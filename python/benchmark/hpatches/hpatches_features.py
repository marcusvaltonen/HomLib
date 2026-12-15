"""
Matches of the HPatches pairs, for hpatches_benchmark.py.

For each pair (image 1 with each of the 5 others in each sequence, 580 pairs), the script matches
features and saves the matched points with the ground-truth homography. The points are centered
on each image's center (HomLib's distortion center), and the homography is in these coordinates.

Pixel coordinates: OpenCV and LightGlue put (0, 0) at the center of the top-left pixel, so the
image center is ((w - 1) / 2, (h - 1) / 2). LoMa puts (0, 0) at the top-left corner of the image
(the center of the top-left pixel is (0.5, 0.5)): the script shifts its points by -0.5 px.

The matches files follow the layout of HEB's (the Homography Estimation Benchmark,
https://github.com/danini/homography-benchmark): for each pair, an Nx10 array of the matches
(common.CORR_COLUMNS), with the ground-truth homography of HPatches, in pixels, and the sizes of
the two images. The loader (hpatches_data.load_matches) centers the points and the homography, and
reads the older files (test-data-v1), which have the centered points and no orientations.

The features and the matcher:
- ``--features sift`` (default): OpenCV SIFT, matched with Lowe's ratio test. Easy to reproduce,
  with no learned model. It uses SIFT's precise upscaling (OpenCV 4.8 or later), which keypoint
  accuracy needs.
- ``--features superpoint``, ``disk``, ``aliked`` or ``sift`` with ``--matcher lightglue``: these
  features matched with LightGlue (Lindenberger et al., ICCV 2023), with its own extractors.
  Wadenbäck et al. (3DV 2026) evaluate on HPatches with SuperPoint and LightGlue, 1024 keypoints,
  and the shorter side of the images resized to 480 pixels: ``--features superpoint --matcher
  lightglue --num_features 1024 --resize 480`` follows their setup. The points are given in the
  original images, so the thresholds and the corner errors of hpatches_benchmark.py are in pixels of
  the original images, while glue-factory's evaluation, and probably Wadenbäck et al., measure them
  in the resized images: ``hpatches_benchmark.py --protocol gluefactory`` measures them as it does.
  LightGlue's SIFT is OpenCV SIFT without precise upscaling, which shifts its points by about
  0.1 px: the script gives it the same SIFT with precise upscaling.
- ``--features loma``: LoMa (Nordström et al., ECCV 2026), which detects, describes and matches the
  points itself. Its pixel origin is the top-left corner of the image: the script shifts its points
  by -0.5 px, to OpenCV's convention.

Each match also gets, in HEB's SNN column, a dissimilarity, lower for a better match: the distance
ratio of the ratio test for SIFT (HEB's SNN ratio), 1 - the match confidence for LightGlue and LoMa.
The loader gives 1 minus it as the ``scores`` of the robust estimators (not sorted). HPatches has no
inlier labels: the inlier column is filled as HEB's, 1.0 for the matches within 5 px of the ground
truth and 0.0 for the others (common.LABEL_THRESHOLD). The benchmarks don't read it: they compute
the true inliers from the ground truth, at their threshold.

The SIFT matches (``--features sift``, with either matcher) also have the angle and the scale of
their keypoints in both images, as HEB's, for the orientation and the SIFT solvers
(``FeatureType.Orientation`` and ``ScaleAndOrientation``):
- the angle is OpenCV's ``KeyPoint.angle``, in degrees, in [0, 360), in pixel coordinates (x to the
  right and y down, so clockwise on the screen): the direction of the dominant image gradient,
  which a homography maps with A^-T, where A is its Jacobian at the point. The solvers take the
  tangent direction, which A maps: the loaders turn the angles by 90 degrees
  (common.corr_orientations, homlib.sift_angle_to_tangent; see
  https://github.com/marcusvaltonen/HomLib/issues/122). On the true inliers of HPatches' viewpoint
  pairs, the angle between the tangents of image i and those of image 1 mapped with A is 2.1
  degrees (median), and 4.8 degrees for the unturned angles;
- the scale is OpenCV's ``KeyPoint.size``, in pixels: twice the Gaussian scale (sigma) of the
  keypoint, which OpenCV calls the diameter of its neighborhood. The solvers use the ratio of the
  two scales of a match, which is that of sigma, and about the square root of the determinant of A.
Both are in the original images: with ``--resize``, LightGlue's SIFT scales and angles, which are
in the resized images, are mapped back. The other features have no angle: their angles and scales
are NaN.

``--export_subset`` writes the matches of 8 pairs (4 viewpoint, 4 illumination) for the regression
test ``python/tests/test_hpatches.py``.

Requirements
------------
pip install 'opencv-python>=4.8' tqdm
For ``--matcher lightglue``: LightGlue from https://github.com/cvg/LightGlue (``pip install -e .``
in a clone). SuperPoint's weights are for non-commercial use only.
For ``--features loma``: LoMa from https://github.com/davnords/LoMa (``pip install -e .`` in a
clone; the PyPI package named ``loma`` is unrelated). Both run much faster on a GPU.

Usage
-----
    python hpatches_features.py --data_dir data --output data/hpatches_sift.npz
    python hpatches_features.py --data_dir data --features superpoint --matcher lightglue \
        --num_features 1024 --resize 480 --output data/hpatches_superpoint_lightglue.npz
    python hpatches_features.py --data_dir data --features loma --output data/hpatches_loma.npz
    python hpatches_features.py --matches data/hpatches_sift.npz --export_subset hpatches_sift_subset.npz
"""

import argparse
from pathlib import Path

import cv2
import numpy as np
from tqdm import tqdm

from hpatches_data import download_hpatches, load_hpatches_pairs, save_matches, save_subset
from common import inlier_labels  # (hpatches_data puts benchmark/ on the path)

SUBSET = ["v_graffiti/2", "v_boat/3", "v_wall/4", "v_bird/2",
          "i_dome/3", "i_castle/2", "i_parking/4", "i_greentea/5"]


def create_sift(**options):
    """OpenCV SIFT with precise upscaling, which removes a shift of the keypoints of the upscaled
    octave (OpenCV >= 4.8)"""
    try:
        return cv2.SIFT_create(**options, enable_precise_upscale=True)
    except (TypeError, cv2.error) as e:
        raise RuntimeError(f"OpenCV {cv2.__version__} has no SIFT precise upscaling: install OpenCV 4.8 or "
                           "later") from e


def sift_matcher(num_features, ratio):
    """match(img1_path, img2_path) -> (points1, points2, snn, angles, scales): Nx2 points in pixels,
    the N distance ratios of the matches, and the angles (KeyPoint.angle, degrees) and the scales
    (KeyPoint.size) of the keypoints, Nx2 (column 0 in image 1, column 1 in image 2)."""
    sift = create_sift(nfeatures=num_features)
    bf = cv2.BFMatcher()
    cache = {}

    def detect(path):
        if path not in cache:
            cache.clear()   # image 1 of a sequence is matched with the 5 others in a row
            cache[path] = sift.detectAndCompute(cv2.imread(path, cv2.IMREAD_GRAYSCALE), None)
        return cache[path]

    def match(path1, path2):
        k1, d1 = detect(path1)
        k2, d2 = sift.detectAndCompute(cv2.imread(path2, cv2.IMREAD_GRAYSCALE), None)
        good = [(m, n) for m, n in bf.knnMatch(d1, d2, k=2) if m.distance < ratio * n.distance]
        kp = [(k1[m.queryIdx], k2[m.trainIdx]) for m, _ in good]
        return (np.array([a.pt for a, _ in kp]).reshape(-1, 2),
                np.array([b.pt for _, b in kp]).reshape(-1, 2),
                np.array([m.distance / n.distance for m, n in good]),
                np.array([(a.angle, b.angle) for a, b in kp], dtype=float).reshape(-1, 2),
                np.array([(a.size, b.size) for a, b in kp], dtype=float).reshape(-1, 2))
    return match


def loma_matcher(num_keypoints):
    """match(img1_path, img2_path) -> (points1, points2, 1 - confidence, None, None): as sift_matcher,
    with no angle and no scale"""
    import torch
    from loma import LoMa, LoMaB
    from loma.loma import filter_matches, to_pixel_coords
    model = LoMa(LoMaB(num_keypoints=num_keypoints))

    @torch.inference_mode()
    def loma_match(path1, path2):
        # LoMa.match, which doesn't return the scores of the matches
        k1, d1, h1, w1 = model.detect_and_describe(path1, None)
        k2, d2, h2, w2 = model.detect_and_describe(path2, None)
        m0, _, scores0, _ = filter_matches(model(k1, k2, d1, d2)["scores"], model.cfg.filter_threshold)
        valid = m0[0] > -1
        return (to_pixel_coords(k1[0][torch.where(valid)[0]], h1, w1).cpu().numpy(),
                to_pixel_coords(k2[0][m0[0][valid]], h2, w2).cpu().numpy(),
                scores0[0][valid].cpu().numpy())

    def match(path1, path2):
        try:
            kpts1, kpts2, scores = loma_match(path1, path2)
        except Exception as e:   # report the pair, and save it with no match
            print(f"LoMa failed on {path1} and {path2}: {e}")
            kpts1 = kpts2 = np.zeros((0, 2))
            scores = np.zeros(0)
        # LoMa's (0, 0) is the top-left corner of the image: shift to OpenCV's convention
        return (np.asarray(kpts1, dtype=float).reshape(-1, 2) - 0.5,
                np.asarray(kpts2, dtype=float).reshape(-1, 2) - 0.5,
                1 - np.asarray(scores, dtype=float).reshape(-1), None, None)
    return match


def lightglue_matcher(features, num_features, resize):
    """match(img1_path, img2_path) -> (points1, points2, 1 - confidence, angles, scales): as
    sift_matcher; angles and scales are None for the features other than SIFT"""
    import torch
    from lightglue import ALIKED, DISK, SIFT, LightGlue, SuperPoint
    from lightglue.utils import ImagePreprocessor, load_image, rbd
    device = "cuda" if torch.cuda.is_available() else "mps" if torch.backends.mps.is_available() else "cpu"
    extractor_class = {"superpoint": SuperPoint, "disk": DISK, "aliked": ALIKED, "sift": SIFT}[features]
    # origin="center": (0, 0) at the center of the top-left pixel, as in OpenCV (LightGlue's default
    # for now; it plans to switch to "corner")
    extractor = extractor_class(max_num_keypoints=num_features, origin="center").eval().to(device)
    if features == "sift" and extractor.conf.backend == "opencv":
        # LightGlue's OpenCV SIFT lacks precise upscaling, which shifts the keypoints of the upscaled
        # octave: use the same SIFT with it, as sift_matcher does (OpenCV >= 4.8)
        c = extractor.conf
        extractor.sift = create_sift(contrastThreshold=c.detection_threshold, nfeatures=c.max_num_keypoints,
                                     edgeThreshold=c.edge_threshold, nOctaveLayers=c.num_octaves)
    matcher = LightGlue(features=features).eval().to(device)
    # resize: the shorter side of the images, in pixels (None: the original images). The extractor
    # gives the keypoints in the original images, but the scales and the orientations of its SIFT
    # in the resized images.
    options = dict(resize=resize, side="short") if resize else dict(resize=None)
    preprocess = ImagePreprocessor(**{**extractor.preprocess_conf, **options})
    cache = {}

    def extract(path):
        """The features of an image, and for SIFT, the sizes of the resized image over those of the
        original image, (sx, sy)"""
        if path not in cache:
            cache.clear()   # image 1 of a sequence is matched with the 5 others in a row
            image = load_image(path).to(device)
            s = preprocess(image[None])[1].cpu().numpy() if features == "sift" else None
            cache[path] = (extractor.extract(image, **options), s)
        return cache[path]

    def frames(f, s, indices):
        """The angles (degrees) and the scales of the keypoints of SIFT features f, in the original
        image. A gradient direction (cos, sin) of the resized image is (sx cos, sy sin) in the
        original image (the resize maps gradients with diag(sx, sy)^-1), and a length is divided by
        sqrt(sx sy). The image keeps its aspect ratio up to the rounding of its sizes, so the angles
        barely change."""
        ori = f["oris"][indices].cpu().numpy().astype(float)
        return (np.degrees(np.arctan2(s[1] * np.sin(ori), s[0] * np.cos(ori))) % 360,
                f["scales"][indices].cpu().numpy().astype(float) / np.sqrt(s[0] * s[1]))

    @torch.no_grad()
    def match(path1, path2):
        (f1, s1), (f2, s2) = extract(path1), extract(path2)
        out = rbd(matcher({"image0": f1, "image1": f2}))
        m = out["matches"]
        f1, f2 = rbd(f1), rbd(f2)
        angles = scales = None
        if features == "sift":
            (o1, q1), (o2, q2) = frames(f1, s1, m[:, 0]), frames(f2, s2, m[:, 1])
            angles, scales = np.array([o1, o2]).reshape(2, -1).T, np.array([q1, q2]).reshape(2, -1).T
        return (f1["keypoints"][m[:, 0]].cpu().numpy().astype(float),
                f2["keypoints"][m[:, 1]].cpu().numpy().astype(float),
                1 - out["scores"].cpu().numpy().astype(float), angles, scales)
    return match


def compute_matches(seq_dir: Path, match):
    pairs = {}
    for seq_name, i, path1, path2, H in tqdm(list(load_hpatches_pairs(seq_dir)), desc="Matches"):
        p1, p2, snn, angles, scales = match(path1, path2)
        (h1, w1), (h2, w2) = (cv2.imread(p, cv2.IMREAD_GRAYSCALE).shape for p in (path1, path2))
        n = len(p1)
        nan = np.full((n, 2), np.nan)
        # The transfer errors under the ground truth, in the pixels of the points, for the labels
        q = H @ np.vstack([np.reshape(p1, (n, 2)).T, np.ones(n)])
        with np.errstate(divide="ignore", invalid="ignore"):
            errors = np.linalg.norm(q[:2] / q[2] - np.reshape(p2, (n, 2)).T, axis=0)
        corr = np.hstack([p1, p2, nan if angles is None else angles, nan if scales is None else scales,
                          np.reshape(snn, (n, 1)), inlier_labels(errors)[:, None]])
        pairs[f"{seq_name}/{i}"] = dict(corr=corr, H=H, width=w1, height=h1, width2=w2, height2=h2)
    return pairs


def main():
    parser = argparse.ArgumentParser(description="Matches of the HPatches pairs")
    parser.add_argument("--data_dir", type=str, default="data", help="Directory for HPatches data")
    parser.add_argument("--features", choices=["sift", "superpoint", "disk", "aliked", "loma"], default="sift")
    parser.add_argument("--matcher", choices=["ratio", "lightglue"], default="ratio",
                        help="Lowe's ratio test (OpenCV SIFT only) or LightGlue")
    parser.add_argument("--num_features", type=int, default=None,
                        help="Keypoints per image (default: 4000 for OpenCV SIFT, 2048 for LightGlue and LoMa)")
    parser.add_argument("--ratio", type=float, default=None, help="Ratio test threshold (default: 0.8)")
    parser.add_argument("--resize", type=int, default=None,
                        help="With LightGlue: resize the shorter side of the images to this size")
    parser.add_argument("--output", type=str, default=None,
                        help="The matches file to write (default: <data_dir>/hpatches_<features>[_lightglue].npz)")
    parser.add_argument("--matches", type=str, default=None, help="An existing matches file (with --export_subset)")
    parser.add_argument("--export_subset", type=str, default=None,
                        help="Write the matches of the 8 pairs of the regression test to this file")
    args = parser.parse_args()

    if args.matches:
        if not args.export_subset:
            parser.error("--matches needs --export_subset")
        matches = Path(args.matches)
    else:
        if args.matcher == "lightglue" and args.features == "loma":
            parser.error("LoMa matches its own points: --features loma doesn't take --matcher lightglue")
        if args.resize and args.matcher != "lightglue":
            parser.error("--resize needs --matcher lightglue")
        if args.ratio is not None and args.matcher != "ratio":
            parser.error("--ratio needs --matcher ratio")
        if args.features == "loma":
            match = loma_matcher(args.num_features or 2048)
        elif args.matcher == "lightglue":
            match = lightglue_matcher(args.features, args.num_features or 2048, args.resize)
        elif args.features == "sift":
            match = sift_matcher(args.num_features or 4000, 0.8 if args.ratio is None else args.ratio)
        else:
            parser.error(f"--features {args.features} needs --matcher lightglue")
        pairs = compute_matches(download_hpatches(Path(args.data_dir)), match)
        name = args.features if args.features == "loma" or args.matcher == "ratio" else f"{args.features}_lightglue"
        output = Path(args.output or Path(args.data_dir) / f"hpatches_{name}.npz")
        save_matches(output, pairs)
        print(f"Wrote the matches of {len(pairs)} pairs to {output}")
        matches = output
    if args.export_subset:
        save_subset(matches, Path(args.export_subset), SUBSET)
        print(f"Wrote {len(SUBSET)} pairs to {args.export_subset}")


if __name__ == "__main__":
    main()

"""
Matches of the HPatches pairs, for hpatches_benchmark.py.

For each pair (image 1 with each of the 5 others in each sequence, 580 pairs), the script matches
features and saves the matched points with the ground-truth homography. The points are centered
on each image's center (HomLib's distortion center), and the homography is in these coordinates.

Pixel coordinates: OpenCV and LightGlue put (0, 0) at the center of the top-left pixel, so the
image center is ((w - 1) / 2, (h - 1) / 2). LoMa puts (0, 0) at the top-left corner of the image
(the center of the top-left pixel is (0.5, 0.5)): the feature class shifts its points by -0.5 px.

The matches files follow the layout of HEB's (the Homography Estimation Benchmark,
https://github.com/danini/homography-benchmark): for each pair, an Nx10 array of the matches
(common.CORR_COLUMNS), with the ground-truth homography of HPatches, in pixels, and the sizes of
the two images. The loader (hpatches_data.load_matches) centers the points and the homography, and
reads the older files (test-data-v1), which have the centered points and no orientations.

The features and the matcher (implemented in ``benchmark/features.py``):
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
  0.1 px: ``SIFT(matcher="lightglue")`` applies the precise upscaling fix.
- ``--features loma``: LoMa (Nordström et al., ECCV 2026), which detects, describes and matches the
  points itself. Its pixel origin is the top-left corner of the image: the feature class shifts its
  points by -0.5 px, to OpenCV's convention.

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
import sys
from pathlib import Path

import cv2
import numpy as np
from tqdm import tqdm

from hpatches_data import download_hpatches, load_hpatches_pairs, save_matches, save_subset

# features.py and common.py are in the parent directory (benchmark/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from features import add_feature_args, create_matcher  # noqa: E402
from common import match_corr  # noqa: E402

SUBSET = ["v_graffiti/2", "v_boat/3", "v_wall/4", "v_bird/2",
          "i_dome/3", "i_castle/2", "i_parking/4", "i_greentea/5"]


def compute_matches(seq_dir: Path, matcher):
    pairs = {}
    for seq_name, i, path1, path2, H in tqdm(list(load_hpatches_pairs(seq_dir)), desc="Matches"):
        result = matcher(path1, path2)
        (h1, w1), (h2, w2) = (cv2.imread(p, cv2.IMREAD_GRAYSCALE).shape for p in (path1, path2))
        p1 = np.asarray(result.points1, dtype=float).reshape(-1, 2)
        p2 = np.asarray(result.points2, dtype=float).reshape(-1, 2)
        n = len(p1)
        # The transfer errors under the ground truth, in the pixels of the points, for the labels
        q = H @ np.vstack([p1.T, np.ones(n)])
        with np.errstate(divide="ignore", invalid="ignore"):
            errors = np.linalg.norm(q[:2] / q[2] - p2.T, axis=0)
        # Only SIFT's angles and scales have HEB's conventions (see the module's docstring)
        corr = match_corr(result, errors, sift=matcher.name == "sift")
        pairs[f"{seq_name}/{i}"] = dict(corr=corr, H=H, width=w1, height=h1, width2=w2, height2=h2)
    return pairs


def main():
    parser = argparse.ArgumentParser(description="Matches of the HPatches pairs")
    parser.add_argument("--data_dir", type=str, default="data", help="Directory for HPatches data")
    add_feature_args(parser)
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
        try:
            matcher = create_matcher(args)
        except ValueError as e:
            parser.error(str(e))
        pairs = compute_matches(download_hpatches(Path(args.data_dir)), matcher)
        name = args.features if args.features == "loma" or args.matcher == "bfmatcher" else f"{args.features}_lightglue"
        output = Path(args.output or Path(args.data_dir) / f"hpatches_{name}.npz")
        save_matches(output, pairs)
        print(f"Wrote the matches of {len(pairs)} pairs to {output}")
        matches = output
    if args.export_subset:
        save_subset(matches, Path(args.export_subset), SUBSET)
        print(f"Wrote {len(SUBSET)} pairs to {args.export_subset}")


if __name__ == "__main__":
    main()

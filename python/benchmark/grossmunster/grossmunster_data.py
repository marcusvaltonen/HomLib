"""Grossmünster Church: the image pairs, and the matches files of grossmunster_ground_truth.py."""

import json
import sys
from pathlib import Path

import numpy as np

# common.py is in the parent directory (benchmark/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import corr_orientations  # noqa: E402

# The six pairs of Wadenbäck et al. (3DV 2026, Section 5), images DSC_<n>.JPG. The first five are
# those given by the authors (https://github.com/marcusvaltonen/HomLib/issues/42), who dropped
# (2515, 2516) and (2516, 2517) for too few SIFT matches; they don't know the sixth, "in the
# neighbourhood". It is here (2519, 2520), the next pair of consecutive images, with 203 matches:
# - the paper's "seven images [...] for which it was possible to extract six consecutive image
#   pairs" suggests (2515, 2517) instead, which links the seven images of the five pairs once 2516 is
#   dropped. But only about 20 of its 531 SIFT matches are on the wall (within 3 px of the ground
#   truth), and every solver finds the facades in the background instead (an error above 0.4, where
#   the paper's are all about 0.04);
# - (2511, 2512), before the first pair, has 268 matches but also about 20 on the wall, and some
#   solvers fail on it.
# grossmunster_benchmark.py --pairs runs on others.
PAIRS = [(2512, 2513), (2513, 2514), (2514, 2515), (2517, 2518), (2518, 2519), (2519, 2520)]
# The other candidate for the sixth pair, which the matches files also have
OTHER_PAIRS = [(2515, 2517)]
# The pair of Fig. 8 (inliers and rectified images), in the paper's order
FIGURE_PAIR = (2518, 2517)
# The images rectified in Fig. 8, each with the distortion estimated on its pair
RECTIFIED_PAIRS = [(2512, 2513), (2514, 2515), (2519, 2520)]
# The paper's LOMSAC settings, as its authors gave them (https://github.com/marcusvaltonen/HomLib/issues/42):
# a 5 px inlier threshold, at least 500 iterations (and HomLib's default maximum, 10,000), 10 local
# optimization steps of 4 least-squares iterations, and a final least-squares refinement
THRESHOLD = 5.0
MIN_ITERATIONS = 500
LOMSAC_SETTINGS = dict(num_lo_steps=10, num_lsq_iterations=4, final_least_squares=True)


def image_name(n):
    return f"DSC_{n}.JPG"


def pair_key(a, b):
    return f"{a}-{b}"


def save_matches(path: Path, pairs, scene):
    """Save the matches to a .npz file. pairs maps "a-b" to dict(corr: the matches of images a and
    b, Nx10, in the layout of HEB (common.CORR_COLUMNS: the points in pixels, the SIFT angles in
    degrees and scales, the SNN ratio, and the inlier labels, 1.0 within 5 px of the ground truth and
    0.0 otherwise, as HEB's: common.LABEL_THRESHOLD); H: the ground truth, in the coordinates
    centered on the principal point). scene: dict of arrays (the calibration, the camera
    centers, the plane points...) and of JSON-serializable values, saved as "scene:<name>"; its
    principal_point centers the points."""
    flat = {}
    for k, p in pairs.items():
        flat[k + ":corr"], flat[k + ":H"] = p["corr"], p["H"]
    for name, v in scene.items():
        flat[f"scene:{name}"] = v if isinstance(v, np.ndarray) else np.array(json.dumps(v))
    np.savez_compressed(path, **flat)


def load_matches(path: Path):
    """(pairs, scene) saved by save_matches, or of the older files (test-data-v1). The pairs are
    dicts of x, y: 2xN points centered on the principal point; H: the ground truth in these
    coordinates; scores: N scores, 1 - the SNN ratio; ori, scale: 2xN orientations (the tangent
    directions, in radians: common.corr_orientations) and scales of the keypoints, row 0 in image a
    and row 1 in image b. The inlier labels of the file aren't returned: the benchmark doesn't use
    them. The older files have the centered points and the scores (":x", ":y", ":scores") instead of
    ":corr", and no orientations: ori and scale are None."""
    flat = np.load(path)
    pairs, scene = {}, {}
    for f in flat.files:
        k, name = f.rsplit(":", 1)
        if k == "scene":
            v = flat[f]
            scene[name] = json.loads(v.item()) if v.dtype.kind == "U" else v
        else:
            pairs.setdefault(k, {})[name] = flat[f]
    for p in pairs.values():
        if "corr" in p:
            corr = p.pop("corr")
            p["x"], p["y"] = (corr[:, 0:2] - scene["principal_point"]).T, (corr[:, 2:4] - scene["principal_point"]).T
            p["scores"] = 1 - corr[:, 8]
            p["ori"], p["scale"] = corr_orientations(corr)
        else:
            p["ori"] = p["scale"] = None
    return pairs, scene

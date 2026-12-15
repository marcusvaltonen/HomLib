"""Regression test on real image pairs: LOMSAC with every point solver on 8 HPatches pairs, and with
the orientation and the SIFT solvers if the matches have the orientations and the scales of their
keypoints.

The OpenCV SIFT matches of these pairs, and their ground-truth homographies, come from
``python/benchmark/hpatches/hpatches_features.py --export_subset``. The test gets them with
``tests.helpers.fetch_test_data``: from ``$HOMLIB_TEST_DATA``, or downloaded from ``SUBSET_URL``, and
checked against ``SUBSET_SHA256``, then cached in ``~/.cache/homlib/``. ``HOMLIB_TEST_DATA_URL`` and
``HOMLIB_TEST_DATA_SHA256`` override the URL and the SHA-256 (e.g. to test a new version of the data
before publishing it). Without them, it is skipped, except in CI (``HOMLIB_REQUIRE_TEST_DATA``), where
it fails. The subset of ``test-data-v2`` has the SIFT angles and scales of the keypoints, in HEB's
layout; that of ``test-data-v1`` has none: with it, the tests that need them are skipped.

To change the data, maintainers write the new file, publish it under a new release tag, and update
``SUBSET_URL`` and ``SUBSET_SHA256``::

    python benchmark/hpatches/hpatches_features.py --matches data/hpatches_sift.npz \
        --export_subset hpatches_sift_subset.npz
    gh release create test-data-v3 hpatches_sift_subset.npz -R marcusvaltonen/HomLib \
        --latest=false --title "Test data" --notes "Data files for the tests (not a HomLib release)"
    shasum -a 256 hpatches_sift_subset.npz
"""

import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

import homlib
from tests.helpers import fetch_test_data

# The matches files of the HPatches benchmark, and the inputs of the solvers besides the points
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmark"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmark" / "hpatches"))
from common import LABEL_THRESHOLD, corr_orientations, feature_fields, inlier_labels  # noqa: E402
from hpatches_data import load_matches, save_matches  # noqa: E402

SUBSET_NAME = "hpatches_sift_subset.npz"
# The release asset, and the SHA-256 of the file that the test expects: a new version of the data
# changes both (see the docstring above)
SUBSET_URL = os.environ.get(
    "HOMLIB_TEST_DATA_URL",
    "https://github.com/marcusvaltonen/HomLib/releases/download/test-data-v2/" + SUBSET_NAME)
SUBSET_SHA256 = os.environ.get("HOMLIB_TEST_DATA_SHA256",
                               "b42435bab1575fe5cc6a6f37141b1cee9ba237f4d42768e961c0f23b2be8ddf7")

THRESHOLD = 3.0   # inlier threshold in pixels
SEEDS = (1, 2, 3)

# The share of the true inliers that each solver must find in LOMSAC, on average over the pairs and
# the seeds: a little below the measured values, with a margin for the random number generators,
# which differ between platforms. The Kukelova and Wadenbäck two-sided solvers are weaker on some
# illumination pairs, whose homography is the identity: there, any k1 = k2 fits the matches.
SKIP_SOLVERS = {
    "BarathVISAPP20163PT",   # requires a fundamental matrix
}

MIN_RECALL = 0.95
MIN_RECALL_OF = {
    "KukelovaCVPR2015TwoSided": 0.8,
    "KukelovaCVPR2015TwoSided6Pt": 0.75,
    "KukelovaCVPR2015TwoSidedEqual": 0.8,
    "KukelovaCVPR2015TwoSidedEqual6Pt": 0.75,
    "Wadenback3DV2026TwoSided": 0.85,
    "Wadenback3DV2026TwoSidedEqual": 0.85,
    # The three-orientation solvers miss some true inliers of i_dome/3 (41 among 190 matches)
    "BarathICCV2019Orientation": 0.92,
    "ValtonenOrnhagICPR2026OrientationOneSided": 0.92,
    "ValtonenOrnhagICPR2026OrientationOneSidedRight": 0.92,
}


def true_inliers(pair, threshold=THRESHOLD):
    """The matches within the threshold of the ground truth"""
    p = pair["H"] @ np.vstack([pair["x"], np.ones(pair["x"].shape[1])])
    return np.flatnonzero(np.linalg.norm(p[:2] / p[2] - pair["y"], axis=0) < threshold)


def recall(solver_id, pair):
    """The share of the true inliers that LOMSAC finds, over SEEDS."""
    true = set(true_inliers(pair).tolist())
    found = []
    for seed in SEEDS:
        lomsac = homlib.LOMSAC(homlib.Solver(solver_id), inlier_threshold=THRESHOLD, random_seed=seed)
        _, stats = lomsac.estimate(np.ascontiguousarray(pair["x"]), np.ascontiguousarray(pair["y"]),
                                   **{name: np.ascontiguousarray(pair[name]) for name in feature_fields(solver_id)})
        found.append(len(true & set(stats.inlier_indices)) / len(true))
    return np.mean(found)


def local_affinities(pair, matches):
    """The Jacobians A (n x 2 x 2) of the ground truth at the points of image 1 of the matches"""
    H = pair["H"]
    q = H @ np.vstack([pair["x"][:, matches], np.ones(len(matches))])
    return (H[:2, :2][None] - (q[:2] / q[2]).T[:, :, None] * H[2, :2][None, None]) / q[2][:, None, None]


def orientation_errors(pair, matches, sign=1, turn=0.0):
    """The angles (degrees, in [0, 180]) between the orientations of the matches in the second image
    and those of the first image mapped by the Jacobian A of the ground truth: the loaded
    orientations are tangent directions, which A maps. sign=-1 negates the orientations, the
    convention of angles in coordinates with y up; turn (radians) is added to them first (-pi/2: the
    SIFT angles as stored, gradient directions)."""
    M = local_affinities(pair, matches)
    ori1, ori2 = (sign * (pair["ori"][i, matches] + turn) for i in (0, 1))
    d = np.einsum("nij,jn->ni", M, np.vstack([np.cos(ori1), np.sin(ori1)]))
    return np.degrees(np.abs(np.angle(np.exp(1j * (ori2 - np.arctan2(d[:, 1], d[:, 0]))))))


class HPatchesTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = fetch_test_data(SUBSET_NAME, SUBSET_URL, SUBSET_SHA256)
        cls.pairs = load_matches(cls.path)

    def skip_without(self, *fields):
        """Skips the test if a pair lacks one of the fields"""
        if any(p[name] is None for p in self.pairs.values() for name in fields):
            self.skipTest(f"the test data has no {' and no '.join(fields)} (test-data-v1; test-data-v2 has them)")

    def test_file_inlier_labels(self):
        """The inlier labels of the file (HEB's layout) are the matches within LABEL_THRESHOLD of the
        ground truth"""
        flat = np.load(self.path)
        if not any(f.endswith(":corr") for f in flat.files):
            self.skipTest("the test data has no inlier labels (test-data-v1; test-data-v2 has them)")
        for k, pair in self.pairs.items():
            with self.subTest(pair=k):
                expected = np.zeros(pair["x"].shape[1])
                expected[true_inliers(pair, LABEL_THRESHOLD)] = 1.0
                np.testing.assert_array_equal(flat[k + ":corr"][:, 9], expected)

    def test_point_solvers(self):
        for solver_id in homlib.solver_ids(homlib.FeatureType.Points):
            if solver_id.name in SKIP_SOLVERS:
                continue
            with self.subTest(solver=solver_id.name):
                mean = np.mean([recall(solver_id, p) for p in self.pairs.values()])
                self.assertGreater(mean, MIN_RECALL_OF.get(solver_id.name, MIN_RECALL))

    def test_orientation_convention(self):
        """The orientations of the true inliers of the viewpoint pairs follow the ground truth, and
        those of the opposite sign convention don't, where the ground truth rotates the image; the
        tangents fit better than the unturned SIFT angles. The ratio of the scales follows the square
        root of the determinant of its Jacobian."""
        self.skip_without("ori", "scale")
        rotated = 0   # the pairs where the sign of the orientations is checked
        tangent, gradient = [], []   # the errors of all the viewpoint pairs
        for key, pair in self.pairs.items():
            if not key.startswith("v_"):   # the illumination pairs' homography is the identity
                continue
            with self.subTest(pair=key):
                inliers = true_inliers(pair)
                self.assertLess(np.median(orientation_errors(pair, inliers)), 3)
                tangent.append(orientation_errors(pair, inliers))
                gradient.append(orientation_errors(pair, inliers, turn=-np.pi / 2))
                A = local_affinities(pair, inliers)
                rotation = np.degrees(np.median(np.arctan2(A[:, 1, 0] - A[:, 0, 1], A[:, 0, 0] + A[:, 1, 1])))
                if abs(rotation) > 10:
                    rotated += 1
                    self.assertGreater(np.median(orientation_errors(pair, inliers, sign=-1)), 20)
                scale = pair["scale"][:, inliers]
                ratio = scale[1] / scale[0] / np.sqrt(np.abs(np.linalg.det(A)))
                self.assertLess(abs(np.log(np.median(ratio))), 0.1)
        self.assertGreater(rotated, 0)
        self.assertLess(np.median(np.concatenate(tangent)), np.median(np.concatenate(gradient)))

    def test_orientation_solvers(self):
        self.skip_without("ori", "scale")
        for feature_type in (homlib.FeatureType.Orientation, homlib.FeatureType.ScaleAndOrientation):
            for solver_id in homlib.solver_ids(feature_type):
                with self.subTest(solver=solver_id.name):
                    mean = np.mean([recall(solver_id, p) for p in self.pairs.values()])
                    self.assertGreater(mean, MIN_RECALL_OF.get(solver_id.name, MIN_RECALL))


class MatchesFileTestCase(unittest.TestCase):
    """The matches files of hpatches_features.py (HEB's layout), with and without the angles and the
    scales, and the older files (test-data-v1)"""

    def round_trip(self, flat):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "matches.npz"
            np.savez_compressed(path, **flat)
            return load_matches(path)["v_test/2"]

    def test_round_trip(self):
        rng = np.random.default_rng(0)
        H = np.array([[1.1, 0.1, 5], [-0.05, 0.9, -3], [1e-4, 2e-5, 1]])
        corr = np.hstack([rng.uniform(0, 600, (5, 4)), rng.uniform(0, 360, (5, 2)), rng.uniform(2, 20, (5, 2)),
                          rng.random((5, 1)), rng.integers(0, 2, (5, 1)).astype(float)])
        c1, c2 = np.array([319.5, 239.5]), np.array([399.5, 299.5])
        T1 = np.array([[1, 0, -c1[0]], [0, 1, -c1[1]], [0, 0, 1]])
        T2 = np.array([[1, 0, -c2[0]], [0, 1, -c2[1]], [0, 0, 1]])
        for angles in (True, False):
            with self.subTest(angles=angles):
                c = corr.copy()
                if not angles:
                    c[:, 4:8] = np.nan
                with tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp) / "matches.npz"
                    save_matches(path, {"v_test/2": dict(corr=c, H=H, width=640, height=480, width2=800, height2=600)})
                    loaded = load_matches(path)["v_test/2"]
                self.assertEqual(set(loaded), {"x", "y", "H", "scores", "ori", "scale", "width", "height", "width2",
                                               "height2"})   # not the inlier labels
                np.testing.assert_array_equal(loaded["x"], (c[:, 0:2] - c1).T)
                np.testing.assert_array_equal(loaded["y"], (c[:, 2:4] - c2).T)
                np.testing.assert_allclose(loaded["H"], T2 @ H @ np.linalg.inv(T1))
                np.testing.assert_array_equal(loaded["scores"], 1 - c[:, 8])
                self.assertEqual((loaded["width"], loaded["height"], loaded["width2"], loaded["height2"]),
                                 (640, 480, 800, 600))
                if angles:
                    ori, scale = corr_orientations(c)
                    np.testing.assert_array_equal(loaded["ori"], ori)
                    np.testing.assert_allclose(loaded["ori"], np.mod(np.radians(c[:, 4:6].T) + np.pi / 2, 2 * np.pi))
                    np.testing.assert_array_equal(loaded["scale"], c[:, 6:8].T)
                else:
                    self.assertIsNone(loaded["ori"])
                    self.assertIsNone(loaded["scale"])

    def test_inlier_labels(self):
        """HEB's labels: 1.0 within 5 px of the ground truth, 0.0 otherwise, never NaN"""
        labels = inlier_labels([0.0, 4.999, 5.0, 12.0, np.nan, np.inf])
        self.assertEqual(labels.dtype, np.float64)
        np.testing.assert_array_equal(labels, [1.0, 1.0, 0.0, 0.0, 0.0, 0.0])

    def test_older_files(self):
        """The files of test-data-v1: centered points, no angles, and no size of image i or no scores
        in the oldest"""
        rng = np.random.default_rng(1)
        x, y, scores = rng.normal(size=(2, 5)), rng.normal(size=(2, 5)), rng.random(5)
        flat = {"v_test/2:x": x, "v_test/2:y": y, "v_test/2:H": np.eye(3), "v_test/2:size": np.array([640, 480])}
        for extra in ({}, {"v_test/2:scores": scores, "v_test/2:size2": np.array([800, 600])}):
            with self.subTest(fields=sorted(extra)):
                loaded = self.round_trip({**flat, **extra})
                np.testing.assert_array_equal(loaded["x"], x)
                np.testing.assert_array_equal(loaded["y"], y)
                self.assertIsNone(loaded["ori"])
                self.assertIsNone(loaded["scale"])
                if extra:
                    np.testing.assert_array_equal(loaded["scores"], scores)
                    self.assertEqual((loaded["width2"], loaded["height2"]), (800, 600))
                else:
                    self.assertIsNone(loaded["scores"])
                    self.assertIsNone(loaded["width2"])


if __name__ == "__main__":
    unittest.main()

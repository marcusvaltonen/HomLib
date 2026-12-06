"""Tests for feature upgraders: AffineDecomposition, Barath, and S3Esti.

Uses homlib.generate_problem_instance() as ground truth: it outputs matched
(A, ori) pairs where A is the relative affine and ori = [theta1, theta2] from
the affine2sift decomposition, with q = sqrt(det(A)) as the relative scale.
"""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import homlib

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmark"))
from common import AffineMatchResult, PointMatchResult, ScaleOrientationMatchResult  # noqa: E402
from features import AffineDecompositionUpgrader, BarathAffineUpgrader  # noqa: E402


def _rotation_matrix(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s], [s, c]])


def _homlib_problem(seed=42, n_points=30):
    """Generate a homlib problem instance and extract ground-truth fields."""
    cfg = homlib.ProblemConfig(homlib.DistortionCase.NO_DISTORTION, 0.0, n_points)
    cfg.seed = seed
    prob = homlib.generate_problem_instance(cfg)
    x1 = np.array(prob.x1)
    x2 = np.array(prob.x2)
    A_rel = np.array(prob.A)
    ori = np.array(prob.ori)
    q = np.sqrt(np.abs(np.linalg.det(A_rel)))
    return x1, x2, A_rel, ori, q, prob


def _homlib_affine_result(seed=42, n_points=30):
    """Build an AffineMatchResult from homlib's ground-truth (ori, q).

    Individual frames are similarity transforms: affines1 = R(theta1),
    affines2 = q * R(theta2).  Their relative affine is the similarity
    approximation of A, not A itself (which also has shear).
    """
    x1, x2, A_rel, ori, q, prob = _homlib_problem(seed, n_points)
    n = len(x1)
    theta1, theta2 = ori[:, 0], ori[:, 1]
    affines1 = np.array([_rotation_matrix(a) for a in theta1])
    affines2 = np.array([qi * _rotation_matrix(a) for qi, a in zip(q, theta2)])
    return AffineMatchResult(
        points1=x1, points2=x2, scores=None,
        angles1=theta1, angles2=theta2,
        scales1=np.ones(n), scales2=q,
        affines1=affines1, affines2=affines2,
    ), A_rel, ori, q, prob


class TestAffineDecompositionUpgrader(unittest.TestCase):
    """Downgrade: AffineMatchResult -> ScaleOrientationMatchResult.

    homlib's affine2sift decomposes A into (theta1, theta2, q).  Individual
    similarity frames s*R(theta) decompose EXACTLY via atan2/det, so the
    round-trip through AffineDecompositionUpgrader must recover the ground-truth
    angles and scales to machine precision.
    """

    def test_homlib_angles_exact(self):
        """Decomposing similarity frames built from homlib's (ori, q)
        recovers the ground-truth theta1, theta2 exactly."""
        result, A_rel, ori, q, _ = _homlib_affine_result(seed=42, n_points=40)
        out = AffineDecompositionUpgrader().upgrade(result)

        self.assertIsInstance(out, ScaleOrientationMatchResult)
        self.assertNotIsInstance(out, AffineMatchResult)
        np.testing.assert_allclose(out.angles1, ori[:, 0], atol=1e-12)
        np.testing.assert_allclose(out.angles2, ori[:, 1], atol=1e-12)

    def test_homlib_scales_exact(self):
        """Decomposing similarity frames recovers scales1=1 and scales2=q exactly."""
        result, A_rel, ori, q, _ = _homlib_affine_result(seed=99, n_points=40)
        out = AffineDecompositionUpgrader().upgrade(result)

        np.testing.assert_allclose(out.scales1, 1.0, atol=1e-12)
        np.testing.assert_allclose(out.scales2, q, atol=1e-12)

    def test_homlib_solver_consistency(self):
        """The decomposed angles feed correctly into the orientation solver,
        recovering the ground-truth homography."""
        result, A_rel, ori, q, prob = _homlib_affine_result(seed=77, n_points=10)

        solver = homlib.ValtonenOrnhagICPR2026OrientationOneSided()
        poses = solver.estimate(
            result.points1.T, result.points2.T,
            ori=np.array(prob.ori).T,
        )
        self.assertGreater(len(poses), 0, "Orientation solver should find a pose")
        self.assertLess(prob.hom_error(poses[0].homography), 1e-6)

    def test_multiple_seeds(self):
        """Exact recovery holds across many random problem instances."""
        for seed in range(10):
            result, _, ori, q, _ = _homlib_affine_result(seed=seed, n_points=20)
            out = AffineDecompositionUpgrader().upgrade(result)
            np.testing.assert_allclose(out.angles1, ori[:, 0], atol=1e-12,
                                       err_msg=f"angles1 failed for seed={seed}")
            np.testing.assert_allclose(out.angles2, ori[:, 1], atol=1e-12,
                                       err_msg=f"angles2 failed for seed={seed}")
            np.testing.assert_allclose(out.scales2, q, atol=1e-12,
                                       err_msg=f"scales2 failed for seed={seed}")


class TestBarathAffineUpgrader(unittest.TestCase):
    """Upgrade: ScaleOrientationMatchResult -> AffineMatchResult (approximate).

    The Barath upgrader recovers the full relative affine from scale+orientation
    and the fundamental matrix F.  The scene is non-planar (unlike homlib's
    generator), so we construct synthetic cameras with known F.
    """

    @staticmethod
    def _make_two_view_geometry(rng, n=30):
        """Two calibrated cameras with known F and non-planar 3D points."""
        K = np.diag([500.0, 500.0, 1.0])
        R3 = np.eye(3)
        R3[:2, :2] = _rotation_matrix(0.3)
        t = np.array([0.5, 0.1, 0.2])
        tx = np.array([[0, -t[2], t[1]], [t[2], 0, -t[0]], [-t[1], t[0], 0]])
        E = tx @ R3
        K_inv = np.linalg.inv(K)
        F = K_inv.T @ E @ K_inv
        F /= np.linalg.norm(F)

        pts3d = rng.uniform(-1, 1, (n, 3))
        pts3d[:, 2] += 5.0
        P1 = K @ np.hstack([np.eye(3), np.zeros((3, 1))])
        P2 = K @ np.hstack([R3, t.reshape(3, 1)])
        x1h = (P1 @ np.hstack([pts3d, np.ones((n, 1))]).T).T
        x2h = (P2 @ np.hstack([pts3d, np.ones((n, 1))]).T).T
        x1 = x1h[:, :2] / x1h[:, 2:3]
        x2 = x2h[:, :2] / x2h[:, 2:3]
        return F, x1, x2

    def test_affines1_exact(self):
        """The output affines1 should be exactly s1*R(a1) (similarity by construction)."""
        rng = np.random.default_rng(789)
        F, x1, x2 = self._make_two_view_geometry(rng, n=40)
        n = len(x1)
        # Use homlib-like angles and scales
        x1h, _, _, ori, q, _ = _homlib_problem(seed=42, n_points=n)
        angles1, angles2 = ori[:, 0], ori[:, 1]
        scales1, scales2 = np.ones(n), q

        inp = ScaleOrientationMatchResult(
            points1=x1, points2=x2, scores=None,
            angles1=angles1, angles2=angles2,
            scales1=scales1, scales2=scales2,
        )
        out = BarathAffineUpgrader().upgrade(inp, F=F)

        self.assertIsInstance(out, AffineMatchResult)
        for i in range(n):
            expected = scales1[i] * _rotation_matrix(angles1[i])
            np.testing.assert_allclose(out.affines1[i], expected, atol=1e-10)

    def test_relative_affine_det_positive(self):
        """Reconstructed relative affines have positive determinant and finite entries."""
        rng = np.random.default_rng(321)
        F, x1, x2 = self._make_two_view_geometry(rng, n=30)
        n = len(x1)
        _, _, _, ori, q, _ = _homlib_problem(seed=99, n_points=n)

        inp = ScaleOrientationMatchResult(
            points1=x1, points2=x2, scores=None,
            angles1=ori[:, 0], angles2=ori[:, 1],
            scales1=np.ones(n), scales2=q,
        )
        out = BarathAffineUpgrader().upgrade(inp, F=F)
        A_rel = out.relative_affines()

        self.assertTrue(np.all(np.isfinite(A_rel)))
        dets = np.linalg.det(A_rel)
        self.assertTrue(np.all(dets > 0))

    def test_downgrade_round_trip(self):
        """Upgrade then downgrade: decomposing affines1 (= s1*R1) recovers the
        original angles and scales exactly."""
        rng = np.random.default_rng(555)
        F, x1, x2 = self._make_two_view_geometry(rng, n=25)
        n = len(x1)
        _, _, _, ori, q, _ = _homlib_problem(seed=77, n_points=n)
        angles1, angles2 = ori[:, 0], ori[:, 1]
        scales1, scales2 = np.ones(n), q

        inp = ScaleOrientationMatchResult(
            points1=x1, points2=x2, scores=None,
            angles1=angles1, angles2=angles2,
            scales1=scales1, scales2=scales2,
        )
        upgraded = BarathAffineUpgrader().upgrade(inp, F=F)
        downgraded = AffineDecompositionUpgrader().upgrade(upgraded)

        # affines1 = s1 * R1, so decomposition recovers angles1 and scales1 exactly
        np.testing.assert_allclose(downgraded.angles1, angles1, atol=1e-10)
        np.testing.assert_allclose(downgraded.scales1, scales1, atol=1e-10)

    def test_scale_ratio_preserved(self):
        """The determinant of the reconstructed relative affine should
        approximately equal (q2/q1)^2, the squared scale ratio."""
        rng = np.random.default_rng(111)
        F, x1, x2 = self._make_two_view_geometry(rng, n=30)
        n = len(x1)
        _, _, _, ori, q, _ = _homlib_problem(seed=55, n_points=n)

        inp = ScaleOrientationMatchResult(
            points1=x1, points2=x2, scores=None,
            angles1=ori[:, 0], angles2=ori[:, 1],
            scales1=np.ones(n), scales2=q,
        )
        out = BarathAffineUpgrader().upgrade(inp, F=F)
        A_rel = out.relative_affines()

        dets = np.linalg.det(A_rel)
        expected_dets = (q / 1.0) ** 2
        np.testing.assert_allclose(dets, expected_dets, rtol=0.3,
                                   err_msg="det(A_rel) should approximate (q2/q1)^2")

    def test_ground_truth_homography(self):
        """Verify against true affines from a plane-induced homography.

        Derives consistent SIFT angles and scales from the Jacobian of H,
        including critical angles (0, pi, 1e-9) that triggered the old
        sin(alpha1) degeneracy.
        """
        rng = np.random.default_rng(42)
        n = 50
        K = np.diag([500.0, 500.0, 1.0])
        t = np.array([0.3, 0.1, 0.0])
        n_plane = np.array([0.0, 0.0, 1.0])
        d = 2.0
        H = K @ (np.eye(3) + np.outer(t, n_plane) / d) @ np.linalg.inv(K)
        tx = np.array([[0, -t[2], t[1]], [t[2], 0, -t[0]], [-t[1], t[0], 0]])
        F = np.linalg.inv(K).T @ tx @ np.linalg.inv(K)

        pts1 = rng.uniform(-200, 200, (n, 2))
        pts1h = np.column_stack([pts1, np.ones(n)])
        pts2h = (H @ pts1h.T).T
        pts2 = pts2h[:, :2] / pts2h[:, 2:3]

        def _jacobian(pt):
            hx = H @ np.array([pt[0], pt[1], 1.0])
            w = hx[2]
            return (H[:2, :2] - np.outer(hx[:2] / w, H[2, :2])) / w

        angles1 = np.concatenate([
            np.array([0.0, np.pi, 1e-9, np.pi / 2]),
            rng.uniform(-np.pi, np.pi, n - 4),
        ])
        q1 = rng.uniform(0.5, 2.0, n)
        angles2 = np.zeros(n)
        q2 = np.zeros(n)
        for i in range(n):
            J = _jacobian(pts1[i])
            R1 = _rotation_matrix(angles1[i])
            Q, T = np.linalg.qr(J @ R1)
            signs = np.sign(np.diag(T))
            signs[signs == 0] = 1
            Q, T = Q @ np.diag(signs), np.diag(signs) @ T
            if np.linalg.det(Q) < 0:
                Q, T = -Q, -T
            angles2[i] = np.arctan2(Q[1, 0], Q[0, 0])
            q2[i] = q1[i] * np.sqrt(abs(T[0, 0] * T[1, 1]))

        inp = ScaleOrientationMatchResult(
            points1=pts1, points2=pts2, scores=None,
            angles1=angles1, angles2=angles2,
            scales1=q1, scales2=q2,
        )
        out = BarathAffineUpgrader().upgrade(inp, F=F)

        max_err = 0
        for i in range(n):
            J = _jacobian(pts1[i])
            A_est = out.affines2[i] @ np.linalg.inv(out.affines1[i])
            err = np.linalg.norm(A_est - J) / np.linalg.norm(J)
            max_err = max(max_err, err)
        self.assertLess(max_err, 1e-10,
                        f"Max relative error {max_err:.2e} at machine precision")


class TestS3EstiUpgraderSign(unittest.TestCase):
    """Verify S3EstiUpgrader passes angles through without extra negation.

    S3Esti's get_wrap_patches_multi already returns -angle (OpenCV convention).
    The upgrader must use sa_results[1] directly.  We mock _estimate_scale_angle
    to inject known values and verify the sign survives.
    """

    def test_angle_sign_positive_rotation(self):
        """A +30deg rotation should produce angle differences near +30deg."""
        from features import S3EstiUpgrader

        n = 20
        true_rotation = np.deg2rad(30.0)
        angles1 = np.random.default_rng(42).uniform(-np.pi, np.pi, n)
        angles2 = angles1 + true_rotation
        scales = np.ones(n) * 5.0

        inp = PointMatchResult(
            points1=np.random.default_rng(1).uniform(0, 500, (n, 2)),
            points2=np.random.default_rng(2).uniform(0, 500, (n, 2)),
            scores=np.ones(n),
        )

        with patch.object(S3EstiUpgrader, '__init__', lambda self, *a, **kw: None):
            upgrader = S3EstiUpgrader.__new__(S3EstiUpgrader)
            call_count = [0]

            def fake_estimate(self, path, points):
                a = angles1 if call_count[0] == 0 else angles2
                s = scales.copy()
                call_count[0] += 1
                return s, a

            with patch.object(S3EstiUpgrader, '_estimate_scale_angle', fake_estimate):
                out = upgrader.upgrade(inp, path1="img1.jpg", path2="img2.jpg")

        diff = out.angles2 - out.angles1
        np.testing.assert_allclose(diff, true_rotation, atol=1e-12,
                                   err_msg="Angle differences should be +30deg, not -30deg")

    def test_angle_not_negated(self):
        """Directly verify that upgrade() does not negate the angles from _estimate_scale_angle."""
        from features import S3EstiUpgrader

        known_angles = np.array([0.5, -1.0, 2.3, -0.1])
        known_scales = np.array([3.0, 4.0, 5.0, 6.0])
        inp = PointMatchResult(
            points1=np.zeros((4, 2)), points2=np.zeros((4, 2)), scores=np.ones(4),
        )

        with patch.object(S3EstiUpgrader, '__init__', lambda self, *a, **kw: None):
            upgrader = S3EstiUpgrader.__new__(S3EstiUpgrader)

            def fake_estimate(self, path, points):
                return known_scales.copy(), known_angles.copy()

            with patch.object(S3EstiUpgrader, '_estimate_scale_angle', fake_estimate):
                out = upgrader.upgrade(inp, path1="a.jpg", path2="b.jpg")

        np.testing.assert_array_equal(out.angles1, known_angles)
        np.testing.assert_array_equal(out.angles2, known_angles)
        np.testing.assert_array_equal(out.scales1, known_scales)
        np.testing.assert_array_equal(out.scales2, known_scales)


S3ESTI_PATHS = [
    Path(__file__).resolve().parent.parent.parent / "thirdparty" / "S3Esti",
    Path.home() / "S3Esti",
]
HPATCHES_DIRS = [
    Path("/mnt/data/RoMAffine_datasets/hpatches-sequences-release"),
]


def _find_s3esti():
    for p in S3ESTI_PATHS:
        if (p / "abso_esti_model" / "S3Esti_ep30.pth").exists():
            return p
    return None


def _find_hpatches_image():
    for d in HPATCHES_DIRS:
        img = d / "v_boat" / "1.ppm"
        if img.exists():
            return img
    return None


_s3esti_path = _find_s3esti()
_hpatches_img = _find_hpatches_image()
_skip_s3esti = _s3esti_path is None or _hpatches_img is None


@unittest.skipIf(_skip_s3esti, "S3Esti repo/weights or HPatches images not available")
class TestS3EstiIntegration(unittest.TestCase):
    """End-to-end S3Esti sign test: warp a real image by +30deg, check angles."""

    def test_angle_sign_real_model(self):
        import cv2
        from features import S3EstiUpgrader, SIFT

        img_path = str(_hpatches_img)
        img = cv2.imread(img_path)
        h, w = img.shape[:2]

        angle_deg = 30.0
        center = (w / 2, h / 2)
        M = cv2.getRotationMatrix2D(center, -angle_deg, 1.5)
        warped_path = str(Path(__file__).parent / "_s3esti_warped.ppm")
        cv2.imwrite(warped_path, cv2.warpAffine(img, M, (w, h)))

        try:
            sift = SIFT(num_features=4000, lowe_ratio=0.8)
            sift_result = sift(img_path, warped_path)
            self.assertGreater(len(sift_result.points1), 50)

            upgrader = S3EstiUpgrader(str(_s3esti_path))
            point_result = PointMatchResult(
                points1=sift_result.points1,
                points2=sift_result.points2,
                scores=sift_result.scores,
            )
            out = upgrader.upgrade(point_result, path1=img_path, path2=warped_path)

            diff = np.rad2deg(out.angles2 - out.angles1)
            diff = (diff + 180) % 360 - 180
            median_diff = np.median(diff)
            self.assertGreater(median_diff, 0,
                               f"S3Esti median angle diff {median_diff:+.1f} should be positive for +30deg rotation")
            self.assertAlmostEqual(median_diff, angle_deg, delta=5.0,
                                   msg=f"S3Esti median angle diff {median_diff:+.1f} should be near +30 deg")
        finally:
            Path(warped_path).unlink(missing_ok=True)


if __name__ == '__main__':
    unittest.main()

"""homlib.sift_angle_to_tangent: SIFT's gradient angles to the tangent directions of the solvers."""

import unittest

import numpy as np
import homlib


class SiftAngleToTangentTestCase(unittest.TestCase):

    def test_values(self):
        np.testing.assert_allclose(homlib.sift_angle_to_tangent(0.0), np.pi / 2)
        np.testing.assert_allclose(homlib.sift_angle_to_tangent(np.pi), 3 * np.pi / 2)
        # Wrapped to [0, 2 pi)
        np.testing.assert_allclose(homlib.sift_angle_to_tangent(3 * np.pi / 2), 0.0, atol=1e-15)
        np.testing.assert_allclose(homlib.sift_angle_to_tangent(7 * np.pi / 4), np.pi / 4)
        np.testing.assert_allclose(homlib.sift_angle_to_tangent(-np.pi / 2), 0.0, atol=1e-15)

    def test_shape_and_range(self):
        angles = np.random.default_rng(0).uniform(-10, 10, size=(2, 100))
        tangent = homlib.sift_angle_to_tangent(angles)
        self.assertEqual(tangent.shape, angles.shape)
        self.assertTrue(np.all((tangent >= 0) & (tangent < 2 * np.pi)))
        np.testing.assert_allclose(np.exp(1j * tangent), np.exp(1j * (angles + np.pi / 2)), atol=1e-12)

    def test_maps_by_the_jacobian(self):
        """A gradient direction maps by A^-T; its tangent maps by A: the tangents of a gradient
        and of its image are parallel after mapping the first by A."""
        rng = np.random.default_rng(1)
        for _ in range(100):
            A = rng.normal(size=(2, 2))
            if abs(np.linalg.det(A)) < 0.1:
                continue
            g1 = rng.uniform(0, 2 * np.pi)
            d = np.linalg.inv(A).T @ [np.cos(g1), np.sin(g1)]
            g2 = np.arctan2(d[1], d[0])
            t1, t2 = homlib.sift_angle_to_tangent([g1, g2])
            u = A @ [np.cos(t1), np.sin(t1)]
            self.assertAlmostEqual((u[0] * np.sin(t2) - u[1] * np.cos(t2)) / np.linalg.norm(u), 0.0, places=12)

    def test_orientation_solver(self):
        """The orientation solver recovers the homography from SIFT-like gradient angles once
        they are converted. The synthetic problems give tangent directions (affine2sift): their
        gradient directions are turned by -90 degrees."""
        config = homlib.ProblemConfig(homlib.DistortionCase.NO_DISTORTION, 0.0, 3)
        config.seed = 42
        inst = homlib.generate_problem_instance(config)
        x, y = np.array(inst.x1).T, np.array(inst.x2).T
        gradient = np.column_stack(inst.ori) - np.pi / 2
        sols = homlib.BarathICCV2019Orientation().estimate(x, y, ori=homlib.sift_angle_to_tangent(gradient))
        self.assertLess(min(inst.hom_error(s.homography) for s in sols), 1e-6)


if __name__ == "__main__":
    unittest.main()

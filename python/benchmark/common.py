"""What the benchmarks share: the robust estimators, the description of a run (its command and its
environment), the check of the settings of two runs, the mapping of points with an estimated
model, the ABCs for feature matchers, and the match result types."""

import datetime
import os
import platform
import shlex
import subprocess
import sys
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import homlib


# ---------------------------------------------------------------------------
# Match result types
# ---------------------------------------------------------------------------

@dataclass
class PointMatchResult:
    """Matched point correspondences between two images."""
    points1: np.ndarray
    points2: np.ndarray
    scores: np.ndarray | None = None


@dataclass(kw_only=True)
class OrientationMatchResult(PointMatchResult):
    """Point matches with per-keypoint orientation (radians). SIFT's angles are gradient directions:
    convert them with homlib.sift_angle_to_tangent before the orientation solvers; the axes of
    affine frames are tangents already."""
    angles1: np.ndarray
    angles2: np.ndarray


@dataclass(kw_only=True)
class ScaleOrientationMatchResult(OrientationMatchResult):
    """Point matches with per-keypoint orientation and scale."""
    scales1: np.ndarray
    scales2: np.ndarray


@dataclass(kw_only=True)
class AffineMatchResult(ScaleOrientationMatchResult):
    """Point matches with per-keypoint affine frames (2x2)."""
    affines1: np.ndarray
    affines2: np.ndarray

    def relative_affines(self):
        """affines2 @ inv(affines1) per correspondence, as Nx2x2."""
        return self.affines2 @ np.linalg.inv(self.affines1)

    @classmethod
    def from_lafs(cls, laf1, laf2, scores=None):
        """Construct from LAFs (Nx2x3): centroid = col 2, affine = cols 0:2,
        angle = atan2(a21, a11), scale = sqrt(|det(affine)|)."""
        points1 = laf1[:, :, 2]
        points2 = laf2[:, :, 2]
        aff1 = laf1[:, :, :2]
        aff2 = laf2[:, :, :2]
        angles1 = np.arctan2(aff1[:, 1, 0], aff1[:, 0, 0])
        angles2 = np.arctan2(aff2[:, 1, 0], aff2[:, 0, 0])
        scales1 = np.sqrt(np.abs(np.linalg.det(aff1)))
        scales2 = np.sqrt(np.abs(np.linalg.det(aff2)))
        return cls(points1=points1, points2=points2, scores=scores,
                   angles1=angles1, angles2=angles2,
                   scales1=scales1, scales2=scales2,
                   affines1=aff1, affines2=aff2)


# ---------------------------------------------------------------------------
# Feature registry
# ---------------------------------------------------------------------------

class FeatureRegistry:
    """Registry of CLI-available feature matchers, populated automatically by
    ``FeatureMatcher.__init_subclass__``.  Feature names are the lowercase class name."""
    _features: dict = {}

    @classmethod
    def register(cls, feature_cls):
        cls._features[feature_cls.__name__.lower()] = feature_cls

    @classmethod
    def get(cls, name):
        return cls._features.get(name)

    @classmethod
    def feature_names(cls):
        return sorted(cls._features)

    @classmethod
    def matcher_names(cls):
        return sorted({m for fc in cls._features.values()
                       for m in getattr(fc, 'cli_matchers', ())})


# ---------------------------------------------------------------------------
# Feature matcher ABC
# ---------------------------------------------------------------------------

class FeatureMatcher(ABC):
    """A feature type with extraction and matching.  Subclasses are named by feature type
    (SIFT, SuperPoint, AffNet, ...), not by matcher.

    Subclasses that should be available from the CLI define a ``from_args(args)`` classmethod
    and ``cli_matchers`` (the set of valid ``--matcher`` values).  ``__init_subclass__``
    auto-registers them in ``FeatureRegistry`` under their lowercase class name.  Private
    base classes (name starting with ``_``) are excluded."""
    supported_features: set

    @property
    def name(self):
        """Lowercase class name — used as the feature identifier everywhere."""
        return type(self).__name__.lower()

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if not cls.__name__.startswith('_') and hasattr(cls, 'from_args'):
            FeatureRegistry.register(cls)

    def __init__(self):
        self._cache = {}

    @abstractmethod
    def _extract(self, path):
        """Extract features from a single image.  Returns a dict of keypoints, descriptors,
        and any extra data the matcher needs."""
        ...

    def extract(self, path):
        """Cached _extract(): holds up to 2 entries, LRU eviction."""
        if path in self._cache:
            self._cache[path] = self._cache.pop(path)
        else:
            if len(self._cache) >= 2:
                self._cache.pop(next(iter(self._cache)))
            self._cache[path] = self._extract(path)
        return self._cache[path]

    @abstractmethod
    def _match_features(self, features1, features2):
        """Match two sets of extracted features.  Returns a PointMatchResult or subclass.
        Typically delegates to a private matcher method (_match_ratio_test, _match_lightglue,
        etc.)."""
        ...

    def match(self, path1, path2):
        """Extract from both images, then match.  End-to-end systems (LoMa, ALoMa) override
        this entirely."""
        f1 = self.extract(path1)
        f2 = self.extract(path2)
        return self._match_features(f1, f2)

    def __call__(self, path1, path2):
        return self.match(path1, path2)


# ---------------------------------------------------------------------------
# Feature upgrader ABC
# ---------------------------------------------------------------------------

class FeatureUpgrader(ABC):
    """Enriches match results with additional geometric features."""
    input_type: type
    output_type: type

    @abstractmethod
    def upgrade(self, result, **kwargs):
        ...


# The robust estimators: their names in HomLib, and the names of their inlier threshold and of their
# iteration bounds. MAGSAC++ has no threshold, but a largest noise level, sigma_max, which also
# selects its final inliers (the matches within sigma_max). Only LOMSAC gets the benchmark's seed
# here: GC-RANSAC and MAGSAC++ take a `seed` too (#85), not passed yet, and SupeRANSAC's runs are
# deterministic.
BACKENDS = {
    "lomsac": ("LOMSAC", "inlier_threshold", "min_num_iterations", "max_num_iterations"),
    "gcransac": ("GCRANSAC", "threshold", "min_iterations", "max_iterations"),
    "magsac": ("MAGSAC", "sigma_max", "min_iterations", "max_iterations"),
    "superansac": ("SupeRANSAC", "inlier_threshold", "min_iterations", "max_iterations"),
}


def make_estimator(backend, solver, threshold, iterations, seed,
                   min_iterations=None, non_minimal_strategy=None,
                   non_minimal_solver=None, **extra):
    """The robust estimator, with the inlier threshold, and exactly this many iterations if
    iterations isn't None, or at least min_iterations if it isn't None. extra: other settings of the
    backend, by their names in HomLib."""
    cls, threshold_name, min_name, max_name = BACKENDS[backend]
    options = {threshold_name: threshold, **extra}
    if iterations is not None:
        options.update({min_name: iterations, max_name: iterations})
    elif min_iterations is not None:
        options[min_name] = min_iterations
    if backend == "lomsac":
        options["random_seed"] = seed
    nm_settings = {}
    if non_minimal_strategy is not None:
        nm_settings["strategy"] = non_minimal_strategy
    if nm_settings:
        options["non_minimal_settings"] = nm_settings
    if non_minimal_solver is not None:
        options["non_minimal_solver"] = non_minimal_solver
    return getattr(homlib, cls)(solver, **options)


# The columns of a match in the matches files of HEB (corr_* in its .h5 files), which the HPatches and
# Grossmünster files follow (":corr"): the points in pixels (x1, y1, x2, y2), the SIFT angles of the
# two keypoints in degrees (OpenCV's KeyPoint.angle: the direction of the image gradient, in the
# pixel coordinates, y down), their scales (OpenCV's KeyPoint.size, twice the Gaussian scale sigma),
# the SNN ratio of the match (Lowe's ratio; lower is better), and whether it is an inlier of the
# ground truth (1.0 or 0.0). Angles and scales are NaN for features without them. The inlier column
# of the HPatches and Grossmünster files follows HEB's labels: see LABEL_THRESHOLD.
CORR_COLUMNS = ("x1", "y1", "x2", "y2", "angle1", "angle2", "scale1", "scale2", "snn", "inlier")

# The inlier labels of the HPatches and Grossmünster matches files: 1.0 for a match within
# LABEL_THRESHOLD pixels of the ground truth (the distance, in image 2, between the match and its
# point of image 1 mapped by the ground-truth homography), 0.0 otherwise, as HEB labels its matches:
# HEB's labeled inliers are all within 5 px of its ground truth (measured on 600 of its test pairs).
# HEB also leaves out a few matches within 5 px (1.7% of its unlabeled ones), presumably those off
# the plane of the homography, which the ground truth alone doesn't tell. The benchmarks don't read
# these labels: the HPatches benchmark computes its true inliers from the ground truth at its
# threshold, the Grossmünster benchmark counts the inliers that the estimator finds, and only HEB's
# benchmark uses HEB's own labels.
LABEL_THRESHOLD = 5.0


def inlier_labels(errors):
    """The inlier column (CORR_COLUMNS) of matches with these transfer errors to the ground truth, in
    pixels: 1.0 below LABEL_THRESHOLD, 0.0 otherwise, also for NaN errors (a point that the ground
    truth maps to infinity)."""
    return (np.asarray(errors) < LABEL_THRESHOLD).astype(float)


def match_corr(result, errors, sift):
    """The matches of a PointMatchResult in HEB's layout (Nx10, CORR_COLUMNS), with the inlier labels
    of these transfer errors (inlier_labels). sift: whether the result is features.SIFT's, whose
    angles (radians, OpenCV's KeyPoint.angle) and scales (KeyPoint.size) are those of CORR_COLUMNS;
    the angles and scales of the other features are NaN."""
    p1 = np.asarray(result.points1, dtype=float).reshape(-1, 2)
    p2 = np.asarray(result.points2, dtype=float).reshape(-1, 2)
    n = len(p1)
    angles, scales = np.full((n, 2), np.nan), np.full((n, 2), np.nan)
    if sift:
        angles = np.degrees(np.column_stack([result.angles1, result.angles2]).astype(float)).reshape(-1, 2) % 360
        scales = np.column_stack([result.scales1, result.scales2]).astype(float).reshape(-1, 2)
    snn = 1 - np.asarray(result.scores, dtype=float).reshape(n, 1)   # the scores are 1 - SNN ratio for SIFT
    return np.hstack([p1, p2, angles, scales, snn, inlier_labels(errors).reshape(n, 1)])


def corr_orientations(corr):
    """(ori, scale) of matches in HEB's layout (Nx10, CORR_COLUMNS), as the estimators take them:
    2xN orientations, the tangent directions in radians (the SIFT angles turned by 90 degrees,
    homlib.sift_angle_to_tangent), and 2xN scales (KeyPoint.size); row 0 for image 1, row 1 for
    image 2. (None, None) if the matches have no angle (NaN)."""
    if len(corr) and np.isnan(corr[:, 4:8]).all():
        return None, None
    return homlib.sift_angle_to_tangent(np.radians(corr[:, 4:6].T)), np.ascontiguousarray(corr[:, 6:8].T)


def feature_fields(solver_id):
    """The fields of the matches, besides the points, that a solver needs, as the keyword arguments
    of the estimators' estimate(): () for the point solvers, ("ori",) for the orientation solvers,
    ("ori", "scale") for the SIFT solvers (scale and orientation); None for the affine solvers,
    whose affinities the matches files don't have."""
    return {homlib.FeatureType.Points: (), homlib.FeatureType.Orientation: ("ori",),
            homlib.FeatureType.ScaleAndOrientation: ("ori", "scale")}.get(homlib.Solver(solver_id).feature_type)


def missing_fields(solver_id, pairs):
    """The fields that a solver needs (feature_fields) and that some pair of pairs (dicts) lacks, as
    a list; ["affinities"] for the affine solvers (a guard: the benchmarks don't offer them)"""
    fields = feature_fields(solver_id)
    if fields is None:
        return ["affinities"]
    return [name for name in fields if any(p.get(name) is None for p in pairs.values())]


def inlier_indices(stats):
    """The indices of the inliers that the estimator found"""
    return stats.inlier_indices if hasattr(stats, "inlier_indices") else stats.inliers


def cpu_model():
    """The model of the CPU, or platform.processor() (often only the architecture) if unknown"""
    try:
        if sys.platform == "darwin":
            return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True,
                                  text=True, check=True).stdout.strip()
        if sys.platform.startswith("linux"):
            with open("/proc/cpuinfo") as f:
                for line in f:
                    if line.startswith("model name"):
                        return line.split(":", 1)[1].strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return platform.processor()


def git_commit():
    """The commit of the repository of the scripts, with "-dirty" if it has uncommitted changes, or
    None outside a git checkout. It can differ from the HomLib that is installed."""
    def git(*args):
        return subprocess.run(["git", "-C", str(Path(__file__).parent), *args], capture_output=True,
                              text=True, check=True).stdout.strip()
    try:
        return git("rev-parse", "HEAD") + ("-dirty" if git("status", "--porcelain", "--untracked-files=no") else "")
    except (OSError, subprocess.SubprocessError):
        return None


def opencv_version():
    try:
        import cv2
        return cv2.__version__
    except ImportError:
        return None


def run_info():
    """The description of a run, saved with its results: the command line, and the environment (the
    host, the versions of HomLib, of its backends and of the Python packages, and the commit of the
    scripts). The environment doesn't count in the check of the settings of two runs."""
    environment = dict(
        date=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        os=platform.platform(), cpu=cpu_model(), cpu_count=os.cpu_count(),
        python=platform.python_version(), homlib=homlib.__version__,
        backends=sorted(name for name, (cls, *_) in BACKENDS.items() if backend_available(cls)),
        numpy=np.__version__, opencv=opencv_version(),
        scripts_commit=git_commit())
    return dict(command=shlex.join([Path(sys.executable).name, *sys.argv]), environment=environment)


def backend_available(cls):
    """Whether HomLib was built with this robust estimator"""
    return cls == "LOMSAC" or bool(getattr(homlib, f"_HAS_{cls.upper()}", False))


def print_runs(run_a, run_b):
    """Prints the commands of two runs, and the differences between their environments (files saved
    before the description of the runs have none)."""
    for label, run in (("A", run_a), ("B", run_b)):
        if run:
            print(f"{label}: {run['command']}")
    if run_a and run_b:
        ea, eb = run_a["environment"], run_b["environment"]
        differ = [f"{k} ({ea.get(k)} vs {eb.get(k)})" for k in sorted(set(ea) | set(eb))
                  if k != "date" and ea.get(k) != eb.get(k)]
        if differ:
            print("The runs have different environments: " + ", ".join(differ))


def warn_settings(settings_a, settings_b):
    """Prints a warning if two runs have different settings, or if one of them has none."""
    if settings_a is None or settings_b is None:
        print("Warning: a file has no settings (saved by an older version of the script): can't check "
              "that the runs have the same settings")
    elif settings_a != settings_b:
        differ = [f"{k} ({settings_a.get(k)} vs {settings_b.get(k)})"
                  for k in sorted(set(settings_a) | set(settings_b)) if settings_a.get(k) != settings_b.get(k)]
        print("Warning: the runs have different settings: " + ", ".join(differ))


def map_points(pose, p):
    """The points p of image 1 mapped to image 2 with an estimated model: undistorted with k1,
    mapped with H, distorted with k2 (division model); and whether each point has an image. It
    hasn't if H maps it to infinity, or if k2 has no distorted point for it (1 - 4 k2 |u|^2 < 0).
    Both are tested before the division and the square root, so that no NaN or infinity is
    created."""
    k1, k2 = pose.distortion_parameter, pose.distortion_parameter2
    # Undistorted with k1 in homogeneous coordinates (w = 1 + k1 |p|^2 as third coordinate): no
    # division by w
    q = np.array(pose.homography) @ np.vstack([p, 1 + k1 * np.sum(p**2, 0)])
    ok = q[2] != 0
    u = np.divide(q[:2], q[2], out=np.zeros_like(q[:2]), where=ok)
    ok &= np.all(np.abs(u) < 1e150, 0)   # a tiny q[2]: |u|^2 would overflow
    u[:, ~ok] = 0
    disc = 1 - 4 * k2 * np.sum(u**2, 0)
    ok &= disc >= 0
    return u * 2 / (1 + np.sqrt(np.where(ok, disc, 0))), ok

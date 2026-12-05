"""
HPatches benchmark of HomLib's point solvers, on precomputed matches (hpatches_features.py).

For each pair, the script runs a robust estimator (LOMSAC by default) with every point solver, and
reports, for the viewpoint and the illumination sequences:
- the share of the true inliers that the estimator finds, the true inliers being the matches within
  the inlier threshold of the ground-truth homography. This share ignores false inliers: the corner
  error accounts for them;
- the AUC of the corner error, which maps the image corners with the estimated model (distortion
  included) and with the ground-truth homography. Wadenbäck et al. (3DV 2026) report the AUC at
  1, 3 and 5 px on HPatches, as "mAA (AUC)";
- the median time of a run.

By default (``--protocol original``), the thresholds and the errors are in pixels of the original
images, on the 580 pairs, and the pairs with no true inlier are left out, since no solver can find
any.

``--protocol gluefactory`` follows glue-factory's HPatches evaluation (gluefactory/eval/hpatches.py
and gluefactory/datasets/hpatches.py in https://github.com/cvg/glue-factory), so that the results
compare with those measured with it:
- each image is resized to 480 px on its shorter side, the other side rounded down (as glue-factory's
  ImagePreprocessor): the points, the ground truth and the image corners are scaled to the resized
  images, so that the inlier threshold, the true inliers and the corner error are in their pixels;
- the ground truth follows glue-factory's convention, which applies the homographies of HPatches to
  coordinates with their origin at the top-left corner of the image, where hpatches_features.py
  applies them with the origin at the center of the top-left pixel (see resize_pair);
- the 8 sequences of large images that glue-factory leaves out (GLUEFACTORY_IGNORED_SCENES) are left
  out: 540 pairs;
- every pair counts in the AUC: a pair with no true inlier counts in the AUC but not in the share of
  the true inliers found, and an estimate with no inlier is a failure, with an infinite corner error;
- the table has a row for all the pairs, as glue-factory's AUCs, besides the rows for the
  illumination and the viewpoint pairs.
glue-factory integrates the AUC with the trapezoidal rule, which adds less than 50 / n points to it
(n: pairs times seeds), so less than 0.1 points on 540 pairs. The robust estimator stays HomLib's,
whereas glue-factory runs OpenCV's findHomography, with a 0.5 px threshold in its configurations of
LightGlue (``--threshold 0.5``). Older matches files, such as the regression test's subset, lack the
sizes of the second images: ``--data_dir`` then gives the directory of HPatches, whose images have
them.

``--backend gcransac|magsac|superansac`` replaces LOMSAC with another robust estimator, if HomLib was
built with it (see BACKENDS for the settings that it gets).

``--iterations N`` runs the estimator for exactly N iterations, instead of stopping when it is
confident. Several runs give the accuracy as a function of the time, as in Fig. 6 of Wadenbäck et al.

``--output`` saves the command line, the environment (host, versions), the settings and the results
of every pair to a JSON file, and ``--compare a.json b.json`` prints the differences between two such
runs (e.g. two versions of HomLib), with their standard errors over the pairs, and warns about the
settings that differ.

Usage
-----
    python hpatches_features.py --data_dir data --output data/hpatches_sift.npz
    python hpatches_benchmark.py data/hpatches_sift.npz [--solvers Wadenback3DV2026TwoSided DLT]
                                 [--backend lomsac] [--seeds 3] [--output results.json]
                                 [--protocol gluefactory [--data_dir data]]
    python hpatches_benchmark.py --compare before.json after.json
"""

import argparse
import json
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np
from tqdm import tqdm

import homlib
from hpatches_data import HPATCHES_DIRNAME, add_image_sizes, load_matches

# common.py is in the parent directory (benchmark/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import (  # noqa: E402
    BACKENDS, Benchmark, BenchmarkResults, corner_error, inlier_indices, make_estimator, standard_error)

# glue-factory's HPatches evaluation: the shorter side of the resized images, and the sequences of
# large images that it leaves out (HPatches.ignored_scenes in gluefactory/datasets/hpatches.py)
GLUEFACTORY_RESIZE = 480
GLUEFACTORY_IGNORED_SCENES = ("i_contruction", "i_crownnight", "i_dc", "i_pencils", "i_whitebuilding",
                              "v_artisans", "v_astronautis", "v_talent")


def true_inliers(pair, threshold):
    """The matches within the threshold of the ground-truth homography."""
    x, y, H = pair["x"], pair["y"], pair["H"]
    p = H @ np.vstack([x, np.ones(x.shape[1])])
    return np.flatnonzero(np.linalg.norm(p[:2] / p[2] - y, axis=0) < threshold)


def gluefactory_size(width, height, side=GLUEFACTORY_RESIZE):
    """(width, height) of an image resized as in glue-factory's evaluation (ImagePreprocessor with
    resize=side, side="short"): the shorter side becomes side, and the other is rounded down."""
    aspect_ratio = width / height
    return (int(side * aspect_ratio), side) if aspect_ratio >= 1.0 else (side, int(side / aspect_ratio))


def resize_pair(pair):
    """The pair in pixels of its two images resized as in glue-factory's evaluation. Resizing an
    image of width w to w' maps x to (x + 0.5) w' / w - 0.5 (pixel centers at integer coordinates),
    and the image center (w - 1) / 2 to (w' - 1) / 2: the points, centered on the image center,
    scale by w' / w, and likewise in y.

    The ground truth follows glue-factory's convention: glue-factory applies the homographies of
    HPatches to coordinates with their origin at the top-left corner of the image, whereas
    hpatches_features.py applies them to coordinates with their origin at the center of the
    top-left pixel, as OpenCV. Which convention HPatches itself uses is undetermined. In the
    centered coordinates, glue-factory's ground truth is T(-1/2) H T(1/2), where H is the pair's
    and T(a) the translation by (a, a). The ground truths of the two conventions map the image
    corners 0.08 px apart (median over the 540 pairs, in the resized images), but more than 1 px
    apart on 1.7% of the pairs (5 px on v_charing/3)."""
    w1, h1 = gluefactory_size(pair["width"], pair["height"])
    w2, h2 = gluefactory_size(pair["width2"], pair["height2"])
    S1 = np.diag([w1 / pair["width"], h1 / pair["height"], 1.0])
    S2 = np.diag([w2 / pair["width2"], h2 / pair["height2"], 1.0])
    H = translation(-0.5) @ pair["H"] @ translation(0.5)
    return dict(x=S1[:2, :2] @ pair["x"], y=S2[:2, :2] @ pair["y"], H=S2 @ H @ np.linalg.inv(S1),
                width=w1, height=h1, width2=w2, height2=h2)


def translation(a):
    """The homography of the translation by (a, a)"""
    return np.array([[1.0, 0, a], [0, 1, a], [0, 0, 1]])


def gluefactory_pairs(pairs, data_dir):
    """The pairs of glue-factory's evaluation, resized as in it. data_dir: the directory of HPatches
    (with hpatches-sequences-release), for the sizes of the second images, if the matches file
    lacks them; None if it has them."""
    pairs = {k: p for k, p in pairs.items() if k.split("/")[0] not in GLUEFACTORY_IGNORED_SCENES}
    if any(p["width2"] is None for p in pairs.values()):
        if data_dir is None:
            raise ValueError("the matches file lacks the sizes of the second images, which --protocol "
                             "gluefactory needs: give the directory of HPatches with --data_dir")
        add_image_sizes(pairs, Path(data_dir) / HPATCHES_DIRNAME)
    return {k: resize_pair(p) for k, p in pairs.items()}


class HPatchesRun(NamedTuple):
    recall: float
    corner_error: float
    time: float


@dataclass
class HPatchesResults(BenchmarkResults):
    """Per-solver, per-pair results: each a list of per-seed HPatchesRun."""
    per_solver: dict[str, dict[str, list[HPatchesRun]]] = field(default_factory=dict)

    @property
    def data(self) -> dict:
        return self.per_solver


class HPatchesBenchmark(Benchmark):
    description = "HPatches benchmark of HomLib's point solvers"

    def load_results(self, path):
        """The files saved before the settings were the results alone: their settings are None.
        The files saved before --protocol used the original protocol.  A null share of the true
        inliers found is NaN, and a null corner error is infinite (older files have NaN and
        Infinity instead).  New files save each run as a dict with field names; old files save
        them as lists."""
        with open(path) as f:
            data = json.load(f)
        kind = data.get("kind")
        if kind is not None and kind != "HPatchesResults":
            raise ValueError(f"{path}: expected HPatchesResults, got {kind}")
        run = data.get("run") if "settings" in data else None
        settings, results = ((None, data) if "settings" not in data
                             else ({"protocol": "original", **data["settings"]}, data["results"]))
        for per_pair in results.values():
            for key, runs in per_pair.items():
                for i, r in enumerate(runs):
                    if isinstance(r, dict):
                        r['recall'] = np.nan if r['recall'] is None else r['recall']
                        r['corner_error'] = np.inf if r['corner_error'] is None else r['corner_error']
                        runs[i] = HPatchesRun(**r)
                    else:
                        r[0] = np.nan if r[0] is None else r[0]
                        r[1] = np.inf if r[1] is None else r[1]
                        runs[i] = HPatchesRun(*r)
        return HPatchesResults(per_solver=results, settings=settings, run=run)

    def compare(self, path_a, path_b):
        """The differences between two runs, b - a, for the pairs and solvers of both: share of
        the true inliers found and AUC@5, averaged over the seeds of each pair, with their
        standard errors over the pairs; and the ratio of the median times."""
        a, b = self.compare_preamble(path_a, path_b)
        # With two runs of glue-factory's protocol, also all the pairs together, as its AUCs
        overall = all(s is not None and s["protocol"] == "gluefactory" for s in (a.settings, b.settings))
        ra, rb = a.data, b.data
        print(f"{'Solver':<46s} {'Sequences':<13s} {'Inliers found':>18s} {'AUC@5':>18s} {'Time':>7s}")
        for name in sorted(set(ra) & set(rb)):
            for k in ("illumination", "viewpoint") + (("all",) if overall else ()):
                keys = [key for key in ra[name] if key in rb[name] and k in ("all", self.kind(key))]
                if not keys:
                    continue
                d_recall = (self._per_pair(rb, name, keys, 0) - self._per_pair(ra, name, keys, 0)) * 100
                d_recall = d_recall[np.isfinite(d_recall)]   # without the pairs with no true inlier
                d_auc = (self._per_pair(rb, name, keys, 1) - self._per_pair(ra, name, keys, 1)) * 100
                ratio = np.median(self._per_pair(rb, name, keys, 2)) / np.median(self._per_pair(ra, name, keys, 2))
                mean_recall = d_recall.mean() if len(d_recall) else np.nan
                print(f"{name:<46s} {k:<13s} {mean_recall:+8.2f} ±{standard_error(d_recall):5.2f} pts"
                      f" {d_auc.mean():+8.2f} ±{standard_error(d_auc):5.2f} pts {ratio:6.2f}x")

    def print_results(self, results, overall=False):
        """The table of the results, for the illumination and the viewpoint pairs, and with overall,
        for all the pairs (as glue-factory's evaluation)."""
        keys = next(iter(results.data.values()), {})
        print(f"\n{sum(self.kind(k) == 'viewpoint' for k in keys)} viewpoint and "
              f"{sum(self.kind(k) == 'illumination' for k in keys)} illumination pairs")
        print(f"{'Solver':<46s} {'Sequences':<13s} {'Inliers found':>13s}  AUC@1  AUC@3  AUC@5 AUC@10  "
              f"{'Time (ms)':>9s}")
        for name, per_pair in sorted(results.data.items()):
            for k in ("illumination", "viewpoint") + (("all",) if overall else ()):
                runs = [r for key, rs in per_pair.items() if k in ("all", self.kind(key)) for r in rs]
                if not runs:
                    continue
                recall, err, t = (np.array(v, dtype=float) for v in zip(*runs))
                # The pairs with no true inlier (--protocol gluefactory) have no share of them found
                recall = recall[np.isfinite(recall)]
                # AUC of the cumulative error curve up to each threshold
                aucs = [np.mean(np.maximum(0, 1 - err / th)) * 100 for th in (1, 3, 5, 10)]
                recall = f"{np.mean(recall) * 100:12.2f}%" if len(recall) else f"{'n/a':>13s}"
                print(f"{name:<46s} {k:<13s} {recall}"
                      + "".join(f" {a:6.2f}" for a in aucs) + f"  {np.median(t) * 1e3:9.2f}")

    @staticmethod
    def kind(key):
        return "viewpoint" if key.startswith("v_") else "illumination"

    @staticmethod
    def _per_pair(results, name, keys, i):
        """For each pair, the mean over the seeds of: the share of the true inliers found (i = 0),
        the AUC@5 of the corner error (i = 1), or the time (i = 2)."""
        value = [lambda run: run[0], lambda run: max(0.0, 1 - run[1] / 5), lambda run: run[2]][i]
        return np.array([np.mean([value(run) for run in results[name][key]]) for key in keys])


benchmark = HPatchesBenchmark()


def main():
    parser = argparse.ArgumentParser(description=benchmark.description)
    parser.add_argument("matches", nargs="?", help="The matches file (hpatches_features.py)")
    parser.add_argument("--threshold", type=float, default=3.0,
                        help="Inlier threshold in pixels (of the resized images with --protocol gluefactory)")
    parser.add_argument("--protocol", choices=["original", "gluefactory"], default="original",
                        help="original (default): in pixels of the original images, on the 580 pairs; "
                             "gluefactory: glue-factory's HPatches evaluation, in images resized to 480 px "
                             "(shorter side), on 540 pairs")
    parser.add_argument("--data_dir", type=str, default=None,
                        help="With --protocol gluefactory, for matches files that lack the sizes of the second "
                             "images: the directory of HPatches (with hpatches-sequences-release)")
    parser.add_argument("--backend", choices=sorted(BACKENDS), default="lomsac",
                        help="Robust estimator (default: lomsac). The others need HomLib built with them")
    parser.add_argument("--seeds", type=int, default=3, help="Runs per pair (random seeds, for LOMSAC)")
    parser.add_argument("--iterations", type=int, default=None,
                        help="Run the estimator for exactly this many iterations")
    point_solvers = homlib.solver_ids(homlib.FeatureType.Points)
    parser.add_argument("--solvers", nargs="+", choices=[s.name for s in point_solvers], default=None,
                        help="SolverId names (default: every point solver)")
    parser.add_argument("--non_minimal_strategy", choices=["sample", "overdetermined"], default=None,
                        help="Non-minimal strategy: 'sample' (default) or 'overdetermined'")
    parser.add_argument("--non_minimal_solver", type=str, default=None,
                        help="Separate non-minimal solver name (e.g. FitzgibbonCVPR2001OneSided)")
    parser.add_argument("--output", type=str, default=None,
                        help="Save the command, the environment, the settings and the results to this JSON file")
    parser.add_argument("--compare", nargs=2, metavar=("A", "B"), default=None,
                        help="Print the differences B - A between two saved runs, and exit")
    args = parser.parse_args()
    if args.compare:
        benchmark.compare(*args.compare)
        return

    if not args.matches:
        parser.error("the matches file is required")
    if args.data_dir is not None and args.protocol != "gluefactory":
        parser.error("--data_dir is only used by --protocol gluefactory")
    pairs = load_matches(Path(args.matches))
    if args.protocol == "gluefactory":
        try:
            pairs = gluefactory_pairs(pairs, args.data_dir)
        except (ValueError, OSError) as e:
            parser.error(f"{e} (--data_dir: the directory that contains {HPATCHES_DIRNAME})")

    solvers = homlib.solver_ids(names=args.solvers) if args.solvers else point_solvers
    nm_solver_obj = homlib.Solver(args.non_minimal_solver) if args.non_minimal_solver else None
    per_solver = {s.name: {} for s in solvers}
    for key, pair in tqdm(pairs.items(), desc="Pairs"):
        gt = set(true_inliers(pair, args.threshold).tolist())
        if not gt and args.protocol == "original":
            continue
        x, y = np.ascontiguousarray(pair["x"]), np.ascontiguousarray(pair["y"])
        for s in solvers:
            runs = []
            for seed in range(1, args.seeds + 1):
                estimator = make_estimator(args.backend, homlib.Solver(s), args.threshold, args.iterations, seed,
                                           non_minimal_strategy=args.non_minimal_strategy,
                                           non_minimal_solver=nm_solver_obj)
                t0 = time.perf_counter()
                pose, stats = estimator.estimate(x, y)
                elapsed = time.perf_counter() - t0
                found = set(inlier_indices(stats))
                failed = not found and args.protocol == "gluefactory"
                runs.append(HPatchesRun(
                    len(gt & found) / len(gt) if gt else np.nan,
                    np.inf if failed else corner_error(pose, pair["width"], pair["height"], pair["H"]),
                    elapsed))
            per_solver[s.name][key] = runs
    results = HPatchesResults(per_solver=per_solver)
    if args.output:
        settings = dict(matches=Path(args.matches).name, threshold=args.threshold, backend=args.backend,
                        seeds=args.seeds, iterations=args.iterations, protocol=args.protocol,
                        non_minimal_strategy=args.non_minimal_strategy,
                        non_minimal_solver=args.non_minimal_solver)
        # Strict JSON: null for the share of the true inliers found of a pair with none (NaN), and
        # for the corner error of a failure (infinite); load_results maps them back
        strict = {name: {key: [HPatchesRun(*(None if not np.isfinite(v) else v for v in run))
                               for run in runs]
                         for key, runs in per_pair.items()} for name, per_pair in results.data.items()}
        benchmark.save_results(args.output, HPatchesResults(per_solver=strict, settings=settings), allow_nan=False)
    benchmark.print_results(results, overall=args.protocol == "gluefactory")


if __name__ == "__main__":
    main()

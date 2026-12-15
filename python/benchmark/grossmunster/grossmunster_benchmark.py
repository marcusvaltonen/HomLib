"""
Grossmünster Church benchmark of HomLib's two-sided solvers (and of others with ``--solvers``), on the
matches and the ground truth of grossmunster_ground_truth.py: Table 3 of Wadenbäck et al. (3DV 2026).

The images have fisheye distortion, which the one-parameter division model only approximates, in
both images of each pair: the paper evaluates the two-sided solvers only, those with independent
distortions (k1, k2) and those with an equal distortion (k1 = k2). Each solver runs in LOMSAC (by
default) with the paper's settings, as its authors gave them (issue #42 of HomLib): a 5 px inlier
threshold, at least 500 and at most 10,000 iterations, 10 local optimization steps of 4
least-squares iterations, and a final least-squares refinement on the inliers. For each solver,
the script reports the means over the pairs and the seeds of:
- the paper's homography error, eps = ||H - H_est||_F, where the ground truth H and the estimate
  H_est are each scaled to unit Frobenius norm and positive determinant, in pixel coordinates (with
  the origin at the top-left corner of the image, as the ground truth K (R + t n'^T / d) K^-1 of the
  paper, where K has the principal point), as the paper measures it;
- eps in calibrated coordinates (K^-1 H K), "Error (cal.)": in pixels, the translation entries of H
  dominate its norm, so that eps is small and mostly measures the translation, while the calibrated
  error weighs the rotation and the plane as the synthetic experiments do;
- the number of inliers found;
- the time of a run of LOMSAC's estimate(), as the paper's times.
``--per_pair`` also prints the errors of each pair (median over the seeds).

``--solvers`` runs other solvers than those of Table 3: the other point solvers, and with the matches
files that have the orientations and the scales of the SIFT keypoints, the orientation and the SIFT
solvers (``FeatureType.Orientation`` and ``ScaleAndOrientation``), which model no distortion or that
of one image only.

``--pairs`` selects the pairs among those of the matches file (default: PAIRS in
grossmunster_data.py, the paper's five known pairs and a guess of its sixth, (2519, 2520); the
other candidate, 2515-2517, is in the file too).

``--backend gcransac|magsac|superansac`` replaces LOMSAC with another robust estimator, if HomLib was
built with it (see BACKENDS in common.py); they run their own final refinement.

``--output`` saves the command line, the environment, the settings and the results of every pair to a
JSON file, and ``--compare
a.json b.json`` prints the differences between two such runs, with their standard errors over the
pairs, and warns about the settings that differ.

Usage
-----
    python grossmunster_ground_truth.py --data_dir data/fisheye_grossmunster --sfm_model data/grossmunster_sfm \
        --output data/grossmunster_sift.npz
    python grossmunster_benchmark.py data/grossmunster_sift.npz [--threshold 5] [--seeds 10] [--output results.json]
    python grossmunster_benchmark.py --compare before.json after.json
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

import homlib
from grossmunster_data import LOMSAC_SETTINGS, MIN_ITERATIONS, PAIRS, THRESHOLD, load_matches, pair_key

# common.py is in the parent directory (benchmark/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import (  # noqa: E402
    BACKENDS, feature_fields, inlier_indices, make_estimator, missing_fields, print_runs, run_info, warn_settings)

# Table 3 of the paper: the solvers, and their mean error and mean time (ms)
TABLE3 = [("KukelovaCVPR2015TwoSided", "Kukelova et al. (5pt)", 0.039, 2657),
          ("KukelovaCVPR2015TwoSided6Pt", "Kukelova et al. (6pt)", 0.040, 330),
          ("Wadenback3DV2026TwoSided", "Wadenbäck et al. (5pt)", 0.038, 150),
          ("FitzgibbonCVPR2001TwoSidedEqual", "Fitzgibbon (5pt), k1 = k2", 0.040, 233),
          ("KukelovaCVPR2015TwoSidedEqual", "Kukelova et al. (5pt), k1 = k2", 0.040, 2053),
          ("KukelovaCVPR2015TwoSidedEqual6Pt", "Kukelova et al. (6pt), k1 = k2", 0.039, 321),
          ("Wadenback3DV2026TwoSidedEqual", "Wadenbäck et al. (4.5pt), k1 = k2", 0.039, 84)]


def normalized(H):
    """H scaled to unit Frobenius norm and positive determinant"""
    H = H / np.linalg.norm(H)
    return H if np.linalg.det(H) > 0 else -H


def homography_errors(H, H_est, K, center):
    """The paper's error ||H - H_est||_F of the normalized homographies, in pixel coordinates with the
    origin at the top-left corner of the image (H and H_est map the points centered on the principal
    point, center, in COLMAP's convention), and in calibrated coordinates (K^-1 H K)"""
    T = np.array([[1, 0, center[0]], [0, 1, center[1]], [0, 0, 1.0]])
    Ti, Ki = np.linalg.inv(T), np.linalg.inv(K)
    return (np.linalg.norm(normalized(T @ H @ Ti) - normalized(T @ H_est @ Ti)),
            np.linalg.norm(normalized(Ki @ H @ K) - normalized(Ki @ H_est @ K)))


def main():
    parser = argparse.ArgumentParser(description="Grossmünster Church benchmark of HomLib's solvers")
    parser.add_argument("matches", nargs="?", help="The matches file (grossmunster_ground_truth.py)")
    parser.add_argument("--threshold", type=float, default=THRESHOLD,
                        help="Inlier threshold in pixels (default: %(default)s)")
    parser.add_argument("--backend", choices=sorted(BACKENDS), default="lomsac",
                        help="Robust estimator (default: lomsac). The others need HomLib built with them")
    parser.add_argument("--min_iterations", type=int, default=MIN_ITERATIONS,
                        help="Minimum number of iterations (default: %(default)s)")
    parser.add_argument("--seeds", type=int, default=10, help="Runs per pair (random seeds, for LOMSAC)")
    parser.add_argument("--pairs", nargs="+", default=None,
                        help="The pairs, as a-b (default: PAIRS of grossmunster_data.py)")
    parser.add_argument("--solvers", nargs="+", default=None,
                        choices=[s.name for s in homlib.solver_ids() if feature_fields(s) is not None],
                        help="SolverId names (default: the seven of Table 3)")
    parser.add_argument("--per_pair", action="store_true", help="Also print the errors of each pair")
    parser.add_argument("--output", type=str, default=None,
                        help="Save the command, the environment, the settings and the results to this JSON file")
    parser.add_argument("--compare", nargs=2, metavar=("A", "B"), default=None,
                        help="Print the differences B - A between two saved runs, and exit")
    args = parser.parse_args()
    if args.compare:
        compare(*args.compare)
        return
    if not args.matches:
        parser.error("the matches file is required")

    pairs, scene = load_matches(Path(args.matches))
    keys = args.pairs or [pair_key(a, b) for a, b in PAIRS]
    missing = [k for k in keys if k not in pairs]
    if missing:
        parser.error(f"pairs not in {args.matches}: {', '.join(missing)} (it has {', '.join(sorted(pairs))})")
    names = args.solvers or [s for s, *_ in TABLE3]
    selected = {k: pairs[k] for k in keys}
    lacking = {name: missing for name in names
               if (missing := missing_fields(homlib.SolverId.__members__[name], selected))}
    if lacking:
        parser.error("the matches lack what these solvers need: "
                     + ", ".join(f"{name} ({', '.join(m)})" for name, m in lacking.items()))
    # The backends other than LOMSAC refine their final model by default
    extra = LOMSAC_SETTINGS if args.backend == "lomsac" else {}
    # The principal point, in COLMAP's convention (the origin at the top-left corner of the image)
    center = scene["principal_point"] + 0.5
    # results[solver][pair] = per seed: (error in pixels, error in calibrated coordinates, inliers, time)
    results = {name: {} for name in names}
    for name in names:
        solver_id = homlib.SolverId.__members__[name]
        for key in keys:
            pair = pairs[key]
            x, y = np.ascontiguousarray(pair["x"]), np.ascontiguousarray(pair["y"])
            inputs = {field: np.ascontiguousarray(pair[field]) for field in feature_fields(solver_id)}
            runs = []
            for seed in range(1, args.seeds + 1):
                estimator = make_estimator(args.backend, homlib.Solver(solver_id), args.threshold, None, seed,
                                           min_iterations=args.min_iterations, **extra)
                t0 = time.perf_counter()
                pose, stats = estimator.estimate(x, y, **inputs)
                elapsed = time.perf_counter() - t0
                runs.append((*homography_errors(pair["H"], np.array(pose.homography), scene["K"], center),
                             len(inlier_indices(stats)), elapsed))
            results[name][key] = runs
    if args.output:
        settings = dict(matches=Path(args.matches).name, threshold=args.threshold, backend=args.backend,
                        min_iterations=args.min_iterations, seeds=args.seeds, pairs=keys, **extra)
        with open(args.output, "w") as f:
            json.dump(dict(run=run_info(), settings=settings, results=results), f)
    print_results(results, keys, pairs, args.per_pair)


def print_results(results, keys, pairs, per_pair):
    paper = {s: (label, err, t) for s, label, err, t in TABLE3}
    print(f"\n{len(keys)} pairs: " + ", ".join(f"{k} ({pairs[k]['x'].shape[1]} matches)" for k in keys))
    print(f"{'Solver':<46s} {'Error':>7s} {'Error (cal.)':>12s} {'Inliers':>8s} {'Time (ms)':>10s}   "
          f"{'Paper: error':>12s} {'time (ms)':>9s}")
    for name, per in results.items():
        e, e_cal, n, t = (np.array([run[i] for k in keys for run in per[k]]) for i in range(4))
        # The solvers that aren't in Table 3 have no paper's values
        p = f"{paper[name][1]:12.3f} {paper[name][2]:9d}" if name in paper else ""
        print(f"{name:<46s} {e.mean():7.3f} {e_cal.mean():12.3f} {n.mean():8.1f} {t.mean() * 1e3:10.1f}   {p}")
    if per_pair:
        print("\nError per pair (median over the seeds), in pixel / calibrated coordinates")
        print(f"{'Solver':<46s} " + " ".join(f"{k:>13s}" for k in keys))
        for name, per in results.items():
            print(f"{name:<46s} " + " ".join(f"{np.median([r[0] for r in per[k]]):6.3f}/"
                                             f"{np.median([r[1] for r in per[k]]):6.3f}" for k in keys))


def compare(path_a, path_b):
    """The differences between two runs, b - a, for the pairs and solvers of both: the errors,
    averaged over the seeds of each pair, with their standard errors over the pairs; and the ratio
    of the mean times."""
    runs = []
    for path in (path_a, path_b):
        with open(path) as f:
            runs.append(json.load(f))
    (a, b) = (r["results"] for r in runs)
    print_runs(runs[0].get("run"), runs[1].get("run"))
    warn_settings(runs[0].get("settings"), runs[1].get("settings"))
    print(f"{'Solver':<46s} {'Error':>17s} {'Error (cal.)':>19s} {'Time':>7s}")
    for name in sorted(set(a) & set(b)):
        keys = [k for k in a[name] if k in b[name]]
        mean = lambda res, i: np.array([np.mean([run[i] for run in res[name][k]]) for k in keys])  # noqa: E731
        d, d_cal = mean(b, 0) - mean(a, 0), mean(b, 1) - mean(a, 1)
        ratio = mean(b, 3).mean() / mean(a, 3).mean()
        print(f"{name:<46s} {d.mean():+8.4f} ±{standard_error(d):6.4f} {d_cal.mean():+10.4f} "
              f"±{standard_error(d_cal):6.4f} {ratio:6.2f}x")


def standard_error(d):
    """The standard error of the mean of d: nan with fewer than 2 values"""
    return d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan


if __name__ == "__main__":
    main()

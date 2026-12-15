HPatches benchmark
==================

`HPatches <https://github.com/hpatches/hpatches-dataset>`__ :cite:`Balntas2017` has 116 sequences of 6 images of planar scenes: in the 59
*viewpoint* sequences the camera moves, in the 57 *illumination* sequences the
lighting changes. Each sequence gives the ground-truth homography from its
first image to the 5 others: 580 pairs. The images have no lens distortion, so
the benchmark measures how each solver does on real matches, and what the
distortion solvers lose by estimating parameters that are zero.

It runs a robust estimator (LOMSAC by default) with every point solver on every
pair, 3 times per pair, and reports, for the viewpoint and the illumination
pairs:

**Inliers found**
   The share of the true inliers (the matches within the inlier threshold, 3 px
   by default, of the ground-truth homography) that the estimator returns.
   It ignores the false inliers: the corner error accounts for them. The pairs
   without any true inlier are left out (except with ``--protocol
   gluefactory``).

**AUC@1, AUC@3, AUC@5, AUC@10**
   The corner error of a pair maps the four corners of the first image with
   the estimated model (distortion included) and with the ground truth, and
   averages the distances. The AUC@t is the area under its cumulative curve up
   to t pixels, in percent: 100 for no error, 0 for an error above t or a
   failed estimate. Wadenbäck et al. :cite:`Wadenback2026` report it as "mAA (AUC)".

**Time**
   The median time of a run of the estimator.

Running it
----------

The benchmark reads a matches file: the matches of the 580 pairs, a score per
match, and the ground truth, so that every run compares the solvers on the
same matches. The release
`test-data-v2 <https://github.com/marcusvaltonen/HomLib/releases/tag/test-data-v2>`__
of HomLib has the SIFT matches, and
`test-data-v1 <https://github.com/marcusvaltonen/HomLib/releases/tag/test-data-v1>`__
the others, each with its SHA-256:

- ``hpatches_sift.npz`` (test-data-v2): OpenCV SIFT, with the defaults of
  ``hpatches_features.py`` (below), with the angles and the scales of the
  keypoints;
- ``hpatches_superpoint_lightglue.npz`` (test-data-v1): SuperPoint and
  LightGlue with the setup of Wadenbäck et al. (below);
- ``hpatches_loma.npz`` (test-data-v1): LoMa, 2048 keypoints.

The matches of a pair follow the layout of the matches of
:doc:`HEB <heb>`: one row per match, with the points in pixels
(``x1, y1, x2, y2``), the SIFT angles of the two keypoints in degrees, their
scales, the SNN ratio, and an inlier label; HPatches' ground-truth homography
(in pixels) and the sizes of the two images complete it. The angle is
OpenCV's ``KeyPoint.angle``, in the coordinates of the points (x to the
right, y down): the direction of the image gradient, as HEB's. The scale is
OpenCV's ``KeyPoint.size`` (twice the keypoint's sigma), in pixels. The
angles and scales are NaN for the features that have none (LightGlue's other
features, LoMa). HPatches has no inlier labels of its own, so the file labels
the matches as HEB does: 1.0 within 5 px of the ground truth, 0.0 otherwise
(HEB's labeled inliers are all within 5 px of its ground truth). The
benchmark doesn't read the labels: it computes the true inliers from the
ground truth, at its threshold (3 px by default). The SNN column holds the
distance ratio of SIFT's ratio test, or 1 minus the match confidence for
LightGlue and LoMa: the score of a match is 1 minus it, higher for a better
match. The benchmark doesn't use the scores
yet: they are for the ``scores`` argument of the robust estimators'
``estimate``, which the samplers guided by the quality of the matches use.

When the matches have angles, the benchmark also runs the orientation and the
SIFT solvers (``FeatureType.Orientation`` and ``ScaleAndOrientation``). These
take tangent directions (see :ref:`the orientation convention
<orientation_convention>`): the loader turns SIFT's angles by 90° with
:func:`homlib.sift_angle_to_tangent`, as the HEB and Grossmünster benchmarks
do. The files of ``test-data-v1``, including its ``hpatches_sift.npz``, have
centered points and no angles; the loader still reads them, and runs the
point solvers only.

.. code-block:: bash

   mkdir -p data && cd data
   for f in test-data-v2/hpatches_sift test-data-v1/hpatches_superpoint_lightglue test-data-v1/hpatches_loma; do
       curl -LO https://github.com/marcusvaltonen/HomLib/releases/download/$f.npz
       curl -LO https://github.com/marcusvaltonen/HomLib/releases/download/$f.npz.sha256
       shasum -a 256 -c $(basename $f).npz.sha256
   done
   cd ..

To compute matches of your own, ``hpatches_features.py`` downloads the
HPatches images (about 2 GB) if needed, and writes a matches file:

.. code-block:: bash

   python benchmark/hpatches/hpatches_features.py --data_dir data --output data/hpatches_sift.npz

The default is OpenCV SIFT (4000 keypoints, ratio test at 0.8). ``--matcher
lightglue`` with ``--features superpoint``, ``disk``, ``aliked`` or ``sift``
uses LightGlue, and ``--features loma`` uses LoMa (see
:ref:`their installation <benchmark_installation>`).
The setup of Wadenbäck et al. is SuperPoint and LightGlue with 1024 keypoints
on images resized to 480 px:

.. code-block:: bash

   python benchmark/hpatches/hpatches_features.py --data_dir data --features superpoint \
       --matcher lightglue --num_features 1024 --resize 480 \
       --output data/hpatches_superpoint_lightglue.npz

Then run the solvers, before and after a change:

.. code-block:: bash

   python benchmark/hpatches/hpatches_benchmark.py data/hpatches_sift.npz --output before.json
   # ... change HomLib, and reinstall it ...
   python benchmark/hpatches/hpatches_benchmark.py data/hpatches_sift.npz --output after.json
   python benchmark/hpatches/hpatches_benchmark.py --compare before.json after.json

Besides the :ref:`common options <benchmark_common_options>`, ``--solvers`` selects
the solvers, ``--threshold`` sets the inlier threshold in pixels, and
``--iterations N`` runs exactly N iterations, so that every solver gets the same
budget (as Fig. 6 of Wadenbäck et al.). ``--protocol gluefactory`` follows
`glue-factory <https://github.com/cvg/glue-factory>`__'s HPatches evaluation,
so that the AUCs compare with its results: images resized to a shorter side of
480 px, its ground-truth convention, 540 pairs, and every pair counted.
``--help`` lists all the options, and the scripts' docstrings give the details.

.. _hpatches_results:

Results
-------

Five of the solvers, with OpenCV SIFT matches, LOMSAC, a 3 px threshold and 3
seeds per pair, on an AWS g4dn.xlarge host (Ubuntu 24.04), with the default
settings of both scripts:

.. code-block:: bash

   python benchmark/hpatches/hpatches_features.py --data_dir data --output data/hpatches_sift.npz
   python benchmark/hpatches/hpatches_benchmark.py data/hpatches_sift.npz

.. list-table::
   :header-rows: 1
   :widths: 34 16 14 9 9 10

   * - Solver
     - Sequences
     - Inliers found
     - AUC@3
     - AUC@5
     - Time (ms)
   * - :class:`~homlib.DLT`
     - viewpoint
     - 93.35%
     - 40.68
     - 52.90
     - 8.50
   * -
     - illumination
     - 96.30%
     - 64.51
     - 75.58
     - 6.46
   * - :class:`~homlib.GuoPRL2019`
     - viewpoint
     - 93.29%
     - 40.65
     - 52.95
     - 5.74
   * -
     - illumination
     - 96.22%
     - 64.52
     - 75.58
     - 3.72
   * - :class:`~homlib.FitzgibbonCVPR2001OneSided`
     - viewpoint
     - 93.03%
     - 20.53
     - 31.93
     - 19.24
   * -
     - illumination
     - 95.62%
     - 60.13
     - 72.52
     - 13.47
   * - :class:`~homlib.Wadenback3DV2026OneSided`
     - viewpoint
     - 92.71%
     - 20.88
     - 32.47
     - 13.47
   * -
     - illumination
     - 95.56%
     - 59.87
     - 72.08
     - 8.61
   * - :class:`~homlib.Wadenback3DV2026TwoSided`
     - viewpoint
     - 92.94%
     - 14.55
     - 25.23
     - 18.14
   * -
     - illumination
     - 91.66%
     - 19.30
     - 29.70
     - 8.39

All five solvers find most of the true inliers. The corner error separates
them: on these undistorted images, the solvers without distortion are the most
accurate, and the more distortion parameters a solver estimates, the lower its
AUC. The two-sided solver loses most on the illumination pairs, whose
homography is the identity, which any equal distortion parameters fit.

The orientation and the SIFT solvers, with DLT for reference, on the same
matches (``hpatches_sift.npz`` of test-data-v2, the default command above),
on a MacBook Pro (M5 Pro); the times are left out, since the machine was
busy:

.. list-table::
   :header-rows: 1
   :widths: 40 16 14 9 9

   * - Solver
     - Sequences
     - Inliers found
     - AUC@3
     - AUC@5
   * - :class:`~homlib.DLT`
     - viewpoint
     - 93.71%
     - 42.34
     - 54.62
   * -
     - illumination
     - 96.10%
     - 65.98
     - 76.54
   * - :class:`~homlib.BarathICCV2019Orientation`
     - viewpoint
     - 92.02%
     - 42.23
     - 54.23
   * -
     - illumination
     - 95.25%
     - 65.79
     - 76.19
   * - :class:`~homlib.BarathICCV2019SIFT`
     - viewpoint
     - 90.59%
     - 41.71
     - 53.41
   * -
     - illumination
     - 95.60%
     - 65.53
     - 75.77
   * - :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSided`
     - viewpoint
     - 91.93%
     - 21.60
     - 33.05
   * -
     - illumination
     - 94.52%
     - 61.09
     - 72.44
   * - :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSidedRight`
     - viewpoint
     - 91.76%
     - 21.69
     - 33.45
   * -
     - illumination
     - 94.64%
     - 61.58
     - 72.92

With 2 or 3 matches per sample instead of 4, these solvers find a little fewer
of the true inliers than DLT (1 to 3 points), and are about as accurate as the
point solvers that model the same distortion: Barath and Kukelova's two as DLT,
the one-sided ones as :class:`~homlib.Wadenback3DV2026OneSided` (AUC@5 33.4 on
the viewpoint pairs).

HEB benchmark
=============

`HEB <https://github.com/danini/homography-benchmark>`__, the Homography
Estimation Benchmark of Barath, Mishkin et al. :cite:`Barath2023heb`, has image pairs of 10 scenes of photo collections, with their
SIFT matches, the matches that are inliers of the ground-truth homography, and
the cameras. The scenes aren't planar: each homography maps one plane of the
scene, so most matches are outliers.

``heb_benchmark.py`` follows the paper's protocol (its Section 4). For each
homography, it keeps the matches whose SNN ratio (Lowe's ratio: the descriptor
distance to the nearest neighbour over the distance to the second nearest) is
below a threshold, runs a robust estimator, and measures mAAs (mean average
accuracies: for each of 10 error thresholds, the share of the homographies with
an error below it, averaged over the thresholds), per scene, then averaged over
the scenes:

**mAA (10°, 5 m)**, the main metric
   The average of the mAAs of the rotation error (1 to 10°) and of the
   absolute translation error (0.1 to 5 m) of the pose decomposed from the
   homography.

**mAA of the transfer error**
   The mean distance, in image 2, between the ground-truth inliers of image 1
   mapped by the estimated model and their matches (1 to 20 px; the
   benchmark's code calls it the reprojection error).

**Time**
   The mean time of a run of the estimator.

Besides the point solvers, it runs the orientation and the SIFT solvers
(``FeatureType.Orientation`` and ``ScaleAndOrientation``), with the angles
and the scales of the SIFT keypoints that HEB's matches have. Each match is a
row of ten values: ``x1, y1, x2, y2`` (pixels), the angles of the keypoints in
image 1 and image 2, their scales, the SNN ratio, and whether it is a
ground-truth inlier (the order in which the benchmark's ``test_gcransac.py``
reads them). The labeled inliers are all within 5 px of HEB's ground-truth
homography (on 600 test pairs), but 1.7% of the other matches are too: HEB
applies another condition, presumably that the point lies on the plane. The
HPatches and Grossmünster files label their matches with the 5 px rule alone.

Measured on the ground-truth inliers against HEB's ground-truth homographies,
the angles are OpenCV's ``KeyPoint.angle``, in degrees, in
pixel coordinates (y down): the direction of the image gradient, which the
homography's Jacobian ``A`` maps with ``A⁻ᵀ`` (median error 2.5°, against
4.7° with ``A``, and 6.0° for the angles negated as with y up). The scales are
OpenCV's ``KeyPoint.size``, twice the keypoint's sigma (the smallest is
1.796, as OpenCV's), and their ratio follows ``sqrt(det A)`` (median 1.005).
The solvers take tangent directions (see :ref:`the orientation convention
<orientation_convention>`): the script turns the angles by 90° with
:func:`homlib.sift_angle_to_tangent`, as the HPatches and Grossmünster
benchmarks do, whose matches files follow HEB's layout.

Running it
----------

Download the dataset (33 GB, of which 25 GB for the test split) from the
`link <https://polybox.ethz.ch/index.php/s/R5sPelZ8688It92>`__ of the
`benchmark's README <https://github.com/danini/homography-benchmark#dataset>`__,
and put it in a directory with ``test/`` and ``training_and_validation/`` (or
``train/``). It has the matches, so the benchmark needs no images. The protocol
has two steps: ``tune`` searches, for each solver, the best inlier threshold
and SNN threshold on the 2 training scenes, with 1000 iterations; ``test``
runs each solver with these settings on the 8 test scenes, for exactly 10,
100, 1000 and 10,000 iterations (``--iterations``):

.. code-block:: bash

   python benchmark/heb/heb_benchmark.py tune /path/to/heb --output settings.json
   python benchmark/heb/heb_benchmark.py test /path/to/heb --settings settings.json --output heb.json
   python benchmark/heb/heb_benchmark.py compare before.json after.json

The full dataset takes days on 4 cores, so ``--max_pairs`` evaluates a fixed
random subset of the homographies of each scene (250 for ``tune``, 1000 for
``test``; 0 for all, as the paper). Without ``--settings``, ``test`` uses a
4 px threshold and an SNN threshold of 0.8 for every solver; ``--snn 1`` tests
without prefiltering.

Unlike the paper, only the two thresholds are tuned, and LOMSAC samples
uniformly, so the results compare with the paper's curves without PROSAC. The
benchmark's code has no license, so the script reimplements its metrics; on the
same estimates (without distortion), both give the same errors. The script's
docstring lists the other details.

.. _heb_results:

Results
-------

A smoke run on four solvers, on part of the data (``tune`` on 50 homographies
per training scene, ``test`` on 100 per test scene), with LOMSAC, on an AWS
g4dn.xlarge host (Ubuntu 24.04, 4 processes in parallel):

.. code-block:: bash

   python benchmark/heb/heb_benchmark.py tune /path/to/heb --max_pairs 50 --output settings.json \
       --solvers DLT GuoPRL2019 Wadenback3DV2026TwoSidedEqual Wadenback3DV2026TwoSided
   python benchmark/heb/heb_benchmark.py test /path/to/heb --max_pairs 100 --settings settings.json \
       --output heb.json --solvers DLT GuoPRL2019 Wadenback3DV2026TwoSidedEqual Wadenback3DV2026TwoSided

Each row gives the solver's tuned thresholds, its mAA (10°, 5 m) in percent
for each number of iterations, and the mean time of a run at 1000 iterations:

.. list-table::
   :header-rows: 1

   * - Solver (threshold, SNN)
     - 10 it.
     - 100 it.
     - 1000 it.
     - 10,000 it.
     - Time (1000 it.)
   * - :class:`~homlib.DLT` (6 px, 0.5)
     - 27.1
     - 30.6
     - 33.4
     - 34.2
     - 16.1 ms
   * - :class:`~homlib.GuoPRL2019` (6 px, 0.5)
     - 27.1
     - 30.6
     - 33.4
     - 34.2
     - 5.5 ms
   * - :class:`~homlib.Wadenback3DV2026TwoSidedEqual` (4 px, 0.5)
     - 21.3
     - 27.3
     - 29.8
     - 31.3
     - 11.0 ms
   * - :class:`~homlib.Wadenback3DV2026TwoSided` (3 px, 0.5)
     - 17.4
     - 25.0
     - 28.7
     - 29.6
     - 19.4 ms

The accuracy grows with the number of iterations. On these scenes, which have
little distortion, the solvers without distortion score best. DLT and Guo score
the same, because a homography through 4 points is unique: from the same
samples, both give the same homography; Guo is faster.

The orientation and the SIFT solvers, with three point solvers for
reference, with the default subsets of both steps (``tune`` on 250
homographies per training scene, ``test`` on 1000 per test scene), with
LOMSAC, on a MacBook Pro (M5 Pro, 4 processes in parallel; the machine was
busy, so the times are left out):

.. code-block:: bash

   S="DLT GuoPRL2019 Wadenback3DV2026TwoSided BarathICCV2019Orientation BarathICCV2019SIFT
      ValtonenOrnhagICPR2026OrientationOneSided ValtonenOrnhagICPR2026OrientationOneSidedRight"
   python benchmark/heb/heb_benchmark.py tune /path/to/heb --output settings.json --solvers $S
   python benchmark/heb/heb_benchmark.py test /path/to/heb --settings settings.json --output heb.json --solvers $S

.. list-table::
   :header-rows: 1

   * - Solver (threshold, SNN)
     - 10 it.
     - 100 it.
     - 1000 it.
     - 10,000 it.
   * - :class:`~homlib.DLT` (8 px, 0.6)
     - 23.9
     - 29.7
     - 33.7
     - 35.2
   * - :class:`~homlib.GuoPRL2019` (8 px, 0.6)
     - 23.9
     - 29.7
     - 33.7
     - 35.2
   * - :class:`~homlib.Wadenback3DV2026TwoSided` (6 px, 0.5)
     - 17.8
     - 25.5
     - 28.4
     - 29.7
   * - :class:`~homlib.BarathICCV2019Orientation` (12 px, 0.6)
     - 26.2
     - 31.4
     - 34.0
     - 35.4
   * - :class:`~homlib.BarathICCV2019SIFT` (12 px, 0.7)
     - 24.6
     - 32.7
     - 35.6
     - 36.7
   * - :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSided` (8 px, 0.6)
     - 21.1
     - 28.2
     - 31.6
     - 33.0
   * - :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSidedRight` (8 px, 0.6)
     - 22.8
     - 28.8
     - 31.8
     - 33.5

With the SIFT angles turned into tangent directions, Barath and Kukelova's
solvers, from 2 or 3 matches per sample, are as accurate as DLT or a little
more (BarathICCV2019SIFT: +1.5 to +3 points from 100 iterations on), and the
orientation solvers with one-sided distortion are close to DLT and above the
two-sided point solver, on these scenes with little distortion.

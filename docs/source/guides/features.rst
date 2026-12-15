.. _feature_types_guide:

Feature Types Guide
===================

HomLib supports four kinds of local features, each enabling different
solvers with different minimal sample sizes.  Richer features encode more
geometric information per correspondence, which reduces the minimal sample
size and dramatically improves RANSAC convergence — especially at high
outlier ratios.


Overview
--------

.. list-table::
   :header-rows: 1
   :widths: 18 25 25 12 20

   * - Feature type
     - Input data
     - Typical detectors
     - Min corrs.
     - Available solvers
   * - :attr:`~homlib.FeatureType.Points`
     - ``x``, ``y`` (2×N)
     - SIFT, ORB, SuperPoint
     - 3–6
     - 12 solvers
   * - :attr:`~homlib.FeatureType.Affine`
     - ``x``, ``y`` (2×N) + ``A`` (N×2×2)
     - Hessian-Affine, AffNet, MSER
     - 1–2
     - 3 solvers
   * - :attr:`~homlib.FeatureType.ScaleAndOrientation`
     - ``x``, ``y`` (2×N) + ``ori`` (2×N) + ``scale`` (2×N)
     - SIFT
     - 2
     - 1 solver
   * - :attr:`~homlib.FeatureType.Orientation`
     - ``x``, ``y`` (2×N) + ``ori`` (2×N)
     - SIFT, AffNet, ALoMa
     - 3
     - 2 solvers

A lower minimal sample size means RANSAC needs exponentially fewer iterations
for the same inlier ratio.  For example, at 50% inliers, a 2-point solver
needs roughly 4× the iterations of a single attempt, while a 5-point solver
needs roughly 32×.


Point features
--------------

The most widely supported feature type.  Any standard keypoint detector
and matcher produces point correspondences.

**Data format:**

- ``x`` — shape ``(2, N)``, centred normalised coordinates in image 1.
- ``y`` — shape ``(2, N)``, centred normalised coordinates in image 2.

**Centring and normalisation:**

.. code-block:: python

   import numpy as np

   # Raw pixel matches from a detector
   # pts1, pts2: shape (N, 2) in pixel coordinates
   cx, cy = width / 2, height / 2
   f = focal_length_pixels

   x = ((pts1 - [cx, cy]) / f).T   # shape (2, N)
   y = ((pts2 - [cx, cy]) / f).T

**Usage:**

.. code-block:: python

   import homlib

   solver = homlib.Wadenback3DV2026OneSided()
   poses = solver.estimate(x, y)

   # With RANSAC
   lomsac = homlib.LOMSAC(solver, inlier_threshold=0.07)
   estimate, stats = lomsac.estimate(x, y)

The :class:`~homlib.BarathVISAPP20163PT` solver requires a known fundamental
matrix, which reduces the minimal sample size to **3 points**
:cite:`Barath2016`:

.. code-block:: python

   import cv2
   import homlib

   # Estimate fundamental matrix from correspondences
   F, mask = cv2.findFundamentalMat(pts1, pts2, cv2.FM_RANSAC)

   solver = homlib.BarathVISAPP20163PT(F=F)
   lomsac = homlib.LOMSAC(solver, inlier_threshold=0.07)
   estimate, stats = lomsac.estimate(x, y)


Affine-covariant features
--------------------------

Affine-covariant features capture the local affine deformation around each
keypoint.  Detectors like Hessian-Affine, MSER, or learned methods like
AffNet produce a 2×2 matrix describing the local image transformation at
each correspondence.

Because each match carries more geometric information, only **2
correspondences** are needed for a minimal sample.

**Data format:**

- ``x``, ``y`` — shape ``(2, N)``, same as point features.
- ``A`` — shape ``(N, 2, 2)``, local affine transformation matrices.
  ``A[i]`` is the 2×2 matrix relating the local patch in image 1 to image 2
  for correspondence ``i``.

**Constructing A from OpenCV keypoints:**

When using detectors that output elliptical regions (e.g. Hessian-Affine),
the affine matrix ``A`` encodes the transformation between the local coordinate
frames of matched features.

.. code-block:: python

   import numpy as np
   import homlib

   # A_matrices: shape (N, 2, 2) from your detector/matcher
   solver = homlib.ValtonenOrnhagICPR2026AffineOneSided()
   poses = solver.estimate(x, y, A=A_matrices)

   # With RANSAC
   lomsac = homlib.LOMSAC(solver, inlier_threshold=0.07)
   estimate, stats = lomsac.estimate(x, y, A=A_matrices)

**Available solvers:**

- :class:`~homlib.BarathVISAPP2016Affine` — 2-point, pure homography (no distortion)
  :cite:`Barath2016`.
- :class:`~homlib.BarathVISAPP2016HAF` — 1-point + known fundamental matrix (no distortion)
  :cite:`Barath2016`.  Requires a pre-estimated fundamental matrix ``F`` passed
  to the constructor: ``homlib.BarathVISAPP2016HAF(F=F)``.
- :class:`~homlib.ValtonenOrnhagICPR2026AffineOneSided` — 2-point, one-sided distortion (left).
- :class:`~homlib.ValtonenOrnhagICPR2026AffineOneSidedRight` — 2-point, one-sided distortion (right).


Scale-and-orientation-covariant features
-----------------------------------------

SIFT keypoints provide both a dominant orientation and a characteristic scale.
Scale-and-orientation-covariant solvers exploit both, needing only **2
correspondences** for a minimal sample :cite:`BarathKukelova2019`.

**Data format:**

- ``x``, ``y`` — shape ``(2, N)``, same as point features.
- ``ori`` — shape ``(2, N)``, the keypoint orientations in radians, as
  tangent directions (see :ref:`the orientation convention
  <orientation_convention>`).  Column ``i`` is ``[θ₁ᵢ, θ₂ᵢ]``, the
  orientations in image 1 and image 2.
- ``scale`` — shape ``(2, N)``, the keypoint scales.  Column ``i``
  is ``[s₁ᵢ, s₂ᵢ]``, the scales in image 1 and image 2.  The solver uses
  their ratio, so sigma and OpenCV's ``KeyPoint.size`` (twice sigma) both
  work.

**Usage:**

.. code-block:: python

   import numpy as np
   import homlib

   # angles1, angles2: shape (N,), SIFT keypoint angles in degrees
   # (OpenCV's KeyPoint.angle); scales1, scales2: shape (N,), keypoint scales
   ori = homlib.sift_angle_to_tangent(np.radians(np.vstack([angles1, angles2])))  # shape (2, N)
   scale = np.vstack([scales1, scales2])  # shape (2, N)

   solver = homlib.BarathICCV2019SIFT()
   poses = solver.estimate(x, y, ori=ori, scale=scale)

   # With RANSAC
   lomsac = homlib.LOMSAC(solver, inlier_threshold=0.07)
   estimate, stats = lomsac.estimate(x, y, ori=ori, scale=scale)

**Available solvers:**

- :class:`~homlib.BarathICCV2019SIFT` — 2-point, pure homography (no distortion)
  :cite:`BarathKukelova2019`.


Orientation-covariant features
-------------------------------

Many keypoint detectors (SIFT, AffNet, ALoMa, etc.) assign a dominant
orientation to each keypoint.  Orientation-covariant solvers exploit this
additional information, needing **3 correspondences** instead of 5.

**Data format:**

- ``x``, ``y`` — shape ``(2, N)``, same as point features.
- ``ori`` — shape ``(2, N)``, the keypoint orientations in radians, as
  tangent directions (below).  Column ``i`` is ``[θ₁ᵢ, θ₂ᵢ]``, where
  ``θ₁ᵢ`` and ``θ₂ᵢ`` are the orientations of the keypoints of match ``i``
  in image 1 and image 2 respectively (the solvers take their sines and
  cosines, so the angles needn't be wrapped).

.. _orientation_convention:

**The orientation convention:** the solvers take *tangent directions*: a
direction ``d₁`` in image 1 that the homography's Jacobian ``A`` at the
point maps to the direction ``d₂`` in image 2 (``A d₁`` parallel to ``d₂``),
in the coordinates of the points.  The axis of an affine frame is one, as
given by AffNet or ALoMa.  The angle of SIFT (OpenCV's ``KeyPoint.angle``,
VLFeat, COLMAP) or SURF is instead the direction of the dominant image
gradient, which ``A⁻ᵀ`` maps; turning it by 90° gives the tangent:
:func:`homlib.sift_angle_to_tangent` adds π/2 and wraps the angle to
[0, 2π).  The two agree when ``A`` is a rotation and a scale, but not under
foreshortening: on the true inliers of the HPatches viewpoint pairs, SIFT's
angles turned to tangents fit the ground truth within 2.1° (median), and
unturned within 4.8° (see `HomLib#122
<https://github.com/marcusvaltonen/HomLib/issues/122>`__).  The solvers
ignore the sign of the direction, so +90° and −90° work alike.  The
benchmarks' matches files store SIFT's angles as the extractor gives them,
as HEB does, and their loaders convert them with this function.

**Converting from SIFT angles:**

.. code-block:: python

   import numpy as np
   import homlib

   # angles1, angles2: shape (N,), the SIFT keypoints' angles in degrees, as
   # OpenCV's KeyPoint.angle (gradient directions)
   ori = homlib.sift_angle_to_tangent(np.radians(np.vstack([angles1, angles2])))  # shape (2, N)

   solver = homlib.ValtonenOrnhagICPR2026OrientationOneSided()
   poses = solver.estimate(x, y, ori=ori)

   # With RANSAC
   lomsac = homlib.LOMSAC(solver, inlier_threshold=0.07)
   estimate, stats = lomsac.estimate(x, y, ori=ori)

**Available solvers:**

- :class:`~homlib.BarathICCV2019Orientation` — 3-point (overdetermined), pure homography
  (no distortion) :cite:`BarathKukelova2019`.
- :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSided` — 3-point,
  one-sided distortion (left).
- :class:`~homlib.ValtonenOrnhagICPR2026OrientationOneSidedRight` — 3-point,
  one-sided distortion (right).


Using features with RANSAC backends
------------------------------------

All four feature types work with all four RANSAC backends.  Pass the extra
feature data as keyword arguments to ``estimate()``:

.. code-block:: python

   import homlib

   # Point solver — no extra data needed
   solver_pt = homlib.Wadenback3DV2026OneSided()
   est, stats = homlib.LOMSAC(solver_pt, inlier_threshold=0.07).estimate(x, y)

   # Affine solver — pass A
   solver_aff = homlib.ValtonenOrnhagICPR2026AffineOneSided()
   est, stats = homlib.LOMSAC(solver_aff, inlier_threshold=0.07).estimate(x, y, A=A)

   # Scale-and-orientation solver — pass ori and scale
   solver_sift = homlib.BarathICCV2019SIFT()
   est, stats = homlib.LOMSAC(solver_sift, inlier_threshold=0.07).estimate(x, y, ori=ori, scale=scale)

   # Orientation solver — pass ori
   solver_ori = homlib.ValtonenOrnhagICPR2026OrientationOneSided()
   est, stats = homlib.LOMSAC(solver_ori, inlier_threshold=0.07).estimate(x, y, ori=ori)

The same pattern works for :class:`~homlib.GCRANSAC`, :class:`~homlib.MAGSAC`,
and :class:`~homlib.SupeRANSAC`.

.. seealso::

   :ref:`solver_guide` for the full solver catalog, :ref:`backend_guide` for
   backend configuration, and the :ref:`examples` for worked examples.

#define _USE_MATH_DEFINES

// Copyright (c) 2020 Marcus Valtonen Örnhag
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

#include <Eigen/Dense>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <cfenv>
#include <catch2/catch_test_macros.hpp>

#include "posedata.hpp"
#include "radial.hpp"
#include "problem_instance.hpp"
#include "generate_problem_instance.hpp"
#include "get_barath_visapp_2016.hpp"
#include "get_barath_iccv_2019.hpp"
#include "get_dlt.hpp"
#include "get_fitzgibbon_cvpr_2001.hpp"
#include "get_kukelova_cvpr_2015.hpp"
#include "get_nakano_icpr_2025.hpp"
#include "get_valtonenornhag_icpr_2026.hpp"
#include "get_wadenback_3dv_2026.hpp"
#include "pose_estimator.h"

#include "affine_ransac_estimator.h"
#include "lomsac_runner.h"
#include "orientation_ransac_estimator.h"
#include "scale_orientation_ransac_estimator.h"
#include "ransac_estimator.h"
#include "solver_utils.h"

#ifdef HOMLIB_HAS_GCRANSAC
#include "gcransac_runner.h"
#endif

#ifdef HOMLIB_HAS_MAGSAC
#include "magsac_runner.h"
#include "magsac_gamma_values.h"
#endif

#ifdef HOMLIB_HAS_SUPERANSAC
#include "superansac_runner.h"
#endif


namespace {

struct TestData {
    HomLib::ProblemInstance instance;
    std::vector<Eigen::Vector2d> x;
    std::vector<Eigen::Vector2d> y;
    std::vector<Eigen::Matrix2d> A;
    std::vector<Eigen::Vector2d> ori;
    std::vector<Eigen::Vector2d> scale;
    int n_total;
    int n_outliers;
};

TestData generate_test_data(int seed, int n_points, int n_outliers, HomLib::DistortionCase distortion,
                           double noise = 1e-4) {
    HomLib::ProblemConfig config;
    config.distortion = distortion;
    config.point_noise = noise;
    config.number_points = n_points;
    config.seed = static_cast<unsigned int>(seed);

    HomLib::ProblemInstance inst = HomLib::generate_problem_instance(config);

    std::vector<int> indices(n_points);
    std::iota(indices.begin(), indices.end(), 0);
    std::mt19937 rng(seed);
    std::shuffle(indices.begin(), indices.end(), rng);

    std::normal_distribution<double> outlier_dist(0.0, 5.0);
    for (int i = 0; i < n_outliers; ++i) {
        int idx = indices[i];
        inst.x1[idx] = Eigen::Vector2d(outlier_dist(rng), outlier_dist(rng));
        inst.x2[idx] = Eigen::Vector2d(outlier_dist(rng), outlier_dist(rng));
    }

    TestData data;
    data.instance = inst;
    data.x = inst.x1;
    data.y = inst.x2;
    data.A = inst.A;
    data.ori = inst.ori;
    data.scale = inst.scale;
    data.n_total = n_points;
    data.n_outliers = n_outliers;
    return data;
}

struct FTestData {
    Eigen::Matrix3d H, F;
    std::vector<Eigen::Vector2d> x, y;
    std::vector<Eigen::Matrix2d> A;
    int n_total;
    int n_outliers;
};

static Eigen::Matrix3d skew3(const Eigen::Vector3d &v) {
    Eigen::Matrix3d S;
    S << 0, -v(2), v(1), v(2), 0, -v(0), -v(1), v(0), 0;
    return S;
}

FTestData generate_f_test_data(int seed, int n_points, int n_outliers) {
    const double kPI = 3.14159265358979323846;
    double fov = std::tan(70.0 / 2.0 * kPI / 180.0);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> depth(0.1, 10.0);
    std::uniform_real_distribution<double> coord(-fov, fov);
    std::normal_distribution<double> dir(0.0, 1.0);
    std::normal_distribution<double> outlier_dist(0.0, 5.0);

    FTestData data;
    data.n_total = n_points;
    data.n_outliers = n_outliers;

    for (int att = 0; att < 100; ++att) {
        Eigen::Vector3d t(dir(rng), dir(rng), dir(rng)); t.normalize();
        Eigen::Quaterniond q(dir(rng), dir(rng), dir(rng), dir(rng)); q.normalize();
        Eigen::Matrix3d R = q.toRotationMatrix();
        Eigen::Vector3d n(dir(rng), dir(rng), dir(rng)); n.normalize();
        double alpha = depth(rng) / n(2);
        data.H = alpha * R + t * n.transpose();
        data.F = skew3(t) * R;
        data.x.clear(); data.y.clear(); data.A.clear();
        bool ok = true;
        for (int j = 0; j < n_points; ++j) {
            bool found = false;
            for (int tr = 0; tr < 20; ++tr) {
                Eigen::Vector3d p1{coord(rng), coord(rng), 1.0}; p1.normalize();
                double lam = alpha / n.dot(p1);
                if (lam < 0) continue;
                Eigen::Vector3d p2 = (R * (p1 * lam) + t).normalized();
                if (p2(2) < 0) continue;
                Eigen::Vector2d x2h = p2.hnormalized();
                if (std::abs(x2h(0)) > fov || std::abs(x2h(1)) > fov) continue;
                Eigen::Vector2d x1h = p1.hnormalized();
                double s = data.H(2,0)*x1h(0) + data.H(2,1)*x1h(1) + data.H(2,2);
                Eigen::Matrix2d Aff;
                Aff(0,0) = (data.H(0,0) - data.H(2,0)*x2h(0))/s;
                Aff(0,1) = (data.H(0,1) - data.H(2,1)*x2h(0))/s;
                Aff(1,0) = (data.H(1,0) - data.H(2,0)*x2h(1))/s;
                Aff(1,1) = (data.H(1,1) - data.H(2,1)*x2h(1))/s;
                if (Aff.determinant() < 0) continue;
                data.x.push_back(x1h); data.y.push_back(x2h); data.A.push_back(Aff);
                found = true; break;
            }
            if (!found) { ok = false; break; }
        }
        if (!ok) continue;
        // Add outliers by corrupting the last n_outliers correspondences
        for (int i = n_points - n_outliers; i < n_points; ++i) {
            data.x[i] = Eigen::Vector2d(outlier_dist(rng), outlier_dist(rng));
            data.y[i] = Eigen::Vector2d(outlier_dist(rng), outlier_dist(rng));
        }
        return data;
    }
    return data;
}

} // anonymous namespace


// ---------------------------------------------------------------------------
// The residual that every backend uses
// ---------------------------------------------------------------------------

namespace {

// Points where computing the residual used to give a NaN or divide by zero
struct ResidualCase {
    const char* what;
    Eigen::Matrix3d H;
    double k1, k2;
    Eigen::Vector2d x;
    bool outlier;
};

std::vector<ResidualCase> residual_cases() {
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d H_inf = I;   // H z at infinity where z(0) = 1
    H_inf.row(2) << 1.0, 0.0, -1.0;
    return {
        {"4 k2 |H z|^2 = 1.6 > 1: H z can't be distorted", I, 0.0, 0.1, {2.0, 0.0}, true},
        {"H z at infinity", H_inf, 0.0, 0.0, {1.0, 0.5}, true},
        {"1 + k1 |x|^2 = 0: x can't be undistorted", I, -0.25, 0.0, {2.0, 0.0}, true},
        {"x = H z = 0", I, 0.0, 0.1, {0.0, 0.0}, false},
    };
}

} // anonymous namespace

TEST_CASE("Residual - a point without a residual is an outlier") {
    HomLib::Wadenback3DV2026::SolverTwoSided solver;
    const Eigen::Vector2d y(0.3, 0.0);
    for (const auto& c : residual_cases()) {
        INFO(c.what);
        HomLib::PoseData pose;
        pose.homography = c.H;
        pose.distortion_parameter = c.k1;
        pose.distortion_parameter2 = c.k2;
        const double r2 = HomLib::detail::compute_squared_residual(solver, pose, c.x, y);
        if (c.outlier)
            CHECK(r2 == std::numeric_limits<double>::max());
        else
            CHECK(r2 == (y - c.x).squaredNorm());
    }

    // Where the distortion can be inverted, the residual is unchanged
    HomLib::PoseData pose;   // H = I, no distortion in the first image
    pose.distortion_parameter2 = 0.1;
    const Eigen::Vector2d x1(1.0, 0.0);
    Eigen::Vector2d y1;
    REQUIRE(HomLib::try_radialdistort(x1, pose.distortion_parameter2, y1));
    REQUIRE(HomLib::detail::compute_squared_residual(solver, pose, x1, y1) < 1e-24);
    REQUIRE(HomLib::detail::compute_squared_residual(solver, pose, x1, x1)
            == (y1 - x1).squaredNorm());
}

TEST_CASE("Residual - no invalid operation or division by zero") {
    // With floating-point traps enabled (feenableexcept), either would raise SIGFPE. The inputs
    // are read through volatile after clearing the flags, and the result stored to a volatile
    // before testing them, so that the compiler neither folds nor moves the computation.
    HomLib::Wadenback3DV2026::SolverTwoSided solver;
    const Eigen::Vector2d y(0.3, 0.0);
    for (const auto& c : residual_cases()) {
        INFO(c.what);
        volatile double k1 = c.k1, k2 = c.k2, x0 = c.x(0), x1 = c.x(1);
        std::feclearexcept(FE_ALL_EXCEPT);
        HomLib::PoseData pose;
        pose.homography = c.H;
        pose.distortion_parameter = k1;
        pose.distortion_parameter2 = k2;
        volatile double r2 = HomLib::detail::compute_squared_residual(
            solver, pose, Eigen::Vector2d(x0, x1), y);
        const int flags = std::fetestexcept(FE_INVALID | FE_DIVBYZERO);
        (void)r2;
        CHECK((flags & FE_INVALID) == 0);
        CHECK((flags & FE_DIVBYZERO) == 0);
    }
}

TEST_CASE("LOMSAC - outliers where the true distortion can't be inverted") {
    // Pincushion distortion in the second image (k2 > 0): its distort has no real solution beyond
    // r = 1 / (2 sqrt(k2)) = 1.118. The inliers lie in the unit disk, and H maps them within that radius;
    // the outliers' x lie at r in [1.5, 2], so that H x is beyond 1.118 for the true model and
    // every model close to it. Their residual used to be NaN, which made the MSAC score of these
    // models NaN, so LOMSAC never selected them.
    const double k2 = 0.2;
    const double c = std::cos(0.2), s = std::sin(0.2);
    Eigen::Matrix3d H;
    H << c, -s, 0.05,
         s,  c, -0.03,
         0.01, 0.02, 1.0;
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> angle(0.0, 2.0 * M_PI), unit(0.0, 1.0);
    std::vector<Eigen::Vector2d> x, y;
    const int n_inliers = 160, n_outliers = 40;
    for (int i = 0; i < n_inliers + n_outliers; ++i) {
        const double a = angle(rng);
        const double r = i < n_inliers ? std::sqrt(unit(rng)) : 1.5 + 0.5 * unit(rng);
        const Eigen::Vector2d xi = r * Eigen::Vector2d(std::cos(a), std::sin(a));
        Eigen::Vector2d yi;
        if (i < n_inliers) {
            REQUIRE(HomLib::try_radialdistort((H * xi.homogeneous()).hnormalized(), k2, yi));
        } else {
            const double b = angle(rng), rb = std::sqrt(unit(rng));
            yi = rb * Eigen::Vector2d(std::cos(b), std::sin(b));
        }
        x.push_back(xi);
        y.push_back(yi);
    }
    HomLib::Wadenback3DV2026::SolverSingleSided solver;
    for (int i = 0; i < n_inliers + n_outliers; ++i) {
        const Eigen::Vector2d Hx = (H * x[i].homogeneous()).hnormalized();
        REQUIRE((4.0 * k2 * Hx.squaredNorm() < 1.0) == (i < n_inliers));
    }

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 7;
    auto [pose, stats] = HomLib::run_lomsac_point(solver, x, y, {}, options);

    REQUIRE(stats.best_num_inliers == n_inliers);
    REQUIRE(std::abs(pose.distortion_parameter2 - k2) < 1e-6);
    Eigen::Matrix3d H1 = H / H(2, 2), H2 = pose.homography / pose.homography(2, 2);
    REQUIRE((H1 - H2).norm() < 1e-6);
}


// ---------------------------------------------------------------------------
// LOMSAC — always available
// ---------------------------------------------------------------------------

TEST_CASE("LOMSAC - point features") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 42;

    auto [pose, stats] = HomLib::run_lomsac_point(solver, data.x, data.y, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - affine features") {
    auto data = generate_test_data(43, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 43;

    auto [pose, stats] = HomLib::run_lomsac_affine(
        solver, data.x, data.y, data.instance.A, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 44;

    auto [pose, stats] = HomLib::run_lomsac_orientation(
        solver, data.x, data.y, data.instance.ori, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - scale-and-orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::NO_DISTORTION);
    HomLib::BarathICCV2019::SIFTSolver solver;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 44;

    auto [pose, stats] = HomLib::run_lomsac_scale_orientation(
        solver, data.x, data.y, data.instance.ori, data.instance.scale, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - overdetermined non-minimal") {
    // Higher noise so non-minimal strategy actually affects the result
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT, 1e-3);
    HomLib::FitzgibbonCVPR2001::SolverSingleSided solver;

    HomLib::NonMinimalSettings nm;
    nm.strategy = HomLib::NonMinimalStrategy::Overdetermined;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.003 * 0.003;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 42;

    auto [pose, stats] = HomLib::run_lomsac_point(solver, data.x, data.y, nm, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - overdetermined affine") {
    auto data = generate_test_data(43, 200, 40, HomLib::ONE_SIDED_RIGHT, 1e-3);
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;

    HomLib::NonMinimalSettings nm;
    nm.strategy = HomLib::NonMinimalStrategy::Overdetermined;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 43;

    auto [pose, stats] = HomLib::run_lomsac_affine(
        solver, data.x, data.y, data.instance.A, nm, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.8 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - overdetermined orientation") {
    auto data = generate_test_data(44, 200, 40, HomLib::ONE_SIDED_RIGHT, 1e-3);
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;

    HomLib::NonMinimalSettings nm;
    nm.strategy = HomLib::NonMinimalStrategy::Overdetermined;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 44;

    auto [pose, stats] = HomLib::run_lomsac_orientation(
        solver, data.x, data.y, data.instance.ori, nm, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.8 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("LOMSAC - HAF (1AC + F)") {
    auto data = generate_f_test_data(45, 200, 40);
    HomLib::BarathVISAPP2016::HAFSolver solver(data.F);

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 45;

    auto [pose, stats] = HomLib::run_lomsac_affine(
        solver, data.x, data.y, data.A, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("LOMSAC - 3PT (3pts + F)") {
    auto data = generate_f_test_data(46, 500, 100);
    HomLib::BarathVISAPP2016::ThreePTSolver solver(data.F);

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 46;

    auto [pose, stats] = HomLib::run_lomsac_point(
        solver, data.x, data.y, {}, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.9 * expected_inlier_ratio);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("LOMSAC - overdetermined fallback for non-OD solver") {
    // Kukelova doesn't support overdetermined; the dispatch should
    // fall back to Sample without crashing or asserting.
    auto data = generate_test_data(42, 500, 100, HomLib::TWO_SIDED_EQUAL, 1e-3);
    HomLib::KukelovaCVPR2015::SolverTwoSidedEqual solver;

    HomLib::NonMinimalSettings nm;
    nm.strategy = HomLib::NonMinimalStrategy::Overdetermined;

    ransac_lib::LORansacOptions options;
    options.squared_inlier_threshold_ = 0.005 * 0.005;
    options.max_num_iterations_ = 5000;
    options.random_seed_ = 42;

    auto [pose, stats] = HomLib::run_lomsac_point(solver, data.x, data.y, nm, options);

    double expected_inlier_ratio = 1.0 - static_cast<double>(data.n_outliers) / data.n_total;
    REQUIRE(stats.inlier_ratio > 0.8 * expected_inlier_ratio);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}


// Helper: total residual for point solvers over 10 seeds via NonMinimalSolver directly.
template <class Solver>
double point_od_residual(const Solver& solver, HomLib::DistortionCase dc,
                         HomLib::NonMinimalStrategy strategy) {
    double total = 0.0;
    for (int seed = 0; seed < 10; ++seed) {
        auto data = generate_test_data(seed, 100, 0, dc, 1e-3);
        HomLib::RansacEstimator<Solver> estimator(data.x, data.y, solver);
        estimator.nm_settings.strategy = strategy;
        estimator.nm_settings.refine = false;
        std::vector<int> all(static_cast<int>(data.x.size()));
        std::iota(all.begin(), all.end(), 0);
        HomLib::PoseData pose;
        if (!estimator.NonMinimalSolver(all, &pose))
            return std::numeric_limits<double>::infinity();
        for (int i : all)
            total += estimator.EvaluateModelOnPoint(pose, i);
    }
    return total;
}

// Helper: total residual for affine solvers.
template <class Solver>
double affine_od_residual(const Solver& solver, HomLib::DistortionCase dc,
                          HomLib::NonMinimalStrategy strategy) {
    double total = 0.0;
    for (int seed = 0; seed < 10; ++seed) {
        auto data = generate_test_data(seed, 100, 0, dc, 1e-3);
        HomLib::AffineRansacEstimator<Solver> estimator(data.x, data.y, data.A, solver);
        estimator.nm_settings.strategy = strategy;
        estimator.nm_settings.refine = false;
        std::vector<int> all(static_cast<int>(data.x.size()));
        std::iota(all.begin(), all.end(), 0);
        HomLib::PoseData pose;
        if (!estimator.NonMinimalSolver(all, &pose))
            return std::numeric_limits<double>::infinity();
        for (int i : all)
            total += estimator.EvaluateModelOnPoint(pose, i);
    }
    return total;
}

// Helper: total residual for orientation solvers.
template <class Solver>
double orientation_od_residual(const Solver& solver, HomLib::DistortionCase dc,
                               HomLib::NonMinimalStrategy strategy) {
    double total = 0.0;
    for (int seed = 0; seed < 10; ++seed) {
        auto data = generate_test_data(seed, 100, 0, dc, 1e-3);
        HomLib::OrientationRansacEstimator<Solver> estimator(data.x, data.y, data.ori, solver);
        estimator.nm_settings.strategy = strategy;
        estimator.nm_settings.refine = false;
        std::vector<int> all(static_cast<int>(data.x.size()));
        std::iota(all.begin(), all.end(), 0);
        HomLib::PoseData pose;
        if (!estimator.NonMinimalSolver(all, &pose))
            return std::numeric_limits<double>::infinity();
        for (int i : all)
            total += estimator.EvaluateModelOnPoint(pose, i);
    }
    return total;
}

TEST_CASE("Overdetermined beats sample - DLT") {
    HomLib::DLT::Solver solver;
    REQUIRE(point_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Overdetermined)
            < point_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - DLT use_qr") {
    HomLib::DLT::Solver solver;
    solver.use_qr = true;
    REQUIRE(point_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Overdetermined)
            < point_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - Fitzgibbon single-sided") {
    HomLib::FitzgibbonCVPR2001::SolverSingleSided solver;
    REQUIRE(point_od_residual(solver, HomLib::ONE_SIDED_LEFT, HomLib::NonMinimalStrategy::Overdetermined)
            < point_od_residual(solver, HomLib::ONE_SIDED_LEFT, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - Fitzgibbon two-sided-equal") {
    HomLib::FitzgibbonCVPR2001::SolverTwoSidedEqual solver;
    REQUIRE(point_od_residual(solver, HomLib::TWO_SIDED_EQUAL, HomLib::NonMinimalStrategy::Overdetermined)
            < point_od_residual(solver, HomLib::TWO_SIDED_EQUAL, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - Nakano") {
    HomLib::NakanoICPR2025::SolverSingleSided solver;
    REQUIRE(point_od_residual(solver, HomLib::ONE_SIDED_LEFT, HomLib::NonMinimalStrategy::Overdetermined)
            < point_od_residual(solver, HomLib::ONE_SIDED_LEFT, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - Barath affine") {
    HomLib::BarathVISAPP2016::AffineSolver solver;
    REQUIRE(affine_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Overdetermined)
            < affine_od_residual(solver, HomLib::NO_DISTORTION, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - HAF") {
    // HAF needs a valid F; generate one from a deterministic camera pair
    auto data = generate_f_test_data(99, 100, 0);
    HomLib::BarathVISAPP2016::HAFSolver solver(data.F);
    double total_od = 0.0, total_sample = 0.0;
    for (int seed = 0; seed < 10; ++seed) {
        auto d = generate_f_test_data(seed, 100, 0);
        solver.F_ = d.F;
        HomLib::AffineRansacEstimator<HomLib::BarathVISAPP2016::HAFSolver> est_od(d.x, d.y, d.A, solver);
        est_od.nm_settings.strategy = HomLib::NonMinimalStrategy::Overdetermined;
        est_od.nm_settings.refine = false;
        HomLib::AffineRansacEstimator<HomLib::BarathVISAPP2016::HAFSolver> est_sa(d.x, d.y, d.A, solver);
        est_sa.nm_settings.strategy = HomLib::NonMinimalStrategy::Sample;
        est_sa.nm_settings.refine = false;
        std::vector<int> all(static_cast<int>(d.x.size()));
        std::iota(all.begin(), all.end(), 0);
        HomLib::PoseData pose_od, pose_sa;
        if (!est_od.NonMinimalSolver(all, &pose_od)) { total_od = 1e30; break; }
        if (!est_sa.NonMinimalSolver(all, &pose_sa)) { total_sample = 1e30; break; }
        for (int i : all) {
            total_od += est_od.EvaluateModelOnPoint(pose_od, i);
            total_sample += est_sa.EvaluateModelOnPoint(pose_sa, i);
        }
    }
    REQUIRE(total_od < total_sample);
}

TEST_CASE("Overdetermined beats sample - Valtonen Ornhag affine") {
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;
    REQUIRE(affine_od_residual(solver, HomLib::ONE_SIDED_RIGHT, HomLib::NonMinimalStrategy::Overdetermined)
            < affine_od_residual(solver, HomLib::ONE_SIDED_RIGHT, HomLib::NonMinimalStrategy::Sample));
}

TEST_CASE("Overdetermined beats sample - Valtonen Ornhag orientation") {
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;
    REQUIRE(orientation_od_residual(solver, HomLib::ONE_SIDED_RIGHT, HomLib::NonMinimalStrategy::Overdetermined)
            < orientation_od_residual(solver, HomLib::ONE_SIDED_RIGHT, HomLib::NonMinimalStrategy::Sample));
}


// ---------------------------------------------------------------------------
// GC-RANSAC — optional
// ---------------------------------------------------------------------------

#ifdef HOMLIB_HAS_GCRANSAC

TEST_CASE("GC-RANSAC - point features") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    // GC-RANSAC uses std::random_device internally (no seed API), so retry
    // up to 3 times to guard against unlucky sampling draws.
    size_t expected_inliers = data.n_total - data.n_outliers;
    bool success = false;
    for (int attempt = 0; attempt < 3 && !success; ++attempt) {
        auto [pose, stats] = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings);
        success = (stats.inliers.size() > 0.9 * expected_inliers) &&
                  (data.instance.hom_error(pose.homography) < 0.1);
    }
    REQUIRE(success);
}

TEST_CASE("GC-RANSAC - affine features") {
    auto data = generate_test_data(43, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_gcransac_affine(
        solver, data.x, data.y, data.instance.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("GC-RANSAC - orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_gcransac_orientation(
        solver, data.x, data.y, data.instance.ori, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("GC-RANSAC - the same seed gives the same results") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;
    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 200;   // fewer than needed: the result depends on the samples
    settings.seed = 7;
    auto [pose1, stats1] = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings);
    auto [pose2, stats2] = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings);
    REQUIRE(pose1.homography == pose2.homography);
    REQUIRE(pose1.distortion_parameter == pose2.distortion_parameter);
    REQUIRE(stats1.inliers == stats2.inliers);
    REQUIRE(stats1.num_iterations == stats2.num_iterations);
}

TEST_CASE("GC-RANSAC - different seeds give different results") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;
    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 200;   // fewer than needed: the result depends on the samples
    settings.seed = 7;
    auto stats7 = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings).second;
    // Some of three other seeds (not necessarily all) must give another run (the inliers can be
    // the same: the matches have no noise)
    bool differs = false;
    for (unsigned int seed : {1000u, 2000u, 3000u}) {
        settings.seed = seed;
        auto stats = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings).second;
        differs = differs || stats.inliers != stats7.inliers || stats.score != stats7.score ||
                  stats.num_iterations != stats7.num_iterations;
    }
    REQUIRE(differs);
}

TEST_CASE("GC-RANSAC - scale-and-orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::NO_DISTORTION);
    HomLib::BarathICCV2019::SIFTSolver solver;

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_gcransac_scale_orientation(
        solver, data.x, data.y, data.instance.ori, data.instance.scale, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("GC-RANSAC - fewer points than a minimal sample") {
    // GC-RANSAC's PROSAC and adaptive reordering samplers drew points that don't exist
    // (an AddressSanitizer error, or a heap corruption): HomLib doesn't run it
    HomLib::Wadenback3DV2026::SolverSingleSided solver;  // 5 points per sample
    auto data = generate_test_data(45, 4, 0, HomLib::ONE_SIDED_LEFT);
    const std::vector<double> probabilities(4, 0.5);

    using S = HomLib::GCSamplerType;
    for (S sampler : {S::Uniform, S::PROSAC, S::ImportanceSampler, S::ARSampler}) {
        HomLib::GCRANSACSettings settings;
        settings.sampler = sampler;
        auto [pose, stats] = HomLib::run_gcransac_point(solver, data.x, data.y, probabilities, {}, settings);
        CHECK(stats.num_iterations == 0);
        CHECK(stats.inliers.empty());
    }
}

TEST_CASE("GC-RANSAC - HAF (1AC + F)") {
    auto data = generate_f_test_data(45, 200, 40);
    HomLib::BarathVISAPP2016::HAFSolver solver(data.F);

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_gcransac_affine(
        solver, data.x, data.y, data.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("GC-RANSAC - 3PT (3pts + F)") {
    auto data = generate_f_test_data(46, 500, 100);
    HomLib::BarathVISAPP2016::ThreePTSolver solver(data.F);

    HomLib::GCRANSACSettings settings;
    settings.threshold = 0.005;
    settings.max_iterations = 5000;

    bool success = false;
    for (int attempt = 0; attempt < 3 && !success; ++attempt) {
        auto [pose, stats] = HomLib::run_gcransac_point(solver, data.x, data.y, {}, {}, settings);
        size_t expected_inliers = data.n_total - data.n_outliers;
        Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
        if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
        success = (stats.inliers.size() > 0.9 * expected_inliers) &&
                  ((H1 - H2).norm() < 0.1);
    }
    REQUIRE(success);
}

TEST_CASE("GC-RANSAC - the grid neighborhood has cells smaller than the points' range") {
    // The grid has cell_number (4) cells along each coordinate, whatever the unit: with coordinates
    // in [-0.5, 0.5], as normalized ones, cells of at least one unit made a single cell, and every
    // point was the neighbor of every other one in the graph cut
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    std::vector<Eigen::Vector2d> x, y;
    std::vector<Eigen::Matrix2d> A;
    for (int i = 0; i < 400; ++i) {
        x.emplace_back(u(rng), u(rng));
        y.push_back(0.9 * x.back());
        A.push_back(Eigen::Matrix2d::Random());
    }
    const HomLib::GCRANSACSettings settings;
    REQUIRE(settings.cell_number == 4);

    // With affine entries, only the four coordinates are split into cells
    for (const cv::Mat& data : {HomLib::detail::pack_point_cvmat(x, y),
                                HomLib::detail::pack_affine_cvmat(x, y, A)}) {
        cv::Mat points;
        const auto graph = HomLib::detail::make_grid_neighborhood(data, settings.cell_number, points);

        // x and y are proportional, so the points fill 4 x 4 cells, about 25 points each, and each
        // point's neighbors are less than a cell (a quarter of the range) away along each axis
        CHECK(graph.filledCellNumber() == 16);
        size_t largest = 0;
        double farthest = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            largest = std::max(largest, graph.getNeighbors(i).size());
            for (size_t j : graph.getNeighbors(i))
                farthest = std::max({farthest, std::abs(x[i](0) - x[j](0)), std::abs(x[i](1) - x[j](1))});
        }
        CAPTURE(largest, farthest);
        CHECK(largest < x.size() / 8);
        CHECK(farthest < 0.25);
    }

    // Points with the same coordinates: a single cell
    const std::vector<Eigen::Vector2d> same(10, Eigen::Vector2d(0.3, -0.2));
    cv::Mat points;
    const auto graph = HomLib::detail::make_grid_neighborhood(
        HomLib::detail::pack_point_cvmat(same, same), settings.cell_number, points);
    CHECK(graph.filledCellNumber() == 1);
}

#endif // HOMLIB_HAS_GCRANSAC


// ---------------------------------------------------------------------------
// MAGSAC++ — optional
// ---------------------------------------------------------------------------

#ifdef HOMLIB_HAS_MAGSAC

TEST_CASE("MAGSAC++ - point features") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    HomLib::MAGSACSettings settings;
    settings.sigma_max = 0.01;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_magsac_point(solver, data.x, data.y, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("MAGSAC++ - affine features") {
    auto data = generate_test_data(43, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;

    HomLib::MAGSACSettings settings;
    settings.sigma_max = 0.01;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_magsac_affine(
        solver, data.x, data.y, data.instance.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("MAGSAC++ - orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;

    HomLib::MAGSACSettings settings;
    settings.sigma_max = 0.01;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_magsac_orientation(
        solver, data.x, data.y, data.instance.ori, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("MAGSAC++ - the constants and gamma tables of 2 degrees of freedom") {
    using Solver = HomLib::Wadenback3DV2026::SolverSingleSided;
    constexpr size_t SS = Solver::minimal_sample_size_value;
    using Est = HomLib::HomLibMAGSACEstimator<Solver, HomLib::GCPointMinimalSolver<Solver, SS>,
                                              HomLib::GCPointNonMinimalSolver<Solver, SS>>;
    // With 2 degrees of freedom, the chi-square distribution is exponential: P(r^2 < k^2) =
    // 1 - exp(-k^2 / 2), and the gamma functions have closed forms
    const double sqrt_pi = std::sqrt(M_PI);
    auto upper = [&](double t) { return sqrt_pi * std::erfc(std::sqrt(t)); };   // Gamma(1/2, t)
    auto lower = [&](double t) {                                                // gamma(3/2, t)
        return sqrt_pi / 2 * std::erf(std::sqrt(t)) - std::sqrt(t) * std::exp(-t);
    };
    const double k = Est::getSigmaQuantile(), t = k * k / 2;
    REQUIRE(Est::getDegreesOfFreedom() == 2);
    REQUIRE(std::abs(1 - std::exp(-t) - 0.99) < 1e-15);
    REQUIRE(Est::getC() == 0.5);   // 1 / (2^(n/2) Gamma(n/2))
    REQUIRE(std::abs(Est::getUpperIncompleteGammaOfK() - upper(t)) < 1e-15);
    REQUIRE(std::abs(Est::getLowerIncompleteGammaOfK() - lower(t)) < 1e-15);
    // The tables that magsac.h reads (magsac_gamma_values.h)
    namespace g = HomLib::magsac_gamma;
    REQUIRE(g::complete.size() == g::number + 1);
    REQUIRE(g::lower.size() == g::number + 1);
    for (size_t i : {size_t(0), size_t(1), size_t(4605), size_t(46052), size_t(100000)}) {
        REQUIRE(std::abs(g::complete[i] - upper(i / g::precision)) < 1e-15);
        REQUIRE(std::abs(g::lower[i] - lower(i / g::precision)) < 1e-15);
    }
    // From SciPy (gamma(a) * gammaincc(a, t), gamma(a) * gammainc(a, t)): at t = 1, and near the
    // threshold, t = k^2 / 2 = 4.6052 (index 46052)
    REQUIRE(std::abs(g::complete[10000] - 0.27880558528065474) < 1e-13);
    REQUIRE(std::abs(g::lower[10000] - 0.3789446916409847) < 1e-13);
    REQUIRE(std::abs(g::complete[46052] - 0.004265305753871823) < 1e-13);
    REQUIRE(std::abs(g::lower[46052] - 0.8626351826388945) < 1e-13);
}

TEST_CASE("MAGSAC++ - the same seed gives the same results") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;
    HomLib::MAGSACSettings settings;
    settings.max_iterations = 200;   // fewer than needed: the result depends on the samples
    settings.seed = 7;
    auto [pose1, stats1] = HomLib::run_magsac_point(solver, data.x, data.y, {}, {}, settings);
    auto [pose2, stats2] = HomLib::run_magsac_point(solver, data.x, data.y, {}, {}, settings);
    REQUIRE(pose1.homography == pose2.homography);
    REQUIRE(pose1.distortion_parameter == pose2.distortion_parameter);
    REQUIRE(stats1.inliers == stats2.inliers);
    REQUIRE(stats1.num_iterations == stats2.num_iterations);
}

TEST_CASE("MAGSAC++ - different seeds give different results") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;
    HomLib::MAGSACSettings settings;
    settings.max_iterations = 200;   // fewer than needed: the result depends on the samples
    settings.seed = 7;
    auto stats7 = HomLib::run_magsac_point(solver, data.x, data.y, {}, {}, settings).second;
    // Some of three other seeds (not necessarily all) must give another run (the inliers can be
    // the same: the matches have no noise)
    bool differs = false;
    for (unsigned int seed : {1000u, 2000u, 3000u}) {
        settings.seed = seed;
        auto stats = HomLib::run_magsac_point(solver, data.x, data.y, {}, {}, settings).second;
        differs = differs || stats.inliers != stats7.inliers || stats.score != stats7.score ||
                  stats.num_iterations != stats7.num_iterations;
    }
    REQUIRE(differs);
}

TEST_CASE("MAGSAC++ - HAF (1AC + F)") {
    auto data = generate_f_test_data(45, 200, 40);
    HomLib::BarathVISAPP2016::HAFSolver solver(data.F);

    HomLib::MAGSACSettings settings;
    settings.sigma_max = 0.01;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_magsac_affine(
        solver, data.x, data.y, data.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("MAGSAC++ - 3PT (3pts + F)") {
    auto data = generate_f_test_data(46, 500, 100);
    HomLib::BarathVISAPP2016::ThreePTSolver solver(data.F);

    HomLib::MAGSACSettings settings;
    settings.sigma_max = 0.01;
    settings.max_iterations = 5000;

    auto [pose, stats] = HomLib::run_magsac_point(
        solver, data.x, data.y, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

#endif // HOMLIB_HAS_MAGSAC


// ---------------------------------------------------------------------------
// SupeRANSAC — optional
// ---------------------------------------------------------------------------

#ifdef HOMLIB_HAS_SUPERANSAC

TEST_CASE("SupeRANSAC - point features") {
    auto data = generate_test_data(42, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_point(solver, data.x, data.y, {},
        {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("SupeRANSAC - affine features") {
    auto data = generate_test_data(43, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::AffineSolverSingleSided solver;

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_affine(
        solver, data.x, data.y, data.instance.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("SupeRANSAC - orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::ONE_SIDED_RIGHT);
    HomLib::ValtonenOrnhagICPR2026::OrientationSolverSingleSided solver;

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_orientation(
        solver, data.x, data.y, data.instance.ori, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("SupeRANSAC - stops early on an easy problem") {
    // SupeRANSAC updated its stopping test only with local optimization inside the loop (off by
    // default), so every run took max_iterations iterations (danini/superansac#12): CMakeLists.txt
    // patches it. With 80% inliers, the stopping test asks for a few iterations: the run stops at
    // min_iterations.
    auto data = generate_test_data(46, 500, 100, HomLib::ONE_SIDED_LEFT);
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.minIterations = 100;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;
    REQUIRE_FALSE(settings.localOptimizationInsideTheLoop);

    auto [pose, stats] = HomLib::run_superansac_point(solver, data.x, data.y, {}, {}, settings);

    CHECK(stats.num_iterations == settings.minIterations);
    CHECK(stats.best_score > 0);
    REQUIRE(stats.inliers.size() > 0.9 * (data.n_total - data.n_outliers));
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("SupeRANSAC - the settings that use grids") {
    // SupeRANSAC's grids take only non-negative coordinates, and HomLib's are centred on the image
    // centre: the runner builds them on shifted coordinates. It also sets up P-NAPSAC's sample
    // size and grid layers (without them, P-NAPSAC's initialization doesn't end).
    // The grids span all the points. generate_test_data draws its outliers far outside the
    // inliers, which put every inlier in one cell, where grid scoring (it counts the cells that
    // hold an inlier) can't tell models apart. So the outliers are drawn in the inliers' bounding
    // boxes, as matches lie in their images.
    auto data = generate_test_data(47, 500, 0, HomLib::ONE_SIDED_LEFT);
    data.n_outliers = 100;
    Eigen::Array2d lo_x = data.x[0], hi_x = lo_x, lo_y = data.y[0], hi_y = lo_y;
    for (int i = 0; i < data.n_total; ++i) {
        lo_x = lo_x.min(data.x[i].array());
        hi_x = hi_x.max(data.x[i].array());
        lo_y = lo_y.min(data.y[i].array());
        hi_y = hi_y.max(data.y[i].array());
    }
    std::mt19937 rng(47);
    std::vector<int> outliers(data.n_total);
    std::iota(outliers.begin(), outliers.end(), 0);
    std::shuffle(outliers.begin(), outliers.end(), rng);
    outliers.resize(data.n_outliers);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int i : outliers) {
        data.x[i] = lo_x + (hi_x - lo_x) * Eigen::Array2d(u(rng), u(rng));
        data.y[i] = lo_y + (hi_y - lo_y) * Eigen::Array2d(u(rng), u(rng));
    }
    HomLib::Wadenback3DV2026::SolverSingleSided solver;

    using S = superansac::samplers::SamplerType;
    for (int variant = 0; variant < 4; variant++) {
        superansac::RANSACSettings settings;
        REQUIRE(settings.neighborhood == superansac::neighborhood::NeighborhoodType::Grid);
        settings.inlierThreshold = 0.005;
        if (variant == 0)
            settings.sampler = S::NAPSAC;
        else if (variant == 1)
            settings.sampler = S::ProgressiveNAPSAC;
        else if (variant == 2)
            settings.localOptimization = superansac::local_optimization::LocalOptimizationType::GCRANSAC;
        else
            settings.scoring = superansac::scoring::ScoringType::GRID;
        CAPTURE(variant);

        auto [pose, stats] = HomLib::run_superansac_point(solver, data.x, data.y, {}, {}, settings);

        REQUIRE(stats.inliers.size() > 0.9 * (data.n_total - data.n_outliers));
        REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
    }
}

TEST_CASE("SupeRANSAC - the grid neighborhood has cells smaller than the points' range") {
    // The grid has neighborhoodGridDensity (4) cells along each axis, whatever the unit: with
    // coordinates in [-0.5, 0.5], as normalized ones, cells of at least one unit made a single cell,
    // and every point was the neighbor of every other one
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    std::vector<Eigen::Vector2d> x, y;
    for (int i = 0; i < 400; ++i) {
        x.emplace_back(u(rng), u(rng));
        y.push_back(0.9 * x.back());
    }
    const DataMatrix data = HomLib::detail::pack_point_data(x, y);
    const DataMatrix shifted = data.rowwise() - data.colwise().minCoeff();
    superansac::RANSACSettings settings;
    REQUIRE(settings.neighborhood == superansac::neighborhood::NeighborhoodType::Grid);
    REQUIRE(settings.neighborhoodSettings.neighborhoodGridDensity == 4);
    std::unique_ptr<superansac::neighborhood::AbstractNeighborhoodGraph> graph;
    HomLib::detail::initialize_neighborhood<4>(shifted, graph, settings);

    // x and y are proportional, so the points fill 4 x 4 cells, about 25 points each
    size_t largest = 0;
    for (size_t i = 0; i < x.size(); ++i)
        largest = std::max(largest, graph->getNeighbors(i).size());
    CAPTURE(largest, graph->filledCellNumber());
    CHECK(graph->filledCellNumber() == 16);
    CHECK(largest < x.size() / 8);

    // With orientations, only the four coordinates are split into cells
    std::vector<Eigen::Vector2d> ori;
    for (int i = 0; i < 400; ++i)
        ori.emplace_back(u(rng), u(rng));
    const DataMatrix with_ori = HomLib::detail::pack_orientation_data(x, y, ori);
    const DataMatrix shifted_ori = with_ori.rowwise() - with_ori.colwise().minCoeff();
    HomLib::detail::initialize_neighborhood<6>(shifted_ori, graph, settings);
    CHECK(graph->filledCellNumber() == 16);
}

TEST_CASE("SupeRANSAC - HAF (1AC + F)") {
    auto data = generate_f_test_data(45, 200, 40);
    HomLib::BarathVISAPP2016::HAFSolver solver(data.F);

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_affine(
        solver, data.x, data.y, data.A, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("SupeRANSAC - 3PT (3pts + F)") {
    auto data = generate_f_test_data(46, 500, 100);
    HomLib::BarathVISAPP2016::ThreePTSolver solver(data.F);

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_point(
        solver, data.x, data.y, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    Eigen::Matrix3d H1 = data.H / data.H(2,2), H2 = pose.homography / pose.homography(2,2);
    if (H1(0,0) * H2(0,0) < 0) H2 *= -1;
    REQUIRE((H1 - H2).norm() < 0.1);
}

TEST_CASE("SupeRANSAC - scale-and-orientation features") {
    auto data = generate_test_data(44, 200, 40, HomLib::NO_DISTORTION);
    HomLib::BarathICCV2019::SIFTSolver solver;

    superansac::RANSACSettings settings;
    settings.inlierThreshold = 0.005;
    settings.maxIterations = 5000;
    settings.sampler = superansac::samplers::SamplerType::Uniform;

    auto [pose, stats] = HomLib::run_superansac_scale_orientation(
        solver, data.x, data.y, data.instance.ori, data.instance.scale, {}, {}, settings);

    size_t expected_inliers = data.n_total - data.n_outliers;
    REQUIRE(stats.inliers.size() > 0.9 * expected_inliers);
    REQUIRE(data.instance.hom_error(pose.homography) < 0.1);
}

TEST_CASE("SupeRANSAC - the uniform sampler draws only indices of points") {
    // SupeRANSAC's UniformRandomSampler, initialized on the data, can draw the index of the row
    // after the last point; create_sampler gives HomLib's
    const DataMatrix data = DataMatrix::Zero(5, 4);
    auto sampler = HomLib::detail::create_sampler<4>(superansac::samplers::SamplerType::Uniform);
    sampler->initialize(data);
    size_t sample[4];
    bool in_range = true;
    for (int i = 0; i < 1000 && in_range; i++) {
        REQUIRE(sampler->sample(data, 4, sample));
        for (size_t j : sample)
            in_range = in_range && j < 5;
    }
    REQUIRE(in_range);
}

TEST_CASE("SupeRANSAC - fewer points than a minimal sample") {
    // SupeRANSAC's PROSAC and adaptive reordering samplers drew points that don't exist
    // (an AddressSanitizer error, or a heap corruption): HomLib doesn't run it
    HomLib::Wadenback3DV2026::SolverSingleSided solver;  // 5 points per sample
    auto data = generate_test_data(45, 4, 0, HomLib::ONE_SIDED_LEFT);
    const std::vector<double> probabilities(4, 0.5);

    using S = superansac::samplers::SamplerType;
    for (S sampler : {S::Uniform, S::PROSAC, S::ImportanceSampler, S::ARSampler}) {
        superansac::RANSACSettings settings;
        settings.sampler = sampler;
        auto [pose, stats] = HomLib::run_superansac_point(solver, data.x, data.y, probabilities, {}, settings);
        CHECK(stats.num_iterations == 0);
        CHECK(stats.inliers.empty());
    }
}

#endif // HOMLIB_HAS_SUPERANSAC

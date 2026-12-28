#define _USE_MATH_DEFINES

// Copyright (c) 2026 Frédéric Devernay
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

// Tests of RansacLib's NumRequiredIterations, through the fixed copy of RansacLib/utils.h that
// CMakeLists.txt writes (tsattler/RansacLib#24), and of LO-MSAC's stopping criterion with the exact
// probability that a sample is all inliers (ransac_stopping.h, through the fixed copy of
// RansacLib/ransac.h).

#include <RansacLib/ransac.h>
#include <RansacLib/utils.h>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include <ransac_stopping.h>

using ransac_lib::utils::NumRequiredIterations;

namespace {
// RansacLib's default success probability is 0.9999 (ransac.h), so the probability of missing
// the best model is 1e-4. Sample size 4: a homography from four points.
constexpr double kProbMissing = 1e-4;
constexpr int kSampleSize = 4;
constexpr uint32_t kMinIterations = 100;
constexpr uint32_t kMaxIterations = 10000;
}  // namespace

TEST_CASE("RansacLib - an iteration count above 2^32 gives the maximum") {
    // About 2^32 + 381 iterations are needed: converting the count to uint32_t before clamping
    // it gives 381 on x86-64. (volatile: computed at run time, as in RANSAC, not folded by the
    // compiler, which may give anything for an undefined conversion.)
    const volatile double inlier_ratio = 0.006805012733;
    REQUIRE(NumRequiredIterations(inlier_ratio, kProbMissing, kSampleSize, kMinIterations,
                                  kMaxIterations) == kMaxIterations);
    REQUIRE(NumRequiredIterations(std::vector<double>{inlier_ratio}, kProbMissing,
                                  std::vector<int>{kSampleSize}, kMinIterations,
                                  kMaxIterations) == kMaxIterations);
}

TEST_CASE("RansacLib - a NaN iteration count gives the maximum") {
    // Fails with RansacLib's own utils.h on any platform: converting NaN to uint32_t gives 0 on
    // x86-64 and ARM64, which becomes min_iterations. So this also checks that the fixed copy is
    // the one included.
    const volatile double nan = std::numeric_limits<double>::quiet_NaN();
    REQUIRE(NumRequiredIterations(nan, kProbMissing, kSampleSize, kMinIterations, kMaxIterations) ==
            kMaxIterations);
    REQUIRE(NumRequiredIterations(std::vector<double>{nan}, kProbMissing, std::vector<int>{kSampleSize},
                                  kMinIterations, kMaxIterations) == kMaxIterations);
}

TEST_CASE("RansacLib - small iteration counts are unchanged") {
    // ceil(log(1e-4) / log(1 - 0.2^4) + 0.5) = 5753, between the minimum and the maximum
    REQUIRE(NumRequiredIterations(0.2, kProbMissing, kSampleSize, kMinIterations, kMaxIterations) == 5753);
    // 0.9^4 = 0.6561: 10 iterations, raised to the minimum
    REQUIRE(NumRequiredIterations(0.9, kProbMissing, kSampleSize, kMinIterations, kMaxIterations) ==
            kMinIterations);
}

TEST_CASE("RansacLib - the all-inlier probability is the share of the all-inlier samples") {
    // Every subset of sample_size of num_data data (the bits of a mask), the inliers the first
    // num_inliers
    for (int num_data = 1; num_data <= 10; ++num_data)
        for (int sample_size = 1; sample_size <= std::min(num_data, 5); ++sample_size)
            for (int num_inliers = 0; num_inliers <= num_data; ++num_inliers) {
                int samples = 0;
                int all_inlier_samples = 0;
                for (unsigned mask = 0; mask < (1u << num_data); ++mask) {
                    int size = 0;
                    for (int i = 0; i < num_data; ++i)
                        size += (mask >> i) & 1u;
                    if (size != sample_size)
                        continue;
                    ++samples;
                    all_inlier_samples += (mask >> num_inliers) == 0;
                }
                CAPTURE(num_data, sample_size, num_inliers);
                CHECK(HomLib::all_inlier_sample_probability(num_inliers, num_data, sample_size) ==
                      Catch::Approx(static_cast<double>(all_inlier_samples) / samples).epsilon(1e-14));
            }
    // Fewer inliers than the sample size, and only inliers: exactly 0 and 1
    REQUIRE(HomLib::all_inlier_sample_probability(3, 100, 4) == 0.0);
    REQUIRE(HomLib::all_inlier_sample_probability(100, 100, 4) == 1.0);
}

TEST_CASE("RansacLib - the iteration count with the exact probability") {
    // 20 inliers of 100: the exact probability, 20 * 19 * 18 * 17 / (100 * 99 * 98 * 97), is 0.77
    // times 0.2^4, and the count 7451 instead of 5753 (python: ceil(log(1e-4) / log(1 - p) + 0.5))
    REQUIRE(HomLib::num_required_iterations(20, 100, kProbMissing, kSampleSize, kMinIterations,
                                            kMaxIterations) == 7451);
    // Fewer inliers than the sample size: no all-inlier sample, the maximum
    REQUIRE(HomLib::num_required_iterations(3, 100, kProbMissing, kSampleSize, kMinIterations,
                                            kMaxIterations) == kMaxIterations);
    // Only inliers: the minimum
    REQUIRE(HomLib::num_required_iterations(100, 100, kProbMissing, kSampleSize, kMinIterations,
                                            kMaxIterations) == kMinIterations);
    // More inliers never need more iterations, and never fewer than with (I / N)^m
    for (const int num_data : {10, 100, 1000}) {
        uint32_t previous = kMaxIterations;
        for (int num_inliers = 0; num_inliers <= num_data; ++num_inliers) {
            const uint32_t count = HomLib::num_required_iterations(num_inliers, num_data, kProbMissing,
                                                                   kSampleSize, kMinIterations, kMaxIterations);
            CAPTURE(num_data, num_inliers);
            CHECK(count <= previous);
            CHECK(count >= NumRequiredIterations(static_cast<double>(num_inliers) / num_data, kProbMissing,
                                                 kSampleSize, kMinIterations, kMaxIterations));
            previous = count;
        }
    }
}

namespace {
// A constant model of 1-D data for LO-MSAC: a sample of two equal values gives their value
class ConstantSolver {
public:
    explicit ConstantSolver(std::vector<double> data) : data_(std::move(data)) {}
    int min_sample_size() const { return 2; }
    int non_minimal_sample_size() const { return 2; }
    int num_data() const { return static_cast<int>(data_.size()); }
    int MinimalSolver(const std::vector<int>& sample, std::vector<double>* models) const {
        models->clear();
        if (data_[sample[0]] != data_[sample[1]])
            return 0;
        models->push_back(data_[sample[0]]);
        return 1;
    }
    int NonMinimalSolver(const std::vector<int>& sample, double* model) const {
        LeastSquares(sample, model);
        return 1;
    }
    double EvaluateModelOnPoint(const double& model, int i) const {
        return (data_[i] - model) * (data_[i] - model);
    }
    void LeastSquares(const std::vector<int>& sample, double* model) const {
        double sum = 0.0;
        for (const int i : sample)
            sum += data_[i];
        *model = sum / static_cast<double>(sample.size());
    }

private:
    std::vector<double> data_;
};
}  // namespace

TEST_CASE("RansacLib - LO-MSAC stops with the exact probability") {
    // 4 inliers (0) and 16 outliers (distinct values) of 20: LO-MSAC finds the model early, then
    // runs until the count of the exact probability, 4 * 3 / (20 * 19): 288 iterations, where
    // (4 / 20)^2 gives 227. So this also checks that the fixed copy of ransac.h is the one included.
    std::vector<double> data(20, 0.0);
    for (int i = 4; i < 20; ++i)
        data[i] = 1000.0 * i;
    const ConstantSolver solver(data);
    ransac_lib::LORansacOptions options;
    options.min_num_iterations_ = 1;
    options.max_num_iterations_ = 100000;
    options.squared_inlier_threshold_ = 1.0;
    options.random_seed_ = 1;
    ransac_lib::LocallyOptimizedMSAC<double, std::vector<double>, ConstantSolver> lomsac;
    ransac_lib::RansacStatistics stats;
    double model = 1.0;
    lomsac.EstimateModel(options, solver, &model, &stats);
    REQUIRE(model == 0.0);
    REQUIRE(stats.best_num_inliers == 4);
    REQUIRE(stats.num_iterations == HomLib::num_required_iterations(4, 20, 1.0 - options.success_probability_, 2,
                                                                     1, 100000));
    REQUIRE(stats.num_iterations == 288);
}

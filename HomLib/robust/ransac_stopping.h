#ifndef HOMLIB_RANSAC_STOPPING_H_
#define HOMLIB_RANSAC_STOPPING_H_

// The stopping criterion of LO-MSAC (RansacLib) with the exact probability that a sample is all
// inliers. RansacLib's NumRequiredIterations takes the inlier ratio I / N, of I inliers among N
// data, and raises it to the sample size m: (I / N)^m is the probability for m data drawn with
// replacement. The samples are drawn without replacement, so the probability is
// prod_{i < m} (I - i) / (N - i), which is smaller: with few inliers, LO-MSAC stopped too early
// (Schönberger, Larsson and Pollefeys, "Fixing the RANSAC Stopping Criterion", arXiv:2503.07829,
// 2025; COLMAP and PoseLib use the exact probability too). HomLib's copy of RansacLib's ransac.h
// (see CMakeLists.txt) calls num_required_iterations() instead of NumRequiredIterations.

#include <cstdint>

#include <RansacLib/utils.h>

namespace HomLib {

// The probability that sample_size distinct data, drawn at random among num_data of which
// num_inliers are inliers, are all inliers: C(num_inliers, sample_size) / C(num_data, sample_size),
// 0 if num_inliers < sample_size
inline double all_inlier_sample_probability(int num_inliers, int num_data, int sample_size) {
    if (num_inliers < sample_size)
        return 0.0;
    double probability = 1.0;
    for (int i = 0; i < sample_size; ++i)
        probability *= static_cast<double>(num_inliers - i) / static_cast<double>(num_data - i);
    return probability;
}

// RansacLib's NumRequiredIterations with the exact probability: the iterations needed to draw an
// all-inlier sample with the probability 1 - prob_missing_best_model, between min_iterations and
// max_iterations
inline uint32_t num_required_iterations(int num_inliers, int num_data, double prob_missing_best_model,
                                        int sample_size, uint32_t min_iterations, uint32_t max_iterations) {
    // NumRequiredIterations raises its first argument to the power of the sample size: with a
    // sample size of 1, it uses the probability as it is.
    return ransac_lib::utils::NumRequiredIterations(
        all_inlier_sample_probability(num_inliers, num_data, sample_size), prob_missing_best_model, 1,
        min_iterations, max_iterations);
}

}  // namespace HomLib

#endif  // HOMLIB_RANSAC_STOPPING_H_

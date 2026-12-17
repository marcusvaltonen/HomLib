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

// Tests of univariate::solve_cubic_real, the cubic solver of the one-sided Wadenbäck solver and
// of the frHfr solver. Each test builds a cubic from known roots.

#include <algorithm>
#include <cmath>
#include <random>
#include <catch2/catch_test_macros.hpp>
#include "univariate.hpp"

namespace {

// Checks the roots that solve_cubic_real finds for (x - r)^2 (x - s), r != s: each is finite and
// within tol * max(|r|, |s|) of r or s, and when it finds three, both r and s are among them.
// (When the discriminant rounds above 0, it finds only s: the double root is then a pair of
// complex roots.)
void check_double_root(double r, double s, double tol) {
    const double c2 = -(2 * r + s), c1 = r * r + 2 * r * s, c0 = -r * r * s;
    double roots[3];
    const int n = HomLib::univariate::solve_cubic_real(c2, c1, c0, roots);
    const double scale = std::max(std::abs(r), std::abs(s));
    CAPTURE(r, s, c2, c1, c0, n);
    bool found_r = false, found_s = false;
    for (int i = 0; i < n; i++) {
        CAPTURE(i, roots[i]);
        REQUIRE(std::isfinite(roots[i]));
        const bool near_r = std::abs(roots[i] - r) <= tol * scale;
        const bool near_s = std::abs(roots[i] - s) <= tol * scale;
        REQUIRE((near_r || near_s));
        found_r = found_r || near_r;
        found_s = found_s || near_s;
    }
    REQUIRE(found_s);
    if (n == 3)
        REQUIRE(found_r);
}

}  // namespace

TEST_CASE("solve_cubic_real - double roots of cubics with small integer roots") {
    // 420 cubics. Before the guard of the Newton step and the clamp of acos's argument, 88 of their
    // 988 roots were NaN or infinite (f' = 0 at an exact double root) and 46 were off by up to 4.5:
    // for x (x + 6)^2, the double root -6 came out as -10.5 and -5
    for (int r = -10; r <= 10; r++)
        for (int s = -10; s <= 10; s++)
            if (r != s)
                check_double_root(r, s, 1e-6);
}

TEST_CASE("solve_cubic_real - triple roots of cubics with small integer roots") {
    // (x - r)^3, r integer in [-10, 10]: the closed form finds r exactly. Before the guard, the
    // Newton step there was 0 / 0: all three roots were NaN
    for (int r = -10; r <= 10; r++) {
        double roots[3];
        CAPTURE(r);
        REQUIRE(HomLib::univariate::solve_cubic_real(-3.0 * r, 3.0 * r * r, -1.0 * r * r * r, roots) == 3);
        for (double x : roots)
            REQUIRE(x == r);
    }
}

TEST_CASE("solve_cubic_real - random double roots") {
    // 10000 cubics (x - r)^2 (x - s), with random signs and magnitudes from 1e-3 to 1e3
    // (log-uniform) for r and s. The uniform values come from the raw output of a fixed generator,
    // so every platform builds the same cubics (up to std::pow's last bit). A double root is
    // ill-conditioned: rounding the coefficients moves it by up to about sqrt(eps) relative, hence
    // the tolerance (the largest error is 3e-7 here). Before the guard and the clamp, 3.6% of the
    // roots were off by more than 1e-4 (up to 3.4 times the largest root), and 2.6% were NaN or
    // infinite.
    std::mt19937 rng(20261202);
    auto uniform = [&rng]() { return rng() / 4294967296.0; };   // in [0, 1)
    auto random_root = [&uniform]() {
        const double sign = uniform() < 0.5 ? -1.0 : 1.0;
        return sign * std::pow(10.0, -3.0 + 6.0 * uniform());
    };
    for (int t = 0; t < 10000; t++) {
        const double r = random_root(), s = random_root();
        CAPTURE(t);
        check_double_root(r, s, 1e-5);
    }
}

TEST_CASE("solve_cubic_real - simple roots") {
    // 10000 cubics with three real roots at least 5% apart, or one real root and a complex pair, with
    // random signs and magnitudes from 1e-3 to 1e3 (log-uniform)
    std::mt19937 rng(20261203);
    auto uniform = [&rng]() { return rng() / 4294967296.0; };   // in [0, 1)
    auto random_value = [&uniform]() {
        const double sign = uniform() < 0.5 ? -1.0 : 1.0;
        return sign * std::pow(10.0, -3.0 + 6.0 * uniform());
    };
    for (int t = 0; t < 10000; t++) {
        double c2, c1, c0, scale;
        double expected[3];
        int n_expected;
        if (t % 2 == 0) {
            double r[3];
            bool far = false;
            while (!far) {
                for (double &x : r)
                    x = random_value();
                far = true;
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < i; j++)
                        far = far && std::abs(r[i] - r[j]) > 0.05 * std::max(std::abs(r[i]), std::abs(r[j]));
            }
            c2 = -(r[0] + r[1] + r[2]);
            c1 = r[0] * r[1] + r[0] * r[2] + r[1] * r[2];
            c0 = -r[0] * r[1] * r[2];
            std::sort(r, r + 3, [](double a, double b) { return a > b; });
            std::copy(r, r + 3, expected);
            n_expected = 3;
            scale = std::max({std::abs(r[0]), std::abs(r[1]), std::abs(r[2])});
        } else {
            // (x - s) ((x - a)^2 + b^2), b at least 5% of max(|a|, |s|)
            const double s = random_value(), a = random_value();
            const double b = std::max(std::abs(random_value()), 0.05 * std::max(std::abs(a), std::abs(s)));
            const double q1 = -2 * a, q0 = a * a + b * b;
            c2 = q1 - s;
            c1 = q0 - s * q1;
            c0 = -s * q0;
            expected[0] = s;
            n_expected = 1;
            scale = std::max({std::abs(s), std::abs(a), b});
        }
        double roots[3];
        const int n = HomLib::univariate::solve_cubic_real(c2, c1, c0, roots);
        CAPTURE(t, c2, c1, c0, n);
        REQUIRE(n == n_expected);
        // The roots come in decreasing order: roots[0] >= roots[1] >= roots[2]
        for (int i = 0; i < n; i++) {
            CAPTURE(i, roots[i], expected[i]);
            REQUIRE(std::abs(roots[i] - expected[i]) <= 1e-9 * scale);
        }
    }
}

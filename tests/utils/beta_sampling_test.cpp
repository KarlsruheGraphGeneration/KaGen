#include "kagen/tools/beta_sampling.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

using namespace kagen;

namespace {
struct Uniform {
    std::mt19937_64 rng;
    long double      operator()() {
        return (static_cast<long double>(rng() >> 11U) + 0.5L) / 9007199254740992.0L;
    }
};

//! CDF of Beta(a, b) for integer a, b >= 1: P[Binomial(a + b - 1, x) >= a].
long double BetaCdf(const int a, const int b, const long double x) {
    if (x <= 0.0L) {
        return 0.0L;
    }
    if (x >= 1.0L) {
        return 1.0L;
    }
    const int   n   = a + b - 1;
    long double cdf = 0.0L;
    for (int j = a; j <= n; ++j) {
        const long double log_term = std::lgamma(n + 1.0L) - std::lgamma(j + 1.0L) - std::lgamma(n - j + 1.0L)
                                     + j * std::log(x) + (n - j) * std::log1p(-x);
        cdf += std::exp(log_term);
    }
    return std::min(cdf, 1.0L);
}
} // namespace

TEST(BetaSamplingTest, GammaHasCorrectMeanAndVariance) {
    constexpr int kSamples = 50000;
    for (const long double shape: {1.0L, 2.5L, 10.0L, 1000.0L, 1e9L}) {
        Uniform     uniform{std::mt19937_64(static_cast<std::uint64_t>(shape * 7) + 1)};
        long double sum = 0.0L, sum_sq = 0.0L;
        for (int i = 0; i < kSamples; ++i) {
            const long double value = SampleGamma(shape, uniform);
            ASSERT_GT(value, 0.0L);
            sum += value;
            sum_sq += value * value;
        }
        const long double mean     = sum / kSamples;
        const long double variance = sum_sq / kSamples - mean * mean;

        // Gamma(k): mean k, variance k; tolerances are five standard errors.
        EXPECT_NEAR(static_cast<double>(mean), static_cast<double>(shape), 5.0 * std::sqrt(static_cast<double>(shape) / kSamples))
            << "shape " << static_cast<double>(shape);
        const double variance_error = std::sqrt((2.0 * shape * shape + 6.0 * shape) / kSamples);
        EXPECT_NEAR(static_cast<double>(variance), static_cast<double>(shape), 5.0 * variance_error)
            << "shape " << static_cast<double>(shape);
    }
}

TEST(BetaSamplingTest, BetaMatchesItsDistributionFunction) {
    constexpr int kSamples = 20000;
    // Kolmogorov-Smirnov critical value at significance 0.001 is about 1.95 / sqrt(n).
    const double critical = 1.95 / std::sqrt(static_cast<double>(kSamples));

    const std::vector<std::pair<int, int>> parameters = {{1, 1}, {1, 5}, {3, 7}, {50, 50}, {1000, 3}, {2, 2000}};
    for (const auto& [a, b]: parameters) {
        Uniform                  uniform{std::mt19937_64(static_cast<std::uint64_t>(a * 1000 + b))};
        std::vector<long double> samples(kSamples);
        for (long double& value: samples) {
            value = SampleBeta(a, b, uniform);
            ASSERT_GT(value, 0.0L);
            ASSERT_LT(value, 1.0L);
        }
        std::sort(samples.begin(), samples.end());

        double statistic = 0.0;
        for (int i = 0; i < kSamples; ++i) {
            const double cdf = static_cast<double>(BetaCdf(a, b, samples[i]));
            statistic        = std::max({statistic, cdf - static_cast<double>(i) / kSamples,
                                         static_cast<double>(i + 1) / kSamples - cdf});
        }
        EXPECT_LT(statistic, critical) << "Beta(" << a << ", " << b << ")";
    }
}

TEST(BetaSamplingTest, RejectsShapesBelowOne) {
    Uniform uniform{std::mt19937_64(1)};
    EXPECT_THROW(SampleGamma(0.5L, uniform), std::domain_error);
}

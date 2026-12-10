#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/generators/hyper/h_erdos/cigam.h"
#include "kagen/generators/hyper/h_erdos/hyper_er_common.h"
#include "kagen/generators/hyper/h_erdos/hyper_gnm.h"
#include "kagen/generators/hyper/h_erdos/hyper_gnp.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include "hypergraph/utils.h"
#include <cmath>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

using namespace kagen;
using kagen::testing::GatherHypergraph;
using kagen::testing::GenerateHypergraph;

namespace {

// Generates the instance in exact mode and in hybrid mode and expects the same hypergraph.
template <typename Factory>
void ExpectHybridMatchesExact(PGeneratorConfig config, const SInt expected_hyperedges) {
    config.hybrid_counts = false;
    const auto exact     = GatherHypergraph(GenerateHypergraph<Factory>(config));

    config.hybrid_counts = true;
    const auto hybrid    = GatherHypergraph(GenerateHypergraph<Factory>(config));

    PEID rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank != 0) {
        return;
    }

    EXPECT_EQ(hybrid, exact);
    if (expected_hyperedges > 0) {
        EXPECT_EQ(hybrid.size(), expected_hyperedges);
    }
}

PGeneratorConfig HGNMConfig(const SInt n, const SInt size) {
    PGeneratorConfig config;
    config.n                     = n;
    config.m                     = 512;
    config.k                     = 8;
    config.seed                  = 1;
    config.size_dist_lower_bound = size;
    config.size_dist_upper_bound = size;
    return config;
}

PGeneratorConfig CIGAMConfig(const CIGAMMode mode, const SInt n, const SInt size) {
    PGeneratorConfig config;
    config.n                 = n;
    config.k                 = 8;
    config.seed              = 1;
    config.cigam_mode        = mode;
    config.cigam_lambda      = 1.0;
    config.cigam_c           = {2.0};
    config.cigam_breakpoints = {1.0};
    config.cigam_sizes       = {size};
    config.edge_budget       = 64;
    return config;
}

} // namespace

// The log-space range count agrees with the exact count, including ranges that are a tiny share of their parent.
TEST(HybridCounts, LogRangeCountMatchesExactCount) {
    for (const SInt n: {SInt{1000}, SInt{100000}, SInt{1000000}}) {
        for (const SInt k: {SInt{3}, SInt{10}, SInt{40}}) {
            const std::vector<std::pair<SInt, SInt>> ranges =
                {{0, 1}, {0, n / 2}, {n / 2, n / 2 + 1}, {10, 11}, {n - k - 5, n - k + 1}};

            for (const auto& [begin, end]: ranges) {
                const CountInt    exact        = MinRangeMassExact(begin, end, n, k);
                const long double expected_log = std::log(exact.convert_to<long double>());
                const long double actual_log   = LogBinomialDifferenceAccurate(n - begin, n - end, k);

                EXPECT_NEAR(static_cast<double>(actual_log), static_cast<double>(expected_log), 1e-13)
                    << "n=" << n << " k=" << k << " range=[" << begin << ", " << end << ")";
            }
        }
    }
}

// Counts that fit an SInt stay exact; above, only the logarithm is kept.
TEST(HybridCounts, SwitchesToLogarithmsAboveSInt) {
    const HybridCount below = HybridBinomial(67, 33); // ~1.42e19 < 2^64
    ASSERT_TRUE(below.exact);
    EXPECT_EQ(CountInt(below.value), BinomialExact(67, 33));

    const HybridCount above = HybridBinomial(68, 34); // ~2.85e19 > 2^64
    ASSERT_FALSE(above.exact);
    EXPECT_NEAR(static_cast<double>(above.log), std::log(BinomialExact(68, 34).convert_to<double>()), 1e-13);

    const HybridCount large = HybridBinomial(1000000, 10); // ~2^177
    ASSERT_FALSE(large.exact);
    EXPECT_NEAR(static_cast<double>(large.log / std::log(2.0L)), 177.52, 0.01);
}

// The 128-bit binomial agrees with the arbitrary-precision one wherever it reports a value.
TEST(HybridCounts, NativeBinomialMatchesExact) {
    // n / 2 only for small n: BinomialExact takes min(k, n - k) arbitrary-precision steps.
    for (const SInt n:
         {SInt{0}, SInt{1}, SInt{10}, SInt{64}, SInt{67}, SInt{68}, SInt{1000}, SInt{1000000}, SInt{1} << 40}) {
        for (const SInt k:
             {SInt{0}, SInt{1}, SInt{2}, SInt{3}, SInt{5}, SInt{33}, SInt{34}, n <= 1000 ? n / 2 : SInt{0}, n}) {
            const CountInt            exact  = BinomialExact(n, k);
            const std::optional<SInt> native = BinomialIfFitsSInt(n, k);
            if (exact <= CountInt(std::numeric_limits<SInt>::max())) {
                ASSERT_TRUE(native.has_value()) << "n=" << n << " k=" << k;
                EXPECT_EQ(CountInt(*native), exact) << "n=" << n << " k=" << k;
            } else {
                EXPECT_FALSE(native.has_value()) << "n=" << n << " k=" << k;
            }
        }
    }
}

// The native ratio rounds exactly like the CountInt ratio, including at 64-bit magnitudes.
TEST(HybridCounts, NativeRatioMatchesExact) {
    const SInt                               max   = std::numeric_limits<SInt>::max();
    const std::vector<std::pair<SInt, SInt>> pairs = {
        {1, 3},
        {2, 3},
        {1, max},
        {max - 1, max},
        {max / 3, max},
        {12345678901234567ULL, 98765432109876543ULL},
        {(SInt{1} << 53) + 1, SInt{1} << 54},
        {(SInt{1} << 63) + 12345, max},
        {7, 1ULL << 63}};

    for (const auto& [numerator, denominator]: pairs) {
        EXPECT_EQ(
            CountIntRatioToDouble(numerator, denominator),
            CountIntRatioToDouble(CountInt(numerator), CountInt(denominator)))
            << numerator << " / " << denominator;
    }
}

// While counts fit an SInt they are exact, so hybrid output equals exact output; above, the log-space
// probabilities differ from the exact ones by ~1e-18, which does not change the seeded draws here.
TEST(HybridCounts, HGNMMatchesExactMode) {
    ExpectHybridMatchesExact<HyperGNMFactory>(HGNMConfig(1000, 4), 512);     // C(n, k) ~ 2^35
    ExpectHybridMatchesExact<HyperGNMFactory>(HGNMConfig(1000000, 5), 512);  // C(n, k) ~ 2^93
    ExpectHybridMatchesExact<HyperGNMFactory>(HGNMConfig(1000000, 10), 512); // C(n, k) ~ 2^177
}

TEST(HybridCounts, HGNPMatchesExactMode) {
    PGeneratorConfig small;
    small.n                     = 1000;
    small.k                     = 8;
    small.seed                  = 1;
    small.p                     = 1e-8;
    small.size_dist_lower_bound = 4;
    small.size_dist_upper_bound = 4;
    ExpectHybridMatchesExact<HyperGNPFactory>(small, 0);

    PGeneratorConfig large      = small;
    large.n                     = 1000000;
    large.p                     = 1e-61; // C(10^6, 12) ~ 2^210, about 200 hyperedges expected
    large.size_dist_lower_bound = 12;
    large.size_dist_upper_bound = 12;
    ExpectHybridMatchesExact<HyperGNPFactory>(large, 0);
}

TEST(HybridCounts, CIGAMMatchesExactAndPaperModes) {
    ExpectHybridMatchesExact<HyperCIGAMFactory>(CIGAMConfig(CIGAMMode::EXACT, 128, 3), 0);  // all blocks fit an SInt
    ExpectHybridMatchesExact<HyperCIGAMFactory>(CIGAMConfig(CIGAMMode::EXACT, 512, 40), 0); // wide blocks above SInt

    // Paper mode has no edge budget; its per-hyperedge probabilities only allow small blocks.
    PGeneratorConfig paper = CIGAMConfig(CIGAMMode::PAPER, 64, 3);
    paper.edge_budget      = 0;
    ExpectHybridMatchesExact<HyperCIGAMFactory>(paper, 0);
}

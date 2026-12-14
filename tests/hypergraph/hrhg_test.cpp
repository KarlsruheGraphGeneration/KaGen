#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/generators/hyper/h_hyperbolic/hyper_hyperbolic.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include "hypergraph/utils.h"
#include <algorithm>
#include <cstddef>
#include <unordered_set>
#include <utility>

using namespace kagen;
using namespace kagen::testing;

namespace {

PGeneratorConfig DefaultConfig() {
    PGeneratorConfig config;

    config.generator = GeneratorType::H_RHG;

    config.n = 5000;
    config.m = 1000;

    config.avg_degree = 16.0;
    config.plexp      = 2.8;

    config.seed  = 42;
    config.quiet = true;
    config.debug = false;

    config.random_radius = false;
    config.r             = 4.0;

    config.partial_cell_mode = PartialCellMode::GenerateAndCheck;

    return config;
}

bool IsRoot() {
    PEID rank;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    return rank == 0;
}

Hypergraph GenerateHyperbolic(PGeneratorConfig config) {
    Hyper_HyperbolicFactory factory;

    PEID rank;
    PEID size;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    MPI_Comm_size(MPI_COMM_WORLD, &size);

    config = factory.NormalizeParameters(config, rank, size, false);

    auto generator = factory.Create(config, rank, size);

    generator->Generate(GraphRepresentation::CSR);

    generator->Finalize(MPI_COMM_WORLD);

    return std::get<Hypergraph>(generator->TakeInstance());
}

ExpandedHypergraph GenerateAndGather(PGeneratorConfig config) {
    const Hypergraph local_graph = GenerateHyperbolic(std::move(config));

    return GatherHypergraph(local_graph);
}

ExpandedHypergraph Canonicalize(ExpandedHypergraph hypergraph) {
    for (auto& edge: hypergraph) {
        std::sort(edge.begin(), edge.end());
    }

    std::sort(hypergraph.begin(), hypergraph.end());

    return hypergraph;
}

void ExpectValidHypergraph(const ExpandedHypergraph& hypergraph, const SInt num_vertices) {
    for (std::size_t e = 0; e < hypergraph.size(); ++e) {
        const auto& edge = hypergraph[e];

        std::unordered_set<SInt> seen;

        for (const SInt pin: edge) {
            EXPECT_GE(pin, SInt{0}) << "negative pin in hyperedge " << e;

            EXPECT_LT(pin, num_vertices) << "invalid pin in hyperedge " << e;

            EXPECT_TRUE(seen.insert(pin).second) << "duplicate pin " << pin << " in hyperedge " << e;
        }
    }
}

std::size_t CountPins(const ExpandedHypergraph& hypergraph) {
    std::size_t pins = 0;

    for (const auto& edge: hypergraph) {
        pins += edge.size();
    }

    return pins;
}

} // namespace

TEST(HHyperbolic, GeneratesValidHypergraphExact) {
    auto config = DefaultConfig();

    config.random_radius = false;
    config.r             = 4.0;

    config.partial_cell_mode = PartialCellMode::GenerateAndCheck;

    const auto hypergraph = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }

    ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));

    ExpectValidHypergraph(hypergraph, config.n);

    EXPECT_GT(CountPins(hypergraph), std::size_t{0});
}

TEST(HHyperbolic, GeneratesValidHypergraphCoverageRange) {
    auto config = DefaultConfig();

    config.partial_cell_mode = PartialCellMode::EstimateByCoverageRange;

    const auto hypergraph = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }

    ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));

    ExpectValidHypergraph(hypergraph, config.n);

    EXPECT_GT(CountPins(hypergraph), std::size_t{0});
}

TEST(HHyperbolic, GeneratesValidHypergraphCoverageFloyd) {
    auto config = DefaultConfig();

    config.partial_cell_mode = PartialCellMode::EstimateByCoverageFloyd;

    const auto hypergraph = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }

    ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));

    ExpectValidHypergraph(hypergraph, config.n);

    EXPECT_GT(CountPins(hypergraph), std::size_t{0});
}

TEST(HHyperbolic, SupportsRandomRadius) {
    auto config = DefaultConfig();

    config.random_radius = true;

    config.min_hyperedge_radius = 0.25;
    config.max_hyperedge_radius = 10.0;

    config.hyperedge_radius_exponent = 30.0;

    const auto hypergraph = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }
    ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));

    ExpectValidHypergraph(hypergraph, config.n);
}

TEST(HHyperbolic, SupportsPinBudgetMode) {
    auto config = DefaultConfig();

    config.random_radius = true;

    config.size_dist_lower_bound = 2;
    config.size_dist_upper_bound = 16;

    //
    // Mean expected hyperedge size:
    //
    //     4000 / 1000 = 4
    //
    // (a mean of 8 is not reachable with these bounds and radius exponents > 0)
    //
    config.size_dist_pin_budget = 4000;

    const auto hypergraph = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }

    ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));

    ExpectValidHypergraph(hypergraph, config.n);
}

TEST(HHyperbolic, PinBudgetModeMatchesRequestedPins) {
    auto config = DefaultConfig();

    config.random_radius = true;

    config.size_dist_lower_bound = 2;
    config.size_dist_upper_bound = 16;

    constexpr int SEEDS = 3;

    for (const SInt budget: {SInt{4000}, SInt{6000}}) {
        config.size_dist_pin_budget = budget;

        std::size_t total_pins = 0;

        for (int seed = 1; seed <= SEEDS; ++seed) {
            config.seed = seed;

            const auto hypergraph = GenerateAndGather(config);

            if (IsRoot()) {
                ASSERT_EQ(hypergraph.size(), static_cast<std::size_t>(config.m));
                total_pins += CountPins(hypergraph);
            }
        }

        if (!IsRoot()) {
            continue;
        }

        //
        // The calibrated radius distribution should realize the requested pin
        // budget on average (model error ~1-3%, sampling noise a few percent).
        //
        const double mean_pins = static_cast<double>(total_pins) / SEEDS;

        EXPECT_NEAR(mean_pins, static_cast<double>(budget), 0.1 * static_cast<double>(budget)) << "budget " << budget;
    }
}

TEST(HHyperbolic, SameSeedProducesSameHypergraph) {
    auto config = DefaultConfig();

    config.seed = 42;

    const auto first = GenerateAndGather(config);

    const auto second = GenerateAndGather(config);

    if (!IsRoot()) {
        return;
    }
    ASSERT_GT(CountPins(first), std::size_t{0});
    ASSERT_GT(CountPins(second), std::size_t{0});
    EXPECT_EQ(Canonicalize(first), Canonicalize(second));
}

TEST(HHyperbolic, DifferentSeedsProduceDifferentHypergraphs) {
    auto first_config = DefaultConfig();

    auto second_config = DefaultConfig();

    first_config.seed  = 1;
    second_config.seed = 42;

    first_config.r  = 4.0;
    second_config.r = 4.0;

    const auto first = GenerateAndGather(first_config);

    const auto second = GenerateAndGather(second_config);

    if (!IsRoot()) {
        return;
    }
    ASSERT_GT(CountPins(first), std::size_t{0});
    ASSERT_GT(CountPins(second), std::size_t{0});
    EXPECT_NE(Canonicalize(first), Canonicalize(second));
}

TEST(HHyperbolic, RejectsUnreachablePinBudget) {
    auto config = DefaultConfig();

    config.random_radius         = true;
    config.size_dist_lower_bound = 2;
    config.size_dist_upper_bound = 16;

    //
    // Mean size 15.9 lies in [2, 16], but is above what radius exponents > 0 can reach.
    //
    config.size_dist_pin_budget = 15900;

    PEID rank;
    PEID size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    Hyper_HyperbolicFactory factory;
    EXPECT_THROW(factory.NormalizeParameters(config, rank, size, false), ConfigurationError);
}

#include "kagen/kagen.h"
#include "kagen/tools/validator.h"

#include <gtest/gtest.h>
#include <mpi.h>

using namespace kagen;

namespace {
int Rank() {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
}

Hypergraph BaseGraph() {
    Hypergraph graph;
    graph.vertex_range      = {10 * Rank(), 10 * (Rank() + 1)};
    graph.hyperedge_offsets = {0, 2};
    graph.hyperedge_pins    = {static_cast<SInt>(10 * Rank() + 2), static_cast<SInt>(10 * Rank())};
    return graph;
}
} // namespace

TEST(HypergraphValidator, AcceptsUnsortedUniquePinsAndEmptyRankEdgeSets) {
    auto graph = BaseGraph();
    if (Rank() != 0) {
        graph.hyperedge_offsets = {0};
        graph.hyperedge_pins.clear();
    }
    EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, RejectsMalformedOffsetsCollectively) {
    for (int variant = 0; variant < 4; ++variant) {
        auto graph = BaseGraph();
        if (Rank() == 0) {
            if (variant == 0)
                graph.hyperedge_offsets = {1, 2};
            if (variant == 1)
                graph.hyperedge_offsets = {0, 3};
            if (variant == 2)
                graph.hyperedge_offsets = {0, 2, 1, 2};
            if (variant == 3)
                graph.hyperedge_offsets.clear();
        }
        EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
    }
}

TEST(HypergraphValidator, RejectsOutOfRangePinOnOnlyOneRank) {
    auto graph = BaseGraph();
    if (Rank() == 0)
        graph.hyperedge_pins[0] = 999999;
    EXPECT_FALSE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, RejectsDuplicatePinsEvenWhenMultiEdgesAllowed) {
    auto graph = BaseGraph();
    if (Rank() == 0)
        graph.hyperedge_pins = {1, 1};
    EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, ChecksMixedRangesAndExplicitPinOverlaps) {
    auto graph                    = BaseGraph();
    graph.hyperedge_range_offsets = {0, 1};
    graph.hyperedge_ranges        = {{static_cast<SInt>(10 * Rank() + 4), static_cast<SInt>(10 * Rank() + 8)}};
    EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
    if (Rank() == 0)
        graph.hyperedge_pins[0] = 5;
    EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, RejectsInvalidOrOverlappingRanges) {
    for (int variant = 0; variant < 3; ++variant) {
        auto graph = BaseGraph();
        if (Rank() == 0) {
            graph.hyperedge_pins.clear();
            graph.hyperedge_offsets       = {0, 0};
            graph.hyperedge_range_offsets = {0, 1};
            graph.hyperedge_ranges        = {{3, 3}};
            if (variant == 1)
                graph.hyperedge_ranges = {{2, 999999}};
            if (variant == 2) {
                graph.hyperedge_range_offsets = {0, 2};
                graph.hyperedge_ranges        = {{1, 5}, {4, 7}};
            }
        }
        EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
    }
}

TEST(HypergraphValidator, RejectsMismatchedPinAndRangeEdgeCounts) {
    auto graph = BaseGraph();
    if (Rank() == 0)
        graph.hyperedge_range_offsets = {0, 0, 0};
    EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, ComparesExplicitAndCompressedEdgesExactly) {
    auto graph = BaseGraph();
    if (Rank() == 0) {
        graph.hyperedge_offsets       = {0, 3, 3};
        graph.hyperedge_pins          = {3, 1, 2};
        graph.hyperedge_range_offsets = {0, 0, 1};
        graph.hyperedge_ranges        = {{1, 4}};
    }
    EXPECT_FALSE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
    EXPECT_TRUE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, DetectsDuplicatesAcrossRanks) {
    auto graph           = BaseGraph();
    graph.hyperedge_pins = {1, 2};
    if (Rank() > 0) {
        graph.hyperedge_offsets = {0, 0};
        graph.hyperedge_pins.clear();
        graph.hyperedge_range_offsets = {0, 1};
        graph.hyperedge_ranges        = {{1, 3}};
    }
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    EXPECT_EQ(ValidateHypergraph(graph, false, MPI_COMM_WORLD), size == 1);
    EXPECT_TRUE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, HandlesEmptyEdgesAndEmptyGraph) {
    auto graph              = BaseGraph();
    graph.hyperedge_offsets = {0, 0, 0};
    graph.hyperedge_pins.clear();
    EXPECT_TRUE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
    EXPECT_FALSE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
    graph.hyperedge_offsets.clear();
    EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, ChecksWeightsWithoutGeneratingThem) {
    auto graph = BaseGraph();
    graph.vertex_weights.resize(10, 1);
    graph.hyperedge_weights = {2};
    EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
    if (Rank() == 0)
        graph.hyperedge_weights.push_back(3);
    EXPECT_FALSE(ValidateHypergraph(graph, true, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, DoesNotExpandLargeRanges) {
    auto       graph        = BaseGraph();
    const SInt vertices     = SInt{1} << 40;
    graph.vertex_range      = {vertices * Rank(), vertices * (Rank() + 1)};
    graph.hyperedge_offsets = {0};
    graph.hyperedge_pins.clear();
    graph.hyperedge_range_offsets = {0, 1};
    graph.hyperedge_ranges        = {{graph.vertex_range.first, graph.vertex_range.second}};
    EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
}

TEST(HypergraphValidator, RespectsSubcommunicator) {
    MPI_Comm comm;
    MPI_Comm_split(MPI_COMM_WORLD, Rank(), 0, &comm);
    auto graph           = BaseGraph();
    graph.vertex_range   = {0, 10};
    graph.hyperedge_pins = {1, 2};
    EXPECT_TRUE(ValidateHypergraph(graph, false, comm));
    MPI_Comm_free(&comm);
}

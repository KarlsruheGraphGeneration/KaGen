#include "kagen/kagen.h"
#include "kagen/tools/statistics.h"
#include "kagen/tools/utils.h"

#include <gtest/gtest.h>
#include <mpi.h>

using namespace kagen;

namespace {
// Rank 0 stores hyperedge {0, 1, 2} as explicit pins, the last rank stores hyperedge [2, 9) as a pin range, and the
// ten vertices are spread over all ranks. Degrees: v9 = 0, v2 = 2, all others 1.
Hypergraph MakeHypergraph() {
    PEID rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    Hypergraph graph;
    graph.vertex_range = ComputeRange(10, size, rank);
    if (rank == 0) {
        graph.hyperedge_pins    = {0, 1, 2};
        graph.hyperedge_offsets = {0, 3};
    }
    if (rank + 1 == size) {
        graph.hyperedge_ranges        = {{2, 9}};
        graph.hyperedge_range_offsets = std::vector<SInt>(graph.hyperedge_offsets.size(), 0);
        graph.hyperedge_range_offsets.push_back(1);
        graph.hyperedge_offsets.push_back(graph.hyperedge_offsets.back());
    }
    return graph;
}

bool IsRoot() {
    PEID rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank == 0;
}
} // namespace

TEST(HypergraphStatistics, SizeBinsCountPinRanges) {
    const auto bins = ComputeHyperedgeSizeBins(MakeHypergraph(), MPI_COMM_WORLD);
    if (IsRoot()) {
        std::vector<SInt> expected(bins.size(), 0);
        expected[2] = 1; // size 3 in [2, 4)
        expected[3] = 1; // size 7 in [4, 8)
        EXPECT_EQ(bins, expected);
    }
}

TEST(HypergraphStatistics, DegreeBinsCountPinsAcrossRanksWithoutExpandingRanges) {
    const auto bins = ComputeHypergraphNodeDegreeBins(MakeHypergraph(), MPI_COMM_WORLD);
    if (IsRoot()) {
        std::vector<SInt> expected(bins.size(), 0);
        expected[0] = 1; // v9
        expected[1] = 8; // degree 1
        expected[2] = 1; // v2, degree 2
        EXPECT_EQ(bins, expected);
    }
}

TEST(HypergraphStatistics, BinsCoverTheLargestValues) {
    Hypergraph graph;
    PEID       rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0) {
        graph.hyperedge_ranges        = {{0, SInt{1} << 40}};
        graph.hyperedge_range_offsets = {0, 1};
        graph.hyperedge_offsets       = {0, 0};
    }
    const auto bins = ComputeHyperedgeSizeBins(graph, MPI_COMM_WORLD);
    if (IsRoot()) {
        EXPECT_EQ(bins[41], 1);
    }
}

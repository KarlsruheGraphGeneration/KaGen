#include "kagen/kagen.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <string>
#include <vector>

#include "tests/gather.h"

using namespace kagen;

namespace {
constexpr PEID kNumChunks = 8; // Across all PEs, must be divisible by the number of PEs

// Generators whose chunks contain the full neighborhoods, with (rhg) and without (all others) nonlocal edges.
const std::vector<std::string> kOptions = {
    "rhg;n=2000;d=8;gamma=2.8",
    "rhg;n=2000;d=16;gamma=2.2",
    "rgg2d;n=2000;r=0.05",
    "gnm-undirected;n=2000;m=10000",
};

PEID CommSize(MPI_Comm comm) {
    PEID size;
    MPI_Comm_size(comm, &size);
    return size;
}

// Streams all nodes and returns the local edges without removing duplicates.
Graph Stream(sKaGen& generator, const StreamingMode mode) {
    Graph graph;
    graph.representation = GraphRepresentation::EDGE_LIST;
    generator.Initialize();
    generator.StreamNodes(
        [&](const SInt u, const std::vector<SInt>& neighbors) {
            for (const SInt v: neighbors) {
                graph.edges.emplace_back(u, v);
            }
        },
        mode);
    return graph;
}

Edgelist GatherSorted(const Graph& local_graph) {
    Edgelist edges = kagen::testing::GatherEdgeLists(local_graph).edges;
    std::sort(edges.begin(), edges.end());
    return edges;
}

Edgelist Reverse(Edgelist edges) {
    for (auto& [u, v]: edges) {
        std::swap(u, v);
    }
    std::sort(edges.begin(), edges.end());
    return edges;
}

class StreamingTest : public ::testing::TestWithParam<std::string> {
protected:
    const PEID chunks_per_pe_ = kNumChunks / CommSize(MPI_COMM_WORLD);
};
} // namespace

// One PE that streams k chunks must produce the same graph as k PEs that generate it in memory.
TEST_P(StreamingTest, SequentialStreamMatchesInMemoryGraph) {
    const PEID size = CommSize(MPI_COMM_WORLD);

    KaGen in_memory(MPI_COMM_WORLD);
    in_memory.UseEdgeListRepresentation();
    const Edgelist expected = GatherSorted(in_memory.GenerateFromOptionString(GetParam()));

    sKaGen   streaming(GetParam(), size, MPI_COMM_SELF);
    Edgelist actual = Stream(streaming, StreamingMode::ALL).edges;
    std::sort(actual.begin(), actual.end());

    EXPECT_EQ(actual, expected);
}

TEST_P(StreamingTest, StreamsEveryNeighborExactlyOnce) {
    sKaGen         generator(GetParam(), chunks_per_pe_, MPI_COMM_WORLD);
    const Edgelist edges = GatherSorted(Stream(generator, StreamingMode::ALL));

    ASSERT_FALSE(edges.empty());
    EXPECT_EQ(std::adjacent_find(edges.begin(), edges.end()), edges.end());
    EXPECT_EQ(edges, Reverse(edges));
}

TEST_P(StreamingTest, OrderedModeStreamsEveryEdgeOnce) {
    sKaGen   all(GetParam(), chunks_per_pe_, MPI_COMM_WORLD);
    Edgelist expected = GatherSorted(Stream(all, StreamingMode::ALL));
    for (auto& [u, v]: expected) {
        if (u < v) {
            std::swap(u, v);
        }
    }
    std::sort(expected.begin(), expected.end());
    expected.erase(std::unique(expected.begin(), expected.end()), expected.end());

    sKaGen ordered(GetParam(), chunks_per_pe_, MPI_COMM_WORLD);
    EXPECT_EQ(GatherSorted(Stream(ordered, StreamingMode::ORDERED)), expected);
}

TEST_P(StreamingTest, SecondPassStreamsTheSameGraph) {
    sKaGen         generator(GetParam(), chunks_per_pe_, MPI_COMM_WORLD);
    const Edgelist first  = GatherSorted(Stream(generator, StreamingMode::ALL));
    const Edgelist second = GatherSorted(Stream(generator, StreamingMode::ALL));

    EXPECT_EQ(first, second);
}

INSTANTIATE_TEST_SUITE_P(Generators, StreamingTest, ::testing::ValuesIn(kOptions));

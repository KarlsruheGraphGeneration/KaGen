#include "kagen/kagen.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include "../gather.h"
#include <algorithm>
#include <map>
#include <string>
#include <vector>

using namespace kagen;

namespace {
Graph GenerateRMAT(const SInt n, const SInt m, const bool scramble, const std::string& redistribution) {
    kagen::KaGen generator(MPI_COMM_WORLD);
    generator.UseEdgeListRepresentation();
    const std::string options = "rmat;n=" + std::to_string(n) + ";m=" + std::to_string(m) + ";seed=42"
                                + ";scramble_ids=" + (scramble ? "1" : "0") + ";redistribution=" + redistribution;
    return generator.GenerateFromOptionString(options);
}

Edgelist GatherSortedEdges(const Graph& local_graph) {
    Graph    local = local_graph;
    Edgelist edges = kagen::testing::GatherEdgeLists(local).edges;
    std::sort(edges.begin(), edges.end());
    return edges;
}

std::vector<SInt> SortedDegrees(const Edgelist& edges) {
    std::map<SInt, SInt> degree;
    for (const auto& [u, v]: edges) {
        ++degree[u];
    }
    std::vector<SInt> degrees;
    for (const auto& [u, d]: degree) {
        degrees.push_back(d);
    }
    std::sort(degrees.begin(), degrees.end());
    return degrees;
}
} // namespace

// Scrambling relabels the vertices with one bijection on all PEs, so the graph is the unscrambled one relabeled:
// same number of edges and the same degree sequence. A PE-dependent scrambling would break this on more than one PE.
TEST(RMATScrambleTest, IsRelabelingOfUnscrambledGraph) {
    const SInt n = 1 << 12;
    for (const SInt m: {n / 2, 4 * n, 16 * n}) {
        const Edgelist plain     = GatherSortedEdges(GenerateRMAT(n, m, false, "balance-vertices"));
        const Edgelist scrambled = GatherSortedEdges(GenerateRMAT(n, m, true, "balance-vertices"));
        EXPECT_EQ(plain.size(), scrambled.size());
        EXPECT_EQ(SortedDegrees(plain), SortedDegrees(scrambled));
        EXPECT_NE(plain, scrambled);
    }
}

TEST(RMATScrambleTest, VertexIDsInRange) {
    const SInt  n     = 1 << 12;
    const Graph graph = GenerateRMAT(n, 4 * n, true, "balance-vertices");
    for (const auto& [u, v]: graph.edges) {
        EXPECT_LT(u, n);
        EXPECT_LT(v, n);
        EXPECT_GE(u, graph.vertex_range.first);
        EXPECT_LT(u, graph.vertex_range.second);
    }
}

TEST(RMATScrambleTest, UndirectedAndSimple) {
    const SInt     n     = 1 << 12;
    const Edgelist edges = GatherSortedEdges(GenerateRMAT(n, 4 * n, true, "balance-vertices"));
    EXPECT_EQ(std::adjacent_find(edges.begin(), edges.end()), edges.end());
    for (const auto& [u, v]: edges) {
        EXPECT_NE(u, v);
        EXPECT_TRUE(std::binary_search(edges.begin(), edges.end(), std::make_pair(v, u)));
    }
}

// The scrambling happens while generating, before the redistribution, so edge balancing does not change the graph.
TEST(RMATScrambleTest, EdgeSetIdenticalAcrossRedistributions) {
    const SInt n = 1 << 12;
    for (const SInt m: {n / 2, 4 * n, 16 * n}) {
        const Edgelist balance_vertices = GatherSortedEdges(GenerateRMAT(n, m, true, "balance-vertices"));
        const Edgelist balance_edges    = GatherSortedEdges(GenerateRMAT(n, m, true, "balance-edges"));
        EXPECT_EQ(balance_vertices, balance_edges);
    }
}

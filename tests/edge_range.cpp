
#include "kagen/kagen.h"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "tests/gather.h"
#include "tests/utils.h"
#include "tools/converter.h"
#include <functional>
#include <iterator>
#include <numeric>
#include <ranges>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace kagen;

using GeneratorFunc = std::function<Graph(KaGen&, SInt, SInt)>;

MATCHER(EdgeIndexMatches, "") {
    auto [iter, expected_idx] = arg;
    return iter.edge_index() == expected_idx;
}

struct EdgeRangeTestFixture : public ::testing::TestWithParam<std::tuple<std::string, GeneratorFunc>> {};

INSTANTIATE_TEST_SUITE_P(
    EdgeRangeTests, EdgeRangeTestFixture,
    ::testing::Values(
        std::make_tuple("GNM", GeneratorFunc([](KaGen& gen, SInt n, SInt m) {
                            return gen.GenerateUndirectedGNM(n, m);
                        })),
        std::make_tuple("RMAT", GeneratorFunc([](KaGen& gen, SInt n, SInt m) {
                            return gen.GenerateRMAT(n, m, 0.56, 0.19, 0.19);
                        })),
        std::make_tuple("RGG2D", GeneratorFunc([](KaGen& gen, SInt n, SInt m) { return gen.GenerateRGG2D_NM(n, m); })),
        std::make_tuple("RGG3D", GeneratorFunc([](KaGen& gen, SInt n, SInt m) { return gen.GenerateRGG3D_NM(n, m); })),
        std::make_tuple("RHG", GeneratorFunc([](KaGen& gen, SInt n, SInt m) { return gen.GenerateRHG_NM(2.6, n, m); })),
        std::make_tuple("Grid2D", GeneratorFunc([](KaGen& gen, SInt n, SInt m) {
                            return gen.GenerateGrid2D_NM(n, m);
                        })),
        std::make_tuple("Grid3D", GeneratorFunc([](KaGen& gen, SInt n, SInt m) {
                            return gen.GenerateGrid3D_NM(n, m);
                        }))),
    [](const ::testing::TestParamInfo<EdgeRangeTestFixture::ParamType>& info) { return std::get<0>(info.param); });

TEST_P(EdgeRangeTestFixture, iterate_edgelist_representation) {
    using ::testing::ElementsAreArray;
    using ::testing::Pointwise;

    auto [name, generate] = GetParam();
    const SInt n          = 1000;
    const SInt m          = 16 * n;

    kagen::KaGen generator(MPI_COMM_WORLD);
    generator.UseEdgeListRepresentation();
    Graph graph = generate(generator, n, m);

    Edgelist  expected = graph.edges;
    EdgeRange edge_range(graph);

    // Check edges match and indices are consecutive
    EXPECT_THAT(std::vector(edge_range.begin(), edge_range.end()), ElementsAreArray(expected));

    std::vector<EdgeRange::iterator> iterators;
    for (auto it = edge_range.begin(); it != edge_range.end(); ++it) {
        iterators.push_back(it);
    }
    std::vector<std::size_t> expected_indices(edge_range.size());
    std::iota(expected_indices.begin(), expected_indices.end(), 0);
    EXPECT_THAT(iterators, Pointwise(EdgeIndexMatches(), expected_indices));
}

TEST_P(EdgeRangeTestFixture, iterate_sparse_edgelist_representation) {
    using ::testing::ElementsAreArray;
    using ::testing::Pointwise;

    auto [name, generate] = GetParam();
    const SInt n          = 1000;
    const SInt m          = 2 * n;

    kagen::KaGen generator(MPI_COMM_WORLD);
    generator.UseEdgeListRepresentation();
    Graph graph = generate(generator, n, m);

    Edgelist  expected = graph.edges;
    EdgeRange edge_range(graph);

    // Check edges match and indices are consecutive
    EXPECT_THAT(std::vector(edge_range.begin(), edge_range.end()), ElementsAreArray(expected));

    std::vector<EdgeRange::iterator> iterators;
    for (auto it = edge_range.begin(); it != edge_range.end(); ++it) {
        iterators.push_back(it);
    }
    std::vector<std::size_t> expected_indices(edge_range.size());
    std::iota(expected_indices.begin(), expected_indices.end(), 0);
    EXPECT_THAT(iterators, Pointwise(EdgeIndexMatches(), expected_indices));
}

TEST_P(EdgeRangeTestFixture, iterate_csr_representation) {
    using ::testing::ElementsAreArray;
    using ::testing::Pointwise;

    auto [name, generate] = GetParam();
    const SInt n          = 1000;
    const SInt m          = 16 * n;

    kagen::KaGen generator(MPI_COMM_WORLD);
    generator.UseCSRRepresentation();
    Graph graph = generate(generator, n, m);

    Edgelist  expected = BuildEdgeListFromCSR(graph.vertex_range, graph.xadj, graph.adjncy);
    EdgeRange edge_range(graph);

    // Check edges match and indices are consecutive
    EXPECT_THAT(std::vector(edge_range.begin(), edge_range.end()), ElementsAreArray(expected));

    std::vector<EdgeRange::iterator> iterators;
    for (auto it = edge_range.begin(); it != edge_range.end(); ++it) {
        iterators.push_back(it);
    }
    std::vector<std::size_t> expected_indices(edge_range.size());
    std::iota(expected_indices.begin(), expected_indices.end(), 0);
    EXPECT_THAT(iterators, Pointwise(EdgeIndexMatches(), expected_indices));
}

TEST_P(EdgeRangeTestFixture, iterate_sparse_csr_representation) {
    using ::testing::ElementsAreArray;
    using ::testing::Pointwise;

    auto [name, generate] = GetParam();
    const SInt n          = 1000;
    const SInt m          = 2 * n;

    kagen::KaGen generator(MPI_COMM_WORLD);
    generator.UseCSRRepresentation();
    Graph graph = generate(generator, n, m);

    Edgelist  expected = BuildEdgeListFromCSR(graph.vertex_range, graph.xadj, graph.adjncy);
    EdgeRange edge_range(graph);

    // Check edges match and indices are consecutive
    EXPECT_THAT(std::vector(edge_range.begin(), edge_range.end()), ElementsAreArray(expected));

    std::vector<EdgeRange::iterator> iterators;
    for (auto it = edge_range.begin(); it != edge_range.end(); ++it) {
        iterators.push_back(it);
    }
    std::vector<std::size_t> expected_indices(edge_range.size());
    std::iota(expected_indices.begin(), expected_indices.end(), 0);
    EXPECT_THAT(iterators, Pointwise(EdgeIndexMatches(), expected_indices));
}

// The view must work with standard ranges and algorithms, and must not be constructible from temporaries.
static_assert(std::forward_iterator<EdgeRange::iterator>);
static_assert(std::ranges::forward_range<EdgeRange>);
static_assert(std::ranges::forward_range<decltype(std::declval<const Graph&>().Edges())>);
static_assert(std::is_same_v<std::iterator_traits<EdgeRange::iterator>::value_type, EdgeRange::Edge>);
static_assert(!std::is_constructible_v<EdgeRange, Graph&&>);
static_assert(!std::is_constructible_v<EdgeRange, Edgelist&&>);
static_assert(!std::is_constructible_v<EdgeRange, XadjArray&&, const AdjncyArray&, VertexRange>);
static_assert(!std::is_convertible_v<const Graph&, EdgeRange>);
template <typename G>
concept HasEdges = requires(G&& graph) { std::forward<G>(graph).Edges(); };
static_assert(HasEdges<const Graph&>);
static_assert(!HasEdges<Graph&&>);

TEST_P(EdgeRangeTestFixture, graph_edges_matches_edge_range) {
    using ::testing::ElementsAreArray;

    auto [name, generate] = GetParam();
    const SInt n          = 1000;
    const SInt m          = 4 * n;

    for (const bool csr: {false, true}) {
        kagen::KaGen generator(MPI_COMM_WORLD);
        if (csr) {
            generator.UseCSRRepresentation();
        } else {
            generator.UseEdgeListRepresentation();
        }
        const Graph graph = generate(generator, n, m);

        const EdgeRange              expected(graph);
        std::vector<EdgeRange::Edge> edges;
        for (const auto& [u, v]: graph.Edges()) {
            edges.emplace_back(u, v);
        }
        EXPECT_THAT(edges, ElementsAreArray(std::vector(expected.begin(), expected.end())));
        EXPECT_EQ(graph.Edges().size(), graph.NumberOfLocalEdges());
    }
}

namespace {
std::vector<EdgeRange::Edge> Collect(const EdgeRange& range) {
    return {range.begin(), range.end()};
}
} // namespace

TEST(EdgeRangeTest, csr_with_empty_vertices) {
    using Edges = std::vector<EdgeRange::Edge>;

    // Vertices 10..15; 10, 12, 14 and 15 have no edges.
    const XadjArray   xadj{0, 0, 2, 2, 3, 3, 3};
    const AdjncyArray adjncy{20, 21, 22};
    const EdgeRange   range(xadj, adjncy, {10, 16});

    EXPECT_EQ(range.size(), 3u);
    EXPECT_EQ(Collect(range), (Edges{{11, 20}, {11, 21}, {13, 22}}));

    std::vector<std::size_t> indices;
    for (auto it = range.begin(); it != range.end(); ++it) {
        indices.push_back(it.edge_index());
    }
    EXPECT_EQ(indices, (std::vector<std::size_t>{0, 1, 2}));
}

TEST(EdgeRangeTest, empty_graphs) {
    const XadjArray   no_vertices{0};
    const XadjArray   isolated_vertices{0, 0, 0};
    const AdjncyArray adjncy;
    const Edgelist    edgelist;

    for (const EdgeRange& range:
         {EdgeRange(no_vertices, adjncy, {0, 0}), EdgeRange(isolated_vertices, adjncy, {5, 7}), EdgeRange(edgelist)}) {
        EXPECT_TRUE(range.empty());
        EXPECT_EQ(range.begin(), range.end());
    }
}

TEST(EdgeRangeTest, iterators_outlive_the_range_object) {
    using Edges = std::vector<EdgeRange::Edge>;

    Graph graph;
    graph.representation = GraphRepresentation::CSR;
    graph.vertex_range   = {0, 2};
    graph.xadj           = {0, 1, 2};
    graph.adjncy         = {1, 0};

    // Both iterators come from temporary EdgeRange objects that are already destroyed.
    const auto begin = graph.Edges().begin();
    const auto end   = graph.Edges().end();
    EXPECT_EQ(Edges(begin, end), (Edges{{0, 1}, {1, 0}}));
}

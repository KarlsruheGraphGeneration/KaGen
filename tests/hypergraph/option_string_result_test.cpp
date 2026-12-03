#include "kagen/generators/generator.h"
#include "kagen/kagen.h"

#include <gtest/gtest.h>

#include <string>

namespace kagen {
namespace {
constexpr auto graph_options = "rgg2d;n=32;r=0.2";
constexpr auto hypergraph_options = "hyper_rgg2d;n=32;r=0.2";

TEST(OptionStringResult, GenericCallReturnsEitherKind) {
    KaGen generator(MPI_COMM_WORLD);
    EXPECT_TRUE(std::holds_alternative<Graph>(generator.GenerateFromOptionString(graph_options)));
    EXPECT_TRUE(std::holds_alternative<Hypergraph>(generator.GenerateFromOptionString(hypergraph_options)));
}

TEST(OptionStringResult, TypedCallsRequireMatchingKind) {
    KaGen generator(MPI_COMM_WORLD);
    EXPECT_NO_THROW(generator.GenerateGraphFromOptionString(graph_options));
    EXPECT_NO_THROW(generator.GenerateHypergraphFromOptionString(hypergraph_options));
    EXPECT_THROW(generator.GenerateGraphFromOptionString(hypergraph_options), ConfigurationError);
    EXPECT_THROW(generator.GenerateHypergraphFromOptionString(graph_options), ConfigurationError);
}

TEST(OptionStringResult, HypergraphCallsDoNotLeakIntoLaterGraphCalls) {
    KaGen generator(MPI_COMM_WORLD);
    generator.GenerateHRGG2D(32, 0.2, false);
    EXPECT_NO_THROW(generator.GenerateDirectedPath(32, /*permute=*/true));
    EXPECT_NO_THROW(generator.GenerateGraphFromOptionString(std::string(graph_options) + ";permute"));
}

TEST(OptionStringResult, RejectsHypergraphPermutation) {
    KaGen generator(MPI_COMM_WORLD);
    EXPECT_THROW(
        generator.GenerateHypergraphFromOptionString(std::string(hypergraph_options) + ";permute"), std::exception);
}
void ExpectWeightsInRange(const std::vector<SSInt>& weights, const SSInt begin, const SSInt end) {
    for (const SSInt weight: weights) {
        EXPECT_GE(weight, begin);
        EXPECT_LT(weight, end);
    }
}

TEST(OptionStringResult, GeneratesUniformRandomHypergraphWeights) {
    KaGen      generator(MPI_COMM_WORLD);
    const auto hypergraph = generator.GenerateHypergraphFromOptionString(
        std::string(hypergraph_options)
        + ";edgeweights_generator=uniform_random;edgeweights_range_begin=3;edgeweights_range_end=9"
          ";vertexweights_generator=uniform_random;vertexweights_range_begin=5;vertexweights_range_end=7");
    ASSERT_EQ(hypergraph.hyperedge_weights.size(), hypergraph.NumberOfLocalHyperedges());
    ASSERT_EQ(hypergraph.vertex_weights.size(), hypergraph.NumberOfLocalVertices());
    ExpectWeightsInRange(hypergraph.hyperedge_weights, 3, 9);
    ExpectWeightsInRange(hypergraph.vertex_weights, 5, 7);
}

#ifdef KAGEN_XXHASH_FOUND
TEST(OptionStringResult, GeneratesHashingBasedHyperedgeWeights) {
    KaGen      generator(MPI_COMM_WORLD);
    const auto hypergraph = generator.GenerateHypergraphFromOptionString(
        std::string(hypergraph_options)
        + ";edgeweights_generator=hashing_based;edgeweights_range_begin=1;edgeweights_range_end=100");
    ASSERT_EQ(hypergraph.hyperedge_weights.size(), hypergraph.NumberOfLocalHyperedges());
    ExpectWeightsInRange(hypergraph.hyperedge_weights, 1, 100);
}
#endif

TEST(OptionStringResult, RejectsEuclideanDistanceHyperedgeWeights) {
    KaGen generator(MPI_COMM_WORLD);
    generator.ConfigureEdgeWeightGeneration(EdgeWeightGeneratorType::EUCLIDEAN_DISTANCE, 1, 10);
    EXPECT_THROW(generator.GenerateHRGG2D(32, 0.2, false), ConfigurationError);
}
} // namespace
} // namespace kagen

#include "kagen/generators/generator.h"
#include "kagen/kagen.h"

#include <gtest/gtest.h>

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
} // namespace
} // namespace kagen

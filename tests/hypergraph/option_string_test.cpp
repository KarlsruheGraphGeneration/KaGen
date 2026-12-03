#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/kagen.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include <string>
#include <vector>

using namespace kagen;

TEST(HypergraphOptions, RecognizesHypergraphGeneratorNames) {
    for (const auto* name: {"hyper_rgg2d", "hyper_hyperbolic", "h_gnm", "h_gnp", "cigam"}) {
        EXPECT_TRUE(CreateConfigFromString(std::string(name) + ";n=128;m=32").is_hypergraph) << name;
        EXPECT_TRUE(CreateConfigFromString(std::string("type=") + name + ";n=128;m=32").is_hypergraph) << name;
    }
}

TEST(HypergraphOptions, RejectsMalformedValuesAndConflictingAliases) {
    for (const auto* suffix:
         {"sizes=2,",
          "sizes=2,x",
          "sizes=-2",
          "sizes=1",
          "sizes=129",
          "sizes=2;lower-size-bound=2",
          "lambda=nan",
          "lambda=1garbage",
          "mode=invalid",
          "PB=64",
          "EB=1024",
          "pin-budget=-1",
          "PB=4;pin-budget=8",
          "EB=4;edge-budget=8",
          "lower-size-bound=4;upper-size-bound=2",
          "lower-size-bound=2;minr=0.1",
          "rq=1.1",
          "exact;approx",
          "alpha=0.2;decay=0.3",
          "approx-range;approx-floyd",
          "allow_duplicate_hyperedges=maybe"}) {
        EXPECT_THROW(CreateConfigFromString(std::string("cigam;n=128;") + suffix), std::exception) << suffix;
    }
}

TEST(HypergraphOptions, RejectsRadiusExponentTogetherWithPinBudget) {
    EXPECT_THROW(
        CreateConfigFromString("hyper_rgg2d;n=1024;m=64;radius_exponent=2;pin_budget=512"), std::exception);
    EXPECT_NO_THROW(CreateConfigFromString("hyper_rgg2d;n=1024;m=64;pin_budget=512"));
    EXPECT_NO_THROW(CreateConfigFromString("hyper_rgg2d;n=1024;m=64;radius_exponent=2"));
}

TEST(HypergraphOptions, AllFiveModelsGenerateThroughPublicOptionStringApi) {
    for (const auto* options:
         {"h_gnm;n=128;m=32;k=4;lower-size-bound=3;upper-size-bound=3", "h_gnp;n=6;k=4;sizes=3;p=1",
          "hyper_rgg2d;n=128;m=32;r=0.1", "hyper_hyperbolic;n=128;m=32;r=1;gamma=2.6",
          "cigam;n=128;k=4;sizes=3;lambda=1;c=2;breakpoints=1;edge-budget=64"}) {
        KaGen      generator(MPI_COMM_WORLD);
        const auto graph = generator.GenerateHypergraphFromOptionString(std::string(options) + ";validate;quiet");
        EXPECT_FALSE(graph.hyperedge_offsets.empty()) << options;
    }
}

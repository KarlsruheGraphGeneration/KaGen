#include "kagen/context.h"
#include "kagen/definitions.h"
#include "kagen/factories.h"
#include "kagen/kagen.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include <filesystem>
#include <string>
#include <vector>

using namespace kagen;

TEST(HypergraphOptions, RecognizesCliAndCanonicalNames) {
    for (const auto* name:
         {"hrgg2d", "hrgg-2d", "hyper_rgg2d", "hrhg", "hyper_rhg", "hyper_hyperbolic", "hgnm", "h-gnm", "h_gnm",
          "hyper_gnm", "hgnp", "h-gnp", "hyper-gnp", "cigam"}) {
        EXPECT_TRUE(CreateConfigFromString(std::string(name) + ";n=128;m=32").is_hypergraph) << name;
        EXPECT_TRUE(CreateConfigFromString(std::string("type=") + name + ";n=128;m=32").is_hypergraph) << name;
    }
}

TEST(HypergraphOptions, ParsesHgnmSizeDistributionAndLogPinBudget) {
    const auto c = CreateConfigFromString(
        "hgnm;N=7;M=5;k=4;seed=17;lower-size-bound=2;upper_size_bound=4;alpha=0.7;"
        "deterministic-size-distribution;size-decay=0.5;PB=7;fast;approx;validate;debug;quiet");
    EXPECT_EQ(c.n, 128);
    EXPECT_EQ(c.m, 32);
    EXPECT_EQ(c.k, 4);
    EXPECT_EQ(c.seed, 17);
    EXPECT_EQ(c.size_dist_lower_bound, 2);
    EXPECT_EQ(c.size_dist_upper_bound, 4);
    EXPECT_DOUBLE_EQ(c.size_dist_alpha, 0.7);
    EXPECT_DOUBLE_EQ(c.size_decay, 0.5);
    EXPECT_EQ(c.size_dist_pin_budget, 128);
    EXPECT_TRUE(c.size_dist_deterministic);
    EXPECT_TRUE(c.allow_duplicates);
    EXPECT_TRUE(c.approx);
    EXPECT_TRUE(c.validate_simple_graph);
    EXPECT_TRUE(c.debug);
    EXPECT_TRUE(c.quiet);
    EXPECT_EQ(c.output_graph.formats, std::vector<FileFormat>{FileFormat::HMETIS});
}

TEST(HypergraphOptions, ParsesHgnpListsFilesAndBudgets) {
    const auto c = CreateConfigFromString(
        "hgnp;n=128;size-probs=0.1,0.2;size-expected=1.5,2.5;"
        "size-probs-file=probabilities.txt;size-expected-file=counts.txt;EB=6;pin-budget=200;sd=0.4");
    EXPECT_EQ(c.size_probabilities, (std::vector<long double>{0.1L, 0.2L}));
    EXPECT_EQ(c.size_expected_counts, (std::vector<long double>{1.5L, 2.5L}));
    EXPECT_EQ(c.size_probabilities_file, "probabilities.txt");
    EXPECT_EQ(c.size_expected_counts_file, "counts.txt");
    EXPECT_DOUBLE_EQ(c.edge_budget, 64);
    EXPECT_EQ(c.size_dist_pin_budget, 200);
    EXPECT_DOUBLE_EQ(c.size_decay, 0.4);
    EXPECT_EQ(CreateConfigFromString("hgnp;n=128;log-edge-budget=5;log-pin-budget=7").size_dist_pin_budget, 128);
}

TEST(HypergraphOptions, ParsesGeometricControlsWithoutDiscardingMinimumRadius) {
    auto c = CreateConfigFromString(
        "hrgg2d;n=128;m=32;k=4;radius-exponent=2.5;minr=0.2;maxr=0.3;rq=0.9;approx-floyd;coordinates");
    EXPECT_TRUE(c.random_radius);
    EXPECT_DOUBLE_EQ(c.hyperedge_radius_exponent, 2.5);
    EXPECT_DOUBLE_EQ(c.min_hyperedge_radius, 0.2);
    EXPECT_DOUBLE_EQ(c.max_hyperedge_radius, 0.3);
    EXPECT_DOUBLE_EQ(c.quantile, 0.9);
    EXPECT_EQ(c.partial_cell_mode, PartialCellMode::EstimateByCoverageFloyd);
    EXPECT_TRUE(c.coordinates);
    c = CreateGeneratorFactory(c.generator)->NormalizeParameters(c, 0, 1, false);
    EXPECT_DOUBLE_EQ(c.min_hyperedge_radius, 0.2);
    const auto h = CreateConfigFromString("hrhg;n=128;m=32;r=1;center-g=2.8;hp-floats;exact");
    EXPECT_DOUBLE_EQ(h.plexp, 2.6);
    EXPECT_DOUBLE_EQ(h.center_plexp, 2.8);
    EXPECT_EQ(h.hp_floats, 1);
    EXPECT_EQ(h.partial_cell_mode, PartialCellMode::GenerateAndCheck);
}

TEST(HypergraphOptions, ParsesCigamListsRatherThanRmatC) {
    const auto c = CreateConfigFromString("cigam;n=128;lambda=1.25;c=2,3;breakpoints=0.5,1;sizes=2,4;mode=paper");
    EXPECT_DOUBLE_EQ(c.cigam_lambda, 1.25);
    EXPECT_EQ(c.cigam_c, (std::vector<long double>{2, 3}));
    EXPECT_EQ(c.cigam_breakpoints, (std::vector<long double>{0.5L, 1}));
    EXPECT_EQ(c.cigam_sizes, (std::vector<SInt>{2, 4}));
    EXPECT_EQ(c.cigam_mode, CIGAMMode::PAPER);
    EXPECT_DOUBLE_EQ(c.rmat_c, Graph500RMATDefaults::c);
    EXPECT_DOUBLE_EQ(CreateConfigFromString("rmat;n=128;m=32;c=0.2").rmat_c, 0.2);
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
          "fast=maybe"}) {
        EXPECT_THROW(CreateConfigFromString(std::string("cigam;n=128;") + suffix), std::exception) << suffix;
    }
}

TEST(HypergraphOptions, RejectsUnsortedOrDuplicateHGNPSizes) {
    EXPECT_NO_THROW(CreateConfigFromString("hgnp;n=128;sizes=3,5;size-probs=0.1,0.2"));
    for (const auto* sizes: {"5,3", "3,3", "3,5,4"}) {
        EXPECT_THROW(
            CreateConfigFromString(std::string("hgnp;n=128;size-probs=0.1,0.2,0.3;sizes=") + sizes),
            std::invalid_argument)
            << sizes;
    }
}

TEST(HypergraphOptions, PreservesExplicitOutputAndValidationConfiguration) {
    PGeneratorConfig initial;
    initial.output_graph.formats  = {FileFormat::NOOP};
    initial.validate_simple_graph = true;
    const auto c                  = CreateConfigFromString("hgnm;n=128;m=32", initial);
    EXPECT_EQ(c.output_graph.formats, std::vector<FileFormat>{FileFormat::NOOP});
    EXPECT_TRUE(c.validate_simple_graph);
}

TEST(HypergraphOptions, AllFiveModelsGenerateThroughPublicOptionStringApi) {
    for (const auto* options:
         {"hgnm;n=128;m=32;k=4;lower-size-bound=3;upper-size-bound=3", "hgnp;n=6;k=4;sizes=3;p=1",
          "hrgg2d;n=128;m=32;r=0.1", "hrhg;n=128;m=32;r=1;gamma=2.6",
          "cigam;n=128;k=4;sizes=3;lambda=1;c=2;breakpoints=1;edge-budget=64"}) {
        KaGen      generator(MPI_COMM_WORLD);
        const auto graph = generator.GenerateHypergraphFromOptionString(std::string(options) + ";validate;quiet");
        EXPECT_FALSE(graph.hyperedge_offsets.empty()) << options;
    }
}

TEST(HypergraphOptions, GeometricHypergraphOwnsVerticesAndCoordinates) {
    KaGen generator(MPI_COMM_WORLD);
    const auto graph = generator.GenerateHypergraphFromOptionString("hrgg2d;n=128;m=32;r=0.1;coordinates;quiet");
    SInt vertices = graph.NumberOfLocalVertices();
    EXPECT_EQ(graph.coordinates.first.size(), vertices);
    MPI_Allreduce(MPI_IN_PLACE, &vertices, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(vertices, 128);
}

TEST(HypergraphOptions, HgnpExplicitSizesRestrictOutput) {
    KaGen      generator(MPI_COMM_WORLD);
    const auto graph = generator.GenerateHypergraphFromOptionString("hgnp;n=6;k=4;sizes=3;p=1;quiet;validate");
    SInt       count = graph.NumberOfLocalHyperedges();
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(count, 20);
    for (std::size_t e = 0; e + 1 < graph.hyperedge_offsets.size(); ++e) {
        EXPECT_EQ(graph.hyperedge_offsets[e + 1] - graph.hyperedge_offsets[e], 3);
    }
}

TEST(HypergraphOptions, HgnpMapsProbabilitiesToNoncontiguousExplicitSizes) {
    KaGen      generator(MPI_COMM_WORLD);
    const auto graph = generator.GenerateHypergraphFromOptionString("hgnp;n=6;k=4;sizes=2,4;size-probs=0,1;quiet;validate");
    SInt       count = graph.NumberOfLocalHyperedges();
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(count, 15);
    for (std::size_t e = 0; e + 1 < graph.hyperedge_offsets.size(); ++e) {
        EXPECT_EQ(graph.hyperedge_offsets[e + 1] - graph.hyperedge_offsets[e], 4);
    }
}

TEST(HypergraphOptions, ReadsPerSizeProbabilitiesFromFile) {
    const auto file =
        std::filesystem::path(__FILE__).parent_path().parent_path() / "data" / "hypergraph_size_probs.txt";
    KaGen      generator(MPI_COMM_WORLD);
    const auto graph = generator.GenerateHypergraphFromOptionString(
        "hgnp;n=6;k=4;sizes=2,4;size-probs-file=" + file.string() + ";quiet;validate");
    SInt count = graph.NumberOfLocalHyperedges();
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(count, 15);
    for (std::size_t e = 0; e + 1 < graph.hyperedge_offsets.size(); ++e) {
        EXPECT_EQ(graph.hyperedge_offsets[e + 1] - graph.hyperedge_offsets[e], 4);
    }
}

TEST(HypergraphOptions, CigamFinalizesIdenticallyForBothApiRepresentations) {
    const std::string options = "cigam;n=128;k=4;sizes=3;lambda=1;c=2;breakpoints=1;edge-budget=64;quiet";
    KaGen             a(MPI_COMM_WORLD), b(MPI_COMM_WORLD);
    b.UseCSRRepresentation();
    const auto first  = a.GenerateHypergraphFromOptionString(options);
    const auto second = b.GenerateHypergraphFromOptionString(options);
    EXPECT_EQ(first.hyperedge_offsets, second.hyperedge_offsets);
    EXPECT_EQ(first.hyperedge_pins, second.hyperedge_pins);
}

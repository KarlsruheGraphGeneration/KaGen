#include "kagen/definitions.h"
#include "kagen/external_memory_facade.h"
#include "kagen/generators/generator.h"
#include "kagen/in_memory_facade.h"
#include "kagen/io.h"
#include "kagen/io/hmetis_hypergraph.h"
#include "kagen/tools/utils.h"
#include "kagen/tools/validator.h"

#include <gtest/gtest.h>
#include <mpi.h>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>

using namespace kagen;
namespace {
const std::vector<SInt>  kOffsets       = {0, 2, 6, 9, 12};
const std::vector<SInt>  kPins          = {0, 1, 0, 6, 4, 5, 4, 5, 3, 1, 2, 3};
const std::vector<SSInt> kEdgeWeights   = {2, 3, 8, 7};
const std::vector<SSInt> kVertexWeights = {5, 1, 8, 7, 3, 9, 3};

// Same tiny incidence and weights as DistHGP's tiny_hypergraph_{00,01,10,11} tests.
std::string Tiny(const int format) {
    std::ostringstream out;
    out << "4 7 " << format << '\n';
    for (std::size_t e = 0; e < 4; ++e) {
        if (format % 10)
            out << kEdgeWeights[e] << ' ';
        for (auto p = kOffsets[e]; p < kOffsets[e + 1]; ++p)
            out << kPins[p] + 1 << ' ';
        out << '\n';
    }
    if (format / 10)
        for (const auto weight: kVertexWeights)
            out << weight << '\n';
    return out.str();
}

class HmetisIOTest : public ::testing::Test {
protected:
    int                   rank, size;
    std::filesystem::path directory;
    void                  SetUp() override {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        int pid = getpid();
        MPI_Bcast(&pid, 1, MPI_INT, 0, MPI_COMM_WORLD);
        directory = std::filesystem::temp_directory_path()
                    / ("kagen-hmetis-" + std::to_string(pid) + "-"
                       + ::testing::UnitTest::GetInstance()->current_test_info()->name());
        if (rank == 0)
            std::filesystem::create_directory(directory);
        MPI_Barrier(MPI_COMM_WORLD);
    }
    void TearDown() override {
        MPI_Barrier(MPI_COMM_WORLD);
        if (rank == 0)
            std::filesystem::remove_all(directory);
    }
    std::string Put(const std::string& text, const std::string& name = "input.hgr") {
        const auto path = directory / name;
        // Finish all mmap reads before rank 0 replaces an input fixture.
        MPI_Barrier(MPI_COMM_WORLD);
        if (rank == 0) {
            std::ofstream out(path, std::ios::binary);
            out << text;
        }
        MPI_Barrier(MPI_COMM_WORLD);
        return path.string();
    }
    Hypergraph Full(const std::string& path) {
        InputGraphConfig config;
        config.filename = path;
        auto reader     = CreateHypergraphReader(FileFormat::HMETIS, config, 0, 1);
        return reader->Read(config, 0, 1);
    }
    void CheckTiny(const Hypergraph& graph, const int format, const bool canonical = false) {
        EXPECT_EQ(graph.vertex_range, (VertexRange{0, 7}));
        EXPECT_EQ(graph.hyperedge_offsets, kOffsets);
        auto expected_pins = kPins;
        if (canonical) {
            for (std::size_t e = 0; e + 1 < kOffsets.size(); ++e) {
                std::sort(expected_pins.begin() + kOffsets[e], expected_pins.begin() + kOffsets[e + 1]);
            }
        }
        EXPECT_EQ(graph.hyperedge_pins, expected_pins);
        EXPECT_EQ(graph.hyperedge_weights, format % 10 ? kEdgeWeights : std::vector<SSInt>{});
        EXPECT_EQ(graph.vertex_weights, format / 10 ? kVertexWeights : std::vector<SSInt>{});
    }
    Hypergraph Distributed(const std::string& path, const InputGraphConfig& settings = {}) {
        auto config     = settings;
        config.filename = path;
        auto reader     = CreateHypergraphReader(FileFormat::HMETIS, config, rank, size);
        return reader->Read(config, MPI_COMM_WORLD);
    }
    void Write(
        const Hypergraph& graph, const std::string& path, const OutputGraphConfig& settings = {},
        const FileFormat format = FileFormat::HMETIS) {
        auto config     = settings;
        config.filename = path;
        GraphInfo info(graph, MPI_COMM_WORLD);
        auto      writer = GetGraphFormatFactory(format)->CreateHypergraphWriter(config, graph, info, rank, size);
        WriteGraph(*writer, config, false, MPI_COMM_WORLD);
    }
};
} // namespace

TEST_F(HmetisIOTest, ReadsAllFourDistHgpWeightFormatsAndExtensions) {
    EXPECT_TRUE(GetGraphFormatFactory(FileFormat::HMETIS)->CanRead(GraphType::HYPERGRAPH));
    EXPECT_FALSE(GetGraphFormatFactory(FileFormat::HMETIS)->CanRead(GraphType::GRAPH));
    EXPECT_EQ(GetInputFormatMap().at("hmetis"), FileFormat::HMETIS);
    for (const int format: {0, 1, 10, 11}) {
        const auto       path = Put(Tiny(format), format % 2 ? "input.hmetis" : "input.hgr");
        InputGraphConfig config;
        config.filename = path;
        auto reader     = CreateHypergraphReader(FileFormat::EXTENSION, config, 0, 1);
        CheckTiny(reader->Read(config, 0, 1), format);
    }
}

TEST_F(HmetisIOTest, HandlesCommentsCrLfTabsEmptyAndSingletonHyperedgesWithoutFinalNewline) {
    const auto graph = Full(Put("% comment\r\n\t4 6 % header\r\n1\t2 % pins\r\n % between edges\r\n\r\n4\r\n1 2 3 4"));
    EXPECT_EQ(graph.hyperedge_offsets, (std::vector<SInt>{0, 2, 2, 3, 7}));
    EXPECT_EQ(graph.hyperedge_pins, (std::vector<SInt>{0, 1, 3, 0, 1, 2, 3}));
    EXPECT_EQ(graph.NumberOfLocalVertices(), 6);
}

TEST_F(HmetisIOTest, RejectsMalformedAndTruncatedInput) {
    for (const auto* text:
         {"", "1\n", "-1 3\n", "1 3 100\n1\n", "1 3 11 2\n1\n", "1 3\n0\n", "1 3\n4\n", "1 3\n1 junk\n",
          "1 3\n18446744073709551616\n", "2 3\n1 2\n", "1 2 1\n9223372036854775808 1\n", "1 2 10\n1\n7\n",
          "0 1 10\n7 8\n", "0 0\n1\n", "1 3 1\n\n"}) {
        const auto path = Put(text);
        EXPECT_THROW(Full(path), IOError) << text;
    }
}

TEST_F(HmetisIOTest, DistributedEdgePinAndDegreeBalancingPreserveAllData) {
    const auto path = Put(Tiny(11));
    for (const auto edges: {HypergraphEdgeDistribution::BALANCE_EDGES, HypergraphEdgeDistribution::BALANCE_PINS}) {
        for (const auto vertices:
             {HypergraphVertexDistribution::BALANCE_VERTICES, HypergraphVertexDistribution::BALANCE_DEGREES}) {
            InputGraphConfig config;
            config.hyperedge_distribution   = edges;
            config.hypervertex_distribution = vertices;
            const auto graph                = Distributed(path, config);
            SInt       local_m = graph.NumberOfLocalHyperedges(), first_edge = 0;
            MPI_Exscan(&local_m, &first_edge, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
            if (rank == 0)
                first_edge = 0;
            for (SInt e = 0; e < local_m; ++e) {
                const auto              global = first_edge + e;
                const std::vector<SInt> expected(
                    kPins.begin() + kOffsets[global], kPins.begin() + kOffsets[global + 1]);
                const std::vector<SInt> actual(
                    graph.hyperedge_pins.begin() + graph.hyperedge_offsets[e],
                    graph.hyperedge_pins.begin() + graph.hyperedge_offsets[e + 1]);
                EXPECT_EQ(actual, expected);
                EXPECT_EQ(graph.hyperedge_weights[e], kEdgeWeights[global]);
            }
            const auto [begin, end] = graph.vertex_range;
            EXPECT_EQ(
                graph.vertex_weights,
                (std::vector<SSInt>(kVertexWeights.begin() + begin, kVertexWeights.begin() + end)));
            SInt totals[] = {graph.NumberOfLocalVertices(), local_m, graph.NumberOfLocalPins()};
            MPI_Allreduce(MPI_IN_PLACE, totals, 3, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
            EXPECT_EQ(totals[0], 7);
            EXPECT_EQ(totals[1], 4);
            EXPECT_EQ(totals[2], 12);
            EXPECT_TRUE(ValidateHypergraph(graph, false, MPI_COMM_WORLD));
        }
    }
}

TEST_F(HmetisIOTest, CollectiveByteRangesMatchIndependentReads) {
    std::ostringstream input;
    input << "% header comment\r\n7 9 10\r\n\r\n4\r\n";
    for (int i = 0; i < 2048; ++i) {
        input << "9\t";
    }
    input << "% long row crosses scanner boundaries\r\n  % between edges\r\n1 2\r\n\r\n7\r\n\r\n";
    for (int v = 1; v <= 9; ++v) {
        input << "\r\n  % weight\r\n" << -v;
    }
    const auto path = Put(input.str());

    MPI_Comm comm;
    MPI_Comm_split(MPI_COMM_WORLD, 0, size - rank, &comm);
    int reversed_rank;
    MPI_Comm_rank(comm, &reversed_rank);
    for (const auto edges: {HypergraphEdgeDistribution::BALANCE_EDGES, HypergraphEdgeDistribution::BALANCE_PINS}) {
        for (const auto vertices:
             {HypergraphVertexDistribution::BALANCE_VERTICES, HypergraphVertexDistribution::BALANCE_DEGREES}) {
            InputGraphConfig config;
            config.filename                 = path;
            config.hyperedge_distribution   = edges;
            config.hypervertex_distribution = vertices;
            auto reader = CreateHypergraphReader(FileFormat::HMETIS, config, reversed_rank, size);
            const auto collective  = reader->Read(config, comm);
            const auto independent = reader->Read(config, reversed_rank, size);
            // Chunked (independent) reads balance vertex counts instead of degrees.
            if (vertices == HypergraphVertexDistribution::BALANCE_VERTICES) {
                EXPECT_EQ(collective.vertex_range, independent.vertex_range);
                EXPECT_EQ(collective.vertex_weights, independent.vertex_weights);
            }
            EXPECT_EQ(collective.hyperedge_offsets, independent.hyperedge_offsets);
            EXPECT_EQ(collective.hyperedge_pins, independent.hyperedge_pins);
        }
    }
    MPI_Comm_free(&comm);
}

TEST_F(HmetisIOTest, DegreeBalancingMatchesDirectDegreePrefixesOnSkewedInput) {
    // Skewed pins (squared uniform IDs) and an n that does not divide evenly across most rank counts. The expected
    // boundaries come from a sequential degree array: rank r starts at the first vertex with at least
    // ComputeRange(P, p, r).first pins in front of it.
    constexpr SInt     n = 1009, m = 600;
    std::mt19937_64    gen(7);
    std::ostringstream input;
    std::vector<SInt>  degrees(n, 0);
    SInt               total_pins = 0;
    input << m << ' ' << n << '\n';
    for (SInt e = 0; e < m; ++e) {
        const auto pins = 1 + gen() % 6;
        for (SInt i = 0; i < pins; ++i) {
            const double u   = std::uniform_real_distribution<double>(0.0, 1.0)(gen);
            const SInt   pin = static_cast<SInt>(u * u * n) % n;
            ++degrees[pin];
            ++total_pins;
            input << pin + 1 << (i + 1 < pins ? ' ' : '\n');
        }
    }
    const auto path = Put(input.str());

    std::vector<SInt> cuts(size + 1, n);
    cuts.front() = 0;
    SInt prefix  = 0;
    PEID cut     = 1;
    for (SInt v = 0; v <= n; ++v) {
        while (cut < size && ComputeRange(total_pins, size, cut).first <= prefix) {
            cuts[cut++] = v;
        }
        if (v < n) {
            prefix += degrees[v];
        }
    }
    const VertexRange expected{cuts[rank], cuts[rank + 1]};

    for (const auto edges: {HypergraphEdgeDistribution::BALANCE_EDGES, HypergraphEdgeDistribution::BALANCE_PINS}) {
        InputGraphConfig config;
        config.filename                 = path;
        config.hyperedge_distribution   = edges;
        config.hypervertex_distribution = HypergraphVertexDistribution::BALANCE_DEGREES;
        auto reader                     = CreateHypergraphReader(FileFormat::HMETIS, config, rank, size);
        EXPECT_EQ(reader->Read(config, MPI_COMM_WORLD).vertex_range, expected);
        // Chunked reads fall back to balancing vertex counts.
        EXPECT_EQ(reader->Read(config, rank, size).vertex_range, ComputeRange(n, size, rank));
    }
}

TEST_F(HmetisIOTest, DegreeBalancingHandlesSparseVertexSpaces) {
    // Pins 257, n, 257 in a sparse vertex space: the cuts depend only on pin positions.
    constexpr SInt n    = SInt{1} << 20;
    const auto     path = Put("3 " + std::to_string(n) + "\n257\n" + std::to_string(n) + "\n257\n");
    InputGraphConfig config;
    config.filename                 = path;
    config.hypervertex_distribution = HypergraphVertexDistribution::BALANCE_DEGREES;
    auto reader                     = CreateHypergraphReader(FileFormat::HMETIS, config, rank, size);
    const auto [first_pin, end_pin] = ComputeRange(3, size, rank);
    const SInt        cuts[]        = {0, 257, 257, n};
    const VertexRange expected{cuts[first_pin], rank + 1 == size ? n : cuts[end_pin]};
    EXPECT_EQ(reader->Read(config, MPI_COMM_WORLD).vertex_range, expected);
}

TEST_F(HmetisIOTest, CollectiveReadRejectsMalformedDataOnEveryRank) {
    for (const auto* input: {"4 9\n1\n2\n3\n10\n", "2 3 10\n1\n3\n-1\n-2\n-3 extra\n"}) {
        InputGraphConfig config;
        config.filename = Put(input);
        auto reader = CreateHypergraphReader(FileFormat::HMETIS, config, rank, size);
        for (const auto edges:
             {HypergraphEdgeDistribution::BALANCE_EDGES, HypergraphEdgeDistribution::BALANCE_PINS}) {
            config.hyperedge_distribution = edges;
            EXPECT_THROW(reader->Read(config, MPI_COMM_WORLD), IOError);
        }
    }
}

TEST_F(HmetisIOTest, RoundTripsAllWeightFormatsAcrossRanks) {
    for (const int format: {0, 1, 10, 11}) {
        const auto       path = Put(Tiny(format));
        InputGraphConfig config;
        config.hyperedge_distribution   = HypergraphEdgeDistribution::BALANCE_PINS;
        config.hypervertex_distribution = HypergraphVertexDistribution::BALANCE_DEGREES;
        auto       graph                = Distributed(path, config);
        const auto output               = (directory / ("output-" + std::to_string(format) + ".hgr")).string();
        Write(graph, output);
        CheckTiny(Full(output), format, true);
    }
}

TEST_F(HmetisIOTest, PreservesSignedWeightLimits) {
    const auto path =
        Put("2 2 11\n-9223372036854775808 1\n9223372036854775807 2\n-9223372036854775808\n9223372036854775807\n");
    auto       graph  = Distributed(path);
    const auto output = (directory / "output.hgr").string();
    Write(graph, output);
    const auto               full    = Full(output);
    const std::vector<SSInt> weights = {std::numeric_limits<SSInt>::min(), std::numeric_limits<SSInt>::max()};
    EXPECT_EQ(full.hyperedge_weights, weights);
    EXPECT_EQ(full.vertex_weights, weights);
}

TEST_F(HmetisIOTest, ExpandsRangesAndRemovesRepeatedPins) {
    Hypergraph      graph;
    const SInt base               = 12 * rank;
    graph.vertex_range            = {base, base + 12};
    graph.hyperedge_offsets       = {0, 3, 3};
    graph.hyperedge_pins          = {base + 5, base + 1, base + 1};
    graph.hyperedge_range_offsets = {0, 1, 2};
    graph.hyperedge_ranges        = {{base + 2, base + 4}, {base + 8, base + 10}};
    graph.hyperedge_weights            = {-10 - rank, rank + 1};
    for (SInt v = base; v < base + 12; ++v)
        graph.vertex_weights.push_back(v + 100);
    const auto output = (directory / "ranges.hgr").string();
    Write(graph, output);
    const auto full = Full(output);
    for (int pe = 0; pe < size; ++pe) {
        const SInt              b        = 12 * pe;
        const std::vector<SInt> expected = {b + 1, b + 2, b + 3, b + 5, b + 8, b + 9};
        EXPECT_EQ(
            (std::vector<SInt>(full.hyperedge_pins.begin() + 6 * pe, full.hyperedge_pins.begin() + 6 * (pe + 1))),
            expected);
    }
    EXPECT_EQ(full.vertex_weights.size(), 12 * size);
}

TEST_F(HmetisIOTest, HandlesEmptyRanksAndZeroPinDegreeFallback) {
    for (const auto* text: {"1 1 11\n-3 1\n4\n", "3 5\n\n\n\n", "0 0"}) {
        const auto       path = Put(text);
        InputGraphConfig config;
        config.hyperedge_distribution   = HypergraphEdgeDistribution::BALANCE_PINS;
        config.hypervertex_distribution = HypergraphVertexDistribution::BALANCE_DEGREES;
        auto graph                      = Distributed(path, config);
        const auto output = (directory / "empty.hgr").string();
        Write(graph, output);
        const auto expected = Full(path), actual = Full(output);
        EXPECT_EQ(actual.hyperedge_offsets, expected.hyperedge_offsets);
        EXPECT_EQ(actual.hyperedge_pins, expected.hyperedge_pins);
        EXPECT_EQ(actual.vertex_weights, expected.vertex_weights);
        EXPECT_EQ(actual.hyperedge_weights, expected.hyperedge_weights);
    }
}

TEST_F(HmetisIOTest, SupportsRootAndExplicitVertexDistributions) {
    const auto       path = Put(Tiny(11));
    InputGraphConfig config;
    config.distribution = GraphDistribution::ROOT;
    auto graph          = Distributed(path, config);
    EXPECT_EQ(graph.NumberOfLocalVertices(), rank == 0 ? 7 : 0);
    EXPECT_EQ(graph.NumberOfLocalHyperedges(), rank == 0 ? 4 : 0);
    for (const bool prefix: {false, true}) {
        std::ostringstream values;
        if (prefix)
            values << "0\n";
        for (int pe = 0; pe < size; ++pe)
            values << (prefix || pe == 0 ? 7 : 0) << '\n';
        config.distribution                        = GraphDistribution::EXPLICIT;
        config.explicit_distribution_filename      = Put(values.str(), "distribution.txt");
        config.explicit_distribution_is_prefix_sum = prefix;
        graph                                      = Distributed(path, config);
        EXPECT_EQ(graph.NumberOfLocalVertices(), rank == 0 ? 7 : 0);
        EXPECT_EQ(
            graph.NumberOfLocalHyperedges(), ComputeRange(4, size, rank).second - ComputeRange(4, size, rank).first);
    }
}

TEST_F(HmetisIOTest, PublicOptionStringReaderPreservesWeightsAndDropOptions) {
    const auto path = Put(Tiny(11));
    KaGen      generator(MPI_COMM_WORLD);
    auto       graph = generator.GenerateHypergraphFromOptionString(
        "file;filename=" + path
        + ";input_format=hmetis;hyperedge_distribution=balance-pins;hypervertex_distribution=balance-degrees");
    const auto options = "file;filename=" + path + ";input_format=hmetis;quiet";
    EXPECT_THROW(generator.GenerateGraphFromOptionString(options), std::exception);
    EXPECT_TRUE(std::holds_alternative<Hypergraph>(generator.GenerateFromOptionString(options)));
    EXPECT_EQ(graph.vertex_weights.size(), graph.NumberOfLocalVertices());
    EXPECT_EQ(graph.hyperedge_weights.size(), graph.NumberOfLocalHyperedges());
    PGeneratorConfig config;
    config.generator                       = GeneratorType::FILE;
    config.quiet                           = true;
    config.input_graph.filename            = path;
    config.input_graph.format              = FileFormat::HMETIS;
    config.input_graph.drop_vertex_weights = true;
    config.input_graph.drop_edge_weights   = true;
    graph = std::get<Hypergraph>(GenerateInMemory(config, GraphRepresentation::EDGE_LIST, MPI_COMM_WORLD));
    EXPECT_TRUE(graph.vertex_weights.empty());
    EXPECT_TRUE(graph.hyperedge_weights.empty());
}

TEST_F(HmetisIOTest, ReadHypergraphFromFileMatchesTheOptionStringReader) {
    const auto path = Put(Tiny(11));
    KaGen      generator(MPI_COMM_WORLD);
    for (const auto edges: {HypergraphEdgeDistribution::BALANCE_EDGES, HypergraphEdgeDistribution::BALANCE_PINS}) {
        for (const auto vertices:
             {HypergraphVertexDistribution::BALANCE_VERTICES, HypergraphVertexDistribution::BALANCE_DEGREES}) {
            const auto read = generator.ReadHypergraphFromFile(
                path, FileFormat::HMETIS, GraphDistribution::BALANCE_VERTICES, edges, vertices);
            const auto expected = generator.GenerateHypergraphFromOptionString(
                "file;quiet;filename=" + path + ";input_format=hmetis;hyperedge_distribution="
                + (edges == HypergraphEdgeDistribution::BALANCE_PINS ? "balance-pins" : "balance-edges")
                + ";hypervertex_distribution="
                + (vertices == HypergraphVertexDistribution::BALANCE_DEGREES ? "balance-degrees"
                                                                             : "balance-vertices"));
            EXPECT_EQ(read.vertex_range, expected.vertex_range);
            EXPECT_EQ(read.hyperedge_offsets, expected.hyperedge_offsets);
            EXPECT_EQ(read.hyperedge_pins, expected.hyperedge_pins);
            EXPECT_EQ(read.vertex_weights, expected.vertex_weights);
            EXPECT_EQ(read.hyperedge_weights, expected.hyperedge_weights);
        }
    }
    const auto root = generator.ReadHypergraphFromFile(path, FileFormat::HMETIS, GraphDistribution::ROOT);
    EXPECT_EQ(root.NumberOfLocalHyperedges(), rank == 0 ? 4 : 0);
}

TEST_F(HmetisIOTest, ReadFromFileAndReadHypergraphFromFileRejectTheOtherKind) {
    const auto hypergraph_path = Put(Tiny(0));
    const auto graph_path      = Put("3 2\n2\n1 3\n2\n", "input.metis");
    KaGen      generator(MPI_COMM_WORLD);
    EXPECT_THROW(generator.ReadFromFile(hypergraph_path, FileFormat::HMETIS, GraphDistribution::BALANCE_VERTICES),
                 ConfigurationError);
    EXPECT_THROW(generator.ReadHypergraphFromFile(graph_path, FileFormat::METIS), IOError);

    // A hypergraph read must not leave the next graph read requiring hypergraph input.
    generator.ReadHypergraphFromFile(hypergraph_path, FileFormat::HMETIS);
    const auto graph = generator.ReadFromFile(graph_path, FileFormat::METIS, GraphDistribution::BALANCE_VERTICES);
    SInt       n     = graph.NumberOfLocalVertices();
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, KAGEN_MPI_SINT, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_EQ(n, 3);
}

TEST_F(HmetisIOTest, ExternalMemoryRoundTripPreservesBothWeightArrays) {
    const auto       path   = Put(Tiny(11));
    const auto       output = (directory / "external.hgr").string();
    PGeneratorConfig config;
    config.generator              = GeneratorType::FILE;
    config.quiet                  = true;
    config.n                      = 7;
    config.external.num_chunks    = 4;
    config.external.tmp_directory = directory.string();
    config.input_graph.filename   = path;
    config.input_graph.format     = FileFormat::HMETIS;
    config.output_graph.filename  = output;
    config.output_graph.formats   = {FileFormat::HMETIS};
    GenerateExternalMemoryToDisk(config, MPI_COMM_WORLD);
    CheckTiny(Full(output), 11, true);
}

TEST_F(HmetisIOTest, RejectsIncompatibleOutputBeforeChangingExistingFile) {
    const auto       path   = Put(Tiny(11));
    const auto       output = Put("keep me\n", "existing");
    PGeneratorConfig config;
    config.generator             = GeneratorType::FILE;
    config.quiet                 = true;
    config.input_graph.filename  = path;
    config.input_graph.format    = FileFormat::HMETIS;
    config.output_graph.filename = output;
    config.output_graph.formats  = {FileFormat::METIS};
    EXPECT_THROW(GenerateInMemoryToDisk(config, MPI_COMM_WORLD), IOError);
    std::ifstream file(output);
    std::string   line;
    std::getline(file, line);
    EXPECT_EQ(line, "keep me");
}

TEST_F(HmetisIOTest, DistributedFilesUseLocalCountsGlobalPinsAndLocalWeights) {
    const auto graph = Distributed(Put(Tiny(11)));
    OutputGraphConfig config;
    config.distributed = true;
    const auto output = (directory / "part").string();
    for (const auto header: {OutputHeader::ALWAYS, OutputHeader::NEVER}) {
        config.header = header;
        Write(graph, output, config);
        std::ifstream part(output + "." + std::to_string(rank));
        std::string line;
        if (header == OutputHeader::ALWAYS) {
            ASSERT_TRUE(std::getline(part, line));
            EXPECT_EQ(line, std::to_string(graph.NumberOfLocalHyperedges()) + " "
                            + std::to_string(graph.NumberOfLocalVertices()) + " 11");
        }
        for (SInt e = 0; e < graph.NumberOfLocalHyperedges(); ++e) {
            ASSERT_TRUE(std::getline(part, line));
            std::istringstream row(line);
            SSInt weight;
            row >> weight;
            EXPECT_EQ(weight, graph.hyperedge_weights[e]);
            std::vector<SInt> expected(
                graph.hyperedge_pins.begin() + graph.hyperedge_offsets[e],
                graph.hyperedge_pins.begin() + graph.hyperedge_offsets[e + 1]);
            std::sort(expected.begin(), expected.end());
            for (const auto global_pin: expected) {
                SInt pin;
                ASSERT_TRUE(row >> pin);
                EXPECT_EQ(pin, global_pin + 1);
            }
        }
        for (const auto weight: graph.vertex_weights) {
            ASSERT_TRUE(std::getline(part, line));
            EXPECT_EQ(line, std::to_string(weight));
        }
        EXPECT_FALSE(std::getline(part, line));
    }
}

TEST_F(HmetisIOTest, WritesWeightedGraphsAndCountsLoopsAndDirectedArcs) {
    for (const auto representation: {GraphRepresentation::EDGE_LIST, GraphRepresentation::CSR}) {
        Graph graph;
        graph.representation = representation;
        graph.vertex_range = ComputeRange(3, size, rank);
        graph.xadj = {0};
        for (SInt u = graph.vertex_range.first; u < graph.vertex_range.second; ++u) {
            const SInt v = 2 - u;
            graph.vertex_weights.push_back(10 + u);
            graph.edge_weights.push_back(4 + u);
            if (representation == GraphRepresentation::CSR) {
                graph.adjncy.push_back(v);
                graph.xadj.push_back(graph.adjncy.size());
            } else {
                graph.edges.emplace_back(u, v);
            }
        }
        for (const auto directed: {false, true}) {
            OutputGraphConfig config;
            config.filename = (directory / "graph.hmetis").string();
            const auto format = directed ? FileFormat::HMETIS_DIRECTED : FileFormat::HMETIS;
            const GraphInfo info(graph, MPI_COMM_WORLD);
            auto writer = GetGraphFormatFactory(format)->CreateWriter(config, graph, info, rank, size);
            WriteGraph(*writer, config, false, MPI_COMM_WORLD);
            const auto output = Full(config.filename);
            EXPECT_EQ(output.NumberOfLocalHyperedges(), directed ? 3 : 2);
            EXPECT_EQ(output.hyperedge_offsets, directed ? (HyperedgeOffsets{0, 2, 3, 5}) : (HyperedgeOffsets{0, 2, 3}));
            EXPECT_EQ(output.hyperedge_pins, directed ? (HyperedgePins{0, 2, 1, 2, 0}) : (HyperedgePins{0, 2, 1}));
            EXPECT_EQ(output.hyperedge_weights, directed ? (EdgeWeights{4, 5, 6}) : (EdgeWeights{4, 5}));
            EXPECT_EQ(output.vertex_weights, (VertexWeights{10, 11, 12}));
        }
    }
}

TEST_F(HmetisIOTest, RejectsMissingWeights) {
    auto              graph = Distributed(Put(Tiny(11)));
    GraphInfo         info(graph, MPI_COMM_WORLD);
    OutputGraphConfig config;
    const auto&       factory = GetGraphFormatFactory(FileFormat::HMETIS);
    if (graph.NumberOfLocalHyperedges() > 0) {
        auto broken = graph;
        broken.hyperedge_weights.clear();
        EXPECT_THROW(factory->CreateHypergraphWriter(config, broken, info, rank, size), IOError);
    }
}

namespace {
std::string ReadText(const std::string& path) {
    std::ifstream in(path);
    return std::string(std::istreambuf_iterator<char>(in), {});
}
} // namespace

TEST_F(HmetisIOTest, ZoltanFormatIsWriteOnlyAndRequiresNativeHyperedges) {
    EXPECT_EQ(GetOutputFormatMap().at("zoltan"), FileFormat::ZOLTAN);
    EXPECT_EQ(GetInputFormatMap().count("zoltan"), 0);
    const auto& factory = GetGraphFormatFactory(FileFormat::ZOLTAN);
    EXPECT_EQ(factory->DefaultExtensions(), (std::vector<std::string>{"hg"}));
    EXPECT_TRUE(factory->CanWrite(GraphType::HYPERGRAPH));
    EXPECT_FALSE(factory->CanWrite(GraphType::GRAPH));
    EXPECT_FALSE(factory->CanRead(GraphType::HYPERGRAPH));
    Graph graph;
    graph.vertex_range   = {0, 1};
    graph.representation = GraphRepresentation::CSR;
    GraphInfo info;
    EXPECT_THROW(factory->CreateWriter({}, graph, info, rank, size), IOError);
    EXPECT_THROW(factory->CreateReader({}, rank, size), IOError);
    EXPECT_THROW(factory->CreateHypergraphReader({}, rank, size), IOError);
}

TEST_F(HmetisIOTest, ZoltanSharedOutputMatchesDocumentedLayoutForAllWeights) {
    const auto output = (directory / "output.hg").string();
    for (const int format: {0, 1, 10, 11}) {
        auto      graph = Distributed(Put(Tiny(format)));
        GraphInfo info(graph, MPI_COMM_WORLD);
        EXPECT_EQ(info.global_pins, 12);
        EXPECT_EQ(info.local_pins, graph.NumberOfLocalPins());
        Write(graph, output, {}, FileFormat::ZOLTAN);
        // IBM .hg: n m pins followed by TWO weight-dimension digits, then
        // the same hyperedge rows and vertex weights as the hMetis fixture.
        const auto hmetis   = Tiny(format);
        const auto expected = "7 4 12 " + std::to_string(format / 10) + std::to_string(format % 10) + "\n"
                              + hmetis.substr(hmetis.find('\n') + 1);
        // Tiny() adds a trailing space to pin rows; compare tokens per line.
        std::istringstream actual_lines(ReadText(output)), expected_lines(expected);
        std::string        actual, wanted;
        while (std::getline(expected_lines, wanted)) {
            ASSERT_TRUE(std::getline(actual_lines, actual));
            while (!wanted.empty() && wanted.back() == ' ')
                wanted.pop_back();
            EXPECT_EQ(actual, wanted);
        }
        EXPECT_FALSE(std::getline(actual_lines, actual));
    }
}

TEST_F(HmetisIOTest, ZoltanCountsExpandedRangesAndPreservesEmptyHyperedges) {
    Hypergraph graph;
    graph.vertex_range            = ComputeRange(5, size, rank);
    graph.hyperedge_offsets       = {0};
    graph.hyperedge_range_offsets = {0};
    if (rank == 0) {
        graph.hyperedge_offsets       = {0, 1, 1};
        graph.hyperedge_pins          = {4};
        graph.hyperedge_range_offsets = {0, 1, 1};
        graph.hyperedge_ranges        = {{0, 3}};
    }
    const auto output = (directory / "ranges.hg").string();
    Write(graph, output, {}, FileFormat::ZOLTAN);
    EXPECT_EQ(ReadText(output), "5 2 4 00\n5 1 2 3\n\n");
}

TEST_F(HmetisIOTest, ZoltanExplicitBaseHandlesZeroAndOneVertex) {
    const auto output = (directory / "small.hg").string();
    for (const SInt n: {0, 1}) {
        Hypergraph graph;
        graph.vertex_range      = ComputeRange(n, size, rank);
        graph.hyperedge_offsets = {0};
        if (rank == 0) {
            graph.hyperedge_offsets = n == 0 ? HyperedgeOffsets{0, 0} : HyperedgeOffsets{0, 1};
            if (n == 1)
                graph.hyperedge_pins = {0};
        }
        Write(graph, output, {}, FileFormat::ZOLTAN);
        EXPECT_EQ(ReadText(output), n == 0 ? "1 0 1 0 0\n\n" : "1 1 1 1 0\n1\n");
    }
    auto graph = Distributed(Put("1 1 11\n7 1\n3\n"));
    Write(graph, output, {}, FileFormat::ZOLTAN);
    EXPECT_EQ(ReadText(output), "1 1 1 1 3\n7 1\n3\n");
}

TEST_F(HmetisIOTest, ZoltanRejectsDistributedWriterConstruction) {
    OutputGraphConfig config;
    config.distributed = true;
    const auto& factory = GetGraphFormatFactory(FileFormat::ZOLTAN);
    for (const int format: {0, 1, 10, 11}) {
        const auto graph = Distributed(Put(Tiny(format)));
        const GraphInfo info(graph, MPI_COMM_WORLD);
        EXPECT_THROW(factory->CreateHypergraphWriter(config, graph, info, rank, size), IOError);
    }
}

TEST_F(HmetisIOTest, ZoltanRejectsDistributedOutputBeforeCreatingFiles) {
    PGeneratorConfig config;
    config.generator = GeneratorType::FILE;
    config.quiet = true;
    config.n = 7;
    config.external.num_chunks = 4;
    config.external.tmp_directory = directory.string();
    config.input_graph.filename = Put(Tiny(0));
    config.input_graph.format = FileFormat::HMETIS;
    config.output_graph.filename = (directory / "out").string();
    config.output_graph.extension = true;
    config.output_graph.distributed = true;
    config.output_graph.formats = {FileFormat::HMETIS, FileFormat::ZOLTAN};

    const auto existing = Put("keep me\n", "out.hmetis.0");
    EXPECT_THROW(GenerateInMemoryToDisk(config, MPI_COMM_WORLD), IOError);
    EXPECT_THROW(GenerateExternalMemoryToDisk(config, MPI_COMM_WORLD), IOError);
    EXPECT_EQ(ReadText(existing), "keep me\n");
    EXPECT_FALSE(std::filesystem::exists(config.output_graph.filename + ".hmetis"));
    EXPECT_FALSE(std::filesystem::exists(config.output_graph.filename + ".hg"));
    EXPECT_FALSE(std::filesystem::exists(config.output_graph.filename + ".hg." + std::to_string(rank)));
}

TEST_F(HmetisIOTest, ZoltanExternalBuffersPreserveGlobalPinCountAndWeights) {
    const auto       path   = Put(Tiny(11));
    const auto       output = (directory / "external.hg").string();
    PGeneratorConfig config;
    config.generator              = GeneratorType::FILE;
    config.quiet                  = true;
    config.n                      = 7;
    config.external.num_chunks    = 4;
    config.external.tmp_directory = directory.string();
    config.input_graph.filename   = path;
    config.input_graph.format     = FileFormat::HMETIS;
    config.output_graph.filename  = output;
    config.output_graph.formats   = {FileFormat::ZOLTAN};
    GenerateExternalMemoryToDisk(config, MPI_COMM_WORLD);
    std::string expected = "7 4 12 11\n2 1 2\n3 1 7 5 6\n8 5 6 4\n7 2 3 4\n5\n1\n8\n7\n3\n9\n3\n";
    EXPECT_EQ(ReadText(output), expected);
}

TEST_F(HmetisIOTest, ZoltanRejectsCountsBeyondReferenceReaderLimits) {
    Hypergraph graph;
    graph.vertex_range      = {0, 0};
    graph.hyperedge_offsets = {0};
    GraphInfo info;
    const auto& factory   = GetGraphFormatFactory(FileFormat::ZOLTAN);
    const SInt  too_large = static_cast<SInt>(std::numeric_limits<int>::max()) + 1;
    info.global_n         = too_large;
    EXPECT_THROW(factory->CreateHypergraphWriter({}, graph, info, rank, size), IOError);
    info.global_n = 0;
    info.global_m = too_large - 1; // The reference reader also allocates m + 1 offsets.
    EXPECT_THROW(factory->CreateHypergraphWriter({}, graph, info, rank, size), IOError);
    info.global_m    = 0;
    info.global_pins = too_large;
    EXPECT_THROW(factory->CreateHypergraphWriter({}, graph, info, rank, size), IOError);
}

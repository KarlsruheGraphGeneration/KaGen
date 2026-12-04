#include "kagen/definitions.h"
#include "kagen/external_memory_facade.h"
#include "kagen/generators/generator.h"
#include "kagen/io.h"
#include "kagen/io/hmetis_hypergraph.h"
#include "kagen/tools/utils.h"
#include "kagen/tools/validator.h"

#include <gtest/gtest.h>
#include <mpi.h>
#include <unistd.h>

#include <filesystem>
#include <fstream>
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

TEST_F(HmetisIOTest, ExpandsRangesAndRemovesRepeatedPins) {
    Hypergraph      graph;
    const SInt base               = 12 * rank;
    graph.vertex_range            = {base, base + 12};
    graph.hyperedge_offsets       = {0, 3, 3};
    graph.hyperedge_pins          = {base + 5, base + 1, base + 1};
    graph.hyperedge_range_offsets = {0, 1, 2};
    graph.hyperedge_ranges        = {{base + 2, base + 4}, {base + 8, base + 10}};
    graph.hyperedge_weights            = {10 + rank, rank + 1};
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

namespace {
std::string ReadText(const std::string& path) {
    std::ifstream in(path);
    return std::string(std::istreambuf_iterator<char>(in), {});
}
} // namespace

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

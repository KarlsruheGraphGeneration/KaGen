#include "kagen/external_memory_facade.h"
#include "kagen/in_memory_facade.h"
#include "kagen/io.h"
#include "kagen/io/edgelist.h"
#include "kagen/io/hmetis_hypergraph.h"
#include "kagen/streaming_facade.h"

#include <gtest/gtest.h>
#include <mpi.h>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <iterator>

using namespace kagen;
namespace {
Hypergraph MakeHypergraph() {
    Hypergraph graph;
    graph.vertex_range      = {0, 4};
    graph.hyperedge_offsets = {0, 3};
    graph.hyperedge_pins    = {0, 1, 2};
    return graph;
}

class TestHypergraphReader : public HypergraphReader {
public:
    using HypergraphReader::Read;
    Hypergraph Read(const InputGraphConfig&, PEID, PEID) override {
        return MakeHypergraph();
    }
};

// Exercise the typed-reader contract without adding a production hypergraph reader.
class HypergraphReaderFactory : public FileFormatFactory {
public:
    bool CanRead(GraphType type) const override {
        return type == GraphType::HYPERGRAPH;
    }
    std::vector<std::string> DefaultExtensions() const override {
        return {"test-hypergraph"};
    }

protected:
    std::unique_ptr<HypergraphReader> CreateHypergraphReaderImpl(const InputGraphConfig&, PEID, PEID) const override {
        return std::make_unique<TestHypergraphReader>();
    }
};

class IOCompatibilityTest : public ::testing::Test {
protected:
    int                   rank, size;
    std::filesystem::path directory;
    void                  SetUp() override {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        int root_pid = getpid();
        MPI_Bcast(&root_pid, 1, MPI_INT, 0, MPI_COMM_WORLD);
        directory = std::filesystem::temp_directory_path()
                    / ("kagen-io-compat-" + std::to_string(root_pid) + "-"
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
    void PutSentinel(const std::filesystem::path& file) {
        if (rank == 0) {
            std::ofstream out(file);
            out << "keep existing data\n";
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
    void ExpectSentinel(const std::filesystem::path& file) {
        MPI_Barrier(MPI_COMM_WORLD);
        if (rank == 0) {
            std::ifstream in(file);
            EXPECT_EQ(std::string(std::istreambuf_iterator<char>(in), {}), "keep existing data\n");
        }
    }
};
} // namespace

TEST(IOCompatibility, EveryRegisteredWriterDeclaresHypergraphSupport) {
    auto              graph = MakeHypergraph();
    OutputGraphConfig config;
    GraphInfo         info;
    info.global_n = 4;
    info.global_m = 1;
    for (const auto& [format, factory]: GetGraphFormatFactories()) {
        const bool supported = format == FileFormat::HMETIS || format == FileFormat::ZOLTAN
                               || format == FileFormat::COORDINATES || format == FileFormat::NOOP;
        EXPECT_EQ(factory->CanWrite(GraphType::HYPERGRAPH), supported) << format;
        if (supported)
            EXPECT_NO_THROW(factory->CreateHypergraphWriter(config, graph, info, 0, 1)) << format;
        else
            EXPECT_THROW(factory->CreateHypergraphWriter(config, graph, info, 0, 1), IOError) << format;
    }
}

TEST(IOCompatibility, RejectsGraphReadersForExplicitHypergraphInputBeforeOpeningFile) {
    InputGraphConfig config;
    config.filename = "/missing/input/metis";
    for (const auto format:
         {FileFormat::METIS, FileFormat::PARHIP, FileFormat::PLAIN_EDGE_LIST, FileFormat::WEIGHTED_BINARY_EDGE_LIST,
          FileFormat::NETD_ARE}) {
        EXPECT_THROW(CreateHypergraphReader(format, config, 0, 1), IOError) << format;
    }
    EXPECT_THROW(CreateHypergraphReader("/missing/input.metis", config, 0, 1), IOError);
}

TEST(IOCompatibility, RejectsHypergraphReaderToGraphOnlyWriter) {
    HypergraphReaderFactory factory;
    auto                    reader     = factory.CreateHypergraphReader({}, 0, 1);
    const auto              hypergraph = reader->Read({}, 0, 1);
    EXPECT_EQ(hypergraph.NumberOfLocalHyperedges(), 1);
    GraphInfo info;
    info.global_n = hypergraph.NumberOfLocalVertices();
    info.global_m = hypergraph.NumberOfLocalHyperedges();
    EXPECT_THROW(GetGraphFormatFactory(FileFormat::METIS)->CreateHypergraphWriter({}, hypergraph, info, 0, 1), IOError);
    EXPECT_NO_THROW(GetGraphFormatFactory(FileFormat::HMETIS)->CreateHypergraphWriter({}, hypergraph, info, 0, 1));
    EXPECT_THROW(factory.CreateReader({}, 0, 1), IOError);
}

TEST(IOCompatibility, RecognizesRangeOnlyHypergraphs) {
    Hypergraph graph;
    graph.hyperedge_range_offsets = {0, 1};
    graph.hyperedge_ranges        = {{0, 4}};
    EXPECT_EQ(graph.NumberOfLocalHyperedges(), 1);
    EXPECT_THROW(GetGraphFormatFactory(FileFormat::EDGE_LIST)->CreateHypergraphWriter({}, graph, {}, 0, 1), IOError);
}

TEST(IOCompatibility, StreamingRejectsHypergraphGenerators) {
    for (const auto* options: {"h_gnm;n=64;m=8", "h_gnp;n=64;p=0.01"}) {
        try {
            StreamingGenerator generator(options, 1, MPI_COMM_WORLD);
            ADD_FAILURE() << options;
        } catch (const ConfigurationError& error) {
            EXPECT_NE(std::string(error.what()).find("streaming"), std::string::npos) << error.what();
        }
    }
}

TEST(IOCompatibility, ExplicitGraphOutputIsNotSilentlyReplacedByOptionParser) {
    PGeneratorConfig config;
    config.output_graph.formats_explicit = true;
    config                               = CreateConfigFromString("h_gnm;n=128;m=32", config);
    EXPECT_EQ(config.output_graph.formats, std::vector<FileFormat>{FileFormat::EDGE_LIST});
    EXPECT_THROW(ValidateIOConfiguration(config, 0, 1), IOError);
}

TEST_F(IOCompatibilityTest, RejectsAllHypergraphGeneratorsBeforeGenerationAndTruncation) {
    const auto output = directory / "existing";
    PutSentinel(output);
    for (const auto generator:
         {GeneratorType::H_GNM, GeneratorType::H_GNP, GeneratorType::HRGG_2D, GeneratorType::H_RHG,
          GeneratorType::CIGAM}) {
        PGeneratorConfig config;
        config.generator = generator; // Intentionally leave is_hypergraph=false: infer it from the generator.
        config.quiet     = true;
        config.n         = 128;
        config.m         = 32;
        config.output_graph.filename = output.string();
        EXPECT_THROW(GenerateInMemoryToDisk(config, MPI_COMM_WORLD), IOError);
        ExpectSentinel(output);
    }
}

TEST_F(IOCompatibilityTest, PreflightsEveryFormatBeforeTouchingAnyOutput) {
    const auto output = directory / "existing";
    PutSentinel(output.string() + ".hmetis");
    for (const bool external: {false, true}) {
        PGeneratorConfig config;
        config.generator              = GeneratorType::H_GNM;
        config.quiet                  = true;
        config.n                      = 128;
        config.m                      = 32;
        config.external.num_chunks    = 4;
        config.external.tmp_directory = directory.string();
        config.output_graph.filename  = output.string();
        config.output_graph.extension = true;
        config.output_graph.formats   = {FileFormat::HMETIS, FileFormat::METIS};
        if (external)
            EXPECT_THROW(GenerateExternalMemoryToDisk(config, MPI_COMM_WORLD), IOError);
        else
            EXPECT_THROW(GenerateInMemoryToDisk(config, MPI_COMM_WORLD), IOError);
        ExpectSentinel(output.string() + ".hmetis");
        EXPECT_FALSE(std::filesystem::exists(output.string() + ".metis"));
        if (rank == 0)
            EXPECT_EQ(
                std::distance(std::filesystem::directory_iterator(directory), std::filesystem::directory_iterator{}),
                1);
    }
}

TEST_F(IOCompatibilityTest, EmptyRanksUseTheHypergraphWriter) {
    const auto hypergraph = rank == size - 1 ? MakeHypergraph() : Hypergraph{};
    const GraphInfo info(hypergraph, MPI_COMM_WORLD);
    EXPECT_THROW(
        GetGraphFormatFactory(FileFormat::EDGE_LIST)->CreateHypergraphWriter({}, hypergraph, info, rank, size),
        IOError);
    EXPECT_NO_THROW(
        GetGraphFormatFactory(FileFormat::HMETIS)->CreateHypergraphWriter({}, hypergraph, info, rank, size));
}

TEST_F(IOCompatibilityTest, CompatibleHypergraphOutputStillWritesAllIncidence) {
    PGeneratorConfig config;
    config.generator             = GeneratorType::H_GNM;
    config.quiet                 = true;
    config.n                     = 128;
    config.m                     = 32;
    config.k                     = 4;
    config.size_dist_lower_bound = 3;
    config.size_dist_upper_bound = 3;
    config.output_graph.formats  = {FileFormat::HMETIS};
    config.output_graph.filename = (directory / "valid.hgr").string();
    EXPECT_NO_THROW(GenerateInMemoryToDisk(config, MPI_COMM_WORLD));
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) {
        std::ifstream input(config.output_graph.filename);
        SInt          m, n;
        input >> m >> n;
        EXPECT_EQ(m, 32);
        EXPECT_EQ(n, 128);
        SInt        pin;
        std::size_t count = 0;
        while (input >> pin)
            ++count;
        EXPECT_EQ(count, 96);
    }
}

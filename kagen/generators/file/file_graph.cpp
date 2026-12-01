#include "kagen/generators/file/file_graph.h"

#include "kagen/io.h"
#include "kagen/tools/converter.h"

namespace kagen {
PGeneratorConfig
FileGraphFactory::NormalizeParameters(PGeneratorConfig config, PEID rank, PEID size, bool output) const {
    config               = GeneratorFactory::NormalizeParameters(std::move(config), rank, size, output);
    config.is_hypergraph = ProbeInput(config.input_graph, config.is_hypergraph, rank, size);
    if (config.is_hypergraph && config.skip_postprocessing) {
        throw ConfigurationError("hypergraph file input requires finalization; do not skip postprocessing");
    }
    return config;
}

std::unique_ptr<Generator> FileGraphFactory::Create(const PGeneratorConfig& config, PEID rank, PEID size) const {
    if (config.is_hypergraph) {
        return std::make_unique<FileHypergraphGenerator>(config.input_graph, rank, size);
    }
    return std::make_unique<FileGraphGenerator>(config, rank, size);
}

std::unique_ptr<Generator> FileGraphFactory::CreateCollectively(
    const PGeneratorConfig& config, PEID rank, PEID size, MPI_Comm comm) const {
    if (config.is_hypergraph) {
        return std::make_unique<FileHypergraphGenerator>(config.input_graph, rank, size, comm);
    }
    return Create(config, rank, size);
}

FileGraphGenerator::FileGraphGenerator(const PGeneratorConfig& config, const PEID rank, const PEID size)
    : config_(config),
      rank_(rank),
      size_(size) {}

void FileGraphGenerator::GenerateEdgeList() {
    GenerateImpl(GraphRepresentation::EDGE_LIST);
}

void FileGraphGenerator::GenerateCSR() {
    GenerateImpl(GraphRepresentation::CSR);
}

void FileGraphGenerator::GenerateImpl(const GraphRepresentation representation) {
    auto reader = CreateGraphReader(config_.input_graph.format, config_.input_graph, rank_, size_);
    fragment_   = ReadGraphFragment(*reader, representation, config_.input_graph, rank_, size_);

    if (config_.input_graph.drop_vertex_weights) {
        fragment_.graph.vertex_weights.clear();
    }
    if (config_.input_graph.drop_edge_weights) {
        fragment_.graph.edge_weights.clear();
    }
}

void FileGraphGenerator::FinalizeEdgeList(MPI_Comm comm) {
    if (fragment_.graph.representation == GraphRepresentation::CSR) {
        FinalizeCSR(comm);

        if (Output()) {
            std::cout << "converting to edge list ... " << std::flush;
        }

        graph_.edges          = BuildEdgeListFromCSR(graph_.vertex_range, graph_.xadj, graph_.adjncy);
        graph_.representation = GraphRepresentation::EDGE_LIST;
        graph_.FreeCSR();
    } else {
        graph_ = FinalizeGraphFragment(std::move(fragment_), Output(), comm);
    }
}

void FileGraphGenerator::FinalizeCSR(MPI_Comm comm) {
    if (fragment_.graph.representation == GraphRepresentation::EDGE_LIST) {
        FinalizeEdgeList(comm);

        if (Output()) {
            std::cout << "converting to CSR ... " << std::flush;
        }

        std::tie(graph_.xadj, graph_.adjncy) =
            BuildCSRFromEdgeList(graph_.vertex_range, graph_.edges, graph_.edge_weights);
        graph_.representation = GraphRepresentation::CSR;
        graph_.FreeEdgelist();
    } else {
        graph_ = FinalizeGraphFragment(std::move(fragment_), Output(), comm);
    }
}

bool FileGraphGenerator::Output() const {
    return !config_.quiet && rank_ == 0;
}
FileHypergraphGenerator::FileHypergraphGenerator(
    const InputGraphConfig& config, PEID rank, PEID size, std::optional<MPI_Comm> comm)
    : config_(config), rank_(rank), size_(size), comm_(comm) {}

void FileHypergraphGenerator::GenerateCSR() {
    std::unique_ptr<HypergraphReader> reader;
    WithCollectiveIO(comm_, [&] { reader = CreateHypergraphReader(config_.format, config_, rank_, size_); });
    hypergraph_ = comm_ ? reader->Read(config_, *comm_) : reader->Read(config_, rank_, size_);
    if (config_.drop_vertex_weights) {
        hypergraph_.vertex_weights.clear();
    }
    if (config_.drop_edge_weights) {
        hypergraph_.hyperedge_weights.clear();
    }
}
} // namespace kagen

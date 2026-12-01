#include "kagen/io/graph_format.h"

#include "kagen/definitions.h"
#include "kagen/hypergraph/hypergraph_utils.h"
#include "kagen/io.h"

#include <mpi.h>

namespace kagen {
namespace {
GraphInfo LocalGraphInfo(SInt n, SInt m, bool has_vertex_weights, bool has_edge_weights, SInt pins = 0) {
    GraphInfo info;
    info.local_n = n;
    info.local_m = m;
    info.local_pins = pins;
    info.has_vertex_weights = has_vertex_weights;
    info.has_edge_weights = has_edge_weights;
    return info;
}
} // namespace

GraphInfo::GraphInfo(const Graph& graph, MPI_Comm comm)
    : GraphInfo(LocalGraphInfo(
          graph.NumberOfLocalVertices(), graph.NumberOfLocalEdges(), !graph.vertex_weights.empty(),
          !graph.edge_weights.empty()), comm) {}

GraphInfo::GraphInfo(const Hypergraph& hypergraph, MPI_Comm comm)
    : GraphInfo(LocalGraphInfo(
          hypergraph.NumberOfLocalVertices(), hypergraph.NumberOfLocalHyperedges(), !hypergraph.vertex_weights.empty(),
          !hypergraph.hyperedge_weights.empty(), hypergraph.NumberOfLocalPins()), comm) {}

GraphInfo::GraphInfo(const GraphInfo& local, MPI_Comm comm)
    : local_n(local.local_n),
      local_m(local.local_m),
      global_n(local.global_n),
      global_m(local.global_m),
      local_pins(local.local_pins),
      has_vertex_weights(local.has_vertex_weights),
      has_edge_weights(local.has_edge_weights) {
    MPI_Allreduce(&local_n, &global_n, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    MPI_Allreduce(&local_m, &global_m, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    MPI_Allreduce(&local_pins, &global_pins, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    MPI_Exscan(&local_n, &offset_n, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    MPI_Exscan(&local_m, &offset_m, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &has_vertex_weights, 1, MPI_C_BOOL, MPI_LOR, comm);
    MPI_Allreduce(MPI_IN_PLACE, &has_edge_weights, 1, MPI_C_BOOL, MPI_LOR, comm);
}
GraphWriter::GraphWriter(
    const OutputGraphConfig& config, const GraphInfo info, const PEID rank, const PEID size)
    : config_(config),
      info_(info),
      rank_(rank),
      size_(size) {}

void GraphWriter::IgnoresVertexWeights() const {
    if (rank_ == ROOT && info_.has_vertex_weights) {
        std::cerr
            << "Warning: output format does not support vertex weights, but the graph was generated with vertex weights"
            << std::endl;
    }
}

void GraphWriter::IgnoresEdgeWeights() const {
    if (rank_ == ROOT && info_.has_edge_weights) {
        std::cerr
            << "Warning: output format does not support edge weights, but the graph was generated with edge weights"
            << std::endl;
    }
}

StandardGraphWriter::StandardGraphWriter(
    const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size)
    : StandardWriter(config, info, rank, size), graph_(graph) {}

StandardHypergraphWriter::StandardHypergraphWriter(
    const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size)
    : StandardWriter(config, info, rank, size), hypergraph_(hypergraph) {}

bool StandardWriter::Write(const int pass, const std::string& filename) {
    const bool write_header_footer = [&] {
        if (config_.distributed) {
            return (rank_ == ROOT && config_.header == OutputHeader::ROOT) || config_.header == OutputHeader::ALWAYS;
        } else {
            return rank_ == ROOT;
        }
    }();

    if (pass == 0) {
        if (write_header_footer) {
            const SInt n =
                config_.distributed ? info_.local_n : info_.global_n;

            const SInt m = config_.distributed ? info_.local_m : info_.global_m;

            WriteHeader(filename, n, m);
        }
        return WriteBody(filename);
    }
    if (write_header_footer || WritesFooterOnEveryRank()) {
        WriteFooter(filename);
    }
    return false;
}

void StandardWriter::WriteFooter(const std::string&) {}
Hypergraph HypergraphReader::Read(const InputGraphConfig& config, MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    return Read(config, rank, size);
}

std::unique_ptr<GraphReader>
FileFormatFactory::CreateReader(const InputGraphConfig& config, PEID rank, PEID size) const {
    if (!CanRead(GraphType::GRAPH)) {
        throw IOError("selected file format does not support reading graphs");
    }
    auto reader = CreateReaderImpl(config, rank, size);
    if (!reader) {
        throw IOError("selected file format has no graph reader");
    }
    return reader;
}

std::unique_ptr<HypergraphReader>
FileFormatFactory::CreateHypergraphReader(const InputGraphConfig& config, PEID rank, PEID size) const {
    if (!CanRead(GraphType::HYPERGRAPH)) {
        throw IOError("selected file format does not support reading hypergraphs");
    }
    auto reader = CreateHypergraphReaderImpl(config, rank, size);
    if (!reader) {
        throw IOError("selected file format has no hypergraph reader");
    }
    return reader;
}

std::unique_ptr<GraphWriter> FileFormatFactory::CreateWriter(
    const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size) const {
    if (!CanWrite(GraphType::GRAPH)) {
        throw IOError("selected output format does not support writing graphs");
    }
    auto writer = CreateWriterImpl(config, graph, info, rank, size);
    if (!writer) {
        throw IOError("selected output format has no graph writer");
    }
    return writer;
}

std::unique_ptr<GraphWriter> FileFormatFactory::CreateWriterForInstance(
    const OutputGraphConfig& config, GeneratedInstance& instance, GraphInfo info, PEID rank, PEID size) const {
    if (const auto* hypergraph = std::get_if<Hypergraph>(&instance)) {
        return CreateHypergraphWriter(config, *hypergraph, info, rank, size);
    }
    return CreateWriter(config, std::get<Graph>(instance), info, rank, size);
}

std::unique_ptr<GraphWriter> FileFormatFactory::CreateHypergraphWriter(
    const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size) const {
    if (!CanWrite(GraphType::HYPERGRAPH)) {
        throw IOError("selected output format does not support writing hypergraphs");
    }
    auto writer = CreateHypergraphWriterImpl(config, hypergraph, info, rank, size);
    if (!writer) {
        throw IOError("selected output format has no hypergraph writer");
    }
    return writer;
}
} // namespace kagen

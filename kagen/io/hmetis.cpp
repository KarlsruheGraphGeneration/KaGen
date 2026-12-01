#include "kagen/io/hmetis.h"

#include "kagen/definitions.h"
#include "kagen/io/buffered_writer.h"
#include "kagen/io/hmetis_hypergraph.h"

#include <unordered_map>

namespace kagen {
namespace {
template <typename Callback>
void ForEachHmetisGraphRecord(const Graph& graph, const bool directed, Callback emit) {
    const auto visit = [&](SInt from, SInt to, SInt edge) {
        if (directed || from <= to) {
            emit(from, to, edge);
        }
    };
    if (graph.representation == GraphRepresentation::CSR) {
        for (SInt u = 0; u < graph.NumberOfLocalVertices(); ++u) {
            for (SInt e = graph.xadj[u]; e < graph.xadj[u + 1]; ++e) {
                visit(graph.vertex_range.first + u, graph.adjncy[e], e);
            }
        }
    } else {
        for (SInt e = 0; e < graph.edges.size(); ++e) {
            visit(graph.edges[e].first, graph.edges[e].second, e);
        }
    }
}
} // namespace

SInt CountHmetisGraphRecords(const Graph& graph, const bool directed) {
    SInt records = 0;
    ForEachHmetisGraphRecord(graph, directed, [&](SInt, SInt, SInt) { ++records; });
    return records;
}

HmetisWriter::HmetisWriter(
    const bool directed, const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank,
    const PEID size)
    : StandardGraphWriter(config, graph, info, rank, size),
      directed_(directed) {
    info_.local_m = CountHmetisGraphRecords(graph, directed);
}

void HmetisWriter::Prepare(MPI_Comm comm) {
    MPI_Allreduce(&info_.local_m, &info_.global_m, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    bool valid_weights = (!info_.has_edge_weights || graph_.edge_weights.size() == graph_.NumberOfLocalEdges())
                         && (!info_.has_vertex_weights || graph_.vertex_weights.size() == graph_.NumberOfLocalVertices());
    MPI_Allreduce(MPI_IN_PLACE, &valid_weights, 1, MPI_C_BOOL, MPI_LAND, comm);
    if (!valid_weights) {
        throw IOError("missing or inconsistent hMetis weights");
    }
}

std::unique_ptr<HypergraphReader>
HmetisFactory::CreateHypergraphReaderImpl(const InputGraphConfig& config, PEID, PEID) const {
    return std::make_unique<HmetisHypergraphReader>(config.filename);
}

void HmetisWriter::WriteHeader(const std::string& filename, const SInt n, const SInt m) {
    BufferedTextOutput<> out(tag::append, filename);
    out.WriteInt(m).WriteChar(' ').WriteInt(n);
    if (info_.has_vertex_weights || info_.has_edge_weights) {
        out.WriteChar(' ');
        if (info_.has_vertex_weights) {
            out.WriteChar('1');
        }
        if (info_.has_edge_weights) {
            out.WriteChar('1');
        } else {
            out.WriteChar('0');
        }
    }
    out.WriteChar('\n').Flush();
}

bool HmetisWriter::WriteBody(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);

    ForEachHmetisGraphRecord(graph_, directed_, [&](SInt from, SInt to, SInt edge) {
        if (info_.has_edge_weights) {
            out.WriteInt(graph_.edge_weights[edge]).WriteChar(' ');
        }
        out.WriteInt(from + 1);
        if (from != to) {
            out.WriteChar(' ').WriteInt(to + 1);
        }
        out.WriteChar('\n').Flush();
    });

    return info_.has_vertex_weights;
}

void HmetisWriter::WriteFooter(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);
    for (const SSInt& weight: graph_.vertex_weights) {
        out.WriteInt(weight).WriteChar('\n').Flush();
    }
}

std::unique_ptr<GraphWriter> HmetisFactory::CreateWriterImpl(
    const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank, const PEID size) const {
    return std::make_unique<HmetisWriter>(false, config, graph, info, rank, size);
}

std::unique_ptr<GraphWriter> HmetisFactory::CreateHypergraphWriterImpl(
    const OutputGraphConfig& config, const Hypergraph& hypergraph, const GraphInfo info, const PEID rank,
    const PEID size) const {
    return std::make_unique<HmetisHypergraphWriter>(config, hypergraph, info, rank, size);
}

std::unique_ptr<GraphWriter> DirectedHmetisFactory::CreateWriterImpl(
    const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank, const PEID size) const {
    return std::make_unique<HmetisWriter>(true, config, graph, info, rank, size);
}

HmetisEpWriter::HmetisEpWriter(
    const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank, const PEID size)
    : StandardGraphWriter(config, graph, info, rank, size) {
    if (size > 1) {
        throw IOError("HmetisEpWriter does not support distributed/chunked output");
    }
}

void HmetisEpWriter::WriteHeader(const std::string& filename, const SInt n, const SInt m) {
    IgnoresEdgeWeights();
    IgnoresVertexWeights();

    BufferedTextOutput<> out(tag::append, filename);
    out.WriteInt(n).WriteChar(' ').WriteInt(m / 2).WriteChar('\n').Flush();
}

bool HmetisEpWriter::WriteBody(const std::string& filename) {
    graph_.SortEdgelist();

    BufferedTextOutput<> out(tag::append, filename);

    // Node and edge weights are ignored
    std::unordered_map<SInt, SInt> hnodes;

    SInt next_hnode        = 0;
    auto map_edge_to_hnode = [&](const SInt u, const SInt v) {
        const SInt key    = std::min(u, v) * info_.global_n + std::max(u, v);
        const auto key_it = hnodes.find(key);
        if (key_it == hnodes.end()) {
            hnodes[key] = ++next_hnode;
            return next_hnode;
        } else {
            return key_it->second;
        }
    };

    SInt cur_edge = 0;
    for (SInt from = graph_.vertex_range.first; from < graph_.vertex_range.second; ++from) {
        bool has_more = cur_edge < graph_.edges.size() && std::get<0>(graph_.edges[cur_edge]) == from;
        while (has_more) {
            const SInt to    = std::get<1>(graph_.edges[cur_edge]);
            const SInt hnode = map_edge_to_hnode(from, to);
            out.WriteInt(hnode);

            ++cur_edge;
            has_more = cur_edge < graph_.edges.size() && std::get<0>(graph_.edges[cur_edge]) == from;
            if (has_more) {
                out.WriteChar(' ').Flush();
            }
        }
        out.WriteChar('\n').Flush();
    }

    return false;
}
std::unique_ptr<GraphWriter> HmetisEpFactory::CreateWriterImpl(
    const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank, const PEID size) const {
    return std::make_unique<HmetisEpWriter>(config, graph, info, rank, size);
}
} // namespace kagen

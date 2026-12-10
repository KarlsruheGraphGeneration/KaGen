#include "kagen/tools/graph_to_hypergraph.h"

#include "kagen/definitions.h"
#include "kagen/tools/utils.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace kagen {
namespace {
// Sorts the adjacency of each local vertex in ascending order and returns the CSR offsets of the local vertices.
// Edge lists are interpreted as CSR whose targets are `edges[e].second`.
XadjArray SortAdjacency(Graph& graph) {
    const SInt first_vertex = graph.vertex_range.first;
    const SInt n            = graph.NumberOfLocalVertices();

    if (graph.representation == GraphRepresentation::EDGE_LIST) {
        SortEdgesAndWeights(graph.edges, graph.edge_weights);

        XadjArray xadj(n + 1, 0);
        for (const auto& [u, v]: graph.edges) {
            if (u < first_vertex || u >= graph.vertex_range.second) {
                throw std::runtime_error("graph contains an edge whose tail is not a local vertex");
            }
            ++xadj[u - first_vertex + 1];
        }
        std::partial_sum(xadj.begin(), xadj.end(), xadj.begin());
        return xadj;
    }

    const bool has_edge_weights = !graph.edge_weights.empty();
    std::vector<std::pair<SInt, SSInt>> neighbors;
    for (SInt u = 0; u < n; ++u) {
        const auto begin = graph.adjncy.begin() + graph.xadj[u];
        const auto end   = graph.adjncy.begin() + graph.xadj[u + 1];
        if (std::is_sorted(begin, end)) {
            continue;
        }
        if (!has_edge_weights) {
            std::sort(begin, end);
            continue;
        }
        neighbors.clear();
        for (SInt e = graph.xadj[u]; e < graph.xadj[u + 1]; ++e) {
            neighbors.emplace_back(graph.adjncy[e], graph.edge_weights[e]);
        }
        std::sort(neighbors.begin(), neighbors.end());
        for (SInt e = graph.xadj[u], i = 0; e < graph.xadj[u + 1]; ++e, ++i) {
            graph.adjncy[e]       = neighbors[i].first;
            graph.edge_weights[e] = neighbors[i].second;
        }
    }
    return std::move(graph.xadj);
}

template <typename Target>
Hypergraph BuildEdgeModel(Graph& graph, const XadjArray& xadj, const Target& target) {
    const SInt first_vertex = graph.vertex_range.first;

    SInt num_nets = 0;
    for (SInt u = graph.vertex_range.first; u < graph.vertex_range.second; ++u) {
        for (SInt e = xadj[u - first_vertex]; e < xadj[u - first_vertex + 1]; ++e) {
            num_nets += target(e) > u;
        }
    }

    Hypergraph hypergraph;
    hypergraph.hyperedge_offsets.reserve(num_nets + 1);
    hypergraph.hyperedge_pins.reserve(2 * num_nets);
    if (!graph.edge_weights.empty()) {
        hypergraph.hyperedge_weights.reserve(num_nets);
    }

    for (SInt u = graph.vertex_range.first; u < graph.vertex_range.second; ++u) {
        for (SInt e = xadj[u - first_vertex]; e < xadj[u - first_vertex + 1]; ++e) {
            const SInt v = target(e);
            if (v > u) {
                hypergraph.hyperedge_pins.push_back(u);
                hypergraph.hyperedge_pins.push_back(v);
                hypergraph.hyperedge_offsets.push_back(hypergraph.hyperedge_pins.size());
                if (!graph.edge_weights.empty()) {
                    hypergraph.hyperedge_weights.push_back(graph.edge_weights[e]);
                }
            }
        }
    }

    hypergraph.vertex_range   = graph.vertex_range;
    hypergraph.vertex_weights = std::move(graph.vertex_weights);
    hypergraph.coordinates    = std::move(graph.coordinates);
    return hypergraph;
}

template <typename Target>
Hypergraph BuildNeighborhoodModel(
    Graph& graph, const XadjArray& xadj, const Target& target, const bool closed, const bool degree_weights) {
    const SInt first_vertex = graph.vertex_range.first;
    const SInt n            = graph.NumberOfLocalVertices();

    Hypergraph hypergraph;
    hypergraph.hyperedge_offsets.reserve(n + 1);
    hypergraph.hyperedge_pins.reserve(xadj[n] + (closed ? n : 0));
    if (degree_weights) {
        hypergraph.hyperedge_weights.reserve(n);
    }

    auto& pins = hypergraph.hyperedge_pins;
    for (SInt u = graph.vertex_range.first; u < graph.vertex_range.second; ++u) {
        const SInt net_begin = pins.size();
        bool       pinned_u  = !closed;
        for (SInt e = xadj[u - first_vertex]; e < xadj[u - first_vertex + 1]; ++e) {
            const SInt v = target(e);
            if (v == u) {
                continue;
            }
            if (!pinned_u && v > u) {
                pins.push_back(u);
                pinned_u = true;
            }
            pins.push_back(v);
        }
        if (!pinned_u) {
            pins.push_back(u);
        }

        const SInt net_size = pins.size() - net_begin;
        if (net_size == 0) {
            continue; // Open neighborhood of an isolated vertex
        }
        hypergraph.hyperedge_offsets.push_back(pins.size());
        if (degree_weights) {
            hypergraph.hyperedge_weights.push_back(static_cast<SSInt>(closed ? net_size - 1 : net_size));
        }
    }

    hypergraph.vertex_range   = graph.vertex_range;
    hypergraph.vertex_weights = std::move(graph.vertex_weights);
    hypergraph.coordinates    = std::move(graph.coordinates);
    return hypergraph;
}

//! Sends `send_buffers[pe]` to PE `pe`; returns the received elements grouped by source PE and the offset of each
//! group in the result (size + 1 entries).
std::pair<std::vector<SInt>, std::vector<SInt>>
ExchangeIDs(const std::vector<std::vector<SInt>>& send_buffers, MPI_Comm comm) {
    const PEID size = static_cast<PEID>(send_buffers.size());

    std::vector<int> send_counts(size), recv_counts(size), send_displs(size), recv_displs(size);
    for (PEID pe = 0; pe < size; ++pe) {
        send_counts[pe] = static_cast<int>(send_buffers[pe].size());
    }
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, comm);
    std::exclusive_scan(send_counts.begin(), send_counts.end(), send_displs.begin(), 0);
    std::exclusive_scan(recv_counts.begin(), recv_counts.end(), recv_displs.begin(), 0);

    std::vector<SInt> send_buf;
    send_buf.reserve(send_displs.back() + send_counts.back());
    for (const auto& buffer: send_buffers) {
        send_buf.insert(send_buf.end(), buffer.begin(), buffer.end());
    }

    std::vector<SInt> recv_buf(recv_displs.back() + recv_counts.back());
    MPI_Alltoallv(
        send_buf.data(), send_counts.data(), send_displs.data(), KAGEN_MPI_SINT, recv_buf.data(), recv_counts.data(),
        recv_displs.data(), KAGEN_MPI_SINT, comm);

    std::vector<SInt> recv_offsets(size + 1);
    std::copy(recv_displs.begin(), recv_displs.end(), recv_offsets.begin());
    recv_offsets[size] = recv_buf.size();
    return {std::move(recv_buf), std::move(recv_offsets)};
}

// Hypervertex IDs: the edges {u, v} with u < v are numbered in ascending (u, v) order. The edge is owned by the PE of
// u; thus, the upper edges (v > u) of a local vertex u get the consecutive IDs [upper_begin[u], upper_begin[u + 1]).
// The net of a vertex v also needs the IDs of its lower edges (u < v):
// - for a local u, v visits u's upper edges in ascending order, i.e., the next unused ID of u is the ID of {u, v};
// - for a remote u, the PE of u sends the ID; both PEs agree on the order (v, u) of these IDs, so no keys are sent.
template <typename Target>
Hypergraph BuildDualModel(
    Graph& graph, const XadjArray& xadj, const Target& target, const HypergraphNetWeights net_weights,
    MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const SInt first_vertex = graph.vertex_range.first;
    const SInt n            = graph.NumberOfLocalVertices();

    // Pass 1: number the upper edges
    std::vector<SInt> upper_begin(n + 1, 0);
    SInt              num_internal_upper_edges = 0; // Upper edges with both endpoints on this PE
    for (SInt u = 0; u < n; ++u) {
        for (SInt e = xadj[u]; e < xadj[u + 1]; ++e) {
            const SInt v = target(e);
            upper_begin[u + 1] += v > u + first_vertex;
            num_internal_upper_edges += v > u + first_vertex && v < graph.vertex_range.second;
        }
    }
    std::partial_sum(upper_begin.begin(), upper_begin.end(), upper_begin.begin());
    const SInt num_local_hypervertices = upper_begin[n];
    SInt       first_id                = 0;
    MPI_Exscan(&num_local_hypervertices, &first_id, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    if (rank == ROOT) {
        first_id = 0;
    }
    for (auto& id: upper_begin) {
        id += first_id;
    }

    // Pass 2: send the IDs of cut edges to the PE of their upper endpoint
    std::vector<VertexRange> ranges;
    std::vector<SInt>        recv_ids;
    std::vector<SInt>        recv_offsets;
    if (size > 1) {
        ranges = AllgatherVertexRange(graph.vertex_range, comm);

        std::vector<std::vector<std::pair<SInt, SInt>>> cut_edges(size); // (v, id)
        for (SInt u = 0; u < n; ++u) {
            SInt id = upper_begin[u];
            for (SInt e = xadj[u]; e < xadj[u + 1]; ++e) {
                const SInt v = target(e);
                if (v <= u + first_vertex) {
                    continue;
                }
                if (v >= graph.vertex_range.second) {
                    cut_edges[FindPEInRangeWithBinarySearch(v, ranges)].emplace_back(v, id);
                }
                ++id;
            }
        }

        // IDs grow with u: sorting by (v, id) orders the cut edges by (v, u) as the receiver visits them
        std::vector<std::vector<SInt>> send_buffers(size);
        for (PEID pe = 0; pe < size; ++pe) {
            std::sort(cut_edges[pe].begin(), cut_edges[pe].end());
            send_buffers[pe].reserve(cut_edges[pe].size());
            for (const auto& [v, id]: cut_edges[pe]) {
                send_buffers[pe].push_back(id);
            }
            std::vector<std::pair<SInt, SInt>>().swap(cut_edges[pe]);
        }
        std::tie(recv_ids, recv_offsets) = ExchangeIDs(send_buffers, comm);
    }

    // Pass 3: build one net per non-isolated vertex
    Hypergraph hypergraph;
    hypergraph.vertex_range = {first_id, first_id + num_local_hypervertices};
    hypergraph.hyperedge_offsets.reserve(n + 1);
    hypergraph.hyperedge_pins.reserve(xadj[n]);
    if (!graph.edge_weights.empty()) {
        hypergraph.vertex_weights.reserve(num_local_hypervertices);
    }
    const bool vertex_weights_as_net_weights =
        net_weights == HypergraphNetWeights::DEFAULT && !graph.vertex_weights.empty();
    if (vertex_weights_as_net_weights || net_weights == HypergraphNetWeights::DEGREE) {
        hypergraph.hyperedge_weights.reserve(n);
    }

    const auto        corrupted = [] {
        throw std::runtime_error("dual hypergraph model requires an undirected graph without duplicate edges");
    };
    std::vector<SInt> next_id(upper_begin.begin(), upper_begin.end() - 1);
    std::vector<SInt> recv_pos(recv_offsets.begin(), recv_offsets.end() - (size > 1 ? 1 : 0));
    auto&             pins = hypergraph.hyperedge_pins;

    for (SInt v = 0; v < n; ++v) {
        const SInt global_v  = v + first_vertex;
        const SInt net_begin = pins.size();
        SInt       id        = upper_begin[v];
        for (SInt e = xadj[v]; e < xadj[v + 1]; ++e) {
            const SInt u = target(e);
            if (u > global_v) {
                pins.push_back(id++);
                if (!graph.edge_weights.empty()) {
                    hypergraph.vertex_weights.push_back(graph.edge_weights[e]);
                }
            } else if (u >= first_vertex && u < global_v) {
                const SInt local_u = u - first_vertex;
                if (next_id[local_u] == upper_begin[local_u + 1]) {
                    corrupted();
                }
                pins.push_back(next_id[local_u]++);
                --num_internal_upper_edges;
            } else if (u < first_vertex) {
                const PEID pe = FindPEInRangeWithBinarySearch(u, ranges);
                if (recv_pos[pe] == recv_offsets[pe + 1]) {
                    corrupted();
                }
                pins.push_back(recv_ids[recv_pos[pe]++]);
            }
        }

        if (pins.size() == net_begin) {
            continue; // Isolated vertex
        }
        hypergraph.hyperedge_offsets.push_back(pins.size());
        if (net_weights == HypergraphNetWeights::DEGREE) {
            hypergraph.hyperedge_weights.push_back(static_cast<SSInt>(pins.size() - net_begin));
        } else if (vertex_weights_as_net_weights) {
            hypergraph.hyperedge_weights.push_back(graph.vertex_weights[v]);
        }
    }

    // Every internal upper edge and every received ID must have been used exactly once
    if (num_internal_upper_edges != 0) {
        corrupted();
    }
    for (PEID pe = 0; pe < static_cast<PEID>(recv_pos.size()); ++pe) {
        if (recv_pos[pe] != recv_offsets[pe + 1]) {
            corrupted();
        }
    }

    return hypergraph;
}

template <typename Target>
Hypergraph Build(
    Graph& graph, const XadjArray& xadj, const Target& target, const HypergraphModel model,
    const HypergraphNetWeights net_weights, MPI_Comm comm) {
    switch (model) {
        case HypergraphModel::EDGE:
            return BuildEdgeModel(graph, xadj, target);

        case HypergraphModel::NEIGHBORHOOD:
        case HypergraphModel::OPEN_NEIGHBORHOOD:
            return BuildNeighborhoodModel(
                graph, xadj, target, model == HypergraphModel::NEIGHBORHOOD,
                net_weights == HypergraphNetWeights::DEGREE);

        case HypergraphModel::DUAL:
            return BuildDualModel(graph, xadj, target, net_weights, comm);

        case HypergraphModel::NONE:
            break;
    }
    throw std::invalid_argument("no hypergraph model selected");
}
} // namespace

Hypergraph TransformGraphToHypergraph(
    Graph graph, const HypergraphModel model, const HypergraphNetWeights net_weights, MPI_Comm comm) {
    if (model == HypergraphModel::EDGE && net_weights == HypergraphNetWeights::DEGREE) {
        throw std::invalid_argument("degree net weights are not available for the edge hypergraph model");
    }
    if (model == HypergraphModel::EDGE && net_weights == HypergraphNetWeights::UNIT) {
        graph.edge_weights.clear();
    }

    const XadjArray xadj = SortAdjacency(graph);
    if (graph.representation == GraphRepresentation::EDGE_LIST) {
        const auto& edges = graph.edges;
        return Build(graph, xadj, [&edges](const SInt e) { return edges[e].second; }, model, net_weights, comm);
    }
    const auto& adjncy = graph.adjncy;
    return Build(graph, xadj, [&adjncy](const SInt e) { return adjncy[e]; }, model, net_weights, comm);
}
} // namespace kagen

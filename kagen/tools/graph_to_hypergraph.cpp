#include "kagen/tools/graph_to_hypergraph.h"

#include "kagen/definitions.h"
#include "kagen/tools/utils.h"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace kagen {
namespace {
//! Finalizer of the splitmix64 PRNG: a cheap 64-bit mixing function.
std::uint64_t SplitMix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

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

// Each edge {u, v} becomes the net {min(u, v), max(u, v)} on the PE of its owner (see HypergraphModelEdgeOwner());
// nets are ordered by (owner, other endpoint).
template <typename Target>
Hypergraph BuildEdgeModel(Graph& graph, const XadjArray& xadj, const Target& target, const SInt seed) {
    const SInt first_vertex = graph.vertex_range.first;
    const auto is_owner     = [&](const SInt u, const SInt v) {
        return u != v && HypergraphModelEdgeOwner(u, v, seed) == u;
    };

    SInt num_nets = 0;
    for (SInt u = graph.vertex_range.first; u < graph.vertex_range.second; ++u) {
        for (SInt e = xadj[u - first_vertex]; e < xadj[u - first_vertex + 1]; ++e) {
            num_nets += is_owner(u, target(e));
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
            if (is_owner(u, v)) {
                hypergraph.hyperedge_pins.push_back(std::min(u, v));
                hypergraph.hyperedge_pins.push_back(std::max(u, v));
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

// Hypervertex IDs: each edge {u, v} is owned by one of its endpoints, chosen by HypergraphModelEdgeOwner(); this
// balances the hypervertices and the cut-edge messages independently of the vertex numbering. Each vertex numbers the
// edges it owns consecutively, i.e., IDs are assigned in ascending (owner, neighbor) order and do not depend on the
// number of PEs. The net of a vertex v contains the IDs of all its edges:
// - edges owned by v: the consecutive IDs of v;
// - edges owned by a local u: v visits u's owned edges to local vertices in ascending order, i.e., a cursor over u's
//   adjacency yields the ID of {u, v};
// - edges owned by a remote u: the PE of u sends the ID; both PEs agree on the order (v, u) of these IDs, so no keys
//   are sent.
template <typename Target>
Hypergraph BuildDualModel(
    Graph& graph, const XadjArray& xadj, const Target& target, const HypergraphNetWeights net_weights, const SInt seed,
    MPI_Comm comm) {
    PEID rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const SInt first_vertex = graph.vertex_range.first;
    const SInt n            = graph.NumberOfLocalVertices();
    const auto is_local     = [&](const SInt v) {
        return v >= first_vertex && v < graph.vertex_range.second;
    };

    // Pass 1: decide which edges are owned by their local endpoint and number them
    std::vector<bool> owned(xadj[n], false);
    std::vector<SInt> owned_begin(n + 1, 0);
    SInt              num_internal_owned_edges = 0; // Owned edges with both endpoints on this PE
    for (SInt u = 0; u < n; ++u) {
        const SInt global_u = u + first_vertex;
        for (SInt e = xadj[u]; e < xadj[u + 1]; ++e) {
            const SInt v = target(e);
            if (v != global_u && HypergraphModelEdgeOwner(global_u, v, seed) == global_u) {
                owned[e] = true;
                ++owned_begin[u + 1];
                num_internal_owned_edges += is_local(v);
            }
        }
    }
    std::partial_sum(owned_begin.begin(), owned_begin.end(), owned_begin.begin());
    const SInt num_local_hypervertices = owned_begin[n];
    SInt       first_id                = 0;
    MPI_Exscan(&num_local_hypervertices, &first_id, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    if (rank == ROOT) {
        first_id = 0;
    }
    for (auto& id: owned_begin) {
        id += first_id;
    }

    // Pass 2: send the IDs of owned cut edges to the PE of their other endpoint
    std::vector<VertexRange> ranges;
    std::vector<SInt>        recv_ids;
    std::vector<SInt>        recv_offsets;
    if (size > 1) {
        ranges = AllgatherVertexRange(graph.vertex_range, comm);

        std::vector<std::vector<std::pair<SInt, SInt>>> cut_edges(size); // (v, id)
        for (SInt u = 0; u < n; ++u) {
            SInt id = owned_begin[u];
            for (SInt e = xadj[u]; e < xadj[u + 1]; ++e) {
                if (!owned[e]) {
                    continue;
                }
                const SInt v = target(e);
                if (!is_local(v)) {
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

    const auto corrupted = [] {
        throw std::runtime_error("dual hypergraph model requires an undirected graph without duplicate edges");
    };
    std::vector<SInt> next_id(owned_begin.begin(), owned_begin.end() - 1); // Cursor of u: next owned ID ...
    std::vector<SInt> next_edge(xadj.begin(), xadj.end() - 1);             // ... and its position in u's adjacency
    std::vector<SInt> recv_pos(recv_offsets.begin(), recv_offsets.end() - (size > 1 ? 1 : 0));
    auto&             pins = hypergraph.hyperedge_pins;

    for (SInt v = 0; v < n; ++v) {
        const SInt global_v  = v + first_vertex;
        const SInt net_begin = pins.size();
        SInt       id        = owned_begin[v];
        for (SInt e = xadj[v]; e < xadj[v + 1]; ++e) {
            const SInt u = target(e);
            if (u == global_v) {
                continue; // Self-loop
            }
            if (owned[e]) {
                pins.push_back(id++);
                if (!graph.edge_weights.empty()) {
                    hypergraph.vertex_weights.push_back(graph.edge_weights[e]);
                }
            } else if (is_local(u)) {
                // Skip u's owned edges to remote vertices: the next owned edge to a local vertex must be {u, v}
                const SInt local_u = u - first_vertex;
                SInt&      pos     = next_edge[local_u];
                while (pos < xadj[local_u + 1] && !(owned[pos] && is_local(target(pos)))) {
                    next_id[local_u] += owned[pos];
                    ++pos;
                }
                if (pos == xadj[local_u + 1] || target(pos) != global_v) {
                    corrupted();
                }
                pins.push_back(next_id[local_u]++);
                ++pos;
                --num_internal_owned_edges;
            } else {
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

    // Every internal owned edge and every received ID must have been used exactly once
    if (num_internal_owned_edges != 0) {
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
    const HypergraphNetWeights net_weights, const SInt seed, MPI_Comm comm) {
    switch (model) {
        case HypergraphModel::EDGE:
            return BuildEdgeModel(graph, xadj, target, seed);

        case HypergraphModel::NEIGHBORHOOD:
        case HypergraphModel::OPEN_NEIGHBORHOOD:
            return BuildNeighborhoodModel(
                graph, xadj, target, model == HypergraphModel::NEIGHBORHOOD,
                net_weights == HypergraphNetWeights::DEGREE);

        case HypergraphModel::DUAL:
            return BuildDualModel(graph, xadj, target, net_weights, seed, comm);

        case HypergraphModel::NONE:
            break;
    }
    throw std::invalid_argument("no hypergraph model selected");
}
} // namespace

SInt HypergraphModelEdgeOwner(const SInt u, const SInt v, const SInt seed) {
    const SInt lower = std::min(u, v);
    const SInt upper = std::max(u, v);
    return (SplitMix64(SplitMix64(seed ^ lower) ^ upper) >> 63) ? upper : lower;
}

Hypergraph TransformGraphToHypergraph(
    Graph graph, const HypergraphModel model, const HypergraphNetWeights net_weights, const SInt seed, MPI_Comm comm) {
    if (model == HypergraphModel::EDGE && net_weights == HypergraphNetWeights::DEGREE) {
        throw std::invalid_argument("degree net weights are not available for the edge hypergraph model");
    }
    if (model == HypergraphModel::EDGE && net_weights == HypergraphNetWeights::UNIT) {
        graph.edge_weights.clear();
    }

    const XadjArray xadj = SortAdjacency(graph);
    if (graph.representation == GraphRepresentation::EDGE_LIST) {
        const auto& edges = graph.edges;
        return Build(graph, xadj, [&edges](const SInt e) { return edges[e].second; }, model, net_weights, seed, comm);
    }
    const auto& adjncy = graph.adjncy;
    return Build(graph, xadj, [&adjncy](const SInt e) { return adjncy[e]; }, model, net_weights, seed, comm);
}
} // namespace kagen

#include "kagen/definitions.h"
#include "kagen/tools/utils.h"
#include "kagen/tools/validator.h"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <vector>

namespace kagen {
namespace {
bool AllValid(bool valid, MPI_Comm comm) {
    MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_C_BOOL, MPI_LAND, comm);
    return valid;
}

bool ValidOffsets(const std::vector<SInt>& offsets, const std::size_t size) {
    return offsets.empty()
               ? size == 0
               : offsets.front() == 0 && offsets.back() == size && std::is_sorted(offsets.begin(), offsets.end());
}

// Canonical edges are disjoint, non-adjacent [begin,end) intervals, regardless of
// whether the original edge used explicit pins, ranges, or a mixture of both.
using CanonicalEdge = std::vector<SInt>;

bool Canonicalize(const Hypergraph& graph, const SInt edge, const SInt n, CanonicalEdge& result) {
    std::vector<std::pair<SInt, SInt>> intervals;
    if (graph.hyperedge_offsets.size() > 1) {
        for (SInt p = graph.hyperedge_offsets[edge]; p < graph.hyperedge_offsets[edge + 1]; ++p) {
            const SInt pin = graph.hyperedge_pins[p];
            if (pin >= n)
                return false;
            intervals.emplace_back(pin, pin + 1);
        }
    }
    if (graph.hyperedge_range_offsets.size() > 1) {
        for (SInt r = graph.hyperedge_range_offsets[edge]; r < graph.hyperedge_range_offsets[edge + 1]; ++r) {
            const auto range = graph.hyperedge_ranges[r];
            if (range.begin >= range.end || range.end > n)
                return false;
            intervals.emplace_back(range.begin, range.end);
        }
    }
    std::sort(intervals.begin(), intervals.end());
    for (const auto& [begin, end]: intervals) {
        if (!result.empty() && begin < result.back())
            return false; // repeated incidence
        if (!result.empty() && begin == result.back())
            result.back() = end;
        else {
            result.push_back(begin);
            result.push_back(end);
        }
    }
    return true;
}

std::uint64_t HashEdge(const CanonicalEdge& edge) {
    std::uint64_t hash = 14695981039346656037ULL;
    for (const auto value: edge) {
        hash ^= value;
        hash *= 1099511628211ULL;
    }
    return hash;
}

bool MakeDisplacements(const std::vector<int>& counts, std::vector<int>& displacements, int& total) {
    total = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        if (counts[i] < 0 || counts[i] > std::numeric_limits<int>::max() - total)
            return false;
        displacements[i] = total;
        total += counts[i];
    }
    return true;
}
} // namespace

bool ValidateHypergraph(const Hypergraph& graph, const bool allow_multi_edges, MPI_Comm comm) {
    // Agree failures collectively before any rank leaves the next MPI phase.
    if (!AllValid(ValidateVertexRanges({}, graph.vertex_range, comm), comm))
        return false;
    const auto  vertex_ranges = AllgatherVertexRange(graph.vertex_range, comm);
    const SInt  n             = vertex_ranges.back().second;
    const auto& offsets       = graph.hyperedge_offsets;
    const auto& range_offsets = graph.hyperedge_range_offsets;
    const SInt  pin_edges     = offsets.empty() ? 0 : offsets.size() - 1;
    const SInt  range_edges   = range_offsets.empty() ? 0 : range_offsets.size() - 1;
    const SInt  m             = std::max(pin_edges, range_edges);
    bool        valid         = ValidOffsets(offsets, graph.hyperedge_pins.size())
                 && ValidOffsets(range_offsets, graph.hyperedge_ranges.size())
                 && (pin_edges == 0 || range_edges == 0 || pin_edges == range_edges)
                 && (graph.vertex_weights.empty() || graph.vertex_weights.size() == graph.NumberOfLocalVertices())
                 && (graph.hyperedge_weights.empty() || graph.hyperedge_weights.size() == m);
    if (!valid)
        std::cerr << "Invalid hypergraph offsets or weight-array lengths\n";
    if (!AllValid(valid, comm))
        return false;

    int size;
    MPI_Comm_size(comm, &size);
    std::vector<std::vector<SInt>> buckets(allow_multi_edges ? 0 : size);
    std::size_t                    send_size = 0;
    for (SInt e = 0; e < m; ++e) {
        CanonicalEdge edge;
        if (!Canonicalize(graph, e, n, edge)) {
            std::cerr << "Hyperedge " << e << " contains an invalid vertex/range or duplicate pins\n";
            valid = false;
            break;
        }
        if (!allow_multi_edges) {
            // Full records follow the hash; collisions cannot cause false duplicates.
            if (edge.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max())
                || send_size > static_cast<std::size_t>(std::numeric_limits<int>::max()) - edge.size() - 1) {
                std::cerr << "Hypergraph duplicate validation exceeds MPI count limits\n";
                valid = false;
                break;
            }
            auto& bucket = buckets[HashEdge(edge) % size];
            bucket.push_back(edge.size());
            bucket.insert(bucket.end(), edge.begin(), edge.end());
            send_size += edge.size() + 1;
        }
    }
    if (!AllValid(valid, comm))
        return false;
    if (allow_multi_edges)
        return true;

    std::vector<int>  send_counts(size), recv_counts(size), send_displs(size), recv_displs(size);
    std::vector<SInt> send;
    send.reserve(send_size);
    for (int pe = 0; pe < size; ++pe) {
        send_counts[pe] = static_cast<int>(buckets[pe].size());
        send.insert(send.end(), buckets[pe].begin(), buckets[pe].end());
    }
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, comm);
    int total_send = 0, total_recv = 0;
    valid = MakeDisplacements(send_counts, send_displs, total_send)
            && MakeDisplacements(recv_counts, recv_displs, total_recv);
    if (!valid)
        std::cerr << "Hypergraph duplicate validation exceeds MPI count limits\n";
    if (!AllValid(valid, comm))
        return false;
    std::vector<SInt> recv(total_recv);
    MPI_Alltoallv(
        send.data(), send_counts.data(), send_displs.data(), KAGEN_MPI_SINT, recv.data(), recv_counts.data(),
        recv_displs.data(), KAGEN_MPI_SINT, comm);

    std::set<CanonicalEdge> seen;
    for (std::size_t i = 0; i < recv.size();) {
        const auto    length = recv[i++];
        CanonicalEdge edge(recv.begin() + i, recv.begin() + i + length);
        i += length;
        if (!seen.insert(std::move(edge)).second) {
            std::cerr << "Hypergraph contains duplicate hyperedges\n";
            valid = false;
            break;
        }
    }
    return AllValid(valid, comm);
}
} // namespace kagen

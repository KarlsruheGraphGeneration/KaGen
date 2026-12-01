#include "kagen/tools/statistics.h"

#include "kagen/definitions.h"
#include "kagen/kagen.h"
#include "kagen/tools/utils.h"

#include <mpi.h>

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace kagen {
// First invalid node on the last PE is the number of nodes in the graph
SInt FindNumberOfGlobalNodes(const VertexRange vertex_range, MPI_Comm comm) {
    PEID size;
    MPI_Comm_size(comm, &size);

    SInt first_invalid_node = vertex_range.second;
    MPI_Bcast(&first_invalid_node, 1, MPI_UNSIGNED_LONG_LONG, size - 1, comm);

    return first_invalid_node;
}

// Length of all edge lists is the number of edges in the graph
SInt FindNumberOfGlobalEdges(const Edgelist& edges, MPI_Comm comm) {
    SInt local_num_edges = edges.size();
    SInt global_num_edges;
    MPI_Allreduce(&local_num_edges, &global_num_edges, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
    return global_num_edges;
}

namespace {
std::vector<SInt> GatherValue(const SInt value, MPI_Comm comm) {
    PEID size;
    MPI_Comm_size(comm, &size);
    std::vector<SInt> values(size);
    MPI_Allgather(&value, 1, MPI_UNSIGNED_LONG_LONG, values.data(), 1, MPI_UNSIGNED_LONG_LONG, comm);
    return values;
}
} // namespace

std::vector<SInt> GatherNumberOfEdges(const Edgelist& edges, MPI_Comm comm) {
    return GatherValue(edges.size(), comm);
}

SInt ReduceSum(const SInt value, MPI_Comm comm) {
    SInt sum = 0;
    MPI_Reduce(&value, &sum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, ROOT, comm);
    return sum;
}

SInt ReduceMin(const SInt value, MPI_Comm comm) {
    SInt min = 0;
    MPI_Reduce(&value, &min, 1, MPI_UNSIGNED_LONG_LONG, MPI_MIN, ROOT, comm);
    return min;
}

LPFloat ReduceMean(const SInt value, MPI_Comm comm) {
    SInt sum = 0;
    MPI_Reduce(&value, &sum, 1, KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);

    PEID size;
    MPI_Comm_size(comm, &size);

    return 1.0 * sum / size;
}

SInt ReduceMax(const SInt value, MPI_Comm comm) {
    SInt max = 0;
    MPI_Reduce(&value, &max, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, ROOT, comm);
    return max;
}

LPFloat ReduceSD(const SInt value, MPI_Comm comm) {
    const auto values = GatherValue(value, comm);
    const auto mean   = ReduceMean(value, comm);

    LPFloat sd_sum = 0.0;
    for (const auto& e: values) {
        sd_sum += (1.0 * e - mean) * (1.0 * e - mean);
    }

    if (sd_sum != 0) { // root
        return std::sqrt(1.0 / (1.0 * values.size()) * sd_sum);
    }
    return 0.0; // non-root
}

namespace {
// Reduces already-computed local min/sum/max degrees into global DegreeStatistics.
DegreeStatistics ReduceLocalDegreeStatistics(
    const SInt local_min, const SInt local_sum, const SInt local_max, const SInt global_num_nodes, MPI_Comm comm) {
    return {ReduceMin(local_min, comm), 1.0 * ReduceSum(local_sum, comm) / global_num_nodes, ReduceMax(local_max, comm)};
}
} // namespace

DegreeStatistics ReduceDegreeStatistics(const Edgelist& edges, const SInt global_num_nodes, MPI_Comm comm) {
    assert(std::is_sorted(edges.begin(), edges.end()));

    SInt min = std::numeric_limits<SInt>::max();
    SInt sum = 0;
    SInt max = std::numeric_limits<SInt>::lowest();

    SInt cur_from   = edges.empty() ? 0 : std::get<0>(edges.front());
    SInt cur_degree = 0;

    auto update = [&](const SInt deg) {
        min = std::min(min, deg);
        max = std::max(max, deg);
        sum += deg;
    };

    for (const auto& [from, to]: edges) {
        if (from == cur_from) {
            ++cur_degree;
        } else {
            update(cur_degree);
            cur_degree = 1;
            if (cur_from + 1 != from) {
                min = 0; // Skipped dgeree 0 vertex
            }
            cur_from = from;
        }
    }
    update(cur_degree);

    return ReduceLocalDegreeStatistics(min, sum, max, global_num_nodes, comm);
}

DegreeStatistics ReduceDegreeStatistics(const XadjArray& xadj, const SInt global_num_nodes, MPI_Comm comm) {
    SInt min = std::numeric_limits<SInt>::max();
    SInt sum = 0;
    SInt max = std::numeric_limits<SInt>::lowest();

    for (std::size_t i = 0; i + 1 < xadj.size(); ++i) {
        const SInt deg = xadj[i + 1] - xadj[i];
        min            = std::min(min, deg);
        max            = std::max(max, deg);
        sum += deg;
    }

    return ReduceLocalDegreeStatistics(min, sum, max, global_num_nodes, comm);
}

std::vector<SInt> ComputeDegreeBins(const Edgelist& edges, const VertexRange vertex_range, MPI_Comm comm) {
    assert(std::is_sorted(edges.begin(), edges.end()));

    std::vector<SInt> bins(std::numeric_limits<SInt>::digits);
    SInt              cur_from   = edges.empty() ? 0 : std::get<0>(edges.front());
    SInt              cur_degree = 0;

    auto yield = [&](const SInt deg) {
        const SInt bin = (deg == 0) ? 0 : (std::log2(deg) + 1);
        ++bins[bin];
    };

    for (const auto& [from, to]: edges) {
        if (from == cur_from) {
            ++cur_degree;
        } else {
            yield(cur_degree);
            cur_degree = 1;
            while (++cur_from < from) {
                ++bins[0];
            }
        }
    }
    if (!edges.empty()) {
        yield(cur_degree);
        while (++cur_from < vertex_range.second) {
            ++bins[0];
        }
    }

    std::vector<SInt> global_bins(bins.size());
    MPI_Reduce(bins.data(), global_bins.data(), bins.size(), KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);

    return global_bins;
}

std::vector<SInt> ComputeDegreeBins(const XadjArray& xadj, MPI_Comm comm) {
    std::vector<SInt> bins(std::numeric_limits<SInt>::digits);

    for (std::size_t i = 0; i + 1 < xadj.size(); ++i) {
        const SInt deg = xadj[i + 1] - xadj[i];
        const SInt bin = (deg == 0) ? 0 : (std::log2(deg) + 1);
        ++bins[bin];
    }

    std::vector<SInt> global_bins(bins.size());
    MPI_Reduce(bins.data(), global_bins.data(), bins.size(), KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);

    return global_bins;
}

namespace {
// Shared tail for ComputeEdgeLocality: given how many of the local edge endpoints are cut edges (point outside
// vertex_range) and the local edge count, reduces both and turns them into a locality fraction.
double ReduceEdgeLocality(const SInt num_local_cut_edges, const SInt num_local_edges, MPI_Comm comm) {
    const SInt num_global_cut_edges = ReduceSum(num_local_cut_edges, comm);
    const SInt num_global_edges     = ReduceSum(num_local_edges, comm);
    return 1.0 - DivideOrDefault(static_cast<double>(num_global_cut_edges), static_cast<double>(num_global_edges), 0.0);
}

// Shared tail for ComputeNumberOfGhostNodes: reduces the count of distinct out-of-range endpoints found locally.
SInt ReduceNumberOfGhostNodes(const std::unordered_set<SInt>& ghost_nodes, MPI_Comm comm) {
    return ReduceSum(static_cast<SInt>(ghost_nodes.size()), comm);
}
} // namespace

double ComputeEdgeLocality(const Edgelist& edges, const VertexRange vertex_range, MPI_Comm comm) {
    const SInt num_local_cut_edges = std::count_if(edges.begin(), edges.end(), [&vertex_range](const auto& edge) {
        return std::get<1>(edge) < vertex_range.first || std::get<1>(edge) >= vertex_range.second;
    });
    return ReduceEdgeLocality(num_local_cut_edges, edges.size(), comm);
}

double ComputeEdgeLocality(const AdjncyArray& adjncy, const VertexRange vertex_range, MPI_Comm comm) {
    const SInt num_local_cut_edges = std::count_if(adjncy.begin(), adjncy.end(), [&vertex_range](const SInt to) {
        return to < vertex_range.first || to >= vertex_range.second;
    });
    return ReduceEdgeLocality(num_local_cut_edges, adjncy.size(), comm);
}

SInt ComputeNumberOfGhostNodes(const Edgelist& edges, const VertexRange vertex_range, MPI_Comm comm) {
    std::unordered_set<SInt> ghost_nodes;

    for (const auto& [from, to]: edges) {
        if (to < vertex_range.first || to >= vertex_range.second) {
            ghost_nodes.insert(to);
        }
    }

    return ReduceNumberOfGhostNodes(ghost_nodes, comm);
}

SInt ComputeNumberOfGhostNodes(const AdjncyArray& adjncy, const VertexRange vertex_range, MPI_Comm comm) {
    std::unordered_set<SInt> ghost_nodes;

    for (const SInt to: adjncy) {
        if (to < vertex_range.first || to >= vertex_range.second) {
            ghost_nodes.insert(to);
        }
    }

    return ReduceNumberOfGhostNodes(ghost_nodes, comm);
}

namespace {
struct DistributedElements {
    SInt   global;
    SInt   min;
    double mean;
    SInt   max;
    double sd;
};

void PrintBasicStatistics(const DistributedElements& vertices, const DistributedElements& edges) {
    const int global_space = std::max<int>(std::log10(vertices.global), std::log10(edges.global)) + 1;
    const int local_space  = std::max<int>(std::log10(vertices.max), std::log10(edges.max)) + 1;

    const double vertex_imbalance = 1.0 * vertices.max / vertices.mean;
    const double edge_imbalance   = 1.0 * edges.max / edges.mean;

    std::cout << "Number of vertices: " << std::setw(global_space) << vertices.global << " ["
              << "Min=" << std::setw(local_space) << vertices.min << " | "
              << "Mean=" << std::setw(local_space + 2) << std::fixed << std::setprecision(1) << vertices.mean << " | "
              << "Max=" << std::setw(local_space) << vertices.max << " | "
              << "SD=" << std::setw(local_space + 3) << std::fixed << std::setprecision(2) << vertices.sd << "]\n";
    std::cout << "  Vertex imbalance: " << std::fixed << std::setprecision(3) << vertex_imbalance << std::endl;
    std::cout << "Number of edges:    " << std::setw(global_space) << edges.global << " ["
              << "Min=" << std::setw(local_space) << edges.min << " | "
              << "Mean=" << std::setw(local_space + 2) << std::fixed << std::setprecision(1) << edges.mean << " | "
              << "Max=" << std::setw(local_space) << edges.max << " | "
              << "SD=" << std::setw(local_space + 3) << std::fixed << std::setprecision(2) << edges.sd << "]\n";
    std::cout << "  Edge imbalance:   " << std::fixed << std::setprecision(3) << edge_imbalance << std::endl;
}

void PrintBasicStatistics(const SInt local_num_vertices, const SInt local_num_edges, const bool root, MPI_Comm comm) {
    const auto global_num_vertices = ReduceSum(local_num_vertices, comm);
    const auto local_min_vertices  = ReduceMin(local_num_vertices, comm);
    const auto local_mean_vertices = ReduceMean(local_num_vertices, comm);
    const auto local_max_vertices  = ReduceMax(local_num_vertices, comm);
    const auto local_sd_vertices   = ReduceSD(local_num_vertices, comm);

    const auto global_num_edges = ReduceSum(local_num_edges, comm);
    const auto local_min_edges  = ReduceMin(local_num_edges, comm);
    const auto local_mean_edges = ReduceMean(local_num_edges, comm);
    const auto local_max_edges  = ReduceMax(local_num_edges, comm);
    const auto local_sd_edges   = ReduceSD(local_num_edges, comm);

    // Print statistics on root
    if (root) {
        PrintBasicStatistics(
            {
                global_num_vertices,
                local_min_vertices,
                local_mean_vertices,
                local_max_vertices,
                local_sd_vertices,
            },
            {
                global_num_edges,
                local_min_edges,
                local_mean_edges,
                local_max_edges,
                local_sd_edges,
            });
    }
}
} // namespace

void PrintBasicStatistics(
    const XadjArray& xadj, const AdjncyArray& adjncy, VertexRange, const bool root, MPI_Comm comm) {
    PrintBasicStatistics(xadj.size() - 1, adjncy.size(), root, comm);
}

namespace {
//! Bin 0 holds the value 0; bin i > 0 holds values in [2^(i-1), 2^i).
SInt LogBin(const SInt value) {
    return static_cast<SInt>(std::bit_width(value));
}

std::vector<SInt> ReduceBins(const std::vector<SInt>& bins, MPI_Comm comm) {
    std::vector<SInt> global_bins(bins.size());
    MPI_Reduce(bins.data(), global_bins.data(), bins.size(), KAGEN_MPI_SINT, MPI_SUM, ROOT, comm);
    return global_bins;
}

//! Number of pins of local hyperedge `e`, counting explicit pins and compressed pin ranges.
SInt LocalHyperedgeSize(const Hypergraph& graph, const SInt e) {
    SInt size = 0;
    if (graph.hyperedge_offsets.size() > e + 1) {
        size += graph.hyperedge_offsets[e + 1] - graph.hyperedge_offsets[e];
    }
    if (graph.hyperedge_range_offsets.size() > e + 1) {
        for (SInt r = graph.hyperedge_range_offsets[e]; r < graph.hyperedge_range_offsets[e + 1]; ++r) {
            size += graph.hyperedge_ranges[r].end - graph.hyperedge_ranges[r].begin;
        }
    }
    return size;
}
} // namespace

std::vector<SInt> ComputeHyperedgeSizeBins(const Hypergraph& graph, MPI_Comm comm) {
    std::vector<SInt> bins(std::numeric_limits<SInt>::digits + 1);
    for (SInt e = 0; e < graph.NumberOfLocalHyperedges(); ++e) {
        ++bins[LogBin(LocalHyperedgeSize(graph, e))];
    }
    return ReduceBins(bins, comm);
}

std::vector<SInt> ComputeHypergraphNodeDegreeBins(const Hypergraph& graph, MPI_Comm comm) {
    // A vertex's degree counts pins on every rank. Each pin or pin range [b, e) becomes the difference events +1 at
    // b and -1 at e, sent to the owners of b and e; the owners turn them into degrees by a prefix sum that starts
    // with the net events of all lower ranks. This never expands pin ranges.
    PEID rank;
    MPI_Comm_rank(comm, &rank);
    const auto        ranges = AllgatherVertexRange(graph.vertex_range, comm);
    std::vector<SInt> firsts;
    SInt              n = 0;
    for (const auto& [first, end]: ranges) {
        firsts.push_back(first);
        n = std::max(n, end);
    }
    auto owner = [&](const SInt vertex) {
        return static_cast<PEID>(std::upper_bound(firsts.begin(), firsts.end(), vertex) - firsts.begin() - 1);
    };

    std::unordered_map<PEID, std::vector<SInt>> increments, decrements;
    auto add = [&](const SInt begin, const SInt end) {
        if (begin < n) {
            increments[owner(begin)].push_back(begin);
        }
        if (end < n) {
            decrements[owner(end)].push_back(end);
        }
    };
    for (const SInt pin: graph.hyperedge_pins) {
        add(pin, pin + 1);
    }
    for (const auto& range: graph.hyperedge_ranges) {
        add(range.begin, range.end);
    }
    const auto received_increments = ExchangeMessageBuffers(std::move(increments), KAGEN_MPI_SINT, comm);
    const auto received_decrements = ExchangeMessageBuffers(std::move(decrements), KAGEN_MPI_SINT, comm);

    // Degrees are non-negative, so unsigned wrap-around in the differences cancels out.
    std::vector<SInt> differences(graph.NumberOfLocalVertices(), 0);
    for (const SInt vertex: received_increments) {
        ++differences[vertex - graph.vertex_range.first];
    }
    for (const SInt vertex: received_decrements) {
        --differences[vertex - graph.vertex_range.first];
    }
    const SInt local_net = received_increments.size() - received_decrements.size();
    SInt       degree    = 0;
    MPI_Exscan(&local_net, &degree, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    if (rank == ROOT) {
        degree = 0;
    }

    std::vector<SInt> bins(std::numeric_limits<SInt>::digits + 1);
    for (const SInt difference: differences) {
        degree += difference;
        ++bins[LogBin(degree)];
    }
    return ReduceBins(bins, comm);
}

void PrintBasicStatistics(const Edgelist& edges, const VertexRange vertex_range, const bool root, MPI_Comm comm) {
    PrintBasicStatistics(vertex_range.second - vertex_range.first, edges.size(), root, comm);
}

namespace {
struct AdvancedStatistics {
    double             density;
    DegreeStatistics   degree;
    std::vector<SInt>  degree_bins;
    double             edge_locality;
    SInt               global_num_nodes;
    SInt               global_num_ghost_nodes;
};

void PrintAdvancedStatistics(const AdvancedStatistics& stats) {
    std::cout << "Density: " << std::fixed << std::setprecision(4) << stats.density << "\n";
    std::cout << "Degrees: [Min=" << stats.degree.min << " | Mean=" << std::fixed << std::setprecision(1)
               << stats.degree.mean << " | Max=" << stats.degree.max << "]\n";

    // Find last non-empty degree bin
    SInt last_nonempty_degree_bin = 0;
    for (SInt i = 0; i < stats.degree_bins.size(); ++i) {
        if (stats.degree_bins[i] > 0) {
            last_nonempty_degree_bin = i;
        }
    }

    // Print degree bins
    const SInt digits10 = std::log10(SInt{1} << last_nonempty_degree_bin) + 1;

    std::cout << "Degree bins:\n";
    for (SInt i = 0; i <= last_nonempty_degree_bin; ++i) {
        const SInt from = (i == 0) ? 0 : SInt{1} << (i - 1);
        const SInt to   = 2 * from;
        std::cout << "  Degree in [" << std::setw(digits10) << from << ", " << std::setw(digits10) << to
                  << "): " << stats.degree_bins[i] << "\n";
    }

    // Print locality statistics
    const double ghost_node_fraction =
        1.0 * stats.global_num_ghost_nodes / (stats.global_num_nodes + stats.global_num_ghost_nodes);
    std::cout << "Edge locality: " << std::fixed << std::setprecision(4) << stats.edge_locality << std::endl;
    std::cout << "Fraction of ghost nodes: " << std::fixed << std::setprecision(4) << ghost_node_fraction
              << std::endl;
    std::cout << "  There are " << stats.global_num_nodes << " real vertices and " << stats.global_num_ghost_nodes
              << " ghost vertices" << std::endl;
}
} // namespace

void PrintAdvancedStatistics(
    const XadjArray& xadj, const AdjncyArray& adjncy, const VertexRange vertex_range, const bool root, MPI_Comm comm) {
    const auto local_num_nodes  = xadj.size() - 1;
    const auto global_num_nodes = ReduceSum(local_num_nodes, comm);
    const auto global_num_edges = ReduceSum(adjncy.size(), comm);

    const double density  = 1.0 * global_num_edges / global_num_nodes / (global_num_nodes - 1);
    const auto   degree   = ReduceDegreeStatistics(xadj, global_num_nodes, comm);
    const auto   degree_bins = ComputeDegreeBins(xadj, comm);

    const double edge_locality          = ComputeEdgeLocality(adjncy, vertex_range, comm);
    const SInt   global_num_ghost_nodes = ComputeNumberOfGhostNodes(adjncy, vertex_range, comm);

    if (root) {
        PrintAdvancedStatistics(
            AdvancedStatistics{density, degree, degree_bins, edge_locality, global_num_nodes, global_num_ghost_nodes});
    }
}

void PrintAdvancedStatistics(Edgelist& edges, const VertexRange vertex_range, const bool root, MPI_Comm comm) {
    // Sort edges for degree computation
    if (!std::is_sorted(edges.begin(), edges.end())) {
        std::sort(edges.begin(), edges.end());
    }

    // Compute degree statistics
    const auto local_num_nodes  = vertex_range.second - vertex_range.first;
    const auto global_num_nodes = ReduceSum(local_num_nodes, comm);
    const auto global_num_edges = ReduceSum(edges.size(), comm);

    const double density     = 1.0 * global_num_edges / global_num_nodes / (global_num_nodes - 1);
    const auto   degree      = ReduceDegreeStatistics(edges, global_num_nodes, comm);
    const auto   degree_bins = ComputeDegreeBins(edges, vertex_range, comm);

    // Compute locality statistics
    const double edge_locality          = ComputeEdgeLocality(edges, vertex_range, comm);
    const SInt   global_num_ghost_nodes = ComputeNumberOfGhostNodes(edges, vertex_range, comm);

    if (root) {
        PrintAdvancedStatistics(
            AdvancedStatistics{density, degree, degree_bins, edge_locality, global_num_nodes, global_num_ghost_nodes});
    }
}

void PrintBasicHypergraphStatistics(const Hypergraph& graph, bool root, MPI_Comm comm) {
    const SInt local_num_vertices   = graph.vertex_range.second - graph.vertex_range.first;
    const SInt local_num_hyperedges = graph.NumberOfLocalHyperedges();
    const SInt local_num_pins       = graph.NumberOfLocalPins();

    // Reuse existing distributed statistics output.
    // This prints "Number of edges", but here this means hyperedges.
    PrintBasicStatistics(local_num_vertices, local_num_hyperedges, root, comm);

    const SInt global_num_hyperedges = ReduceSum(local_num_hyperedges, comm);
    const SInt global_num_pins       = ReduceSum(local_num_pins, comm);

    const SInt min_pins  = ReduceMin(local_num_pins, comm);
    const auto mean_pins = ReduceMean(local_num_pins, comm);
    const SInt max_pins  = ReduceMax(local_num_pins, comm);
    const auto sd_pins   = ReduceSD(local_num_pins, comm);

    if (root) {
        std::cout << "Number of pins:     " << global_num_pins << " [Min=" << min_pins << " | Mean=" << std::fixed
                  << std::setprecision(1) << mean_pins << " | Max=" << max_pins << " | SD=" << std::fixed
                  << std::setprecision(2) << sd_pins << "]\n";

        std::cout << "Average hyperedge size: "
                  << DivideOrDefault(
                         static_cast<double>(global_num_pins), static_cast<double>(global_num_hyperedges), 0.0)
                  << "\n";
    }
}
namespace {
void PrintBins(const std::string& name, const std::vector<SInt>& bins) {
    SInt last_nonempty_bin = 0;
    for (SInt i = 0; i < bins.size(); ++i) {
        if (bins[i] > 0) {
            last_nonempty_bin = i;
        }
    }

    // Bin i > 0 covers [2^(i-1), 2^i); the upper bound of the last bin does not fit into SInt.
    auto bound = [](const SInt i) {
        return i >= std::numeric_limits<SInt>::digits ? std::string("2^64") : std::to_string(SInt{1} << i);
    };
    const auto width = static_cast<int>(bound(last_nonempty_bin).size());

    std::cout << name << ":\n";
    for (SInt i = 0; i <= last_nonempty_bin; ++i) {
        const std::string from = i == 0 ? "0" : bound(i - 1);
        const std::string to   = i == 0 ? "0" : bound(i);
        std::cout << "  [" << std::setw(width) << from << ", " << std::setw(width) << to << "): " << bins[i] << "\n";
    }
}
} // namespace

void PrintAdvancedHypergraphStatistics(const Hypergraph& graph, const bool root, MPI_Comm comm) {
    // Basic statistics are printed separately by the caller.
    SInt local_min_size = std::numeric_limits<SInt>::max();
    SInt local_max_size = 0;
    SInt local_size_sum = 0;

    for (SInt e = 0; e < graph.NumberOfLocalHyperedges(); ++e) {
        const SInt size = LocalHyperedgeSize(graph, e);

        local_min_size = std::min(local_min_size, size);
        local_max_size = std::max(local_max_size, size);
        local_size_sum += size;
    }

    const SInt global_min_size     = ReduceMin(local_min_size, comm);
    const SInt global_max_size     = ReduceMax(local_max_size, comm);
    const SInt global_size_sum     = ReduceSum(local_size_sum, comm);
    const SInt global_m            = ReduceSum(graph.NumberOfLocalHyperedges(), comm);
    const auto node_degree_bins    = ComputeHypergraphNodeDegreeBins(graph, comm);
    const auto hyperedge_size_bins = ComputeHyperedgeSizeBins(graph, comm);

    if (root) {
        std::cout << "Hyperedge size:    [Min=" << (global_m == 0 ? 0 : global_min_size) << " | Mean=" << std::fixed
                  << std::setprecision(1)
                  << DivideOrDefault(static_cast<double>(global_size_sum), static_cast<double>(global_m), 0.0)
                  << " | Max=" << global_max_size << "]\n";

        PrintBins("Node degree bins", node_degree_bins);
        PrintBins("Hyperedge size bins", hyperedge_size_bins);
    }
}

} // namespace kagen

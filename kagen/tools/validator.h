#pragma once

#include "kagen/kagen.h"

#include <mpi.h>

namespace kagen {
bool ValidateVertexRanges(const Edgelist& edge_list, VertexRange vertex_range, MPI_Comm comm);

bool ValidateGraph(
    Graph& graph, bool allow_self_loops, bool allow_directed_graphs, bool allow_multi_edges, MPI_Comm comm);

bool ValidateGraphInplace(
    Graph& graph, bool allow_self_loops, bool allow_directed_graphs, bool allow_multi_edges, MPI_Comm comm);

// Collective, non-mutating validation, including exact distributed duplicate checks.
// Compressed pin ranges are never expanded.
bool ValidateHypergraph(const Hypergraph& graph, bool allow_multi_edges, MPI_Comm comm);
} // namespace kagen

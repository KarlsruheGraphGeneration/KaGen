#pragma once

#include "kagen/kagen.h"

#include <mpi.h>

namespace kagen {
/*!
 * Transforms a finalized, undirected graph into the given hypergraph model.
 *
 * The graph may be given as edge list or CSR; its local edges must start at local vertices and, for the dual model,
 * every edge must be stored in both directions. Self-loops are ignored. The graph is consumed: its adjacency is
 * sorted in place and its weights and coordinates are moved into the hypergraph where the model keeps them.
 *
 * - EDGE:              hypervertices and vertex weights of the graph; one net {u, v} per edge.
 * - NEIGHBORHOOD:      hypervertices and vertex weights of the graph; one net {v} + N(v) per vertex v.
 * - OPEN_NEIGHBORHOOD: as NEIGHBORHOOD, but net N(v), and only for non-isolated vertices.
 * - DUAL:              one hypervertex per edge {u, v} (weighted by the edge weight), numbered by (min, max) in
 *                      ascending order; one net per non-isolated vertex v, containing its incident edges.
 *
 * Only the dual model communicates: one ID per edge whose endpoints are on different PEs.
 */
Hypergraph TransformGraphToHypergraph(
    Graph graph, HypergraphModel model, HypergraphNetWeights net_weights, MPI_Comm comm);
} // namespace kagen

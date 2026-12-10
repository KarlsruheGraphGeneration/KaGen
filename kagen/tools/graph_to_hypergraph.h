#pragma once

#include "kagen/kagen.h"

#include <mpi.h>

namespace kagen {
/*!
 * Transforms a finalized, undirected graph into the given hypergraph model.
 *
 * The graph may be given as edge list or CSR; its local edges must start at local vertices and, for the edge and
 * dual models, every edge must be stored in both directions. Self-loops are ignored. The graph is consumed: its
 * adjacency is sorted in place and its weights and coordinates are moved into the hypergraph where the model keeps
 * them.
 *
 * - EDGE:              hypervertices and vertex weights of the graph; one net {u, v} per edge, stored on the PE of
 *                      the edge's owner HypergraphModelEdgeOwner(u, v, seed) and ordered by (owner, other endpoint).
 * - NEIGHBORHOOD:      hypervertices and vertex weights of the graph; one net {v} + N(v) per vertex v.
 * - OPEN_NEIGHBORHOOD: as NEIGHBORHOOD, but net N(v), and only for non-isolated vertices.
 * - DUAL:              one hypervertex per edge {u, v} (weighted by the edge weight); one net per non-isolated vertex
 *                      v, containing its incident edges. Each edge is owned by the endpoint
 *                      HypergraphModelEdgeOwner(u, v, seed); hypervertices are numbered in ascending (owner, other
 *                      endpoint) order, independently of the number of PEs.
 *
 * Only the dual model communicates: one ID per edge whose endpoints are on different PEs, sent by the PE of its owner.
 */
Hypergraph TransformGraphToHypergraph(
    Graph graph, HypergraphModel model, HypergraphNetWeights net_weights, SInt seed, MPI_Comm comm);

/*!
 * Returns the endpoint of the edge {u, v} that owns its net (edge model) or hypervertex (dual model): a hash of
 * (min(u, v), max(u, v)) and the seed picks either endpoint with probability 1/2, so each vertex owns about half of its
 * edges. This balances the nets or hypervertices independently of the vertex numbering.
 */
SInt HypergraphModelEdgeOwner(SInt u, SInt v, SInt seed);
} // namespace kagen

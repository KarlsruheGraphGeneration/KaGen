#pragma once

#include "kagen/context.h"
#include "kagen/kagen.h"

#include <mpi.h>

namespace kagen {
//! Generates the configured instance and writes it to disk; whether it is a graph or a hypergraph is decided at
//! runtime by the generator (e.g., after probing an input file).
void GenerateInMemoryToDisk(PGeneratorConfig config, MPI_Comm comm);

//! Generates an instance of the requested kind (`Graph` or `Hypergraph`).
//! Throws a ConfigurationError if the configured generator produces the other kind.
template <typename Instance>
Instance GenerateInMemory(const PGeneratorConfig& config, GraphRepresentation representation, MPI_Comm comm);

extern template Graph GenerateInMemory<Graph>(const PGeneratorConfig&, GraphRepresentation, MPI_Comm);
extern template Hypergraph GenerateInMemory<Hypergraph>(const PGeneratorConfig&, GraphRepresentation, MPI_Comm);
} // namespace kagen

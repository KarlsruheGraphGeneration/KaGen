#pragma once

#include <optional>

#include "kagen/context.h"
#include "kagen/kagen.h"

#include <mpi.h>

namespace kagen {
void  GenerateInMemoryToDisk(PGeneratorConfig config, MPI_Comm comm);
enum class InstanceKind { GRAPH, HYPERGRAPH };

GeneratedInstance GenerateInMemory(
    const PGeneratorConfig& config, GraphRepresentation representation, MPI_Comm comm,
    std::optional<InstanceKind> expected_kind = std::nullopt);
} // namespace kagen

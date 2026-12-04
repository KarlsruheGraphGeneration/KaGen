#pragma once

#include "kagen/context.h"
#include "kagen/generators/generator.h"
#include "kagen/kagen.h"

namespace kagen {
class PathDirectedFactory : public GeneratorFactory {
public:
    PGeneratorConfig NormalizeParameters(PGeneratorConfig config, PEID rank, PEID size, bool output) const final;

    std::unique_ptr<Generator> Create(const PGeneratorConfig& config, PEID rank, PEID size) const final;
};

//! Edge probability of the directed path; p == 0 (not set) keeps every edge.
LPFloat PathEdgeProbability(const PGeneratorConfig& config);

class PathDirected : public virtual Generator, private EdgeListOnlyGenerator {
public:
    PathDirected(const PGeneratorConfig& config, const PEID rank, const PEID size);

    void PermuteVertices(const PGeneratorConfig& /*config*/, MPI_Comm /*comm*/)
        override { /* do nothing as paths can be permutet without communication during construction */ }

protected:
    void GenerateEdgeList() final;

private:
    const PGeneratorConfig& config_;

    PEID rank_;
    PEID size_;
};
} // namespace kagen

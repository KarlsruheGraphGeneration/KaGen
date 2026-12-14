#pragma once

#include "kagen/context.h"
#include "kagen/edgeweight_generators/per_edge_weight_generator.h"
#include "kagen/kagen.h"

namespace kagen {
class HashingBasedEdgeWeightGenerator : public PerEdgeWeightGenerator<HashingBasedEdgeWeightGenerator> {
public:
    HashingBasedEdgeWeightGenerator(EdgeWeightConfig config, VertexRange vertex_range);

    SSInt GenerateEdgeWeight(SInt u, SInt v);

    //! Depends only on the pin set: not on pin order, pin representation or the number of PEs.
    SSInt GenerateHyperedgeWeight(const Hypergraph& hypergraph, SInt e);

private:
    SSInt HashToWeight(SInt hash) const;

    const EdgeWeightConfig config_;
};
} // namespace kagen

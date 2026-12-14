#pragma once

#include "kagen/context.h"
#include "kagen/edgeweight_generators/edge_weight_generator.h"
#include "kagen/kagen.h"

#include <stdexcept>

namespace kagen {
class EuclideanDistanceEdgeWeightGenerator : public EdgeWeightGenerator {
public:
    EuclideanDistanceEdgeWeightGenerator(EdgeWeightConfig) {}

    void GenerateEdgeWeights(const Edgelist&, EdgeWeights&) final {}

    void GenerateEdgeWeights(const XadjArray&, const AdjncyArray&, EdgeWeights&) final {}

    void GenerateEdgeWeights(const Hypergraph&, EdgeWeights&) final {
        throw std::runtime_error("euclidean distance edge weights are not supported for hypergraphs");
    }
};
} // namespace kagen

#pragma once

#include "kagen/context.h"
#include "kagen/edge_range.h"
#include "kagen/edgeweight_generators/edge_weight_generator.h"
#include "kagen/kagen.h"

namespace kagen {
template <typename Derived>
class PerEdgeWeightGenerator : public EdgeWeightGenerator {
public:
    PerEdgeWeightGenerator(VertexRange vertex_range) :
          vertex_range_{vertex_range} {}

    void GenerateEdgeWeights(const Edgelist& edgelist, EdgeWeights& weights) final {
        EdgeRange edge_range(edgelist);
        GenerateEdgeWeightsImpl(edge_range, weights);
    }

    void GenerateEdgeWeights(const XadjArray& xadj, const AdjncyArray& adjncy, EdgeWeights& weights) final {
        EdgeRange edge_range(xadj, adjncy, vertex_range_);
        GenerateEdgeWeightsImpl(edge_range, weights);
    }

    void GenerateEdgeWeights(const Hypergraph& hypergraph, EdgeWeights& weights) final {
        const SInt num_hyperedges = hypergraph.NumberOfLocalHyperedges();
        weights.resize(num_hyperedges);
        for (SInt e = 0; e < num_hyperedges; ++e) {
            weights[e] = static_cast<Derived*>(this)->GenerateHyperedgeWeight(hypergraph, e);
        }
    }

private:
    VertexRange vertex_range_;

    void GenerateEdgeWeightsImpl(EdgeRange range, EdgeWeights& weights) {
        weights.reserve(range.size());
        for (auto it = range.begin(); it != range.end(); ++it) {
            auto [u, v]  = *it;
            SSInt weight = static_cast<Derived*>(this)->GenerateEdgeWeight(u, v);
            weights.push_back(weight);
        }
    }
};
} // namespace kagen

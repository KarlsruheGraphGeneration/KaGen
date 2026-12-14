#pragma once

#include "kagen/kagen.h"

namespace kagen {
class EdgeWeightGenerator {
public:
    virtual ~EdgeWeightGenerator() = default;

    virtual void GenerateEdgeWeights(const Edgelist& edgelist, EdgeWeights& weights) = 0;

    virtual void GenerateEdgeWeights(const XadjArray& xadj, const AdjncyArray& adjncy, EdgeWeights& weights) = 0;

    //! One weight per local hyperedge; each hyperedge is stored on exactly one PE.
    virtual void GenerateEdgeWeights(const Hypergraph& hypergraph, EdgeWeights& weights) = 0;
};
} // namespace kagen

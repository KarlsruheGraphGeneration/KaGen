#pragma once

#include "kagen/context.h"
#include "kagen/kagen.h"

#include <mpi.h>

#include <exception>
#include <memory>
#include <vector>

namespace kagen {
class Generator {
public:
    virtual ~Generator();

    Generator* Generate(GraphRepresentation representation);

    void GenerateEdgeWeights(EdgeWeightConfig weight_config, MPI_Comm comm);

    void GenerateVertexWeights(VertexWeightConfig weight_config, MPI_Comm comm);

    Generator* Finalize(MPI_Comm comm);

    virtual SInt GetNumberOfEdges() const;

    virtual GeneratedInstance Take();

    virtual bool IsHypergraph() const { return false; }

    virtual void PermuteVertices(const PGeneratorConfig& config, MPI_Comm comm);

    Edgelist TakeNonlocalEdges();

protected:
    virtual void GenerateEdgeList() = 0;

    virtual void GenerateCSR() = 0;

    virtual void FinalizeEdgeList(MPI_Comm comm);

    virtual void FinalizeCSR(MPI_Comm comm);

    void SetVertexRange(VertexRange vetrex_range);

    inline void PushCoordinate(const HPFloat x, const HPFloat y) {
        graph_.coordinates.first.emplace_back(x, y);
    }

    inline void PushCoordinate(const HPFloat x, const HPFloat y, const HPFloat z) {
        graph_.coordinates.second.emplace_back(x, y, z);
    }

    inline void PushVertexWeight(const SSInt weight) {
        graph_.vertex_weights.push_back(weight);
    }

    inline void PushEdge(const SInt from, const SInt to) {
        graph_.edges.emplace_back(from, to);
    }

    inline void PushNonlocalEdge(const SInt from, const SInt to) {
        nonlocal_edges_.emplace_back(from, to);
    }

    inline void PushEdgeWeight(const SSInt weight) {
        graph_.edge_weights.push_back(weight);
    }

    inline void SetVertexRange(const SInt first_vertex, const SInt first_invalid_vertex) {
        graph_.vertex_range = std::make_pair(first_vertex, first_invalid_vertex);
    }

    void FilterDuplicateEdges();

    GraphRepresentation desired_representation_;
    Graph               graph_;
    Edgelist            nonlocal_edges_;

private:
    virtual void Reset();
};

// Native incidence generators own a Hypergraph throughout generation.
class HypergraphGenerator : public virtual Generator {
public:
    GeneratedInstance Take() final;
    bool IsHypergraph() const final { return true; }
    SInt GetNumberOfEdges() const final;

protected:
    void GenerateEdgeList() final;

    void SetVertexRange(SInt first, SInt end) {
        hypergraph_.vertex_range = {first, end};
    }

    void PushCoordinate(HPFloat x, HPFloat y) {
        hypergraph_.coordinates.first.emplace_back(x, y);
    }

    inline void PushHyperedge(const std::vector<SInt>& pins) {
        if (hypergraph_.hyperedge_offsets.empty()) {
            hypergraph_.hyperedge_offsets.push_back(0);
        }

        hypergraph_.hyperedge_pins.insert(hypergraph_.hyperedge_pins.end(), pins.begin(), pins.end());

        hypergraph_.hyperedge_offsets.push_back(static_cast<SInt>(hypergraph_.hyperedge_pins.size()));
    }

    Hypergraph hypergraph_;

private:
    void Reset() final;
};

class ConfigurationError : public std::exception {
public:
    ConfigurationError(std::string what) : _what(std::move(what)) {}

    const char* what() const noexcept override {
        return _what.c_str();
    }

private:
    std::string _what;
};

class EdgeListOnlyGenerator : virtual Generator {
public:
    void GenerateCSR() override;
    void FinalizeCSR(MPI_Comm comm) override;
};

class CSROnlyGenerator : virtual Generator {
public:
    void GenerateEdgeList() final;
    void FinalizeEdgeList(MPI_Comm comm) final;
};

class GeneratorFactory {
public:
    virtual ~GeneratorFactory();

    virtual PGeneratorConfig NormalizeParameters(PGeneratorConfig config, PEID rank, PEID size, bool output) const;

    virtual std::unique_ptr<Generator> Create(const PGeneratorConfig& config, PEID rank, PEID size) const = 0;
    virtual std::unique_ptr<Generator>
    CreateCollectively(const PGeneratorConfig& config, PEID rank, PEID size, MPI_Comm) const {
        return Create(config, rank, size);
    }

protected:
    void EnsureSquarePowerOfTwoChunkSize(PGeneratorConfig& config, PEID size, bool output) const;
    void EnsureCubicPowerOfTwoChunkSize(PGeneratorConfig& config, PEID size, bool output) const;
    void EnsureOneChunkPerPE(PGeneratorConfig& config, PEID size) const;
};
} // namespace kagen

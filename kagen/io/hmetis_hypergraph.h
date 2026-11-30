#pragma once

#include "kagen/io/graph_format.h"
#include "kagen/io/mmap_toker.h"

namespace kagen {
// Adapted from DistHGP's hMetis reader (Jannick Borowitz), itself based on
// KaMinPar's distributed METIS parser. Uses KaGen's mmap/token and range helpers.
class HmetisHypergraphReader : public GraphReader {
public:
    explicit HmetisHypergraphReader(const std::string& filename);
    GraphType Type() const final;
    GraphSize ReadSize() final;
    Graph     Read(SInt from_vertex, SInt to_vertex, SInt to_edge, GraphRepresentation representation) final;
    Hypergraph ReadHypergraph(const InputGraphConfig& config, PEID rank, PEID size) final;
    SInt      FindNodeByEdge(SInt edge) final;

private:
    void  BuildIndex(bool degrees);
    Hypergraph ReadSlice(VertexRange vertices, VertexRange hyperedges);

    MappedFileToker          toker_;
    SInt                     n_                       = 0;
    SInt                     m_                       = 0;
    bool                     has_vertex_weights_      = false;
    bool                     has_edge_weights_        = false;
    bool                     indexed_                 = false;
    std::size_t              body_position_           = 0;
    std::size_t              vertex_weights_position_ = 0;
    std::vector<std::size_t> edge_positions_;
    std::vector<SInt>        pin_offsets_;
    std::vector<SInt>        degree_offsets_;
};

class HmetisHypergraphWriter : public GraphWriter {
public:
    HmetisHypergraphWriter(const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size,
        bool canonicalize_pins = true);
    bool Write(int pass, const std::string& filename) final;

protected:
    virtual void WriteHeader(const std::string& filename);
    const Hypergraph& hypergraph_;

private:
    void WriteBody(const std::string& filename);
    void WriteFooter(const std::string& filename);

    bool canonicalize_pins_;
};

} // namespace kagen

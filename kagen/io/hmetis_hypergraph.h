#pragma once

#include "kagen/io/graph_format.h"
#include "kagen/io/mmap_toker.h"

#include <optional>

namespace kagen {
// Adapted from DistHGP's hMetis reader (Jannick Borowitz), itself based on
// KaMinPar's distributed METIS parser. Uses KaGen's mmap/token and range helpers.
class HmetisHypergraphReader : public HypergraphReader {
public:
    explicit HmetisHypergraphReader(const std::string& filename);
    Hypergraph Read(const InputGraphConfig& config, PEID rank, PEID size) final;
    Hypergraph Read(const InputGraphConfig& config, MPI_Comm comm) final;

private:
    Hypergraph ReadImpl(const InputGraphConfig& config, PEID rank, PEID size, std::optional<MPI_Comm> comm);

    MappedFileToker toker_;
    SInt            n_                  = 0;
    SInt            m_                  = 0;
    bool            has_vertex_weights_ = false;
    bool            has_edge_weights_   = false;
    std::size_t     body_position_      = 0;
};

class HmetisHypergraphWriter : public StandardHypergraphWriter {
public:
    HmetisHypergraphWriter(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size,
        bool canonicalize_pins = true);

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) override;
    bool WriteBody(const std::string& filename) final;
    // All ranks append their vertex weights, in rank/vertex order, after all edge rows.
    void WriteFooter(const std::string& filename) final;
    bool WritesFooterOnEveryRank() const final { return true; }

private:
    bool canonicalize_pins_;
};

} // namespace kagen

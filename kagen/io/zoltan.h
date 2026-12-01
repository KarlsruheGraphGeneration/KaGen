#pragma once

#include "kagen/io/hmetis_hypergraph.h"

namespace kagen {
// Zoltan's zdrive .hg format; body and weights have the same layout as hMetis.
class ZoltanWriter : public HmetisHypergraphWriter {
public:
    ZoltanWriter(const OutputGraphConfig& config, const Hypergraph& graph, GraphInfo info, PEID rank, PEID size);

    static void ValidateOutputConfig(const OutputGraphConfig& config);

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) final;
};

class ZoltanFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType type) const final {
        return type == GraphType::HYPERGRAPH;
    }
    std::vector<std::string> DefaultExtensions() const final {
        return {"hg"};
    }

protected:
    std::unique_ptr<GraphWriter>
    CreateHypergraphWriterImpl(const OutputGraphConfig& config, const Hypergraph& graph, GraphInfo info, PEID rank, PEID size) const final;
};
} // namespace kagen

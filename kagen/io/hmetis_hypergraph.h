#pragma once

#include "kagen/io/graph_format.h"

namespace kagen {
class HmetisHypergraphWriter : public StandardWriter {
public:
    HmetisHypergraphWriter(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size)
        : StandardWriter(config, info, rank, size), hypergraph_(hypergraph) {}

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) override;
    bool WriteBody(const std::string& filename) override;
    void WriteFooter(const std::string& filename) override;

private:
    const Hypergraph& hypergraph_;
};
} // namespace kagen

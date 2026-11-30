#pragma once

#include "kagen/io/graph_format.h"

#include <mpi.h>

#include <string>

namespace kagen {
class CoordinatesWriter : public StandardWriter {
public:
    CoordinatesWriter(const OutputGraphConfig& config, const Coordinates& coordinates, GraphInfo info, PEID rank, PEID size);

protected:
    void WriteHeader(const std::string& filename, const SInt n, const SInt m) final;

    bool WriteBody(const std::string& filename) final;

private:
    const Coordinates& coordinates_;
};

class CoordinatesFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType) const final { return true; }
    std::vector<std::string> DefaultExtensions() const final {
        return {"xyz"};
    }

    std::unique_ptr<GraphWriter>
    CreateWriterImpl(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size) const final;

    std::unique_ptr<GraphWriter> CreateHypergraphWriterImpl(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size) const final;
};
} // namespace kagen

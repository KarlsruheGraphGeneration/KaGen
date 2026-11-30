#pragma once

#include "kagen/io/graph_format.h"

#include <mpi.h>

#include <string>

namespace kagen {
class DotWriter : public StandardGraphWriter {
public:
    DotWriter(const bool directed, const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size);

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) final;

    bool WriteBody(const std::string& filename) final;

    void WriteFooter(const std::string& filename) final;

private:
    bool directed_;
};

class DotFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType type) const final { return type == GraphType::GRAPH; }
    std::vector<std::string> DefaultExtensions() const final {
        return {"dot"};
    }

protected:
    std::unique_ptr<GraphWriter>
    CreateWriterImpl(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size) const final;
};

class DirectedDotFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType type) const final { return type == GraphType::GRAPH; }
    std::vector<std::string> DefaultExtensions() const final {
        return {"dot"};
    }

protected:
    std::unique_ptr<GraphWriter>
    CreateWriterImpl(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size) const final;
};
} // namespace kagen

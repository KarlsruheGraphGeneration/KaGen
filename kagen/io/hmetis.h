#pragma once

#include "kagen/io/graph_format.h"

#include <mpi.h>

#include <string>

namespace kagen {
SInt CountHmetisGraphRecords(const Graph& graph, bool directed);

class HmetisWriter : public StandardGraphWriter {
public:
    HmetisWriter(bool directed, const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size);
    void Prepare(MPI_Comm comm) final;

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) final;

    bool WriteBody(const std::string& filename) final;

    void WriteFooter(const std::string& filename) final;
    bool WritesFooterOnEveryRank() const final { return true; }

private:
    bool directed_;
};

class HmetisFactory : public FileFormatFactory {
public:
    bool CanRead(GraphType type) const final {
        return type == GraphType::HYPERGRAPH;
    }
    bool CanWrite(GraphType) const final {
        return true;
    }
    std::vector<std::string> DefaultExtensions() const final {
        return {"hmetis", "hgr"};
    }

protected:
    std::unique_ptr<HypergraphReader>
    CreateHypergraphReaderImpl(const InputGraphConfig& config, PEID rank, PEID size) const final;
    std::unique_ptr<GraphWriter> CreateWriterImpl(
        const OutputGraphConfig& config, Graph& graph, GraphInfo info, const PEID rank, const PEID size) const final;
    std::unique_ptr<GraphWriter> CreateHypergraphWriterImpl(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size) const final;
};

class DirectedHmetisFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType type) const final {
        return type == GraphType::GRAPH;
    }
    std::vector<std::string> DefaultExtensions() const final {
        return {"hmetis"};
    }

    std::unique_ptr<GraphWriter> CreateWriterImpl(
        const OutputGraphConfig& config, Graph& graph, GraphInfo info, const PEID rank, const PEID size) const final;
};

class HmetisEpWriter : public StandardGraphWriter {
public:
    HmetisEpWriter(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size);

protected:
    void WriteHeader(const std::string& filename, SInt n, SInt m) final;

    bool WriteBody(const std::string& filename) final;
};

class HmetisEpFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType type) const final {
        return type == GraphType::GRAPH;
    }
    std::vector<std::string> DefaultExtensions() const final {
        return {"ep.hmetis"};
    }

    std::unique_ptr<GraphWriter> CreateWriterImpl(
        const OutputGraphConfig& config, Graph& graph, GraphInfo info, const PEID rank, const PEID size) const final;
};
} // namespace kagen

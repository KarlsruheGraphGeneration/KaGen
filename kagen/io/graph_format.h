#pragma once

#include "kagen/context.h"
#include "kagen/kagen.h"

#include <mpi.h>

#include <memory>
#include <optional>
#include <string>

namespace kagen {
enum class GraphType { GRAPH, HYPERGRAPH };
enum ReaderDeficits {
    //! Indicates that the reader has no deficits, i.e., none of the deficits enumerated is applicable.
    NONE = 0,

    //! Indicates that the reader does not respect the given vertex- or edge range, and that outgoing edges of one
    //! vertex might exist on multiple PEs
    REQUIRES_REDISTRIBUTION = 1,

    //! Indicates that the reader always returns the graph as an edge list.
    EDGE_LIST_ONLY = 2,

    //! Indicates that the reader always returns the graph as CSR.
    CSR_ONLY = 4,

    //! Indicates that the `ReadSize()` function does not return the correct number of vertices.
    UNKNOWN_NUM_VERTICES = 8,

    //! Indicates that the `ReadSize()` function does not return the correct number of edges.
    UNKNOWN_NUM_EDGES = 16,
};

class GraphReader {
public:
    //! Number of vertices (first) and number of edges (second) in the graph.
    using GraphSize = std::pair<SInt, SInt>;

    virtual ~GraphReader() = default;

    /*!
     * Should return the number of vertices and the number of edges in the graph. If the size of the graph can not be
     * determined without reading the graph, the reader should report the `ReaderDeficits::UNKNOWN_NUM_VERTICES` and/or
     * `ReaderDeficits::UNKNOWN_NUM_EDGES` deficits via `Deficits()`.
     * The returned values are used to determine the parameters passed to `Read()`.
     *
     * @return Number of vertices and number of edges in the graph, or any other values appropriate to guide the vertex
     * or edge range passed to `Read()`.
     */
    virtual GraphSize ReadSize() = 0;

    /*!
     * Reads the part of the graph specified by the given vertex- or edge range. If the reader cannot respect the range,
     * it should report the `ReaderDeficits::REQUIRES_REDISTRIBUTION` deficit.
     *
     * @param from_vertex The first vertex ID to be read.
     * @param to_vertex The last vertex ID to be read; this might possibly be larger than the number of vertices in the
     * graph.
     * @param to_edge The last edge ID to be read; this might possibly be larger than the number of edges in the graph.
     * @param representation Whether the graph should be returned as an edge list or in CSR. This parameter can be
     * ignored if indicated via the appropriate deficit.
     * @return The read graph.
     */
    virtual Graph Read(SInt from_vertex, SInt to_vertex, SInt to_edge, GraphRepresentation representation) = 0;

    /*!
     * Finds the tail vertex of the given edge ID.
     *
     * @param edge The edge ID.
     * @return The tail vertex of the given edge ID.
     */
    virtual SInt FindNodeByEdge(SInt edge) = 0;

    virtual int Deficits() const {
        return ReaderDeficits::NONE;
    }

    bool HasDeficit(const ReaderDeficits deficit) const {
        return Deficits() & deficit;
    }
};

/*!
 * Reader for hypergraph formats. Unlike graphs, hypergraphs distribute vertices and hyperedges independently, so the
 * reader receives the full input configuration and decides both ranges itself.
 */
class HypergraphReader {
public:
    virtual ~HypergraphReader() = default;

    //! Read one logical slice independently of other ranks or chunks.
    virtual Hypergraph Read(const InputGraphConfig& config, PEID rank, PEID size) = 0;

    //! Read collectively on the given communicator; defaults to an independent read of this rank's slice.
    virtual Hypergraph Read(const InputGraphConfig& config, MPI_Comm comm);
};

struct GraphInfo {
    GraphInfo() = default;
    GraphInfo(const Graph& graph, MPI_Comm comm);
    GraphInfo(const Hypergraph& hypergraph, MPI_Comm comm);
    GraphInfo(const GraphInfo& local, MPI_Comm comm);

    SInt local_n            = 0;
    SInt local_m            = 0;
    SInt global_n           = 0;
    SInt global_m           = 0;
    SInt local_pins         = 0;
    SInt global_pins        = 0;
    SInt offset_n           = 0;
    SInt offset_m           = 0;
    bool has_vertex_weights = false;
    bool has_edge_weights   = false;
};

class GraphWriter {
public:
    GraphWriter(const OutputGraphConfig& config, GraphInfo info, PEID rank, PEID size);

    virtual ~GraphWriter() = default;

    virtual void Prepare(MPI_Comm) {}

    // Note: may not  assume that previous passes were called on the same GraphWriter object
    /*!
     * Write the graph to the given file. This can happen interleaved with the output from other PEs by calling this
     * function repeatedly in multiple passes, as indicated by the `pass` parameter. Once this function returns `false`,
     * no more passes will be made.
     *
     * More precisely, output works as follows: in sequential mode, the procedure first calls Write(pass = 0) on PE 0,
     * then on PE 1, ..., on PE <nproc>. If the functions returns `true`, the process is repeated with `pass = 1`, and
     * so on, until it returns `false` (the return value is expected to be the same on all PEs during a pass).
     *
     * The writer *MAY NOT* assume that all passes are called on the same writer object.
     *
     * @param pass The current pass.
     * @param filename The name of the file to write to.
     * @return Whether IO requires another pass after this one.
     */
    virtual bool Write(int pass, const std::string& filename) = 0;

protected:
    //! Indicates that the writer will ignore vertex coordinates if they are present (to be called from `Write()`).
    void IgnoresVertexWeights() const;

    //! Indicates that the writer will ignore edge coordinates if they are present (to be called from `Write()`).
    void IgnoresEdgeWeights() const;

    const OutputGraphConfig& config_;

    GraphInfo info_;
    PEID      rank_;
    PEID      size_;
};

/*!
 * Default graph writer which performs three passes: writing a file header (only on the root PE in sequential output
 * mode), the contents and a footer (only on the root PE in sequential mode).
 */
class StandardWriter : public GraphWriter {
public:
    using GraphWriter::GraphWriter;

    bool Write(int pass, const std::string& filename) final;

protected:
    virtual void WriteHeader(const std::string& filename, SInt n, SInt m) = 0;

    virtual bool WriteBody(const std::string& filename) = 0;

    virtual void WriteFooter(const std::string& filename);

    virtual bool WritesFooterOnEveryRank() const { return false; }
};

class StandardGraphWriter : public StandardWriter {
public:
    StandardGraphWriter(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size);

protected:
    Graph& graph_;
};

class StandardHypergraphWriter : public StandardWriter {
public:
    StandardHypergraphWriter(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size);

protected:
    const Hypergraph& hypergraph_;
};

/*!
 * Factory responsible for creating reader and writer objects for a file format.
 */
class FileFormatFactory {
public:
    virtual ~FileFormatFactory() = default;

    /*!
     * Unique file extension linked to this file format. This is used when determining the file format from a file
     * extension and vice-versa.
     *
     * @return The default file extension for this file format.
     */
    virtual std::vector<std::string> DefaultExtensions() const = 0;

    virtual bool CanRead(GraphType) const { return false; }
    virtual bool CanWrite(GraphType) const { return false; }

    std::unique_ptr<GraphReader> CreateReader(const InputGraphConfig& config, PEID rank, PEID size) const;
    std::unique_ptr<HypergraphReader>
    CreateHypergraphReader(const InputGraphConfig& config, PEID rank, PEID size) const;
    std::unique_ptr<GraphWriter>
    CreateWriter(const OutputGraphConfig& config, Graph& graph, GraphInfo info, PEID rank, PEID size) const;
    std::unique_ptr<GraphWriter> CreateWriterForInstance(
        const OutputGraphConfig& config, GeneratedInstance& instance, GraphInfo info, PEID rank, PEID size) const;
    std::unique_ptr<GraphWriter> CreateHypergraphWriter(
        const OutputGraphConfig& config, const Hypergraph& hypergraph, GraphInfo info, PEID rank, PEID size) const;

protected:
    virtual std::unique_ptr<GraphReader> CreateReaderImpl(const InputGraphConfig&, PEID, PEID) const {
        return nullptr;
    }
    virtual std::unique_ptr<HypergraphReader> CreateHypergraphReaderImpl(const InputGraphConfig&, PEID, PEID) const {
        return nullptr;
    }
    virtual std::unique_ptr<GraphWriter> CreateWriterImpl(
        const OutputGraphConfig&, Graph&, GraphInfo, PEID, PEID) const { return nullptr; }
    virtual std::unique_ptr<GraphWriter> CreateHypergraphWriterImpl(
        const OutputGraphConfig&, const Hypergraph&, GraphInfo, PEID, PEID) const { return nullptr; }

};

//
// Noop format = empty output, no input
//
class NoopWriter : public GraphWriter {
public:
    NoopWriter(const OutputGraphConfig& config, const GraphInfo info, PEID rank, PEID size)
        : GraphWriter(config, info, rank, size) {}

    inline bool Write(int, const std::string&) final {
        return false;
    }
};

class NoopFactory : public FileFormatFactory {
public:
    bool CanWrite(GraphType) const final { return true; }
    std::vector<std::string> DefaultExtensions() const final {
        return {};
    }

    std::unique_ptr<GraphWriter> CreateWriterImpl(
        const OutputGraphConfig& config, Graph&, const GraphInfo info, const PEID rank,
        const PEID size) const final {
        return std::make_unique<NoopWriter>(config, info, rank, size);
    }

    std::unique_ptr<GraphWriter> CreateHypergraphWriterImpl(
        const OutputGraphConfig& config, const Hypergraph&, const GraphInfo info, const PEID rank,
        const PEID size) const final {
        return std::make_unique<NoopWriter>(config, info, rank, size);
    }
};
} // namespace kagen

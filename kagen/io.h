#pragma once

#include "kagen/context.h"
#include "kagen/io/graph_format.h"
#include "kagen/kagen.h"

#include <mpi.h>

#include <exception>
#include <string>
#include <unordered_map>

namespace kagen {
class IOError : public std::exception {
public:
    IOError(std::string what) : _what(std::move(what)) {}

    const char* what() const noexcept override {
        return _what.c_str();
    }

private:
    std::string _what;
};

//! Complete a local I/O step on every rank before continuing to a collective.
template <typename Read>
void WithCollectiveIO(const std::optional<MPI_Comm> comm, Read read) {
    if (!comm) {
        read();
        return;
    }
    std::exception_ptr error;
    try {
        read();
    } catch (const IOError&) {
        error = std::current_exception();
    }
    int failed = error != nullptr;
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, *comm);
    if (error) {
        std::rethrow_exception(error);
    }
    if (failed) {
        throw IOError("input failed on another rank");
    }
}

const std::unordered_map<FileFormat, std::unique_ptr<FileFormatFactory>>& GetGraphFormatFactories();

const std::unique_ptr<FileFormatFactory>& GetGraphFormatFactory(FileFormat format);

std::unique_ptr<GraphReader>
CreateGraphReader(const std::string& filename, const InputGraphConfig& config, PEID rank, PEID size);

std::unique_ptr<GraphReader>
CreateGraphReader(const FileFormat format, const InputGraphConfig& config, PEID rank, PEID size);

std::unique_ptr<HypergraphReader>
CreateHypergraphReader(const std::string& filename, const InputGraphConfig& config, PEID rank, PEID size);

std::unique_ptr<HypergraphReader>
CreateHypergraphReader(const FileFormat format, const InputGraphConfig& config, PEID rank, PEID size);

//! Whether the configured input is read as a graph or a hypergraph (formats that read both default to graphs).
GraphType ResolveInputType(const InputGraphConfig& config, std::optional<GraphType> required_type = std::nullopt);

//! Resolve the input type and open the input once, so that missing or malformed files fail before generation.
//! Returns whether the input is a hypergraph.
bool ProbeInput(const InputGraphConfig& config, bool require_hypergraph, PEID rank, PEID size);

//! Check every output format before generation or file mutation.
void ValidateOutputFormats(const OutputGraphConfig& config, GraphType type);
//! Resolve generator/reader type and check input/output compatibility before generation.
void ValidateIOConfiguration(PGeneratorConfig& config, PEID rank, PEID size);

struct GraphFragment {
    Graph graph;
    int   deficits;
};

std::vector<SInt> ReadExplicitVertexDistribution(const std::string& filename, bool is_prefix_sum);

GraphFragment ReadGraphFragment(
    GraphReader& reader, GraphRepresentation representation, const InputGraphConfig& config, PEID rank, PEID size);

Graph FinalizeGraphFragment(GraphFragment fragment, bool output, MPI_Comm comm);

void WriteGraph(GraphWriter& writer, const OutputGraphConfig& config, bool output, MPI_Comm comm);
} // namespace kagen

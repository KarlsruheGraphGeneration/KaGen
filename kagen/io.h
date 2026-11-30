#pragma once

#include "kagen/context.h"
#include "kagen/io/graph_format.h"
#include "kagen/kagen.h"

#include <mpi.h>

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

const std::unordered_map<FileFormat, std::unique_ptr<FileFormatFactory>>& GetGraphFormatFactories();

const std::unique_ptr<FileFormatFactory>& GetGraphFormatFactory(FileFormat format);

std::unique_ptr<GraphReader> CreateGraphReader(
    const std::string& filename, const InputGraphConfig& config, PEID rank, PEID size,
    std::optional<GraphType> required_type = std::nullopt);

std::unique_ptr<GraphReader> CreateGraphReader(
    const FileFormat format, const InputGraphConfig& config, PEID rank, PEID size,
    std::optional<GraphType> required_type = std::nullopt);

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

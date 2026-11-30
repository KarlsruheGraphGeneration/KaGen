#include "kagen/io/coordinates.h"

#include "kagen/io/buffered_writer.h"
#include "kagen/io.h"

#include <iomanip>
#include <limits>

namespace kagen {
CoordinatesWriter::CoordinatesWriter(
    const OutputGraphConfig& config, const Coordinates& coordinates, const GraphInfo info, const PEID rank, const PEID size)
    : StandardWriter(config, info, rank, size), coordinates_(coordinates) {}

void CoordinatesWriter::WriteHeader(const std::string&, SInt, SInt) {}

bool CoordinatesWriter::WriteBody(const std::string& filename) {
    if (coordinates_.first.size() != info_.local_n && coordinates_.second.size() != info_.local_n) {
        throw IOError("output format requires coordinates, but the graph was generated without coordinates");
    }

    BufferedTextOutput<> out(tag::append, filename);
    for (const auto& [x, y]: coordinates_.first) {
        out.WritePreciseFloat(x)
            .WriteChar(' ')
            .WritePreciseFloat(y)
            .WriteChar(' ')
            .WritePreciseFloat(0.0)
            .WriteChar('\n')
            .Flush();
    }
    for (const auto& [x, y, z]: coordinates_.second) {
        out.WritePreciseFloat(x)
            .WriteChar(' ')
            .WritePreciseFloat(y)
            .WriteChar(' ')
            .WritePreciseFloat(z)
            .WriteChar('\n')
            .Flush();
    }

    return false;
}

std::unique_ptr<GraphWriter> CoordinatesFactory::CreateWriterImpl(
    const OutputGraphConfig& config, Graph& graph, const GraphInfo info, const PEID rank, const PEID size) const {
    return std::make_unique<CoordinatesWriter>(config, graph.coordinates, info, rank, size);
}

std::unique_ptr<GraphWriter> CoordinatesFactory::CreateHypergraphWriterImpl(
    const OutputGraphConfig& config, const Hypergraph& hypergraph, const GraphInfo info, const PEID rank,
    const PEID size) const {
    return std::make_unique<CoordinatesWriter>(config, hypergraph.coordinates, info, rank, size);
}
} // namespace kagen

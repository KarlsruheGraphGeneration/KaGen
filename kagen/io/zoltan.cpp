#include "kagen/io/zoltan.h"

#include "kagen/io/buffered_writer.h"

#include <limits>

namespace kagen {
void ZoltanWriter::ValidateOutputConfig(const OutputGraphConfig& config) {
    if (config.distributed) {
        throw IOError("Zoltan output requires a shared .hg file; omit --distributed-output");
    }
}

ZoltanWriter::ZoltanWriter(
    const OutputGraphConfig& config, const Hypergraph& graph, const GraphInfo info, const PEID rank, const PEID size)
    : HmetisHypergraphWriter(config, graph, info, rank, size, false) {
    ValidateOutputConfig(config_);
    // HG_readfile uses int for all counts and vertex IDs, even with 64-bit Zoltan IDs.
    const auto limit = static_cast<SInt>(std::numeric_limits<int>::max());
    if (info_.global_n > limit || info_.global_m >= limit || info_.global_pins > limit) {
        throw IOError("Zoltan .hg reader requires n, m + 1 and the pin count to fit in int");
    }
}

void ZoltanWriter::WriteHeader(const std::string& filename, SInt, SInt) {
    // Specification and reference reader:
    // https://github.com/sandialabs/Zoltan/blob/main/src/driver/dr_hg_readfile.c
    BufferedTextOutput<> out(tag::append, filename);
    if (info_.global_n <= 1) {
        // The reference reader interprets an initial 0 or 1 as a PaToH base.
        // Use its explicit one-based variant to also represent n = 0 or 1.
        out.WriteInt(1)
            .WriteChar(' ')
            .WriteInt(info_.global_n)
            .WriteChar(' ')
            .WriteInt(info_.global_m)
            .WriteChar(' ')
            .WriteInt(info_.global_pins)
            .WriteChar(' ')
            .WriteInt(info_.has_vertex_weights + 2 * info_.has_edge_weights);
    } else {
        // Two separate digits give the vertex and hyperedge weight dimensions.
        out.WriteInt(info_.global_n)
            .WriteChar(' ')
            .WriteInt(info_.global_m)
            .WriteChar(' ')
            .WriteInt(info_.global_pins)
            .WriteChar(' ')
            .WriteInt(info_.has_vertex_weights)
            .WriteInt(info_.has_edge_weights);
    }
    out.WriteChar('\n').Flush();
}

std::unique_ptr<GraphWriter> ZoltanFactory::CreateHypergraphWriterImpl(
    const OutputGraphConfig& config, const Hypergraph& graph, GraphInfo info, PEID rank, PEID size) const {
    return std::make_unique<ZoltanWriter>(config, graph, info, rank, size);
}
} // namespace kagen

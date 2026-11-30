#include "kagen/io/hmetis_hypergraph.h"

#include "kagen/definitions.h"
#include "kagen/io/buffered_writer.h"

namespace kagen {
namespace {
bool ValidOffsets(const std::vector<SInt>& offsets, std::size_t size) {
    return offsets.empty()
               ? size == 0
               : offsets.front() == 0 && offsets.back() == size && std::is_sorted(offsets.begin(), offsets.end());
}
} // namespace

HmetisHypergraphWriter::HmetisHypergraphWriter(
    const OutputGraphConfig& config, const Hypergraph& hypergraph, const GraphInfo info, const PEID rank, const PEID size,
    const bool canonicalize_pins)
    : GraphWriter(config, info, rank, size), hypergraph_(hypergraph), canonicalize_pins_(canonicalize_pins) {
    const auto m = hypergraph_.NumberOfLocalHyperedges();
    if (!ValidOffsets(hypergraph_.hyperedge_offsets, hypergraph_.hyperedge_pins.size())
        || !ValidOffsets(hypergraph_.hyperedge_range_offsets, hypergraph_.hyperedge_ranges.size())
        || (hypergraph_.hyperedge_offsets.size() > 1 && hypergraph_.hyperedge_range_offsets.size() > 1
            && hypergraph_.hyperedge_offsets.size() != hypergraph_.hyperedge_range_offsets.size())) {
        throw IOError("invalid hMetis hyperedge offsets");
    }
    if ((info_.has_edge_weights && hypergraph_.hyperedge_weights.size() != m)
        || (info_.has_vertex_weights && hypergraph_.vertex_weights.size() != hypergraph_.NumberOfLocalVertices())) {
        throw IOError("missing or inconsistent hMetis weights");
    }
    for (const auto pin: hypergraph_.hyperedge_pins) {
        if (pin >= info_.global_n)
            throw IOError("hMetis pin outside global vertex range");
    }
    for (const auto range: hypergraph_.hyperedge_ranges) {
        if (range.begin >= range.end || range.end > info_.global_n)
            throw IOError("invalid hMetis pin range");
    }
}

bool HmetisHypergraphWriter::Write(const int pass, const std::string& filename) {
    if (pass == 0) {
        const bool header = !config_.distributed ? rank_ == ROOT
                                                 : config_.header == OutputHeader::ALWAYS
                                                       || (rank_ == ROOT && config_.header == OutputHeader::ROOT);
        if (header)
            WriteHeader(filename);
        WriteBody(filename);
        return info_.has_vertex_weights;
    }
    // All ranks append their vertex weights, in rank/vertex order, after all edge rows.
    WriteFooter(filename);
    return false;
}

void HmetisHypergraphWriter::WriteHeader(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);
    const auto           m = config_.distributed ? hypergraph_.NumberOfLocalHyperedges() : info_.global_m;
    out.WriteInt(m).WriteChar(' ').WriteInt(config_.distributed ? info_.local_n : info_.global_n);
    if (info_.has_edge_weights || info_.has_vertex_weights) {
        out.WriteChar(' ').WriteInt(10 * info_.has_vertex_weights + info_.has_edge_weights);
    }
    out.WriteChar('\n').Flush();
}

void HmetisHypergraphWriter::WriteBody(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);
    std::vector<PinRange> intervals;
    const auto num_edges = hypergraph_.NumberOfLocalHyperedges();
    for (SInt e = 0; e < num_edges; ++e) {
        intervals.clear();
        bool first = true;
        if (info_.has_edge_weights) {
            out.WriteInt(hypergraph_.hyperedge_weights[e]);
            first = false;
        }
        auto write_pin = [&](const SInt pin) {
            if (!first)
                out.WriteChar(' ');
            out.WriteInt(pin + 1);
            first = false;
        };
        if (hypergraph_.hyperedge_offsets.size() > 1) {
            for (SInt p = hypergraph_.hyperedge_offsets[e]; p < hypergraph_.hyperedge_offsets[e + 1]; ++p) {
                const auto pin = hypergraph_.hyperedge_pins[p];
                intervals.push_back({pin, pin + 1});
            }
        }
        if (hypergraph_.hyperedge_range_offsets.size() > 1) {
            for (SInt r = hypergraph_.hyperedge_range_offsets[e]; r < hypergraph_.hyperedge_range_offsets[e + 1]; ++r) {
                intervals.push_back(hypergraph_.hyperedge_ranges[r]);
            }
        }
        if (canonicalize_pins_) {
            // Merge explicit pins and ranges before expanding them into the output record.
            std::sort(intervals.begin(), intervals.end(), [](const auto& lhs, const auto& rhs) {
                return lhs.begin < rhs.begin;
            });
        }
        SInt emitted_end = 0;
        for (const auto [begin, end]: intervals) {
            const auto first_pin = canonicalize_pins_ ? std::max(begin, emitted_end) : begin;
            for (SInt pin = first_pin; pin < end; ++pin) {
                write_pin(pin);
            }
            emitted_end = std::max(emitted_end, end);
        }
        out.WriteChar('\n').Flush();
    }
}

void HmetisHypergraphWriter::WriteFooter(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);
    for (const auto weight: hypergraph_.vertex_weights)
        out.WriteInt(weight).WriteChar('\n').Flush();
}

} // namespace kagen

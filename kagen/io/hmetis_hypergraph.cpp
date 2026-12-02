#include "kagen/io/hmetis_hypergraph.h"

#include "kagen/definitions.h"
#include "kagen/io/buffered_writer.h"
#include "kagen/tools/hash_map.h"
#include "kagen/tools/utils.h"

#include <algorithm>
#include <charconv>
#include <iostream>
#include <numeric>

namespace kagen {
//
// Reader
//
namespace {
constexpr auto kWhitespace = " \t\r";

std::string_view SkipWhitespace(std::string_view line) {
    return line.substr(std::min(line.find_first_not_of(kWhitespace), line.size()));
}

std::string_view Content(std::string_view line) {
    line            = line.substr(0, line.find('%'));
    const auto last = line.find_last_not_of(kWhitespace);
    return last == std::string_view::npos ? std::string_view{} : line.substr(0, last + 1);
}

template <typename Visit>
void ScanRecords(MappedFileToker& toker, const std::size_t begin, const std::size_t end, Visit visit) {
    toker.Seek(begin);
    while (toker.Position() < end) {
        const auto position = toker.Position();
        const auto line     = SkipWhitespace(toker.ScanLine());
        if (line.empty() || line.front() != '%') {
            visit(position, line);
        }
    }
}

template <typename Integer>
Integer ScanInteger(std::string_view& line) {
    if (line.empty()) {
        throw IOError("missing integer in hMetis input");
    }
    Integer value;
    const auto [end, error] = std::from_chars(line.data(), line.data() + line.size(), value);
    if (error != std::errc{} || (end != line.data() + line.size() && *end != ' ' && *end != '\t')) {
        throw IOError("invalid or overflowing integer in hMetis input");
    }
    line = SkipWhitespace(line.substr(end - line.data()));
    return value;
}

// hMetis weights are positive; zero is accepted, negative weights are rejected.
SSInt ScanWeightValue(std::string_view& line) {
    const auto weight = ScanInteger<SSInt>(line);
    if (weight < 0) {
        throw IOError("negative weight in hMetis input");
    }
    return weight;
}

template <typename Pin>
SSInt ScanEdge(std::string_view line, const SInt n, const bool weighted, Pin visit) {
    line              = Content(line);
    const auto weight = weighted ? ScanWeightValue(line) : 0;
    while (!line.empty()) {
        const auto pin = ScanInteger<SInt>(line);
        if (pin == 0 || pin > n) {
            throw IOError("hMetis vertex ID is outside [1, n]");
        }
        visit(pin - 1);
    }
    return weight;
}

SSInt ScanWeight(std::string_view line) {
    const auto weight = ScanWeightValue(line);
    if (!line.empty()) {
        throw IOError("hMetis requires one weight per vertex line");
    }
    return weight;
}

std::vector<SInt> Gather(const SInt local, const std::optional<MPI_Comm> comm) {
    if (!comm) {
        return {local};
    }
    std::vector<SInt> result(GetCommSize(*comm));
    MPI_Allgather(&local, 1, KAGEN_MPI_SINT, result.data(), 1, KAGEN_MPI_SINT, *comm);
    return result;
}

std::vector<SInt> Prefixes(const SInt local, const std::optional<MPI_Comm> comm) {
    const auto        counts = Gather(local, comm);
    std::vector<SInt> prefix(counts.size() + 1, 0);
    for (std::size_t i = 0; i < counts.size(); ++i) {
        if (counts[i] > std::numeric_limits<SInt>::max() - prefix[i]) {
            throw IOError("hMetis record or pin count overflows");
        }
        prefix[i + 1] = prefix[i] + counts[i];
    }
    return prefix;
}

void Reduce(std::vector<SInt>& values, const MPI_Op op, const std::optional<MPI_Comm> comm) {
    if (comm) {
        for (std::size_t i = 0; i < values.size();) {
            const auto count =
                static_cast<int>(std::min<std::size_t>(values.size() - i, std::numeric_limits<int>::max()));
            MPI_Allreduce(MPI_IN_PLACE, values.data() + i, count, KAGEN_MPI_SINT, op, *comm);
            i += count;
        }
    }
}

//! Degree-balanced vertex range for collective reading: count degrees in temporary equal-size
//! vertex blocks, send counts for other blocks' vertices to their owners, and let every owner place the boundaries
//! that fall into its block. Needs O(n / p) memory per rank and one all-to-all exchange.
VertexRange BalanceDegreesCollectively(
    const SInt n, const SInt pins, const std::vector<SInt>& local_pins, const PEID rank, const PEID size,
    MPI_Comm comm) {
    if (pins == 0 || size == 1) {
        return ComputeRange(n, size, rank);
    }

    // Blocks as in ComputeRange: the first n % size blocks hold one extra vertex.
    const SInt chunk = n / size;
    const SInt large = (n % size) * (chunk + 1);
    auto       owner = [&](const SInt vertex) {
        return static_cast<PEID>(vertex < large ? vertex / (chunk + 1) : n % size + (vertex - large) / chunk);
    };
    const auto [first, end] = ComputeRange(n, size, rank);

    // Count pins of the own block directly and aggregate the others per vertex, so that each remote vertex is sent
    // once as a (vertex, count) pair.
    std::vector<SInt> degrees(end - first, 0);
    std::vector<SInt> send_sizes(size, 0);
    std::vector<SInt> send_buffer;
    {
        HashMap<SInt, SInt> remote;
        remote.set_empty_key(std::numeric_limits<SInt>::max()); // vertex IDs are < n
        for (const SInt pin: local_pins) {
            if (first <= pin && pin < end) {
                ++degrees[pin - first];
            } else {
                ++remote[pin];
            }
        }
        for (const auto& [vertex, count]: remote) {
            send_sizes[owner(vertex)] += 2;
        }
        std::vector<SInt> offsets(size);
        std::exclusive_scan(send_sizes.begin(), send_sizes.end(), offsets.begin(), SInt{0});
        send_buffer.resize(offsets.back() + send_sizes.back());
        for (const auto& [vertex, count]: remote) {
            auto& offset           = offsets[owner(vertex)];
            send_buffer[offset++] = vertex;
            send_buffer[offset++] = count;
        }
    }

    SInt largest = send_sizes.empty() ? 0 : *std::max_element(send_sizes.begin(), send_sizes.end());
    MPI_Allreduce(MPI_IN_PLACE, &largest, 1, KAGEN_MPI_SINT, MPI_MAX, comm);
    if (largest > static_cast<SInt>(std::numeric_limits<int>::max())) {
        throw IOError("hMetis degree exchange exceeds MPI count limits");
    }
    std::vector<int> send_counts(send_sizes.begin(), send_sizes.end());
    std::vector<int> recv_counts(size);
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, comm);
    std::vector<int> send_displs(size), recv_displs(size);
    std::exclusive_scan(send_counts.begin(), send_counts.end(), send_displs.begin(), 0);
    std::exclusive_scan(recv_counts.begin(), recv_counts.end(), recv_displs.begin(), 0);
    std::vector<SInt> recv_buffer(static_cast<std::size_t>(recv_displs.back()) + recv_counts.back());
    MPI_Alltoallv(
        send_buffer.data(), send_counts.data(), send_displs.data(), KAGEN_MPI_SINT, recv_buffer.data(),
        recv_counts.data(), recv_displs.data(), KAGEN_MPI_SINT, comm);
    send_buffer = {};
    for (std::size_t i = 0; i < recv_buffer.size(); i += 2) {
        degrees[recv_buffer[i] - first] += recv_buffer[i + 1];
    }

    // Walk the block with the number of pins before it. Boundary r is the first vertex with at least the r-th
    // target's pins in front of it; candidates from later blocks are larger, so the minimum over all ranks wins.
    SInt prefix = 0;
    SInt block  = std::accumulate(degrees.begin(), degrees.end(), SInt{0});
    MPI_Exscan(&block, &prefix, 1, KAGEN_MPI_SINT, MPI_SUM, comm);
    if (rank == 0) {
        prefix = 0;
    }
    std::vector<SInt> boundaries(static_cast<std::size_t>(size) + 1, n);
    boundaries.front() = 0;
    PEID cut           = 1;
    for (SInt v = 0; v <= degrees.size(); ++v) {
        while (cut < size && ComputeRange(pins, size, cut).first <= prefix) {
            boundaries[cut++] = first + v;
        }
        if (v < degrees.size()) {
            prefix += degrees[v];
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, boundaries.data(), size + 1, KAGEN_MPI_SINT, MPI_MIN, comm);
    return {boundaries[rank], boundaries[rank + 1]};
}
} // namespace

HmetisHypergraphReader::HmetisHypergraphReader(const std::string& filename) : toker_(filename) {
    std::string_view line;
    while (line.empty()) {
        if (!toker_.ValidPosition()) {
            throw IOError("unexpected end of hMetis input");
        }
        line = Content(SkipWhitespace(toker_.ScanLine()));
    }
    m_                = ScanInteger<SInt>(line);
    n_                = ScanInteger<SInt>(line);
    const auto format = line.empty() ? 0 : ScanInteger<SInt>(line);
    if (!line.empty() || (format != 0 && format != 1 && format != 10 && format != 11)) {
        throw IOError("unsupported hMetis format: expected 0, 1, 10 or 11 with one vertex weight");
    }
    if (m_ == std::numeric_limits<SInt>::max()) {
        throw IOError("hMetis hyperedge count is too large");
    }
    has_edge_weights_   = format % 10 != 0;
    has_vertex_weights_ = format / 10 != 0;
    body_position_      = toker_.Position();
}

Hypergraph HmetisHypergraphReader::Read(const InputGraphConfig& config, const PEID rank, const PEID size) {
    return ReadImpl(config, rank, size, std::nullopt);
}

Hypergraph HmetisHypergraphReader::Read(const InputGraphConfig& config, const MPI_Comm comm) {
    const auto rank = GetCommRank(comm);
    const auto size = GetCommSize(comm);
    if (size == 1) {
        return Read(config, rank, size);
    }
    if (config.distribution == GraphDistribution::ROOT) {
        Hypergraph graph;
        graph.vertex_range = {n_, n_};
        WithCollectiveIO(comm, [&] {
            if (rank == ROOT) {
                graph = Read(config, rank, size);
            }
        });
        return graph;
    }
    return ReadImpl(config, rank, size, comm);
}

Hypergraph HmetisHypergraphReader::ReadImpl(
    const InputGraphConfig& config, const PEID rank, const PEID size, const std::optional<MPI_Comm> comm) {
    if (size <= 0 || rank < 0 || rank >= size) {
        throw IOError("invalid hMetis reader rank/size");
    }
    const bool root    = config.distribution == GraphDistribution::ROOT;
    const bool degrees_requested = !root && config.distribution != GraphDistribution::EXPLICIT && size > 1
                                   && config.hypervertex_distribution == HypergraphVertexDistribution::BALANCE_DEGREES;
    // Degree balancing exchanges vertex degrees between ranks. Chunks read without a communicator (streaming and
    // external memory) balance vertex counts instead.
    const bool degrees = degrees_requested && comm.has_value();
    if (degrees_requested && !comm && rank == 0) {
        std::cerr << "Warning: hMetis degree balancing needs in-memory generation; balancing vertex counts instead\n";
    }
    const bool balance_pins =
        !root && size > 1 && config.hyperedge_distribution == HypergraphEdgeDistribution::BALANCE_PINS;

    auto vertices = ComputeRange(n_, size, rank);
    if (root) {
        vertices = rank == ROOT ? VertexRange{0, n_} : VertexRange{n_, n_};
    } else if (config.distribution == GraphDistribution::EXPLICIT) {
        WithCollectiveIO(comm, [&] {
            const auto distribution = ReadExplicitVertexDistribution(
                config.explicit_distribution_filename, config.explicit_distribution_is_prefix_sum);
            if (distribution.size() != static_cast<std::size_t>(size) + 1 || distribution.front() != 0
                || distribution.back() != n_ || !std::is_sorted(distribution.begin(), distribution.end())) {
                throw IOError("invalid explicit hMetis vertex distribution");
            }
            vertices = {distribution[rank], distribution[rank + 1]};
        });
    }

    // Assign scans by file byte ranges. Ownership is determined by the
    // requested edge and vertex distributions after the record counts are known.
    const SInt length = toker_.Length();
    SInt       begin = body_position_, end = length;
    if (comm) {
        const auto [left, right] = ComputeRange(length - body_position_, size, rank);
        auto align               = [&](const SInt cut) {
            if (cut == body_position_ || cut == length) {
                return cut;
            }
            toker_.Seek(cut - 1);
            toker_.SkipLine();
            return static_cast<SInt>(toker_.Position());
        };
        begin = align(body_position_ + left);
        end   = align(body_position_ + right);
    }
    SInt records = 0;
    ScanRecords(toker_, begin, end, [&](auto, auto) { ++records; });
    const auto record_prefix = Prefixes(records, comm);
    if (record_prefix.back() < m_) {
        throw IOError("unexpected end of hMetis hyperedges");
    }

    const PEID scanner      = comm ? rank : 0;
    const SInt first_record = record_prefix[scanner];
    const PEID first_cut    = comm ? 0 : rank;
    const PEID last_cut     = comm ? size : rank + 1;
    const auto cut_count    = static_cast<std::size_t>(last_cut) - first_cut + 1;
    // The last entry also tracks where the edge records end.
    std::vector<SInt> offsets(cut_count + 1, length);
    std::vector<SInt> targets(cut_count);
    auto              set_targets = [&](const SInt total) {
        for (std::size_t i = 0; i < cut_count; ++i) {
            const auto boundary = first_cut + static_cast<PEID>(i);
            targets[i]          = root ? (boundary == 0 ? 0 : m_)
                                                    : (boundary == size ? total : ComputeRange(total, size, boundary).first);
        }
    };
    set_targets(m_);

    SInt local_pins = 0, local_weights = 0, first_weight_pos = length;
    auto find_cut = [&](std::size_t& cut, const SInt prefix, const SInt position) {
        // The terminal cut always includes trailing empty hyperedges.
        while (cut < cut_count && first_cut + static_cast<PEID>(cut) < size && targets[cut] <= prefix) {
            offsets[cut++] = position;
        }
    };
    WithCollectiveIO(comm, [&] {
        auto        record = first_record;
        std::size_t cut    = 0;
        ScanRecords(toker_, begin, end, [&](const SInt position, const std::string_view line) {
            if (record < m_) {
                if (!balance_pins) {
                    find_cut(cut, record, position);
                }
                if (balance_pins) {
                    ScanEdge(line, n_, has_edge_weights_, [&](SInt) { ++local_pins; });
                }
            } else {
                if (record == m_) {
                    offsets.back() = position;
                }
                const auto content = Content(line);
                if (!content.empty()) {
                    if (!has_vertex_weights_) {
                        throw IOError("extra data after hMetis input");
                    }
                    ScanWeight(content);
                    first_weight_pos = std::min(first_weight_pos, position);
                    ++local_weights;
                }
            }
            ++record;
        });
    });
    const auto weight_prefix = has_vertex_weights_ ? Prefixes(local_weights, comm) : std::vector<SInt>{};
    if (has_vertex_weights_ && weight_prefix.back() != n_) {
        throw IOError("hMetis vertex weight count does not match the header");
    }

    SInt total_pins = local_pins;
    if (balance_pins) {
        const auto pin_prefix = Prefixes(local_pins, comm);
        total_pins            = pin_prefix.back();
        set_targets(total_pins == 0 ? m_ : total_pins);
        if (first_record < m_) {
            auto        record = first_record;
            SInt        pins   = pin_prefix[scanner];
            std::size_t cut    = 0;
            ScanRecords(toker_, begin, std::min(end, offsets.back()), [&](const SInt position, const auto line) {
                find_cut(cut, total_pins == 0 ? record : pins, position);
                if (total_pins != 0) {
                    ScanEdge(line, n_, has_edge_weights_, [&](SInt) { ++pins; });
                }
                ++record;
            });
        }
    }
    Reduce(offsets, MPI_MIN, comm);
    const auto edge_end   = offsets.back();
    const auto edge_begin = std::min(offsets[rank - first_cut], edge_end);
    const auto edge_limit = std::min(offsets[rank - first_cut + 1], edge_end);

    Hypergraph graph;
    WithCollectiveIO(comm, [&] {
        ScanRecords(toker_, edge_begin, edge_limit, [&](auto, const auto line) {
            const auto weight =
                ScanEdge(line, n_, has_edge_weights_, [&](const SInt pin) { graph.hyperedge_pins.push_back(pin); });
            if (has_edge_weights_) {
                graph.hyperedge_weights.push_back(weight);
            }
            graph.hyperedge_offsets.push_back(graph.hyperedge_pins.size());
        });
    });

    if (degrees) {
        if (!balance_pins) {
            total_pins = Prefixes(graph.hyperedge_pins.size(), comm).back();
        }
        vertices = BalanceDegreesCollectively(n_, total_pins, graph.hyperedge_pins, rank, size, *comm);
    }
    graph.vertex_range = vertices;
    if (has_vertex_weights_) {
        const auto weight_offsets = Gather(first_weight_pos, comm);
        if (vertices.first < vertices.second) {
            const auto owner = std::upper_bound(weight_prefix.begin(), weight_prefix.end(), vertices.first)
                               - weight_prefix.begin() - 1;
            auto v = weight_prefix[owner];
            toker_.Seek(weight_offsets[owner]);
            while (v < vertices.second) {
                const auto line = Content(SkipWhitespace(toker_.ScanLine()));
                if (!line.empty()) {
                    if (v >= vertices.first) {
                        graph.vertex_weights.push_back(ScanWeight(line));
                    }
                    ++v;
                }
            }
        }
    }
    return graph;
}

//
// Writer
//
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
    : StandardHypergraphWriter(config, hypergraph, info, rank, size), canonicalize_pins_(canonicalize_pins) {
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
    const auto negative = [](const SSInt weight) { return weight < 0; };
    if (std::any_of(hypergraph_.hyperedge_weights.begin(), hypergraph_.hyperedge_weights.end(), negative)
        || std::any_of(hypergraph_.vertex_weights.begin(), hypergraph_.vertex_weights.end(), negative)) {
        throw IOError("hMetis cannot write negative weights");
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

void HmetisHypergraphWriter::WriteHeader(const std::string& filename, const SInt n, const SInt m) {
    BufferedTextOutput<> out(tag::append, filename);
    out.WriteInt(m).WriteChar(' ').WriteInt(n);
    if (info_.has_edge_weights || info_.has_vertex_weights) {
        out.WriteChar(' ').WriteInt(10 * info_.has_vertex_weights + info_.has_edge_weights);
    }
    out.WriteChar('\n').Flush();
}

bool HmetisHypergraphWriter::WriteBody(const std::string& filename) {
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
    return info_.has_vertex_weights;
}

void HmetisHypergraphWriter::WriteFooter(const std::string& filename) {
    BufferedTextOutput<> out(tag::append, filename);
    for (const auto weight: hypergraph_.vertex_weights)
        out.WriteInt(weight).WriteChar('\n').Flush();
}

} // namespace kagen

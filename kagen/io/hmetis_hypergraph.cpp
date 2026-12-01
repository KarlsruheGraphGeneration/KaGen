#include "kagen/io/hmetis_hypergraph.h"

#include "kagen/definitions.h"
#include "kagen/io/buffered_writer.h"
#include "kagen/tools/utils.h"

#include <bit>
#include <charconv>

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

template <typename Pin>
SSInt ScanEdge(std::string_view line, const SInt n, const bool weighted, Pin visit) {
    line              = Content(line);
    const auto weight = weighted ? ScanInteger<SSInt>(line) : 0;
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
    const auto weight = ScanInteger<SSInt>(line);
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

template <typename ScanPins>
VertexRange BalanceDegrees(
    const SInt n, const SInt pins, const PEID rank, const PEID size, const std::optional<MPI_Comm> comm,
    ScanPins scan_pins) {
    if (pins == 0 || size == 1) {
        return ComputeRange(n, size, rank);
    }
    struct Query {
        SInt prefix;
        SInt index;
    };
    const PEID         first = comm ? 0 : rank;
    const PEID         last  = comm ? size : rank + 1;
    const auto         count = static_cast<std::size_t>(last) - first + 1;
    std::vector<Query> queries;
    std::vector<SInt>  cuts(count, 0);
    for (std::size_t i = 0; i < count; ++i) {
        const auto boundary = first + static_cast<PEID>(i);
        if (boundary == size) {
            cuts[i] = n;
        } else if (const auto target = ComputeRange(pins, size, boundary).first; target != 0) {
            queries.push_back({0, target - 1});
        }
    }

    // The first degree prefix >= target ends just after the (target - 1)th
    // pin in vertex order. Select those pins a byte at a time using only
    // histograms for prefixes that still contain a requested boundary.
    constexpr std::size_t buckets = 256;
    for (int shift = (static_cast<int>(std::bit_width(n)) - 1) / 8 * 8; shift >= 0 && !queries.empty(); shift -= 8) {
        std::vector<SInt> keys;
        for (const auto& query: queries) {
            if (keys.empty() || keys.back() != query.prefix) {
                keys.push_back(query.prefix);
            }
        }
        std::vector<SInt> histogram(keys.size() * buckets, 0);
        scan_pins([&](const SInt pin) {
            const SInt key = (pin >> shift) & ~SInt{buckets - 1};
            const auto it  = std::lower_bound(keys.begin(), keys.end(), key);
            if (it != keys.end() && *it == key) {
                histogram[(it - keys.begin()) * buckets + ((pin >> shift) % buckets)]++;
            }
        });
        Reduce(histogram, MPI_SUM, comm);
        std::size_t key = 0;
        for (auto& query: queries) {
            while (query.prefix != keys[key]) {
                ++key;
            }
            const auto* counts = histogram.data() + key * buckets;
            SInt        bucket = 0;
            while (query.index >= counts[bucket]) {
                query.index -= counts[bucket++];
            }
            query.prefix = (query.prefix | bucket) << (shift == 0 ? 0 : 8);
        }
    }
    std::size_t selected = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto boundary = first + static_cast<PEID>(i);
        if (boundary < size && ComputeRange(pins, size, boundary).first != 0) {
            cuts[i] = queries[selected++].prefix + 1;
        }
    }
    return {cuts[rank - first], cuts[rank - first + 1]};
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
    const bool degrees = !root && config.distribution != GraphDistribution::EXPLICIT && size > 1
                         && config.hypervertex_distribution == HypergraphVertexDistribution::BALANCE_DEGREES;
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
                if (!comm || balance_pins) {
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
        if (comm && !balance_pins) {
            total_pins = Prefixes(graph.hyperedge_pins.size(), comm).back();
        }
        vertices = BalanceDegrees(n_, total_pins, rank, size, comm, [&](auto visit) {
            if (comm) {
                std::for_each(graph.hyperedge_pins.begin(), graph.hyperedge_pins.end(), visit);
            } else {
                ScanRecords(toker_, body_position_, edge_end, [&](auto, const auto line) {
                    ScanEdge(line, n_, has_edge_weights_, visit);
                });
            }
        });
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

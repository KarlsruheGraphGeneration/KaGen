#include "kagen/io/hmetis_hypergraph.h"
#include "kagen/tools/utils.h"

#include <charconv>
#include <numeric>

namespace kagen {
namespace {
std::string_view Trim(std::string_view line) {
    const auto begin = line.find_first_not_of(" \t\r");
    if (begin == std::string_view::npos)
        return {};
    const auto end = line.find_last_not_of(" \t\r");
    return line.substr(begin, end - begin + 1);
}

std::string_view Content(std::string_view line) {
    return Trim(line.substr(0, line.find('%')));
}

std::string_view ReadRecord(MappedFileToker& toker, bool skip_empty) {
    while (toker.ValidPosition()) {
        const auto line = Trim(toker.ScanLine());
        if (!line.empty() && line.front() == '%')
            continue;
        const auto content = Content(line);
        if (skip_empty && content.empty())
            continue;
        return content;
    }
    throw IOError("unexpected end of hMetis input");
}

template <typename Integer>
Integer ScanInteger(std::string_view& line) {
    line = Trim(line);
    if (line.empty())
        throw IOError("missing integer in hMetis input");
    Integer value;
    const auto [end, error] = std::from_chars(line.data(), line.data() + line.size(), value);
    if (error != std::errc{} || (end != line.data() + line.size() && *end != ' ' && *end != '\t')) {
        throw IOError("invalid or overflowing integer in hMetis input");
    }
    line.remove_prefix(end - line.data());
    line = Trim(line);
    return value;
}

SInt ScanPin(std::string_view& line, const SInt n) {
    const auto pin = ScanInteger<SInt>(line);
    if (pin == 0 || pin > n)
        throw IOError("hMetis vertex ID is outside [1, n]");
    return pin - 1;
}

VertexRange BalancedByPrefix(const std::vector<SInt>& offsets, PEID rank, PEID size) {
    const SInt count = offsets.size() - 1;
    if (offsets.back() == 0)
        return ComputeRange(count, size, rank);
    const auto [begin, end] = ComputeRange(offsets.back(), size, rank);
    auto boundary           = [&](SInt target) {
        return static_cast<SInt>(std::lower_bound(offsets.begin(), offsets.end(), target) - offsets.begin());
    };
    return {rank == 0 ? 0 : boundary(begin), rank + 1 == size ? count : boundary(end)};
}
} // namespace

HmetisHypergraphReader::HmetisHypergraphReader(const std::string& filename) : toker_(filename) {
    auto line         = ReadRecord(toker_, true);
    m_                = ScanInteger<SInt>(line);
    n_                = ScanInteger<SInt>(line);
    const auto format = line.empty() ? 0 : ScanInteger<SInt>(line);
    if (!line.empty() || (format != 0 && format != 1 && format != 10 && format != 11)) {
        throw IOError("unsupported hMetis format: expected 0, 1, 10 or 11 with one vertex weight");
    }
    if (m_ == std::numeric_limits<SInt>::max())
        throw IOError("hMetis hyperedge count is too large");
    has_edge_weights_   = format % 10 != 0;
    has_vertex_weights_ = format / 10 != 0;
    body_position_      = toker_.Position();
}

GraphType HmetisHypergraphReader::Type() const {
    return GraphType::HYPERGRAPH;
}
GraphReader::GraphSize HmetisHypergraphReader::ReadSize() {
    return {n_, m_};
}

void HmetisHypergraphReader::BuildIndex(const bool degrees) {
    if (indexed_ && (!degrees || !degree_offsets_.empty()))
        return;
    indexed_ = false;
    edge_positions_.clear();
    pin_offsets_ = {0};
    degree_offsets_.clear();
    if (degrees) {
        if (n_ >= degree_offsets_.max_size())
            throw IOError("hMetis degree index is too large");
        degree_offsets_.resize(n_ + 1, 0);
    }
    toker_.Seek(body_position_);
    for (SInt e = 0; e < m_; ++e) {
        edge_positions_.push_back(toker_.Position());
        auto line = ReadRecord(toker_, false);
        if (has_edge_weights_)
            ScanInteger<SSInt>(line);
        SInt pins = pin_offsets_.back();
        while (!line.empty()) {
            const auto pin = ScanPin(line, n_);
            if (pins == std::numeric_limits<SInt>::max())
                throw IOError("hMetis pin count overflows");
            ++pins;
            if (degrees)
                ++degree_offsets_[pin + 1];
        }
        pin_offsets_.push_back(pins);
    }
    vertex_weights_position_ = toker_.Position();
    if (has_vertex_weights_) {
        for (SInt v = 0; v < n_; ++v) {
            auto line = ReadRecord(toker_, true);
            ScanInteger<SSInt>(line);
            if (!line.empty())
                throw IOError("hMetis requires one weight per vertex line");
        }
    }
    while (toker_.ValidPosition()) {
        if (!Content(toker_.ScanLine()).empty())
            throw IOError("extra data after hMetis input");
    }
    if (degrees)
        std::partial_sum(degree_offsets_.begin(), degree_offsets_.end(), degree_offsets_.begin());
    indexed_ = true;
}

Hypergraph HmetisHypergraphReader::ReadSlice(const VertexRange vertices, const VertexRange hyperedges) {
    BuildIndex(false);
    if (vertices.first > vertices.second || vertices.second > n_ || hyperedges.first > hyperedges.second
        || hyperedges.second > m_) {
        throw IOError("invalid hMetis input range");
    }
    Hypergraph graph;
    graph.vertex_range = vertices;
    for (SInt e = hyperedges.first; e < hyperedges.second; ++e) {
        toker_.Seek(edge_positions_[e]);
        auto line = ReadRecord(toker_, false);
        if (has_edge_weights_)
            graph.hyperedge_weights.push_back(ScanInteger<SSInt>(line));
        while (!line.empty())
            graph.hyperedge_pins.push_back(ScanPin(line, n_));
        graph.hyperedge_offsets.push_back(graph.hyperedge_pins.size());
    }
    if (has_vertex_weights_) {
        toker_.Seek(vertex_weights_position_);
        for (SInt v = 0; v < vertices.second; ++v) {
            auto       line   = ReadRecord(toker_, true);
            const auto weight = ScanInteger<SSInt>(line);
            if (v >= vertices.first)
                graph.vertex_weights.push_back(weight);
        }
    }
    return graph;
}

Graph HmetisHypergraphReader::Read(SInt, SInt, SInt, GraphRepresentation) {
    throw IOError("hMetis input is a hypergraph; use ReadHypergraph");
}

Hypergraph HmetisHypergraphReader::ReadHypergraph(const InputGraphConfig& config, const PEID rank, const PEID size) {
    if (size <= 0 || rank < 0 || rank >= size)
        throw IOError("invalid hMetis reader rank/size");
    const bool balanced =
        config.distribution != GraphDistribution::ROOT && config.distribution != GraphDistribution::EXPLICIT;
    BuildIndex(balanced && config.hypervertex_distribution == HypergraphVertexDistribution::BALANCE_DEGREES);
    if (config.distribution == GraphDistribution::ROOT) {
        return ReadSlice(
            rank == 0 ? VertexRange{0, n_} : VertexRange{n_, n_}, rank == 0 ? VertexRange{0, m_} : VertexRange{m_, m_});
    }
    auto vertices = ComputeRange(n_, size, rank);
    if (config.distribution == GraphDistribution::EXPLICIT) {
        const auto distribution = ReadExplicitVertexDistribution(
            config.explicit_distribution_filename, config.explicit_distribution_is_prefix_sum);
        if (distribution.size() != static_cast<std::size_t>(size) + 1 || distribution.front() != 0
            || distribution.back() != n_ || !std::is_sorted(distribution.begin(), distribution.end())) {
            throw IOError("invalid explicit hMetis vertex distribution");
        }
        vertices = {distribution[rank], distribution[rank + 1]};
    } else if (config.hypervertex_distribution == HypergraphVertexDistribution::BALANCE_DEGREES) {
        vertices = BalancedByPrefix(degree_offsets_, rank, size);
    }
    const auto hyperedges = config.hyperedge_distribution == HypergraphEdgeDistribution::BALANCE_PINS
                                ? BalancedByPrefix(pin_offsets_, rank, size)
                                : ComputeRange(m_, size, rank);
    return ReadSlice(vertices, hyperedges);
}

SInt HmetisHypergraphReader::FindNodeByEdge(SInt) {
    throw IOError("hyperedges have no tail vertex; use ReadHypergraph");
}
} // namespace kagen

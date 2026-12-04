#include "kagen/generators/path/path_directed.h"

#include "kagen/sampling/spooky/spooky.h"

#include <cmath>
#include <cstdint>

#ifdef KAGEN_XXHASH_FOUND
    #include "kagen/tools/random_permutation.h"
#endif // KAGEN_XXHASH_FOUND

namespace kagen {

std::unique_ptr<Generator>
PathDirectedFactory::Create(const PGeneratorConfig& config, const PEID rank, const PEID size) const {
    return std::make_unique<PathDirected>(config, rank, size);
}

PGeneratorConfig PathDirectedFactory::NormalizeParameters(PGeneratorConfig config, PEID, PEID, bool) const {
#ifndef KAGEN_XXHASH_FOUND
    if (config.permute) {
        throw ConfigurationError("path permutation requires xxHash, but build was configured without xxHash");
    }
#endif // KAGEN_XXHASH_FOUND
    // p == 0 means "not set" and keeps every edge (see PathEdgeProbability()).
    if (!std::isfinite(config.p) || config.p < 0.0 || config.p > 1.0) {
        throw ConfigurationError("edge probability p must be in (0, 1]");
    }
    config.p = PathEdgeProbability(config);
    return config;
}

LPFloat PathEdgeProbability(const PGeneratorConfig& config) {
    return config.p == 0.0 ? 1.0 : config.p;
}

PathDirected::PathDirected(const PGeneratorConfig& config, const PEID rank, const PEID size)
    : config_(config),
      rank_(rank),
      size_(size) {}

void PathDirected::GenerateEdgeList() {
    if (config_.n <= 1) {
        return;
    }

#ifdef KAGEN_XXHASH_FOUND
    auto permutator = random_permutation::FeistelPseudoRandomPermutation::buildPermutation(config_.n - 1, 0);
#endif // KAGEN_XXHASH_FOUND

    // all PE get n / size nodes
    // the first n modulo size PEs obtain one additional node.
    const SInt nodes_per_pe                = config_.n / size_;
    const PEID num_pe_with_additional_node = config_.n % size_;
    const bool has_pe_additional_node      = rank_ < num_pe_with_additional_node;
    const SInt begin_nodes                 = std::min(num_pe_with_additional_node, rank_) + rank_ * nodes_per_pe;
    const SInt end_nodes                   = begin_nodes + nodes_per_pe + has_pe_additional_node;
    // this is an exclusive range
    SetVertexRange(begin_nodes, end_nodes);

    // Keep an edge if its 64-bit hash falls below p * 2^64: one hash per edge instead of reseeding an RNG.
    // SpookyHash::Hash64 is used directly since sampling::Spooky::hash() only yields 32 bits on non-x86 platforms.
    const LPFloat p              = PathEdgeProbability(config_);
    const bool    keep_all_edges = p >= 1.0;
    const double  threshold      = p * 0x1p64;
    const auto    keep_edge      = [&](const SInt source) {
        const std::uint64_t hash =
            SpookyHash::Hash64(&source, sizeof(source), static_cast<std::uint64_t>(config_.seed));
        return static_cast<double>(hash) < threshold;
    };

    for (SInt i = begin_nodes; i < end_nodes; ++i) {
        const auto [j, is_valid] = [&]() -> std::pair<SInt, bool> {
#ifdef KAGEN_XXHASH_FOUND
            if (config_.permute) {
                SInt j = (permutator.finv(i) + 1) % config_.n;
                return std::make_pair(permutator.f(j), j != 0 || config_.periodic);
            }
#endif // KAGEN_XXHASH_FOUND

            const SInt j = (i + 1) % config_.n;
            return std::make_pair(j, j != 0 || config_.periodic);
        }();

        // Every vertex has at most one out-edge, so the source identifies the edge independently of the number of PEs.
        if (is_valid && (keep_all_edges || keep_edge(i))) {
            PushEdge(i, j);
        }
    }
}

} // namespace kagen

#include "kagen/edgeweight_generators/hashing_based_generator.h"

#include "kagen/context.h"
#include "kagen/kagen.h"

#include <array>

#ifdef KAGEN_XXHASH_FOUND
    #include "xxhash.h"
#else // KAGEN_XXHASH_FOUND
    #include <stdexcept>
#endif // KAGEN_XXHASH_FOUND

namespace kagen {
HashingBasedEdgeWeightGenerator::HashingBasedEdgeWeightGenerator(EdgeWeightConfig config, VertexRange vertex_range)
    : PerEdgeWeightGenerator(vertex_range),
      config_(config) {}

SSInt HashingBasedEdgeWeightGenerator::GenerateEdgeWeight(SInt u, SInt v) {
#ifdef KAGEN_XXHASH_FOUND
    if (u > v) {
        std::swap(u, v);
    }
    std::array<SInt, 2> buf{u, v};
    return HashToWeight(XXH64(buf.data(), sizeof(buf), 0));
#else  // KAGEN_XXHASH_FOUND
    ((void)u);
    ((void)v);
    throw std::runtime_error("xxHash is required for hashing based edge weights");
#endif // KAGEN_XXHASH_FOUND
}

SSInt HashingBasedEdgeWeightGenerator::GenerateHyperedgeWeight(const Hypergraph& hypergraph, const SInt e) {
#ifdef KAGEN_XXHASH_FOUND
    // Sum of per-pin hashes plus the pin count, hashed again.
    std::array<SInt, 2> buf{0, 0};
    const auto          add_pin = [&](const SInt pin) {
        buf[0] += XXH64(&pin, sizeof(pin), 0);
        ++buf[1];
    };

    if (e + 1 < hypergraph.hyperedge_offsets.size()) {
        for (SInt i = hypergraph.hyperedge_offsets[e]; i < hypergraph.hyperedge_offsets[e + 1]; ++i) {
            add_pin(hypergraph.hyperedge_pins[i]);
        }
    }
    if (e + 1 < hypergraph.hyperedge_range_offsets.size()) {
        for (SInt r = hypergraph.hyperedge_range_offsets[e]; r < hypergraph.hyperedge_range_offsets[e + 1]; ++r) {
            for (SInt pin = hypergraph.hyperedge_ranges[r].begin; pin < hypergraph.hyperedge_ranges[r].end; ++pin) {
                add_pin(pin);
            }
        }
    }

    return HashToWeight(XXH64(buf.data(), sizeof(buf), 0));
#else  // KAGEN_XXHASH_FOUND
    ((void)hypergraph);
    ((void)e);
    throw std::runtime_error("xxHash is required for hashing based edge weights");
#endif // KAGEN_XXHASH_FOUND
}

SSInt HashingBasedEdgeWeightGenerator::HashToWeight(const SInt hash) const {
    const SInt range = config_.weight_range_end - config_.weight_range_begin;
#if defined(__SIZEOF_INT128__)
    const SInt hash_in_range = (static_cast<__uint128_t>(hash) * range >> 64);
#else
    const SInt hash_in_range = hash % range;
#endif
    return hash_in_range + config_.weight_range_begin;
}
} // namespace kagen

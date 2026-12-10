#pragma once

#include "kagen/context.h"
#include "kagen/kagen.h"
#include "kagen/tools/mersenne.h"
#include "kagen/tools/rng_wrapper.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <unordered_set>
#include <vector>

namespace kagen {
//! Ensure room for `needed` elements with geometric growth, so repeated appends stay amortized O(1).
template <typename T>
void ReserveForAppend(std::vector<T>& vector, const std::size_t needed) {
    if (needed > vector.capacity()) {
        vector.reserve(std::max(needed, vector.capacity() + vector.capacity() / 2));
    }
}

/**
 * Checks ```random_radius`` flag of @link PGeneratorConfig
 */
double getSampledOrConstantRadius(
    const PGeneratorConfig& config, SInt identifier, double actual_lower_bound, double actual_upper_bound,
    RNGWrapper<>& rng);

double
SampleHyperedgeRadius(const PGeneratorConfig& config, double lower_bound, double upper_bound, Mersenne& mersenne);

double EuclideanRadiusForExpectedHyperedgeSize(SInt expected_size, SInt num_vertices);
double ExpectedHyperedgeSizeForEuclideanRadius(double radius, SInt num_vertices);

double SampleHyperedgeRadiusFromUniform(
    const PGeneratorConfig& config, double uniform_random, double lower_bound, double upper_bound);

bool RandomRadiusChecks(PGeneratorConfig& config);

PinRange getRandomPinRange(SInt target_cell_size, SInt range_size, SInt target_cell_offset, Mersenne& mersenne);

double QuantileOrConstantHyperedgeRadius(const PGeneratorConfig& config);

template <typename RNG>
void FloydSampleGeometricAppend(
    const SInt universe_offset, const SInt universe_size, const SInt sample_size, RNG& rng, std::vector<SInt>& out,
    std::unordered_set<SInt>& selected) {
    if (sample_size > universe_size) {
        throw ConfigurationError("Cannot sample more pins than available vertices");
    }
    selected.clear();

    if (selected.bucket_count() < sample_size * 2) {
        selected.reserve(static_cast<std::size_t>(sample_size) * 2);
    }

    if (sample_size == 0) {
        return;
    }

    if (sample_size <= 32) {
        std::array<SInt, 32> local;
        SInt                 count = 0;

        while (count < sample_size) {
            const long double x = std::min<long double>(
                static_cast<long double>(rng.GenerateCanonicalDoubleStream()), std::nextafter(1.0L, 0.0L));

            const SInt candidate = universe_offset + static_cast<SInt>(x * static_cast<long double>(universe_size));

            bool duplicate = false;
            for (SInt i = 0; i < count; ++i) {
                if (local[i] == candidate) {
                    duplicate = true;
                    break;
                }
            }

            if (!duplicate) {
                local[count++] = candidate;
            }
        }

        out.insert(out.end(), local.begin(), local.begin() + count);
        return;
    }

    const SInt start = universe_size - sample_size;

    for (SInt j = start; j < universe_size; ++j) {
        const long double x = std::min<long double>(
            static_cast<long double>(rng.GenerateCanonicalDoubleStream()), std::nextafter(1.0L, 0.0L));

        const SInt t = static_cast<SInt>(x * static_cast<long double>(j + 1));

        const SInt candidate = universe_offset + t;
        const SInt fallback  = universe_offset + j;

        selected.insert(selected.contains(candidate) ? fallback : candidate);
    }

    out.insert(out.end(), selected.begin(), selected.end());
}

double ExpectedSquaredHyperedgeRadius(double lower, double upper, double alpha);
//! Supremum of ExpectedSquaredHyperedgeRadius over alpha > 0 (attained as alpha -> 0).
double MaxExpectedSquaredHyperedgeRadius(double lower, double upper);
double SolveRadiusExponentForExpectedPins(double target_e_r2, double lower, double upper);

double SolveHyperbolicRadiusExponentForExpectedPins(const PGeneratorConfig& config);

enum class CellBallRelation : std::uint8_t { INSIDE, PARTIAL, OUTSIDE };
} // namespace kagen
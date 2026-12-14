#pragma once

#include "kagen/generators/generator.h"
#include "kagen/hypergraph/debug_logger_erdos.h"
#include "kagen/hypergraph/hypergraph_utils.h"
#include "kagen/kagen.h"
#include "kagen/sampling/hash.hpp"
#include "kagen/tools/big_integer.h"
#include "kagen/tools/flat_hash_set.h"
#include "kagen/tools/mersenne.h"
#include "kagen/tools/rng_wrapper.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <optional>
#include <vector>

namespace kagen {

// 128-bit intermediate for overflow-free products of 64-bit counts (GCC/Clang extension).
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
using UInt128 = unsigned __int128;
#pragma GCC diagnostic pop

// Communication-free random access to one jointly consistent sample of the
// order statistics of n independent U(0, 1) variables.
//
// The recursive construction samples the middle order statistic conditional
// on its two enclosing order statistics, a scaled Beta variate. Randomness is keyed by the interval,
// so every PE reconstructs the same value without storing or communicating the
// complete rank vector.
class SortedUniformOrderStatistics {
public:
    SortedUniformOrderStatistics(SInt count, std::uint64_t seed);

    long double Ascending(SInt position) const;
    long double Descending(SInt position) const;

    void FillAscending(SInt begin, SInt end, std::vector<long double>& values) const;

    void FillDescending(SInt begin, SInt end, std::vector<long double>& values) const;

    SInt size() const {
        return count_;
    }

private:
    void FillAscendingRecursive(
        SInt node_begin, SInt node_end, long double lower, long double upper, SInt requested_begin, SInt requested_end,
        std::vector<long double>& values) const;

    long double SampleNodeValue(SInt begin, SInt end, long double lower, long double upper) const;

    std::uint64_t NodeKey(SInt begin, SInt end) const;

    SInt          count_;
    std::uint64_t seed_;
};

using CountInt         = BigInteger;
using FloydScratchSet  = FlatHashSet64;
using HyperedgeSeenSet = FlatHashSet64;

constexpr unsigned long long kCountSeedMultiplier    = 999999ULL;
constexpr unsigned long long kRankSeedMultiplier     = 104729ULL;
constexpr unsigned long long kEdgeSeedMultiplier     = 1234567ULL;
constexpr unsigned long long kEdgeRankSeedMultiplier = 932456ULL;
constexpr unsigned long long kGNMCountSeedMultiplier = 7919ULL;
constexpr std::size_t        kFNVOffsetBasis         = 1469598103934665603ULL;
constexpr std::size_t        kFNVPrime               = 1099511628211ULL;

inline std::uint64_t FingerprintPins(const std::vector<SInt>& pins) {
    std::uint64_t hash_value = kFNVOffsetBasis;

    for (const SInt value: pins) {
        hash_value ^= static_cast<std::uint64_t>(value);
        hash_value *= kFNVPrime;
    }

    return hash_value;
}

long double LogBinomialApprox(SInt n, SInt k);

struct LogBinomCache {
    SInt fixed_k = -1;

    long double log_k_factorial = 0.0L;
    long double inv_k;

    // Fixed rank-local interval tails.
    bool        range_initialized = false;
    SInt        range_n           = 0;
    SInt        range_begin       = 0;
    SInt        range_end         = 0;
    long double log_begin_tail    = -std::numeric_limits<long double>::infinity();
    long double log_end_tail      = -std::numeric_limits<long double>::infinity();

#ifdef KAGEN_USE_LOGBINOM_CURSOR_CACHE
    bool        get_cursor_initialized = false;
    SInt        get_cursor_x           = 0;
    long double get_cursor_value       = -std::numeric_limits<long double>::infinity();
#endif

    explicit LogBinomCache(const SInt k = -1, [[maybe_unused]] const std::size_t expected_size = 4096) : fixed_k(k) {
        log_k_factorial = std::lgammal(static_cast<long double>(fixed_k) + 1.0L);

        inv_k = 1.0L / static_cast<long double>(fixed_k);
    }

    long double EvaluateDirect(const SInt x) const {
        if (x < fixed_k) {
            return -std::numeric_limits<long double>::infinity();
        }

        if (fixed_k <= 32) {
            return LogBinomialSmallKFast(x);
        }

        return LogBinomialApprox(x, fixed_k);
    }

    long double LogBinomialSmallKFast(const SInt n) const {
        long double result = -log_k_factorial;

        for (SInt i = 0; i < fixed_k; ++i) {
            result += std::log(static_cast<long double>(n - i));
        }

        return result;
    }

    long double LogBinomialRatioSmallK(const SInt x, const SInt anchor_x) const {
        assert(x >= fixed_k);
        assert(anchor_x >= fixed_k);

        /*
         * log(C(x,k) / C(anchor_x,k))
         *
         *   = sum_i log((x-i)/(anchor_x-i))
         *   = sum_i log(1 + (x-anchor_x)/(anchor_x-i)).
         *
         * In the minimum sampler x <= anchor_x, so each term is
         * nonpositive.
         */
        const long double difference = static_cast<long double>(x) - static_cast<long double>(anchor_x);

        long double result = 0.0L;

        for (SInt i = 0; i < fixed_k; ++i) {
            const long double denominator = static_cast<long double>(anchor_x - i);

            result += std::log1pl(difference / denominator);
        }

        return result;
    }

    long double StepBackward(const SInt x, const long double value) const {
        assert(x >= fixed_k);
        assert(x > 0);

        // C(k - 1, k) = 0.
        if (x == fixed_k) {
            return -std::numeric_limits<long double>::infinity();
        }

        // log C(x - 1, k)
        // = log C(x, k) + log((x - k) / x)
        return value + std::log1pl(-static_cast<long double>(fixed_k) / static_cast<long double>(x));
    }

    long double StepForward(const SInt x, const long double value) const {
        assert(x >= fixed_k);

        // log C(x + 1, k)
        // = log C(x, k) + log((x + 1) / (x + 1 - k))
        return value + std::log1pl(static_cast<long double>(fixed_k) / static_cast<long double>(x + 1 - fixed_k));
    }

    long double Get(const SInt x, const SInt /*k*/) {
#ifdef KAGEN_USE_LOGBINOM_CURSOR_CACHE
        return GetCached(x);
#else
        return EvaluateDirect(x);
#endif
    }
#ifdef KAGEN_USE_LOGBINOM_CURSOR_CACHE
    long double GetCached(const SInt target_x) {
        constexpr SInt kMaxRecurrenceDistance = 16;

        if (target_x < fixed_k) {
            return -std::numeric_limits<long double>::infinity();
        }

        if (!get_cursor_initialized) {
            get_cursor_value       = EvaluateDirect(target_x);
            get_cursor_x           = target_x;
            get_cursor_initialized = true;

            return get_cursor_value;
        }

        if (target_x == get_cursor_x) {
            return get_cursor_value;
        }

        const SInt distance = target_x > get_cursor_x ? target_x - get_cursor_x : get_cursor_x - target_x;

        if (distance > kMaxRecurrenceDistance) {
            get_cursor_value = EvaluateDirect(target_x);
            get_cursor_x     = target_x;

            return get_cursor_value;
        }

        while (get_cursor_x < target_x) {
            get_cursor_value = StepForward(get_cursor_x, get_cursor_value);
            ++get_cursor_x;
        }

        while (get_cursor_x > target_x) {
            get_cursor_value = StepBackward(get_cursor_x, get_cursor_value);
            --get_cursor_x;
        }

        return get_cursor_value;
    }
#endif
    void InitializeRange(const SInt n, const SInt local_begin, const SInt local_end) {
        if (local_begin >= local_end) {
            throw ConfigurationError("LogBinomCache requires a nonempty local minimum range");
        }

        range_n     = n;
        range_begin = local_begin;
        range_end   = local_end;

        log_begin_tail = Get(n - local_begin, fixed_k);

        log_end_tail =
            n - local_end >= fixed_k ? Get(n - local_end, fixed_k) : -std::numeric_limits<long double>::infinity();

        range_initialized = true;
    }
};

struct HyperERPartitionRange {
    SInt begin;
    SInt end;
};

HyperERPartitionRange AssignPartitionsToPE(SInt num_partitions, PEID rank, PEID size);

inline std::size_t ComputeLogBinomCacheSize(const SInt local_m, const SInt local_min_begin, const SInt local_min_end) {
    constexpr std::size_t kMaximumInitialSize = 1U << 16;

    if (local_m <= 0 || local_min_begin >= local_min_end) {
        return 0;
    }

    const auto search_width = static_cast<std::uint64_t>(local_min_end - local_min_begin);

    return static_cast<std::size_t>(std::min<std::uint64_t>(search_width, kMaximumInitialSize));
}

bool ExpectedCountIsNegligible(double expected_m_k);

long double LogDifferenceOfExponentials(long double log_larger, long double log_smaller);

long double LogAdd(long double log_a, long double log_b);

long double MinRangeMassApproxCached(SInt begin, SInt end, SInt n, SInt k, LogBinomCache& cache);

SInt FindMinBoundaryByMass(SInt n, SInt k, SInt rank, SInt size);

CountInt BinomialExact(SInt n, SInt k);

CountInt MinRangeMassExact(SInt begin, SInt end, SInt n, SInt k);

/*
 * Hybrid counts (PGeneratorConfig::hybrid_counts).
 *
 * Hybrid mode never uses arbitrary-precision arithmetic. A count of possible
 * hyperedges is kept exact as an SInt while it fits one (at most 2^64 - 1),
 * computed with 128-bit intermediates. Every edge count is an SInt, so this
 * covers every case in which exactness changes a sampling decision: larger
 * populations exceed every feasible draw and feed nothing but probabilities
 * and Poisson means. They are represented only by their natural logarithm,
 * computed without cancellation.
 */

//! C(n, k) if it fits an SInt, computed exactly with 128-bit intermediates; std::nullopt otherwise.
std::optional<SInt> BinomialIfFitsSInt(SInt n, SInt k);

//! log C(n, k) as a sum of min(k, n - k) terms; relative error about k * 1e-19.
long double LogBinomialAccurate(SInt n, SInt k);

//! log(C(a, q) - C(b, q)) for b < a, via the ratio C(b, q) / C(a, q) and expm1.
long double LogBinomialDifferenceAccurate(SInt a, SInt b, SInt q);

struct HybridCount {
    bool        exact = true;
    SInt        value = 0;                                             // valid if exact
    long double log   = -std::numeric_limits<long double>::infinity(); // valid if !exact
};

//! C(a, q) - C(b, q), where C(b, q) counts as zero for b < q. Exact iff C(a, q) fits an SInt.
HybridCount HybridBinomialDifference(SInt a, SInt b, SInt q);

//! C(n, k) as a hybrid count.
HybridCount HybridBinomial(SInt n, SInt k);

//! Hybrid counterpart of MinRangeMassExact.
HybridCount HybridMinRangeMass(SInt begin, SInt end, SInt n, SInt k);

long double MersenneUniform01(Mersenne& mersenne);

long double BinomSmallExactLD(SInt n, SInt q);

std::vector<SInt> FloydSample(SInt universe_offset, SInt universe_size, SInt sample_size, Mersenne& mersenne);
void              FloydSampleInto(
    SInt universe_offset, SInt universe_size, SInt sample_size, Mersenne& mersenne, std::vector<SInt>& out,
    FloydScratchSet& scratch, std::size_t offset);

class LogBinomialCorrectionState {
public:
    LogBinomialCorrectionState(
        const SInt candidate, const SInt n, const SInt k, const long double candidate_residual,
        const long double k_tail_residual, const SInt local_begin, const SInt local_end)
        : candidate_(candidate),
          candidate_x_(n - (candidate + 1)),
          n_(n),
          k_(k),
          candidate_residual_(candidate_residual),
          k_tail_residual_(k_tail_residual),
          local_begin_(local_begin),
          local_end_(local_end) {
        AssertInvariant();
    }

    long double CandidateResidual() const {
        return candidate_residual_;
    }

    bool HasPredecessor() const {
        return candidate_ > local_begin_;
    }

    long double CurrentPredecessorResidual() const {
        assert(HasPredecessor());
        return PredecessorResidual();
    }

    SInt Candidate() const {
        return candidate_;
    }

    bool CandidateIsAtOrRight() const {
        return candidate_residual_ <= 0.0L;
    }

    bool PredecessorIsAtOrRight() const {
        if (candidate_ == local_begin_) {
            return false;
        }

        return PredecessorResidual() <= 0.0L;
    }

    void MoveLeft() {
        assert(candidate_ > local_begin_);

        candidate_residual_ = PredecessorResidual();

        --candidate_;
        ++candidate_x_;

        AssertInvariant();
    }

    void MoveRight() {
        assert(candidate_ < local_end_ - 1);

        candidate_residual_ = SuccessorResidual();

        ++candidate_;
        --candidate_x_;

        AssertInvariant();
    }

private:
    void AssertInvariant() const {
        assert(local_begin_ < local_end_);
        assert(candidate_ >= local_begin_);
        assert(candidate_ < local_end_);
        assert(candidate_x_ == n_ - (candidate_ + 1));
    }

    long double PredecessorResidual() const {
        if (candidate_x_ < k_) {
            /*
             * candidate_x_ == k - 1.
             * The predecessor has x == k and C(k,k) == 1.
             *
             * Its normalized target residual was computed directly
             * by the caller.
             */
            return k_tail_residual_;
        }

        /*
         * Moving to the predecessor changes x to x + 1:
         *
         * log C(x+1,k)
         *   = log C(x,k)
         *     + log(1 + k/(x+1-k)).
         *
         * The anchor and target terms cancel, so the same recurrence
         * applies to the residual.
         */
        return candidate_residual_
               + std::log1pl(static_cast<long double>(k_) / static_cast<long double>(candidate_x_ + 1 - k_));
    }

    long double SuccessorResidual() const {
        if (candidate_x_ <= k_) {
            /*
             * Moving from x == k to x == k - 1 gives C(x,k) == 0.
             */
            return -std::numeric_limits<long double>::infinity();
        }

        /*
         * Moving to the successor changes x to x - 1:
         *
         * log C(x-1,k)
         *   = log C(x,k)
         *     + log(1 - k/x).
         */
        return candidate_residual_
               + std::log1pl(-static_cast<long double>(k_) / static_cast<long double>(candidate_x_));
    }

    SInt candidate_;
    SInt candidate_x_;
    [[maybe_unused]] SInt n_; // only read in assertions
    SInt k_;

    long double candidate_residual_;

    /*
     * Residual for x == k:
     *
     * log(C(k,k)/begin_tail) - log(target/begin_tail).
     */
    long double k_tail_residual_;

    SInt local_begin_;
    [[maybe_unused]] SInt local_end_; // only read in assertions
};
struct CorrectedMinimumCandidate {
    SInt        candidate;
    long double residual;

    bool        has_predecessor;
    long double predecessor_residual;
};

inline CorrectedMinimumCandidate CorrectMinimumCandidateByRecurrence(
    const SInt initial_candidate, const SInt local_begin, const SInt local_end, const SInt n, const SInt k,
    const long double candidate_residual, const long double k_tail_residual, std::uint64_t* steps) {
    constexpr SInt kMaxLinearCorrections = 8;

    LogBinomialCorrectionState state(
        initial_candidate, n, k, candidate_residual, k_tail_residual, local_begin, local_end);

    SInt corrections = 0;

    while (state.Candidate() > local_begin && state.PredecessorIsAtOrRight()) {
        state.MoveLeft();
        ++corrections;

        if (steps != nullptr) {
            ++(*steps);
        }

        if (corrections >= kMaxLinearCorrections) {
            break;
        }
    }

    while (corrections < kMaxLinearCorrections && state.Candidate() < local_end - 1 && !state.CandidateIsAtOrRight()) {
        state.MoveRight();
        ++corrections;

        if (steps != nullptr) {
            ++(*steps);
        }
    }

    const bool has_predecessor = state.HasPredecessor();

    return {
        .candidate = state.Candidate(),
        .residual  = state.CandidateResidual(),

        .has_predecessor = has_predecessor,

        .predecessor_residual =
            has_predecessor ? state.CurrentPredecessorResidual() : -std::numeric_limits<long double>::infinity(),
    };
}

template <typename Predicate>
inline SInt ResolveMinimumCandidate(
    const SInt candidate, const SInt local_begin, const SInt local_end, Predicate&& at_or_right_of_answer,
    std::uint64_t* steps) {
    /*
     * Verify that candidate is the first position satisfying the monotone
     * predicate.
     */
    const bool candidate_valid = at_or_right_of_answer(candidate);

    const bool predecessor_invalid = candidate == local_begin || !at_or_right_of_answer(candidate - 1);

    if (candidate_valid && predecessor_invalid) {
        return candidate;
    }
    /*
     * Restrict the fallback search to the unresolved side of candidate.
     */
    SInt left;
    SInt right;

    if (!candidate_valid) {
        if (candidate == local_end - 1) {
            throw ConfigurationError(
                "Minimum sampler predicate has no solution "
                "inside the local range");
        }

        left  = candidate + 1;
        right = local_end - 1;
    } else {
        left  = local_begin;
        right = candidate - 1;
    }

    while (left < right) {
        if (steps != nullptr) {
            ++(*steps);
        }

        const SInt mid = left + ((right - left) / 2);

        if (at_or_right_of_answer(mid)) {
            right = mid;
        } else {
            left = mid + 1;
        }
    }
    return left;
}

inline SInt EstimateMinimumCandidate(
    const SInt local_begin, const SInt local_end, const SInt n, const SInt k, const long double log_target_tail,
    const long double log_k_factorial, const long double inv_k) {
    SInt candidate = local_begin;

    const bool estimate_is_usable = std::isfinite(log_target_tail) && std::isfinite(log_k_factorial);

    if (!estimate_is_usable) {
        return candidate;
    }

    const long double inverse_exponent = (log_target_tail + log_k_factorial) * inv_k;

    const long double base_estimate = std::exp(inverse_exponent);

    const long double x_estimate = base_estimate + (0.5L * static_cast<long double>(k - 1));

    const long double s_estimate = static_cast<long double>(n) - 1.0L - x_estimate;

    /*
     * Check floating-point bounds before converting to SInt.
     */
    if (!std::isfinite(s_estimate) || s_estimate <= static_cast<long double>(local_begin)) {
        return local_begin;
    }

    if (s_estimate >= static_cast<long double>(local_end - 1)) {
        return local_end - 1;
    }

    return static_cast<SInt>(std::floor(s_estimate));
}

template <typename RNG>
SInt SampleMinimumImplicitK2(const SInt local_begin, const SInt local_end, const SInt n, RNG& rng, SInt& seed) {
    const SInt draw_seed = sampling::Spooky::hash(seed++);

    const auto raw_u  = rng.GenerateUniform(draw_seed, 0.0L, 1.0L);
    using UniformType = decltype(raw_u);

    const long double u = static_cast<long double>(std::min(raw_u, std::nextafter(UniformType{1}, UniformType{0})));

    const auto choose2 = [](const long double x) {
        return (x * (x - 1.0L)) / 2.0L;
    };

    const long double begin_tail = choose2(static_cast<long double>(n - local_begin));
    const long double end_tail   = (n - local_end >= 2) ? choose2(static_cast<long double>(n - local_end)) : 0.0L;

    const long double target_tail = begin_tail - (u * (begin_tail - end_tail));

    long double x_real = (1.0L + std::sqrt(1.0L + (8.0L * target_tail))) / 2.0L;

    SInt x = static_cast<SInt>(std::floor(x_real));

    SInt s = n - x - 1;
    s      = std::clamp<SInt>(s, local_begin, local_end - 1);

    // Correct possible rounding error.
    while (s > local_begin) {
        const long double prev_tail = choose2(static_cast<long double>(n - s));

        if (prev_tail > target_tail) {
            break;
        }

        --s;
    }

    while (s < local_end - 1) {
        const long double tail = choose2(static_cast<long double>(n - (s + 1)));

        if (tail <= target_tail) {
            break;
        }

        ++s;
    }

    return s;
}

template <typename RNG>
SInt SampleMinimumImplicit(
    const SInt local_begin, const SInt local_end, const SInt n, const SInt k, RNG& rng, SInt& seed,
    LogBinomCache& cache, std::uint64_t* steps = nullptr, std::uint64_t* cache_gets = nullptr) {
    if (k == 2) {
        return SampleMinimumImplicitK2(local_begin, local_end, n, rng, seed);
    }

    if (local_begin >= local_end) {
        throw ConfigurationError("SampleMinimumImplicit requires a nonempty local minimum range");
    }

    /*
     * Draw a target from the exact rank-local tail interval.
     *
     * For a minimum S,
     *
     *     tail(s) = C(n - s, k).
     *
     * The returned minimum is the smallest s for which
     *
     *     C(n - (s + 1), k) <= target_tail.
     */
    const SInt draw_seed = sampling::Spooky::hash(seed++);

    const auto raw_u  = rng.GenerateUniform(draw_seed, 0.0L, 1.0L);
    using UniformType = decltype(raw_u);

    const long double u = static_cast<long double>(std::min(raw_u, std::nextafter(UniformType{1}, UniformType{0})));

    assert(cache.range_initialized);
    assert(cache.fixed_k == k);
    assert(cache.range_n == n);
    assert(cache.range_begin == local_begin);
    assert(cache.range_end == local_end);

    const long double log_begin_tail = cache.log_begin_tail;
    const long double log_end_tail   = cache.log_end_tail;

    /*
     * Normalize all tails by begin_tail.
     *
     * end_ratio = end_tail / begin_tail.
     *
     * local_mass_fraction
     *     = (begin_tail - end_tail) / begin_tail
     *     = 1 - end_ratio.
     */
    const long double local_mass_fraction =
        std::isinf(log_end_tail) && log_end_tail < 0.0L ? 1.0L : -std::expm1l(log_end_tail - log_begin_tail);

    /*
     * target_tail
     *     = begin_tail
     *       - uniform01 * (begin_tail - end_tail)
     *
     * Therefore
     *
     * target_tail / begin_tail
     *     = 1 - uniform01 * local_mass_fraction.
     */
    const long double log_target_ratio = std::log1pl(-u * local_mass_fraction);

    const SInt begin_x = n - local_begin;

    auto normalized_log_binomial = [&](const SInt x) -> long double {
        if (cache_gets != nullptr) {
            ++(*cache_gets);
        }

        return cache.LogBinomialRatioSmallK(x, begin_x);
    };
    auto at_or_right_of_answer = [&](const SInt s) -> bool {
        /*
         * The target was sampled from [end_tail, begin_tail].
         * Consequently, the last local minimum always satisfies the
         * inverse-CDF predicate. Enforce this exact boundary identity instead
         * of recomputing it using independently rounded logarithms.
         */
        if (s == local_end - 1) {
            return true;
        }

        const SInt remaining = n - (s + 1);

        if (remaining < k) {
            return true;
        }

        const long double log_tail_ratio = normalized_log_binomial(remaining);

        return log_tail_ratio <= log_target_ratio;
    };

    /*
     * Approximate inverse:
     *
     *     C(x, k)
     *       = x(x-1)...(x-k+1) / k!
     *       ~= (x - (k-1)/2)^k / k!.
     *
     * Therefore
     *
     *     x ~= exp((log(target) + log(k!)) / k) + (k-1)/2,
     *
     * and because x = n - (s + 1),
     *
     *     s ~= n - 1 - x.
     */
    /*
     * EstimateMinimumCandidate still expects an absolute log-tail value.
     * Reconstruct it only for the coarse approximation.
     */
    const long double log_target_tail_for_estimate = log_begin_tail + log_target_ratio;

    SInt candidate = EstimateMinimumCandidate(
        local_begin, local_end, n, k, log_target_tail_for_estimate, cache.log_k_factorial, cache.inv_k);

    const SInt candidate_x = n - (candidate + 1);

    /*
     * Evaluate the candidate in normalized coordinates:
     *
     *   log_candidate_ratio
     *     = log(C(candidate_x, k) / C(begin_x, k)).
     */
    const long double log_candidate_ratio =
        candidate_x >= k ? normalized_log_binomial(candidate_x) : -std::numeric_limits<long double>::infinity();

    /*
     * residual
     *   = log(candidate_tail / begin_tail)
     *     - log(target_tail / begin_tail)
     *
     * The candidate satisfies the predicate iff residual <= 0.
     */
    const long double candidate_residual = log_candidate_ratio - log_target_ratio;

    /*
     * Residual for x == k.
     *
     * Since C(k,k) == 1:
     *
     *   log(C(k,k) / begin_tail)
     *     = -log_begin_tail.
     */
    const long double k_tail_residual = -log_begin_tail - log_target_ratio;

    const CorrectedMinimumCandidate corrected = CorrectMinimumCandidateByRecurrence(
        candidate, local_begin, local_end, n, k, candidate_residual, k_tail_residual, steps);

    candidate = corrected.candidate;

    const bool candidate_valid = corrected.residual <= 0.0L;

    const bool predecessor_invalid = !corrected.has_predecessor || corrected.predecessor_residual > 0.0L;

    if (candidate_valid && predecessor_invalid) {
        return candidate;
    }

    // Rare fallback.
    // The recurrence could not prove correctness, so perform the exact
    // monotone search using the already-defined predicate.
    return ResolveMinimumCandidate(candidate, local_begin, local_end, at_or_right_of_answer, steps);
}

inline std::pair<SInt, SInt>
HypergeometricSupport(const CountInt& population, const CountInt& successes, const SInt draws) {
    const CountInt failures = population - successes;

    const CountInt lower = std::max(CountInt{0}, CountInt(draws) - failures);

    const CountInt upper = std::min(CountInt(draws), successes);

    return {
        lower.convert_to<SInt>(),
        upper.convert_to<SInt>(),
    };
}

//! Native counterpart for populations that fit an SInt (hybrid counts).
inline std::pair<SInt, SInt> HypergeometricSupport(const SInt population, const SInt successes, const SInt draws) {
    const SInt failures = population - successes;
    return {
        draws > failures ? draws - failures : 0,
        std::min(draws, successes),
    };
}

/*
 * Correctly rounded double of numerator / denominator.
 *
 * The quotient numerator * 2^shift / denominator is computed exactly with 63 or
 * 64 significant bits. A nonzero remainder is folded into its lowest bit (a
 * "sticky" bit), which lies below the rounding position of a double, so the
 * final integer-to-double conversion rounds to nearest exactly as the real
 * ratio would. Ratios below DBL_MIN can be rounded twice by ldexp; the
 * probabilities computed here are far larger.
 */
inline double CountIntRatioToDouble(const CountInt& numerator, const CountInt& denominator) {
    if (denominator <= 0) {
        throw ConfigurationError("CountIntRatioToDouble requires denominator > 0");
    }

    if (numerator <= 0) {
        return 0.0;
    }

    if (numerator >= denominator) {
        return 1.0;
    }

    // numerator / denominator lies in (2^(a-b-1), 2^(a-b+1)) for a = msb(numerator), b = msb(denominator),
    // so scaling by 2^(b-a+63) puts the quotient in (2^62, 2^64).
    const unsigned shift = static_cast<unsigned>(msb(denominator))
                           - static_cast<unsigned>(msb(numerator)) + 63U;

    const CountInt scaled = numerator << shift;

    std::uint64_t quotient = (scaled / denominator).convert_to<std::uint64_t>();
    if (scaled % denominator != 0) {
        quotient |= 1U;
    }

    return std::ldexp(static_cast<double>(quotient), -static_cast<int>(shift));
}

/*
 * Native counterpart for counts that fit an SInt (hybrid counts), with the
 * same rounding. The scaled numerator stays below 2^(msb(denominator) + 64)
 * <= 2^128, so it fits a UInt128.
 */
inline double CountIntRatioToDouble(const SInt numerator, const SInt denominator) {
    if (denominator == 0) {
        throw ConfigurationError("CountIntRatioToDouble requires denominator > 0");
    }

    if (numerator == 0) {
        return 0.0;
    }

    if (numerator >= denominator) {
        return 1.0;
    }

    const auto msb64 = [](const SInt value) {
        return static_cast<unsigned>(std::numeric_limits<SInt>::digits - 1 - std::countl_zero(value));
    };
    const unsigned shift = msb64(denominator) - msb64(numerator) + 63U;

    const UInt128 scaled = static_cast<UInt128>(numerator) << shift;

    std::uint64_t quotient = static_cast<std::uint64_t>(scaled / denominator);
    if (scaled % denominator != 0) {
        quotient |= 1U;
    }

    return std::ldexp(static_cast<double>(quotient), -static_cast<int>(shift));
}

inline long double LogPositiveCountIntApprox(const CountInt& value) {
    if (value <= 0) {
        return -std::numeric_limits<long double>::infinity();
    }

    constexpr unsigned kRetainedBits = 64;

    const unsigned bit_count = msb(value) + 1;
    const unsigned shift     = bit_count > kRetainedBits ? bit_count - kRetainedBits : 0;

    const std::uint64_t top = (value >> shift).convert_to<std::uint64_t>();

    constexpr long double kLogTwo = 0.693147180559945309417232121458176568L;
    return std::log(static_cast<long double>(top)) + static_cast<long double>(shift) * kLogTwo;
}

template <typename RNG>
SInt GenerateBinomialHybrid(
    const CountInt& population, const long double log_population, const long double log_probability, RNG& rng,
    const SInt seed, const char* error_context) {
    if (population < 0) {
        throw ConfigurationError(std::string(error_context) + " binomial population must be nonnegative");
    }

    if (population == 0) {
        return 0;
    }

    if (log_probability == -std::numeric_limits<long double>::infinity()) {
        return 0;
    }

    if (!(log_probability <= 0.0L)) {
        throw ConfigurationError(std::string(error_context) + " binomial probability exceeds one");
    }

    /*
     * std::binomial_distribution performs its internal calculations using
     * binary64 arithmetic. Restrict the native path to trial counts for which
     * consecutive integer values remain exactly representable.
     */
    constexpr std::uint64_t kNativeBinomialLimit = std::numeric_limits<std::uint32_t>::max();

    const CountInt native_limit = kNativeBinomialLimit;

    if (population <= native_limit) {
        const SInt trials = population.convert_to<SInt>();

        const double probability = static_cast<double>(std::exp(log_probability));

        if (probability <= 0.0) {
            return 0;
        }

        return rng.GenerateBinomial(seed, trials, probability);
    }
    return GenerateHugeBinomialCorrectedPoisson(population, log_population, log_probability, rng, seed, error_context);
}

template <typename RNG>
SInt GenerateBinomialHybrid(
    const CountInt& population, const long double log_probability, RNG& rng, const SInt seed,
    const char* error_context) {
    const long double log_population =
        population > 0 ? LogPositiveCountIntApprox(population) : -std::numeric_limits<long double>::infinity();

    return GenerateBinomialHybrid(population, log_population, log_probability, rng, seed, error_context);
}

inline long double TransformCountIntToLongDoubleFast(const CountInt& value) {
    if (value <= 0) {
        return 0.0L;
    }

    constexpr unsigned kRetainedBits = std::numeric_limits<long double>::digits;

    const unsigned bit_count = msb(value) + 1;

    const unsigned shift = bit_count > kRetainedBits ? bit_count - kRetainedBits : 0;

    const std::uint64_t top = (value >> shift).convert_to<std::uint64_t>();

    return std::ldexp(static_cast<long double>(top), static_cast<int>(shift));
}

/*
 * Corrected-Poisson sampler for Binomial(N, p) with huge N and small p, given
 * N as a long double and log(N). Shared by the exact path (N converted from a
 * CountInt) and the hybrid path (N known only through its logarithm).
 */
template <typename RNG>
SInt GenerateBinomialCorrectedPoissonFromLog(
    const long double population_ld, const long double log_population, const long double log_probability, RNG& rng,
    const SInt seed, const char* error_context) {
    if (!std::isfinite(log_probability)) {
        if (log_probability == -std::numeric_limits<long double>::infinity()) {
            return 0;
        }

        throw ConfigurationError(std::string(error_context) + " invalid log probability");
    }

    if (log_probability >= 0.0L) {
        throw ConfigurationError(
            std::string(error_context) + " binomial probability must be below one for huge populations");
    }

    /*
     * Compute
     *
     *     log(mean) = log(N) + log(p)
     *
     * without converting the complete population directly to a native
     * integer.
     */
    const long double log_mean = log_population + log_probability;

    const long double log_denorm_min = std::log(static_cast<long double>(std::numeric_limits<double>::denorm_min()));

    if (log_mean <= log_denorm_min) {
        return 0;
    }

    const long double log_sint_max = std::log(static_cast<long double>(std::numeric_limits<SInt>::max()));

    if (log_mean > log_sint_max) {
        throw ConfigurationError(std::string(error_context) + " expected block count exceeds SInt");
    }

    const double proposal_mean = std::exp(static_cast<double>(log_mean));

    if (!std::isfinite(proposal_mean) || proposal_mean <= 0.0) {
        return 0;
    }

    /*
     * The correction targets Binomial(N, p_eff), where
     *
     *     p_eff = proposal_mean / N.
     *
     * This ensures that the Poisson proposal mean and the corrected
     * binomial mean agree despite the proposal_mean being rounded to
     * binary64 for GeneratePoisson().
     */
    if (!std::isfinite(population_ld) || population_ld <= 0.0L) {
        throw ConfigurationError(std::string(error_context) + " population cannot be represented as long double");
    }

    const long double effective_probability = static_cast<long double>(proposal_mean) / population_ld;

    if (effective_probability <= 0.0L || effective_probability >= 1.0L) {
        /*
         * This path is intended for huge N and small p. A native-sized or
         * dense population should use the native binomial sampler.
         */
        throw ConfigurationError(std::string(error_context) + " corrected-Poisson path requires 0 < p_eff < 1");
    }

    /*
     * For lambda = N p_eff,
     *
     *     R(k + 1) / R(k)
     *       = (N - k) / (N (1 - p_eff)),
     *
     * where R(k) is BinomialPMF(k) / PoissonPMF(k).
     *
     * A maximizing value is ceil(lambda). If lambda is integral, the two
     * adjacent values are both maxima and either is suitable.
     */
    const SInt        ratio_mode                = static_cast<SInt>(std::ceil(static_cast<long double>(proposal_mean)));
    const long double log_one_minus_probability = std::log1pl(-effective_probability);
    auto              log_acceptance_ratio      = [&](const SInt value) -> long double {
        long double log_acceptance = 0.0L;

        if (value > ratio_mode) {
            for (SInt j = ratio_mode; j < value; ++j) {
                /*
                 * log((N-j) / N) - log(1-p_eff)
                 *
                 * Use log1p so that tiny j/N and p_eff are retained.
                 */
                const long double j_over_population = static_cast<long double>(j) / population_ld;

                log_acceptance += std::log1pl(-j_over_population) - log_one_minus_probability;
            }
        } else if (value < ratio_mode) {
            for (SInt j = value; j < ratio_mode; ++j) {
                const long double j_over_population = static_cast<long double>(j) / population_ld;

                /*
                 * Reciprocal of the rightward ratio.
                 */
                log_acceptance += log_one_minus_probability - std::log1pl(-j_over_population);
            }
        }

        /*
         * The exact value is at most zero. Tiny positive values can occur
         * through floating-point roundoff.
         */
        return std::min(0.0L, log_acceptance);
    };

    constexpr SInt kMaximumAttempts = 1'000'000;

    for (SInt attempt = 0; attempt < kMaximumAttempts; ++attempt) {
        const SInt proposal_seed = sampling::Spooky::hash(
            static_cast<unsigned long long>(seed) + (static_cast<unsigned long long>(attempt) * 0x9e3779b97f4a7c15ULL));

        const SInt proposal = rng.GeneratePoisson(proposal_seed, proposal_mean);

        const long double log_acceptance = log_acceptance_ratio(proposal);

        const SInt acceptance_seed = sampling::Spooky::hash(
            static_cast<unsigned long long>(seed) ^ 0xd1b54a32d192ed03ULL
            ^ (static_cast<unsigned long long>(attempt) * 0x94d049bb133111ebULL));

        const long double uniform = std::min<long double>(
            static_cast<long double>(rng.GenerateUniform(acceptance_seed, 0.0, 1.0)), std::nextafter(1.0L, 0.0L));

        const long double acceptance_probability = std::exp(log_acceptance);

        if (uniform <= acceptance_probability) {
            return proposal;
        }
    }

    throw ConfigurationError(std::string(error_context) + " corrected-Poisson binomial sampler exceeded attempt limit");
}

template <typename RNG>
SInt GenerateHugeBinomialCorrectedPoisson(
    const CountInt& population, const long double log_population, const long double log_probability, RNG& rng,
    const SInt seed, const char* error_context) {
    if (population < 0) {
        throw ConfigurationError(std::string(error_context) + " binomial population must be nonnegative");
    }

    if (population == 0) {
        return 0;
    }

    if (!std::isfinite(log_probability)) {
        if (log_probability == -std::numeric_limits<long double>::infinity()) {
            return 0;
        }

        throw ConfigurationError(std::string(error_context) + " invalid log probability");
    }

    if (log_probability >= 0.0L) {
        // p >= 1. CIGAM validation should normally prevent p > 1.
        if (log_probability > 0.0L) {
            throw ConfigurationError(std::string(error_context) + " binomial probability exceeds one");
        }

        if (population > CountInt(std::numeric_limits<SInt>::max())) {
            throw ConfigurationError(std::string(error_context) + " binomial result exceeds SInt");
        }

        return population.convert_to<SInt>();
    }

    const long double population_ld = TransformCountIntToLongDoubleFast(population);

    return GenerateBinomialCorrectedPoissonFromLog(
        population_ld, log_population, log_probability, rng, seed, error_context);
}

/*
 * Native counterparts of GenerateBinomialHybrid for populations that fit an
 * SInt (hybrid counts). They take the same paths as the CountInt versions:
 * below 2^32 the native binomial sampler, above it the corrected Poisson
 * sampler, which a long double feeds exactly (64 significand bits).
 */
template <typename RNG>
SInt GenerateBinomialHybrid(
    const SInt population, const long double log_population, const long double log_probability, RNG& rng,
    const SInt seed, const char* error_context) {
    if (population == 0 || log_probability == -std::numeric_limits<long double>::infinity()) {
        return 0;
    }

    if (!(log_probability <= 0.0L)) {
        throw ConfigurationError(std::string(error_context) + " binomial probability exceeds one");
    }

    if (population <= std::numeric_limits<std::uint32_t>::max()) {
        const double probability = static_cast<double>(std::exp(log_probability));
        return probability <= 0.0 ? 0 : rng.GenerateBinomial(seed, population, probability);
    }

    if (log_probability == 0.0L) {
        return population;
    }

    return GenerateBinomialCorrectedPoissonFromLog(
        static_cast<long double>(population), log_population, log_probability, rng, seed, error_context);
}

template <typename RNG>
SInt GenerateBinomialHybrid(
    const SInt population, const long double log_probability, RNG& rng, const SInt seed, const char* error_context) {
    const long double log_population =
        population > 0 ? std::log(static_cast<long double>(population)) : -std::numeric_limits<long double>::infinity();

    return GenerateBinomialHybrid(population, log_population, log_probability, rng, seed, error_context);
}

std::vector<double> ReadNumericLines(const std::string& filename, const std::string& error_message);
// Fast approximate Boltzmann-style sampler for HGNM pin-budget size counts.
class BoltzmannPinBudgetSizeCountSampler {
public:
    BoltzmannPinBudgetSizeCountSampler(SInt m, SInt lower, SInt upper, SInt pin_budget)
        : m_(m),
          lower_(lower),
          d_(upper - lower),
          r_(pin_budget - (lower * m)) {}

    std::unordered_map<SInt, SInt> Sample() {
        if (r_ == 0) {
            return {{lower_, m_}};
        }

        if (r_ == d_ * m_) {
            return {{lower_ + d_, m_}};
        }
        const auto probs = BuildProbabilities();

        if (r_ == d_ * m_) {
            return {{lower_ + d_, m_}};
        }

        const SInt        active_d = static_cast<SInt>(probs.size()) - 1;
        std::vector<SInt> counts(probs.size(), 0);

        SInt edges_sum = 0;
        SInt pins_sum  = 0;

        std::vector<std::pair<long double, SInt>> fractional;
        fractional.reserve(probs.size());

        for (SInt t = 0; t <= active_d; ++t) {
            const long double exact = static_cast<long double>(m_) * probs[t];
            const SInt        base  = static_cast<SInt>(std::floor(exact));

            counts[t] = base;
            edges_sum += base;
            pins_sum += base * t;

            fractional.emplace_back(exact - static_cast<long double>(base), t);
        }

        std::sort(fractional.begin(), fractional.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

        for (SInt i = 0; edges_sum < m_; ++i) {
            const SInt t = fractional[i % fractional.size()].second;
            ++counts[t];
            ++edges_sum;
            pins_sum += t;
        }

        Repair(counts, edges_sum, pins_sum, active_d);

        std::unordered_map<SInt, SInt> size_counts;

        for (SInt t = 0; t <= active_d; ++t) {
            if (counts[t] > 0) {
                size_counts[lower_ + t] = counts[t];
            }
        }

        return size_counts;
    }

private:
    std::vector<long double> BuildProbabilities() const {
        const long double target = static_cast<long double>(r_) / static_cast<long double>(m_);

        if (target <= 0.0L) {
            return {1.0L};
        }

        if (target >= static_cast<long double>(d_)) {
            return {1.0L};
        }

        const long double q     = target / (target + 1.0L);
        const long double alpha = 1.0L - q;

        std::vector<long double> probs;
        probs.reserve(1024);

        long double z = 0.0L;
        long double p = alpha;

        for (SInt t = 0; t <= d_; ++t) {
            const long double expected = static_cast<long double>(m_) * p;

            if (t > 0 && expected < 1e-9L) {
                break;
            }

            probs.push_back(p);
            z += p;
            p *= q;
        }

        for (auto& x: probs) {
            x /= z;
        }

        return probs;
    }

    void Repair(std::vector<SInt>& counts, SInt& edges_sum, SInt& pins_sum, SInt active_d) {
        if (edges_sum != m_) {
            throw ConfigurationError("Boltzmann pin-budget sampler expected exact edge count before repair");
        }

        if (pins_sum < r_) {
            MoveUpBatched(counts, pins_sum, active_d);
        } else if (pins_sum > r_) {
            MoveDownBatched(counts, pins_sum, active_d);
        }
    }
    void MoveUpBatched(std::vector<SInt>& counts, SInt& pins_sum, SInt active_d) const {
        SInt delta = r_ - pins_sum;

        for (SInt from = 0; from < active_d && delta > 0; ++from) {
            if (counts[from] == 0) {
                continue;
            }

            const SInt to   = std::min<SInt>(active_d, from + delta);
            const SInt gain = to - from;

            if (gain <= 0) {
                continue;
            }

            const SInt move = std::min<SInt>(counts[from], delta / gain);

            if (move > 0) {
                counts[from] -= move;
                counts[to] += move;
                pins_sum += move * gain;
                delta -= move * gain;
            }

            if (delta > 0 && counts[from] > 0 && from + 1 <= active_d) {
                --counts[from];
                ++counts[from + 1];
                ++pins_sum;
                --delta;
            }
        }

        if (pins_sum != r_) {
            throw ConfigurationError("Failed to repair HGNM pin budget upward");
        }
    }

    void MoveDownBatched(std::vector<SInt>& counts, SInt& pins_sum, SInt active_d) const {
        SInt delta = pins_sum - r_;

        for (SInt from = active_d; from > 0 && delta > 0; --from) {
            if (counts[from] == 0) {
                continue;
            }

            const SInt to   = std::max<SInt>(0, from - delta);
            const SInt loss = from - to;

            if (loss <= 0) {
                continue;
            }

            const SInt move = std::min<SInt>(counts[from], delta / loss);

            if (move > 0) {
                counts[from] -= move;
                counts[to] += move;
                pins_sum -= move * loss;
                delta -= move * loss;
            }

            if (delta > 0 && counts[from] > 0) {
                --counts[from];
                ++counts[from - 1];
                --pins_sum;
                --delta;
            }
        }

        if (pins_sum != r_) {
            throw ConfigurationError("Failed to repair HGNM pin budget downward");
        }
    }

    SInt m_;
    SInt lower_;
    SInt d_;
    SInt r_;
};

struct HypergraphMemoryStats {
    SInt max_pins_per_hyperedge = 0;
};

struct FixedCountLocalRange {
    SInt min_begin = 0;
    SInt min_end   = 0;
    SInt local_m   = 0;
};

// Result of the zero-communication minimum-partition count allocation.
// Each rank follows only its own root-to-leaf path in the deterministic
// binary split tree. No global rank-count vector is materialized.
enum class LocalDensity : std::uint8_t {
    Sparse,
    Dense,
    ExceedsPopulation,
};

struct MinimumPartitionLocalCount {
    SInt local_m = 0;
    // Classified at the leaf against the exact local population. Hybrid counts
    // above SInt leave the population unmaterialized; it then exceeds every
    // possible draw, so the result is sparse.
    LocalDensity density = LocalDensity::Sparse;
};

class ExactFixedCountHyperedgeGenerator {
public:
    ExactFixedCountHyperedgeGenerator(
        const PGeneratorConfig& config, SInt partition_id, SInt num_partitions, RNGWrapper<>& rng, Mersenne& mersenne,
        Hypergraph& graph, HypergraphMemoryStats& memory_stats, FloydScratchSet& floyd_scratch,
        ErdosHypergraphDebugLogger* debug_logger, SInt* next_debug_hyperedge_id
    );

    FixedCountLocalRange PrepareLocalRange(SInt hyperedge_size, SInt global_m);

    void Generate(SInt hyperedge_size, const FixedCountLocalRange& range);

private:
    MinimumPartitionLocalCount ComputeLocalCount(SInt hyperedge_size, SInt global_m);

    // Count is CountInt in exact mode and SInt for hybrid counts that fit one.
    template <typename Count>
    MinimumPartitionLocalCount
    ComputeLocalCountFromTotal(SInt hyperedge_size, SInt global_m, const Count& total_population);

    template <typename Count>
    MinimumPartitionLocalCount ComputeLocalCountRecursive(
        SInt hyperedge_size, SInt rank_begin, SInt rank_end, SInt target_rank, SInt min_begin, SInt min_end,
        const Count& population, SInt draws, SInt level);
    // Hybrid counts: the same split for populations above SInt, driven by
    // accurate logarithms; hands over to the exact recursion once a child fits.
    MinimumPartitionLocalCount ComputeLocalCountLogRecursive(
        SInt hyperedge_size, SInt rank_begin, SInt rank_end, SInt target_rank, SInt min_begin, SInt min_end, SInt draws,
        SInt level);

    template <typename Count>
    Count MinRangeMass(SInt begin, SInt end, SInt hyperedge_size) const;

    template <typename Count>
    double SplitProbability(const Count& child_population, const Count& parent_population) const;

    void ValidateDuplicateCheckingIsFeasible(SInt local_m) const;

    template <typename Count>
    static LocalDensity ClassifyLocalDensity(SInt local_m, const Count& local_population);

    void ValidateExactSparseDensity(LocalDensity density) const;

    SInt EdgeSeed(SInt hyperedge_size) const;

    SInt RankSplitSeed(SInt hyperedge_size, SInt rank_begin, SInt rank_end, SInt level) const;

    void GenerateSampledHyperedges(
        SInt hyperedge_size, SInt local_min_begin, SInt local_min_end, SInt local_m, SInt& edge_seed,
        LogBinomCache& log_binom_cache);

    void SampleHyperedgeInto(SInt minimum_vertex, SInt hyperedge_size, std::vector<SInt>& pins);

    bool TryPushHyperedge(const std::vector<SInt>& pins, HyperedgeSeenSet& local_seen);

    const PGeneratorConfig& config_;
    SInt                    partition_id_;
    SInt                    num_partitions_;

    RNGWrapper<>&               rng_;
    Mersenne&                   mersenne_;
    Hypergraph&                      graph_;
    HypergraphMemoryStats&      memory_stats_;
    FloydScratchSet&            floyd_scratch_;
    ErdosHypergraphDebugLogger* debug_logger_            = nullptr;
    SInt*                       next_debug_hyperedge_id_ = nullptr;
    std::size_t log_binom_cache_reserve_hint_ = 4096;
};

inline void ObservePinsAndMaybeReserve(Hypergraph& graph, HypergraphMemoryStats& stats, const std::size_t pins) {
    stats.max_pins_per_hyperedge = std::max(stats.max_pins_per_hyperedge, static_cast<SInt>(pins));

    const std::size_t needed_pins = graph.hyperedge_pins.size() + pins;
    ReserveForAppend(graph.hyperedge_pins, needed_pins);
}

inline void PushUncompressedHyperedge(Hypergraph& graph, HypergraphMemoryStats& stats, const std::vector<SInt>& pins) {
    ObservePinsAndMaybeReserve(graph, stats, pins.size());

    if (graph.hyperedge_offsets.empty()) {
        graph.hyperedge_offsets.push_back(0);
    }

    graph.hyperedge_pins.insert(graph.hyperedge_pins.end(), pins.begin(), pins.end());
    graph.hyperedge_offsets.push_back(static_cast<SInt>(graph.hyperedge_pins.size()));
}

inline std::pair<SInt, SInt> BalancedVertexRange(const SInt n, const PEID rank, const PEID size) {
    const SInt vertices_per_pe = n / size;
    const SInt remainder       = n % size;

    const SInt start = (rank * vertices_per_pe) + std::min<SInt>(rank, remainder);
    const SInt end   = start + vertices_per_pe + static_cast<SInt>(static_cast<SInt>(rank) < remainder);

    return {start, end};
}

inline HyperedgeSeenSet MakeLocalSeenSet(const bool allow_duplicates, const SInt local_edge_count) {
    HyperedgeSeenSet local_seen;

    if (!allow_duplicates) {
        local_seen.reserve(static_cast<std::size_t>(local_edge_count));
    }

    return local_seen;
}

} // namespace kagen

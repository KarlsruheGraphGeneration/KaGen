#include "kagen/generators/hyper/h_erdos/hyper_gnp.h"

#include "kagen/generators/hyper/h_erdos/hyper_er_common.h"
#include "kagen/kagen.h"
#include "kagen/sampling/hash.hpp"

#include <sched.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace kagen {

PGeneratorConfig
HyperGNPFactory::NormalizeParameters(PGeneratorConfig config, PEID rank, PEID size, bool output) const {
    config = GeneratorFactory::NormalizeParameters(std::move(config), rank, size, output);
    if (config.hybrid_counts && config.approx) {
        throw ConfigurationError("hybrid counts apply to exact generation, not approx");
    }

    const auto& sizes = config.cigam_sizes;
    if (sizes.empty()) {
        return config;
    }
    // Probabilities and expected counts are matched to sizes by position, so the sizes must already be strictly
    // increasing: reordering or merging them would silently pair sizes with the wrong values.
    if (std::adjacent_find(sizes.begin(), sizes.end(), std::greater_equal<>{}) != sizes.end()) {
        throw ConfigurationError("HGNP explicit sizes must be strictly increasing and free of duplicates");
    }
    if (sizes.front() < 2 || sizes.back() > config.n) {
        throw ConfigurationError("HGNP explicit sizes must be in [2, n]");
    }
    if (config.edge_budget > 0.0 || config.size_dist_pin_budget > 0) {
        throw ConfigurationError("HGNP explicit sizes require probabilities or per-size expected counts, not budgets");
    }
    // Lists read from files are checked once they are loaded during generation.
    if ((!config.size_probabilities.empty() && config.size_probabilities.size() != sizes.size())
        || (!config.size_expected_counts.empty() && config.size_expected_counts.size() != sizes.size())) {
        throw ConfigurationError(
            "HGNP requires one probability/expected count per explicit size (in increasing size order)");
    }
    return config;
}

std::unique_ptr<Generator>
HyperGNPFactory::Create(const PGeneratorConfig& config, const PEID rank, const PEID size) const {
    return std::make_unique<HyperGNP>(config, rank, size);
}

HyperGNP::HyperGNP(const PGeneratorConfig& config, const PEID rank, const PEID size)
    : config_(config),
      rank_(rank),
      size_(size),
      rng_(config) {
    if (config_.n == 0) {
        throw ConfigurationError("HGNP requires n > 0");
    }

    if (config_.k == 0) {
        throw ConfigurationError("HGNP requires at least one chunk");
    }

    if (config_.debug) {
        debug_logger_.emplace(
            config_.output_graph.filename + "_hgnp_debug_pe_" + std::to_string(rank_) + ".csv", false);
    }
}

void HyperGNP::GenerateCSR() {
    if (!config_.cigam_sizes.empty()) {
        // HyperGNPFactory::NormalizeParameters validated the sizes (strictly increasing, within [2, n]).
        const auto& sizes             = config_.cigam_sizes;
        config_.size_dist_lower_bound = sizes.front();
        config_.size_dist_upper_bound = sizes.back();
    }
    const SInt lower_bound = config_.size_dist_lower_bound;
    const SInt hard_upper_bound =
        config_.size_dist_upper_bound != 0 ? std::min(config_.size_dist_upper_bound, config_.n) : config_.n;

    if (lower_bound > hard_upper_bound) {
        throw ConfigurationError("Invalid HGNP hyperedge size range");
    }

    {
        LoadSizeDistributionInputs();
        SelectProbabilityMode();
    }

    if (!config_.cigam_sizes.empty()) {
        if (probs_type_ == ProbabilityMode::EdgeBudget || probs_type_ == ProbabilityMode::EdgeAndPinBudget) {
            throw ConfigurationError("HGNP explicit sizes require probabilities or per-size expected counts, not budgets");
        }
        if ((probs_type_ == ProbabilityMode::ExplicitProbabilities
             && config_.size_probabilities.size() != config_.cigam_sizes.size())
            || (probs_type_ == ProbabilityMode::ExplicitExpectedCounts
                && config_.size_expected_counts.size() != config_.cigam_sizes.size())) {
            throw ConfigurationError("HGNP requires one probability/expected count per explicit size (in increasing size order)");
        }
    }

    const SInt upper_bound = EffectiveUpperBound(hard_upper_bound, lower_bound);

    if (probs_type_ == ProbabilityMode::EdgeAndPinBudget) {
        GenerateBudgetSizeCounts(lower_bound, hard_upper_bound);
    }

    std::vector<HGNPSizePlan> plan;
    {
        plan = BuildGenerationPlan(lower_bound, upper_bound);
    }

    {
        ReserveCSRForPlan(plan);
    }

    {
        GenerateHyperedgesFromPlan(plan);
    }

    SetLocalVertexRange();
}

void HyperGNP::ReserveCSRForPlan(const std::vector<HGNPSizePlan>& plan) {
    std::size_t expected_edges = 0;
    std::size_t expected_pins  = 0;

    for (const HGNPSizePlan& entry: plan) {
        const std::size_t local_m = static_cast<std::size_t>(entry.range.local_m);

        const std::size_t reserve_m = local_m + (local_m / 8) + 16;

        const std::size_t k = static_cast<std::size_t>(entry.hyperedge_size);

        if (reserve_m > std::numeric_limits<std::size_t>::max() - expected_edges) {
            throw ConfigurationError("HGNP local edge reservation overflows size_t");
        }

        if (k != 0 && reserve_m > (std::numeric_limits<std::size_t>::max() - expected_pins) / k) {
            throw ConfigurationError("HGNP local pin reservation overflows size_t");
        }

        expected_edges += reserve_m;
        expected_pins += reserve_m * k;
    }

    hypergraph_.hyperedge_offsets.reserve(expected_edges + 1);
    hypergraph_.hyperedge_pins.reserve(expected_pins);
}

void HyperGNP::GenerateHyperedgesFromPlan(const std::vector<HGNPSizePlan>& plan) {
    for (const HGNPSizePlan& entry: plan) {
        GenerateHyperedgesFromSizePlan(entry);
    }
}

void HyperGNP::GenerateHyperedgesFromSizePlan(const HGNPSizePlan& entry) {
    if (entry.range.local_m == 0) {
        return;
    }

    if (config_.approx) {
        GenerateApproxHyperedgesFromPlan(entry);
        return;
    }

    ExactFixedCountHyperedgeGenerator fixed_count_generator(
        config_, entry.partition_id, config_.k, rng_, mersenne_, hypergraph_, memory_stats_, floyd_scratch_,
        debug_logger_ ? &*debug_logger_ : nullptr, &next_debug_hyperedge_id_
    );

    fixed_count_generator.Generate(
        entry.hyperedge_size, FixedCountLocalRange{
                                  .min_begin = entry.range.begin,
                                  .min_end   = entry.range.end,
                                  .local_m   = entry.range.local_m,
                              });
}

void HyperGNP::GenerateApproxHyperedgesFromPlan(const HGNPSizePlan& entry) {
    const std::size_t cache_size = ComputeLogBinomCacheSize(entry.range.local_m, entry.range.begin, entry.range.end);

    [[maybe_unused]] const double cache_start = MPI_Wtime(); // only read with instrumentation

    LogBinomCache cache(entry.hyperedge_size, cache_size);

    cache.InitializeRange(config_.n, entry.range.begin, entry.range.end);
    std::vector<SInt> pins;
    pins.reserve(static_cast<std::size_t>(entry.hyperedge_size));

    auto seen = MakeLocalSeenSet(config_.allow_duplicates, entry.range.local_m);

    SInt edge_seed = LocalEdgeSeed(entry.hyperedge_size, entry.partition_id);

    mersenne_.RandomInit(edge_seed);

    GenerateLocalHyperedges(entry, edge_seed, cache, pins, seen);
}

// #### Size /Probability Setup ####
SInt HyperGNP::SampleExactEdgeCountNative(const SInt population, const double probability, const SInt seed) {
    if (population == 0 || probability <= 0.0) {
        return 0;
    }

    if (probability >= 1.0) {
        return population;
    }

    return rng_.GenerateBinomial(seed, population, probability);
}

SInt HyperGNP::SampleEdgeCountFromLog(
    const long double population, const long double log_population, const double probability, const SInt seed) {
    if (probability >= 1.0) {
        throw ConfigurationError("HGNP local population with p=1 does not fit in SInt");
    }

    const long double log_lambda     = log_population + std::log(static_cast<long double>(probability));

    // Keep the rest of the existing rejection sampler.

    if (!std::isfinite(population) || population <= 0.0L) {
        throw ConfigurationError("HGNP population cannot be represented as long double");
    }

    if (log_lambda <= std::log(static_cast<long double>(std::numeric_limits<double>::denorm_min()))) {
        return 0;
    }

    const long double log_sint_max = std::log(static_cast<long double>(std::numeric_limits<SInt>::max()));

    if (log_lambda > log_sint_max) {
        throw ConfigurationError("HGNP sampled edge count may exceed SInt");
    }

    const long double lambda_ld = std::exp(log_lambda);

    if (!std::isfinite(lambda_ld) || lambda_ld < 0.0L) {
        throw ConfigurationError("Invalid HGNP binomial expected edge count");
    }

    const double lambda = static_cast<double>(lambda_ld);

    /*
     * R(y + 1) / R(y) >= 1 exactly while y <= Np.
     * floor(Np) is therefore a maximizing mode of the
     * binomial-to-Poisson ratio.
     */
    const SInt mode = lambda_ld >= static_cast<long double>(std::numeric_limits<SInt>::max())
                          ? std::numeric_limits<SInt>::max()
                          : static_cast<SInt>(std::floor(lambda_ld));

    if (static_cast<long double>(mode) > population) {
        throw ConfigurationError("HGNP binomial correction mode exceeds population");
    }

    Mersenne acceptance_rng;
    acceptance_rng.RandomInit(sampling::Spooky::hash(static_cast<unsigned long long>(seed) + 0x9e3779b97f4a7c15ULL));

    SInt proposal_seed = seed;

    constexpr SInt kMaximumAttempts = 1'000'000;

    for (SInt attempt = 0; attempt < kMaximumAttempts; ++attempt) {
        const SInt value = rng_.GeneratePoisson(sampling::Spooky::hash(proposal_seed++), lambda);

        /*
         * A sampled count cannot exceed the population.
         * This is practically impossible in the sparse regime,
         * but the condition is required for correctness.
         */
        if (static_cast<long double>(value) > population) {
            continue;
        }

        long double log_acceptance =
            LogBinomialPoissonRatioRelativeToMode(value, mode, population, static_cast<long double>(probability));

        /*
         * Numerical roundoff can produce a tiny positive value
         * even though the theoretical ratio is at most one.
         */
        log_acceptance = std::min<long double>(log_acceptance, 0.0L);

        const long double uniform = MersenneUniform01(acceptance_rng);

        /*
         * MersenneUniform01 can return zero. In that case,
         * log(U) is -infinity and acceptance is automatic.
         */
        const long double log_uniform =
            uniform > 0.0L ? std::log(uniform) : -std::numeric_limits<long double>::infinity();

        if (log_uniform <= log_acceptance) {
            return value;
        }
    }

    throw ConfigurationError(
        "HGNP exact huge-population binomial rejection sampler "
        "exceeded its attempt limit");
}

SInt HyperGNP::SampleExactEdgeCountHuge(const CountInt& exact_population, const double probability, const SInt seed) {
    if (exact_population <= 0 || probability <= 0.0) {
        return 0;
    }

    if (exact_population <= std::numeric_limits<SInt>::max()) {
        return SampleExactEdgeCountNative(exact_population.convert_to<SInt>(), probability, seed);
    }

    if (probability >= 1.0) {
        throw ConfigurationError("HGNP local population with p=1 does not fit in SInt");
    }

    const long double population = exact_population.convert_to<long double>();

    if (!std::isfinite(population) || population <= 0.0L) {
        throw ConfigurationError("HGNP population cannot be represented as long double");
    }

    const long double log_population = std::log(population);

    return SampleEdgeCountFromLog(population, log_population, probability, seed);
}

void HyperGNP::PrepareSampledExactPlan(HGNPSizePlan& entry, const double probability) {
    const SInt k = entry.hyperedge_size;

    const auto [min_begin, min_end] = LocalMinOwnerRange(k, entry.partition_id);

    entry.range.begin   = min_begin;
    entry.range.end     = min_end;
    entry.range.local_m = 0;

    if (min_begin >= min_end || probability <= 0.0) {
        return;
    }

    if (config_.hybrid_counts) {
        const HybridCount hybrid_population = HybridMinRangeMass(min_begin, min_end, config_.n, k);
        if (!hybrid_population.exact) {
            entry.range.local_m = SampleEdgeCountFromLog(
                std::exp(hybrid_population.log), hybrid_population.log, probability,
                LocalCountSeed(k, entry.partition_id));
            return;
        }

        // Fits an SInt: the same native binomial draw as exact mode.
        entry.range.local_m =
            SampleExactEdgeCountNative(hybrid_population.value, probability, LocalCountSeed(k, entry.partition_id));
        return;
    }

    CountInt local_population;
    {
        local_population = MinRangeMassExact(min_begin, min_end, config_.n, k);
    }

    if (local_population == 0) {
        return;
    }

    SInt local_m;
    {
        local_m = SampleExactEdgeCount(local_population, probability, LocalCountSeed(k, entry.partition_id));
    }

    entry.range.local_m = local_m;
}

void HyperGNP::PrepareUnderflowExactPlan(HGNPSizePlan& entry, const double expected_count) {
    const SInt k = entry.hyperedge_size;

    const auto [min_begin, min_end] = LocalMinOwnerRange(k, entry.partition_id);

    entry.range.begin   = min_begin;
    entry.range.end     = min_end;
    entry.range.local_m = 0;

    if (min_begin >= min_end || expected_count <= 0.0) {
        return;
    }

    long double population = 0.0L;
    if (config_.hybrid_counts) {
        const HybridCount hybrid_population = HybridMinRangeMass(min_begin, min_end, config_.n, k);
        if (!hybrid_population.exact) {
            const long double log_lambda = hybrid_population.log + std::log(static_cast<long double>(expected_count))
                                           - LogBinomialAccurate(config_.n, k);
            const double lambda = static_cast<double>(std::exp(log_lambda));
            entry.range.local_m =
                lambda > 0.0 ? rng_.GeneratePoisson(LocalCountSeed(k, entry.partition_id), lambda) : 0;
            return;
        }
        // Fits an SInt, so it converts to long double exactly, as the exact count does.
        population = static_cast<long double>(hybrid_population.value);
    } else {
        population = MinRangeMassExact(min_begin, min_end, config_.n, k).template convert_to<long double>();
    }

    if (population == 0.0L) {
        return;
    }

    if (!std::isfinite(population) || population <= 0.0L) {
        throw ConfigurationError("HGNP local population cannot be represented as long double");
    }

    /*
     * We cannot represent
     *
     *     p = expected_count / C(n,k)
     *
     * as double here.
     *
     * Instead compute
     *
     *     lambda_local = N_local * p
     *
     * directly in log space.
     */
    const long double log_lambda =
        std::log(population) + std::log(static_cast<long double>(expected_count)) - LogBinomialApprox(config_.n, k);

    /*
     * lambda itself normally has a perfectly ordinary magnitude even
     * though p does not.
     */
    const long double lambda_ld = std::exp(log_lambda);

    if (!std::isfinite(lambda_ld) || lambda_ld < 0.0L) {
        throw ConfigurationError("Invalid HGNP underflow local expected edge count");
    }

    if (lambda_ld > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw ConfigurationError("HGNP underflow local expected edge count exceeds double");
    }

    const double lambda = static_cast<double>(lambda_ld);

    if (lambda <= 0.0) {
        return;
    }

    entry.range.local_m = rng_.GeneratePoisson(LocalCountSeed(k, entry.partition_id), lambda);
}

SInt HyperGNP::SampleExactEdgeCount(const CountInt& population, const double probability, const SInt seed) {
    if (population <= std::numeric_limits<SInt>::max()) {
        return SampleExactEdgeCountNative(population.convert_to<SInt>(), probability, seed);
    }

    return SampleExactEdgeCountHuge(population, probability, seed);
}

long double HyperGNP::LogBinomialPoissonRatioRelativeToMode(
    const SInt value, const SInt mode, const long double population, const long double probability) const {
    if (!(population > 0.0L) || !(probability > 0.0L) || !(probability < 1.0L)) {
        throw ConfigurationError("Invalid parameters for HGNP binomial count correction");
    }

    const long double log_q = std::log1pl(-probability);

    long double log_ratio = 0.0L;

    if (value > mode) {
        for (SInt j = mode; j < value; ++j) {
            const long double fraction = static_cast<long double>(j) / population;

            /*
             * R(j + 1) / R(j)
             *     = (1 - j / N) / (1 - p).
             */
            log_ratio += std::log1pl(-fraction) - log_q;
        }

        return log_ratio;
    }

    for (SInt j = value; j < mode; ++j) {
        const long double fraction = static_cast<long double>(j) / population;

        /*
         * Moving from mode down to value requires the inverse
         * of each forward ratio.
         */
        log_ratio -= std::log1pl(-fraction) - log_q;
    }

    return log_ratio;
}

std::vector<HGNPSizePlan> HyperGNP::BuildGenerationPlan(const SInt lower_bound, const SInt upper_bound) {
    std::vector<HGNPSizePlan> plan;

    if (!config_.cigam_sizes.empty()) {
        for (const SInt k: config_.cigam_sizes) AppendSizePlanIfNeeded(k, lower_bound, plan);
        return plan;
    }

    /*
     * EdgeAndPinBudget produces a sparse set of nonzero size counts.
     * Iterating through every k in [lower_bound, upper_bound] would
     * take Theta(n) time and reserve Theta(n) plan entries.
     */
    if (probs_type_ == ProbabilityMode::EdgeAndPinBudget) {
        std::vector<SInt> active_sizes;
        active_sizes.reserve(budget_size_counts_.size());

        for (const auto& [k, count]: budget_size_counts_) {
            if (count > 0 && k >= lower_bound && k <= upper_bound) {
                active_sizes.push_back(k);
            }
        }

        /*
         * budget_size_counts_ is apparently unordered. Sorting preserves
         * the previous increasing-k generation and CSR order.
         */
        std::sort(active_sizes.begin(), active_sizes.end());

        plan.reserve(active_sizes.size());

        for (const SInt k: active_sizes) {
            /*
             * This reuses the existing probability resolution, exact-count
             * sampling, instrumentation and plan insertion logic.
             */
            const bool continue_planning = AppendSizePlanIfNeeded(k, lower_bound, plan);

            if (!continue_planning) {
                /*
                 * This should not currently happen for EdgeAndPinBudget,
                 * but retaining the check makes the contract explicit.
                 */
                break;
            }
        }

        return plan;
    }

    /*
     * Existing dense/terminating behavior for all other probability modes.
     */
    if (upper_bound >= lower_bound) {
        const SInt number_of_sizes = upper_bound - lower_bound + 1;

        plan.reserve(static_cast<std::size_t>(number_of_sizes));
    }

    // Avoid overflowing k when upper_bound == SInt::max().
    for (SInt k = lower_bound;; ++k) {
        if (!AppendSizePlanIfNeeded(k, lower_bound, plan)) {
            break;
        }

        if (k == upper_bound) {
            break;
        }
    }

    return plan;
}
HGNPLocalGenerationRange HyperGNP::PrepareUnderflowApproxLocalRange(
    const SInt hyperedge_size, const double expected_count, const SInt partition_id) {
    const auto [begin, end] = LocalMinOwnerRange(hyperedge_size, partition_id);

    HGNPLocalGenerationRange range;
    range.begin = begin;
    range.end   = end;

    if (begin >= end || expected_count <= 0.0) {
        return range;
    }

    LogBinomCache cache(hyperedge_size);

    // Unused, but kept: the lookup fills the cache, and later lookups depend on its state.
    [[maybe_unused]] const long double log_total = cache.Get(config_.n, hyperedge_size);

    const long double mass = MinRangeMassApproxCached(begin, end, config_.n, hyperedge_size, cache);

    if (mass <= 0.0L) {
        return range;
    }

    /*
     * Normally:
     *
     *   lambda_local
     *       = p * C(n,k) * mass
     *
     * with
     *
     *   p = expected_count / C(n,k).
     *
     * Since p itself underflows double, compute lambda directly:
     *
     *   log(lambda_local)
     *       = log(expected_count)
     *         - log(C(n,k))
     *         + log(C(n,k))
     *         + log(mass)
     *
     *       = log(expected_count) + log(mass).
     *
     * Keep the unsimplified form conceptually tied to the normal
     * probability-based path, but avoid constructing p entirely.
     */
    const long double log_lambda = std::log(static_cast<long double>(expected_count)) + std::log(mass);

    if (log_lambda > std::log(static_cast<long double>(std::numeric_limits<SInt>::max()))) {
        throw ConfigurationError("HGNP approximate local edge count exceeds SInt");
    }

    const long double lambda_ld = std::exp(log_lambda);

    if (!std::isfinite(lambda_ld) || lambda_ld < 0.0L) {
        throw ConfigurationError("Invalid HGNP approximate local edge count");
    }

    const double lambda = static_cast<double>(lambda_ld);

    range.local_m = lambda > 0.0 ? rng_.GeneratePoisson(LocalCountSeed(hyperedge_size, partition_id), lambda) : 0;

    return range;
}

bool HyperGNP::AppendSizePlanIfNeeded(
    const SInt hyperedge_size, const SInt lower_bound, std::vector<HGNPSizePlan>& plan) {
    const SizeGenerationParameters params = GetSizeGenerationParameters(hyperedge_size, lower_bound);

    if (ExpectedCountSkipsRemainingSizes(params)) {
        return false;
    }

    if (ExpectedCountSkipsCurrentSize(params)) {
        return true;
    }

    double probability = params.probability;

    if (params.expected_count > 0.0) {
        const auto resolved = ResolveProbabilityForSize(hyperedge_size, params);

        if (!resolved) {
            /*
             * EdgeAndPinBudget may produce valid expected counts whose
             * corresponding probability is smaller than double can
             * represent.
             */
            if (probs_type_ == ProbabilityMode::EdgeAndPinBudget) {
                const auto partitions = AssignPartitionsToPE(config_.k, rank_, size_);

                for (SInt partition_id = partitions.begin; partition_id < partitions.end; ++partition_id) {
                    HGNPSizePlan entry;
                    entry.hyperedge_size = hyperedge_size;
                    entry.partition_id   = partition_id;

                    if (config_.approx) {
                        entry.range =
                            PrepareUnderflowApproxLocalRange(hyperedge_size, params.expected_count, partition_id);
                    } else {
                        PrepareUnderflowExactPlan(entry, params.expected_count);
                    }

                    if (entry.range.local_m > 0) {
                        plan.push_back(std::move(entry));
                    }
                }

                return true;
            }

            return probs_type_ != ProbabilityMode::EdgeBudget;
        }

        probability = *resolved;
    }

    ValidateProbability(probability);

    if (ShouldSkipSizeGeneration(hyperedge_size, probability)) {
        return true;
    }

    const auto partitions = AssignPartitionsToPE(config_.k, rank_, size_);

    for (SInt partition_id = partitions.begin; partition_id < partitions.end; ++partition_id) {
        HGNPSizePlan entry = PrepareSizePlan(hyperedge_size, probability, partition_id);

        if (entry.range.local_m > 0) {
            plan.push_back(std::move(entry));
        }
    }
    return true;
}

HGNPSizePlan HyperGNP::PrepareSizePlan(const SInt hyperedge_size, const double probability, SInt partition_id) {
    HGNPSizePlan entry;
    entry.hyperedge_size = hyperedge_size;
    entry.partition_id   = partition_id;

    if (config_.approx) {
        entry.range = PrepareApproxLocalRange(hyperedge_size, probability, partition_id);
    } else {
        PrepareSampledExactPlan(entry, probability);
    }

    return entry;
}

SInt HyperGNP::LocalCountSeed(const SInt hyperedge_size, const SInt partition_id) const {
    return sampling::Spooky::hash(
        static_cast<unsigned long long>(config_.seed)
        + (static_cast<unsigned long long>(hyperedge_size) * kCountSeedMultiplier)
        + (static_cast<unsigned long long>(partition_id) * kRankSeedMultiplier));
}

HGNPLocalGenerationRange
HyperGNP::PrepareApproxLocalRange(const SInt hyperedge_size, const double probability, SInt partition_id) {
    const auto [begin, end] = LocalMinOwnerRange(hyperedge_size, partition_id);

    HGNPLocalGenerationRange range;
    range.begin = begin;
    range.end   = end;

    if (begin >= end || probability <= 0.0) {
        return range;
    }

    LogBinomCache cache(hyperedge_size);

    const long double log_total = cache.Get(config_.n, hyperedge_size);

    const long double mass = MinRangeMassApproxCached(begin, end, config_.n, hyperedge_size, cache);

    if (mass <= 0.0L) {
        return range;
    }

    const long double log_lambda = std::log(static_cast<long double>(probability)) + log_total + std::log(mass);

    if (log_lambda > std::log(static_cast<long double>(std::numeric_limits<SInt>::max()))) {
        throw ConfigurationError("HGNP approximate local edge count exceeds SInt");
    }

    const double lambda = static_cast<double>(std::exp(log_lambda));

    range.local_m = lambda > 0.0 ? rng_.GeneratePoisson(LocalCountSeed(hyperedge_size, partition_id), lambda) : 0;

    return range;
}

void HyperGNP::LoadSizeDistributionInputs() {
    LoadSizeProbabilitiesFromFile();
    LoadExpectedSizeCountsFromFile();
}

void HyperGNP::LoadSizeProbabilitiesFromFile() {
    if (config_.size_probabilities_file.empty()) {
        return;
    }

    const auto values = ReadNumericLines(config_.size_probabilities_file, "Could not open HGNP size probability file");

    config_.size_probabilities.insert(config_.size_probabilities.end(), values.begin(), values.end());
}

void HyperGNP::LoadExpectedSizeCountsFromFile() {
    if (config_.size_expected_counts_file.empty()) {
        return;
    }

    const auto values =
        ReadNumericLines(config_.size_expected_counts_file, "Could not open HGNP size expected counts file");

    config_.size_expected_counts.insert(config_.size_expected_counts.end(), values.begin(), values.end());
}

void HyperGNP::SelectProbabilityMode() {
    const bool explicit_probs       = !config_.size_probabilities.empty();
    const bool explicit_expected    = !config_.size_expected_counts.empty();
    const bool edge_budget_mode     = config_.edge_budget > 0.0;
    const bool edge_pin_budget_mode = config_.edge_budget > 0.0 && config_.size_dist_pin_budget > 0;
    if (explicit_probs) {
        probs_type_ = ProbabilityMode::ExplicitProbabilities;
        return;
    }
    if (explicit_expected) {
        probs_type_ = ProbabilityMode::ExplicitExpectedCounts;
        return;
    }
    if (edge_pin_budget_mode) {
        probs_type_ = ProbabilityMode::EdgeAndPinBudget;
        return;
    }
    if (edge_budget_mode) {
        probs_type_ = ProbabilityMode::EdgeBudget;
        return;
    }

    probs_type_ = ProbabilityMode::GlobalProbability;
}

SizeGenerationParameters HyperGNP::GetSizeGenerationParameters(const SInt hyperedge_size, const SInt lower_bound) {
    SizeGenerationParameters params;
    const auto index = config_.cigam_sizes.empty()
                           ? hyperedge_size - lower_bound
                           : static_cast<SInt>(std::lower_bound(config_.cigam_sizes.begin(), config_.cigam_sizes.end(), hyperedge_size)
                                               - config_.cigam_sizes.begin());

    switch (probs_type_) {
        case ProbabilityMode::ExplicitProbabilities:
            params.probability = config_.size_probabilities[index];
            break;

        case ProbabilityMode::ExplicitExpectedCounts:
            params.expected_count = config_.size_expected_counts[index];
            break;

        case ProbabilityMode::EdgeBudget:
            params.expected_count =
                config_.edge_budget * config_.size_decay
                * std::pow(1.0 - config_.size_decay, static_cast<double>(hyperedge_size - lower_bound));
            break;

        case ProbabilityMode::EdgeAndPinBudget: {
            auto it = budget_size_counts_.find(hyperedge_size);
            if (it != budget_size_counts_.end()) {
                params.expected_count = static_cast<double>(it->second);
            } else {
                params.expected_count = 0.0;
            }
            break;
        }

        case ProbabilityMode::GlobalProbability:
            params.probability = config_.p;
            break;
    }

    return params;
}

// Convert an expected number of hyperedges of this size into the
// equivalent independent edge probability p = expected / C(n, k).
// Returns nullopt if p underflows to zero.
std::optional<double>
HyperGNP::ResolveProbabilityForSize(SInt hyperedge_size, const SizeGenerationParameters& params) const {
    if (params.expected_count > 0.0) {
        const long double log_p =
            std::log(static_cast<long double>(params.expected_count)) - LogBinomialApprox(config_.n, hyperedge_size);

        if (log_p < std::log(static_cast<long double>(std::numeric_limits<double>::denorm_min()))) {
            return std::nullopt;
        }

        return std::clamp(static_cast<double>(std::exp(log_p)), 0.0, 1.0);
    }

    return params.probability;
}

void HyperGNP::GenerateBudgetSizeCounts(const SInt lower_bound, const SInt upper_bound) {
    budget_size_counts_.clear();

    if (config_.edge_budget <= 0.0 || config_.size_dist_pin_budget <= 0) {
        return;
    }

    const SInt edge_budget = static_cast<SInt>(std::llround(config_.edge_budget));

    const auto min_pins = static_cast<UInt128>(lower_bound) * static_cast<UInt128>(edge_budget);
    const auto max_pins = static_cast<UInt128>(upper_bound) * static_cast<UInt128>(edge_budget);
    const auto pins     = static_cast<UInt128>(config_.size_dist_pin_budget);

    if (pins < min_pins || pins > max_pins) {
        throw ConfigurationError("Invalid HGNP pin budget");
    }

    BoltzmannPinBudgetSizeCountSampler sampler(edge_budget, lower_bound, upper_bound, config_.size_dist_pin_budget);

    budget_size_counts_ = sampler.Sample();
}

SInt HyperGNP::EffectiveUpperBound(SInt hard_upper_bound, SInt lower_bound) {
    if (!config_.cigam_sizes.empty()) return config_.cigam_sizes.back();
    switch (probs_type_) {
        case ProbabilityMode::ExplicitProbabilities:
            return std::min<SInt>(lower_bound + static_cast<SInt>(config_.size_probabilities.size()) - 1, config_.n);
        case ProbabilityMode::ExplicitExpectedCounts:
            return std::min<SInt>(lower_bound + static_cast<SInt>(config_.size_expected_counts.size()) - 1, config_.n);
        default:
            return hard_upper_bound;
    }
}

bool HyperGNP::UsesExpectedCount() const {
    return probs_type_ == ProbabilityMode::ExplicitExpectedCounts || probs_type_ == ProbabilityMode::EdgeBudget
           || probs_type_ == ProbabilityMode::EdgeAndPinBudget;
}

bool HyperGNP::ExpectedCountSkipsRemainingSizes(const SizeGenerationParameters& params) const {
    switch (probs_type_) {
        case ProbabilityMode::EdgeBudget:
            // Geometric decay produces monotonically decreasing counts, so once
            // we hit zero we can stop.
            return ExpectedCountSkipsCurrentSize(params);

        case ProbabilityMode::EdgeAndPinBudget:
            // Boltzmann-generated counts are not guaranteed to be contiguous.
            // A later size may still receive a nonzero count.
            return false;

        default:
            return false;
    }
}

bool HyperGNP::ExpectedCountSkipsCurrentSize(const SizeGenerationParameters& params) const {
    return UsesExpectedCount() && (params.expected_count == 0.0 || ExpectedCountIsNegligible(params.expected_count));
}

void HyperGNP::ValidateProbability(const double probability) const {
    if (probability < 0.0 || probability > 1.0) {
        throw ConfigurationError("HGNP probability must be in [0, 1]");
    }
}

bool HyperGNP::ShouldSkipSizeGeneration(const SInt hyperedge_size, const double probability) const {
    return hyperedge_size == 0 || hyperedge_size > config_.n || probability <= 0.0;
}

// #### Partition helpers ####
void HyperGNP::SetLocalVertexRange() {
    const auto [start, end] = BalancedVertexRange(config_.n, rank_, size_);
    SetVertexRange(start, end);
}

std::pair<SInt, SInt> HyperGNP::LocalMinOwnerRange(const SInt hyperedge_size, const SInt partition_id) const {
    const SInt begin = FindMinBoundaryByMass(config_.n, hyperedge_size, partition_id, config_.k);

    const SInt end = FindMinBoundaryByMass(config_.n, hyperedge_size, partition_id + 1, config_.k);
    return {begin, end};
}

// #### Approx generation ####

void HyperGNP::GenerateLocalHyperedges(
    const HGNPSizePlan& entry, SInt& edge_seed, LogBinomCache& cache, std::vector<SInt>& pins, HyperedgeSeenSet& seen) {
    const SInt local_m = entry.range.local_m;

    const std::uint64_t local_m_u64 = static_cast<std::uint64_t>(local_m);

    const std::uint64_t max_attempts = local_m_u64 > std::numeric_limits<std::uint64_t>::max() / 10
                                           ? std::numeric_limits<std::uint64_t>::max()
                                           : std::max<std::uint64_t>(local_m_u64 * 10, 1000);

    SInt generated = 0;

    while (generated < local_m) {
        const auto event_start = std::chrono::steady_clock::now();

        std::uint64_t sampling_attempts    = 0;
        std::uint64_t duplicate_rejections = 0;
        std::uint64_t minimum_search_steps = 0;
        std::uint64_t minimum_cache_gets   = 0;

        while (true) {
            std::uint64_t attempt_search_steps = 0;
            std::uint64_t attempt_cache_gets   = 0;

            SampleLocalHyperedgeInto(
                entry.hyperedge_size, entry.range.begin, entry.range.end, edge_seed, cache, pins, attempt_search_steps,
                attempt_cache_gets);

            ++sampling_attempts;
            minimum_search_steps += attempt_search_steps;
            minimum_cache_gets += attempt_cache_gets;

            bool accepted = true;

            if (!config_.allow_duplicates) {
                accepted = seen.insert(FingerprintPins(pins)).second;
            }

            if (!accepted) {
                ++duplicate_rejections;

                if (sampling_attempts > max_attempts) {
                    throw ConfigurationError("HGNP sampling exceeded attempt limit");
                }

                continue;
            }

            PushUncompressedHyperedge(hypergraph_, memory_stats_, pins);

            ++generated;

            if (debug_logger_) {
                const auto duration_ns =
                    std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - event_start)
                        .count();

                debug_logger_->LogHyperedge({
                    .hyperedge_id         = next_debug_hyperedge_id_++,
                    .hyperedge_size       = entry.hyperedge_size,
                    .minimum_vertex       = pins.front(),
                    .sampling_attempts    = static_cast<SInt>(sampling_attempts),
                    .duplicate_rejections = static_cast<SInt>(duplicate_rejections),
                    .minimum_search_steps = static_cast<SInt>(minimum_search_steps),
                    .minimum_cache_gets   = static_cast<SInt>(minimum_cache_gets),
                    .duration_ns          = duration_ns,
                });
            }

            break;
        }
    }
}

void HyperGNP::SampleLocalHyperedgeInto(
    const SInt hyperedge_size, const SInt local_min_begin, const SInt local_min_end, SInt& edge_seed,
    LogBinomCache& log_binom_cache, std::vector<SInt>& pins, std::uint64_t& minimum_search_steps,
    std::uint64_t& minimum_cache_gets) {
    pins.clear();

    minimum_search_steps = 0;
    minimum_cache_gets   = 0;

    SInt minimum_vertex;

    {
        minimum_vertex = SampleMinimumImplicit(
            local_min_begin, local_min_end, config_.n, hyperedge_size, rng_, edge_seed, log_binom_cache,
            &minimum_search_steps, &minimum_cache_gets);
    }
    pins.push_back(minimum_vertex);

    {
        FloydSampleInto(
            minimum_vertex + 1, config_.n - minimum_vertex - 1, hyperedge_size - 1, mersenne_, pins, floyd_scratch_, 1);
    }
}
SInt HyperGNP::LocalEdgeSeed(const SInt hyperedge_size, const SInt partition_id) const {
    return sampling::Spooky::hash(
        static_cast<unsigned long long>(config_.seed)
        + (static_cast<unsigned long long>(partition_id) * kEdgeRankSeedMultiplier)
        + (static_cast<unsigned long long>(hyperedge_size) * kEdgeSeedMultiplier));
}

// #### Logging/graph mutation ####
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#pragma GCC diagnostic pop
} // namespace kagen

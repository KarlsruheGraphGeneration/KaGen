/*******************************************************************************
 * kagen/tools/beta_sampling.h
 *
 * Exact samplers for the gamma and beta distributions, driven by an external
 * source of uniform variates so that callers control reproducibility.
 *
 * Gamma(shape >= 1) uses the rejection method of
 *   G. Marsaglia and W. W. Tsang, "A simple method for generating gamma
 *   variables", ACM Transactions on Mathematical Software 26(3), 2000,
 *   pp. 363-372, doi:10.1145/358407.358414.
 * Its normal variates come from the transformation of
 *   G. E. P. Box and M. E. Muller, "A Note on the Generation of Random Normal
 *   Deviates", The Annals of Mathematical Statistics 29(2), 1958, pp. 610-611,
 *   doi:10.1214/aoms/1177706645.
 * Beta(a, b) is sampled as X / (X + Y) with independent X ~ Gamma(a) and
 * Y ~ Gamma(b). The implementation is original KaGen code written from these
 * descriptions.
 *
 * Published under the BSD-2 license in the LICENSE file.
 ******************************************************************************/
#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace kagen {

//! `uniform()` must return independent variates strictly inside (0, 1).
template <typename UniformSource>
long double SampleStandardNormal(UniformSource& uniform) {
    const long double radius = std::sqrt(-2.0L * std::log(uniform()));
    return radius * std::cos(2.0L * std::numbers::pi_v<long double> * uniform());
}

//! Gamma(shape, 1) for shape >= 1 (Marsaglia & Tsang).
template <typename UniformSource>
long double SampleGamma(const long double shape, UniformSource& uniform) {
    if (!(shape >= 1.0L)) {
        throw std::domain_error("SampleGamma requires shape >= 1");
    }

    const long double d = shape - 1.0L / 3.0L;
    const long double c = 1.0L / std::sqrt(9.0L * d);

    while (true) {
        long double x;
        long double w; // v = (1 + w)^3 with w = c * x
        do {
            x = SampleStandardNormal(uniform);
            w = c * x;
        } while (w <= -1.0L);

        const long double v = (1.0L + w) * (1.0L + w) * (1.0L + w);
        const long double u = uniform();

        // Squeeze: accept most proposals without a logarithm.
        if (u < 1.0L - 0.0331L * (x * x) * (x * x)) {
            return d * v;
        }

        // Exact test log(u) < x^2/2 + d (1 - v + log v). For large shapes w is tiny and
        // 1 - v + log v cancels; writing it as 3 log1p(w) - (3w + 3w^2 + w^3) keeps it accurate.
        const long double one_minus_v_plus_log_v = 3.0L * std::log1p(w) - (3.0L * w + 3.0L * w * w + w * w * w);
        if (std::log(u) < 0.5L * x * x + d * one_minus_v_plus_log_v) {
            return d * v;
        }
    }
}

//! Beta(alpha, beta) for alpha, beta >= 1, as X / (X + Y) with X ~ Gamma(alpha), Y ~ Gamma(beta).
template <typename UniformSource>
long double SampleBeta(const long double alpha, const long double beta, UniformSource& uniform) {
    const long double x = SampleGamma(alpha, uniform);
    const long double y = SampleGamma(beta, uniform);
    return x / (x + y);
}

} // namespace kagen

/*******************************************************************************
 * kagen/tools/big_integer.h
 *
 * Arbitrary-precision signed integer for exact combinatorial counts (for example
 * binomial coefficients far beyond 128 bits) in the hypergraph generators.
 *
 * Magnitudes are stored as little-endian 64-bit limbs. Addition, subtraction,
 * multiplication and division follow the classical algorithms A, S, M and D
 * described in D. E. Knuth, "The Art of Computer Programming, Vol. 2:
 * Seminumerical Algorithms", 3rd ed., Addison-Wesley, 1997, Section 4.3.1. The
 * implementation is original KaGen code written from that description.
 *
 * Semantics follow the arithmetic of built-in signed integers, without overflow:
 * division truncates toward zero and the remainder takes the sign of the
 * dividend. Conversion to an unsigned integer type yields the low bits of the
 * magnitude (as for unsigned overflow) and rejects negative values; conversion to
 * a floating-point type rounds to nearest, ties to even.
 *
 * Published under the BSD-2 license in the LICENSE file.
 ******************************************************************************/
#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace kagen {

class BigInteger {
public:
    using Limb = std::uint64_t;

    BigInteger() = default;

    //! Implicit conversion from built-in integers, so that mixed expressions
    //! such as `value + 1` or `value > 0` work as for built-in types.
    template <typename T>
        requires std::is_integral_v<T> && (!std::is_same_v<T, bool>)
    BigInteger(const T value) { // NOLINT(google-explicit-constructor)
        if constexpr (std::is_signed_v<T>) {
            using Unsigned = std::make_unsigned_t<T>;
            negative_      = value < 0;
            // Two's complement negation of the unsigned value also handles the minimum value.
            AssignMagnitude(negative_ ? Unsigned(0) - static_cast<Unsigned>(value) : static_cast<Unsigned>(value));
        } else {
            AssignMagnitude(value);
        }
    }

    // ------------------------------------------------------------------------
    // Queries and conversions
    // ------------------------------------------------------------------------

    bool IsZero() const {
        return limbs_.empty();
    }

    bool IsNegative() const {
        return negative_;
    }

    //! Number of bits of the magnitude (0 for zero).
    std::size_t BitLength() const {
        if (limbs_.empty()) {
            return 0;
        }
        return (limbs_.size() - 1) * 64 + static_cast<std::size_t>(std::bit_width(limbs_.back()));
    }

    //! Value of bit `index` of the magnitude.
    bool TestBit(const std::size_t index) const {
        const std::size_t limb = index / 64;
        return limb < limbs_.size() && ((limbs_[limb] >> (index % 64)) & 1U) != 0;
    }

    //! Unsigned integers receive the low bits of the magnitude; negative values are
    //! rejected. Floating-point types receive the value rounded to nearest, ties to even.
    template <typename T>
    T convert_to() const {
        if constexpr (std::is_floating_point_v<T>) {
            return ToFloatingPoint<T>();
        } else {
            static_assert(std::is_integral_v<T> && !std::is_same_v<T, bool>, "unsupported conversion target");
            if constexpr (std::is_unsigned_v<T>) {
                if (negative_) {
                    throw std::range_error("BigInteger: cannot convert a negative value to an unsigned type");
                }
                return static_cast<T>(LowBits());
            } else {
                using Unsigned = std::make_unsigned_t<T>;
                const auto low = static_cast<Unsigned>(LowBits());
                return static_cast<T>(negative_ ? Unsigned(0) - low : low);
            }
        }
    }

    std::string ToHexString() const {
        if (limbs_.empty()) {
            return "0x0";
        }
        static constexpr char kDigits[] = "0123456789abcdef";
        std::string           digits;
        for (std::size_t bit = BitLength(); bit > 0;) {
            const std::size_t width = bit % 4 == 0 ? 4 : bit % 4;
            bit -= width;
            unsigned nibble = 0;
            for (std::size_t i = width; i > 0; --i) {
                nibble = (nibble << 1) | (TestBit(bit + i - 1) ? 1U : 0U);
            }
            digits.push_back(kDigits[nibble]);
        }
        return (negative_ ? "-0x" : "0x") + digits;
    }

    friend std::ostream& operator<<(std::ostream& out, const BigInteger& value) {
        return out << value.ToHexString();
    }

    // ------------------------------------------------------------------------
    // Comparison
    // ------------------------------------------------------------------------

    friend bool operator==(const BigInteger& lhs, const BigInteger& rhs) {
        return lhs.negative_ == rhs.negative_ && lhs.limbs_ == rhs.limbs_;
    }

    friend std::strong_ordering operator<=>(const BigInteger& lhs, const BigInteger& rhs) {
        if (lhs.negative_ != rhs.negative_) {
            return lhs.negative_ ? std::strong_ordering::less : std::strong_ordering::greater;
        }
        const std::strong_ordering magnitude = CompareMagnitudes(lhs.limbs_, rhs.limbs_);
        return lhs.negative_ ? 0 <=> magnitude : magnitude;
    }

    // ------------------------------------------------------------------------
    // Arithmetic
    // ------------------------------------------------------------------------

    BigInteger operator-() const {
        BigInteger result = *this;
        result.negative_  = !result.limbs_.empty() && !negative_;
        return result;
    }

    BigInteger& operator+=(const BigInteger& rhs) {
        AddSigned(rhs, rhs.negative_);
        return *this;
    }

    BigInteger& operator-=(const BigInteger& rhs) {
        AddSigned(rhs, !rhs.negative_);
        return *this;
    }

    BigInteger& operator*=(const BigInteger& rhs) {
        const bool negative = negative_ != rhs.negative_;
        limbs_              = MultiplyMagnitudes(limbs_, rhs.limbs_);
        negative_           = negative && !limbs_.empty();
        return *this;
    }

    BigInteger& operator/=(const BigInteger& rhs) {
        BigInteger remainder;
        DivideTruncated(*this, rhs, this, &remainder);
        return *this;
    }

    BigInteger& operator%=(const BigInteger& rhs) {
        BigInteger quotient;
        DivideTruncated(*this, rhs, &quotient, this);
        return *this;
    }

    BigInteger& operator++() {
        return *this += 1;
    }

    BigInteger& operator--() {
        return *this -= 1;
    }

    BigInteger operator++(int) {
        BigInteger previous = *this;
        *this += 1;
        return previous;
    }

    BigInteger operator--(int) {
        BigInteger previous = *this;
        *this -= 1;
        return previous;
    }

    friend BigInteger operator+(BigInteger lhs, const BigInteger& rhs) {
        return lhs += rhs;
    }

    friend BigInteger operator-(BigInteger lhs, const BigInteger& rhs) {
        return lhs -= rhs;
    }

    friend BigInteger operator*(BigInteger lhs, const BigInteger& rhs) {
        return lhs *= rhs;
    }

    friend BigInteger operator/(BigInteger lhs, const BigInteger& rhs) {
        return lhs /= rhs;
    }

    friend BigInteger operator%(BigInteger lhs, const BigInteger& rhs) {
        return lhs %= rhs;
    }

    //! Quotient (truncated toward zero) and remainder in one division.
    friend void DivideWithRemainder(
        const BigInteger& dividend, const BigInteger& divisor, BigInteger& quotient, BigInteger& remainder) {
        DivideTruncated(dividend, divisor, &quotient, &remainder);
    }

    // ------------------------------------------------------------------------
    // Bit operations (defined for non-negative values only)
    // ------------------------------------------------------------------------

    template <std::integral Shift>
    BigInteger& operator<<=(const Shift bits) {
        RequireNonNegativeShift(bits);
        ShiftLeftMagnitude(limbs_, static_cast<std::size_t>(bits));
        return *this;
    }

    template <std::integral Shift>
    BigInteger& operator>>=(const Shift bits) {
        RequireNonNegativeShift(bits);
        if (negative_) {
            throw std::domain_error("BigInteger: right shift of a negative value");
        }
        ShiftRightMagnitude(limbs_, static_cast<std::size_t>(bits));
        return *this;
    }

    template <std::integral Shift>
    friend BigInteger operator<<(BigInteger value, const Shift bits) {
        return value <<= bits;
    }

    template <std::integral Shift>
    friend BigInteger operator>>(BigInteger value, const Shift bits) {
        return value >>= bits;
    }

    //! Bitwise AND with a 64-bit mask; the value must be non-negative.
    friend BigInteger operator&(const BigInteger& value, const std::uint64_t mask) {
        if (value.negative_) {
            throw std::domain_error("BigInteger: bitwise AND of a negative value");
        }
        return BigInteger(value.LowBits() & mask);
    }

private:
    // ------------------------------------------------------------------------
    // Helpers on magnitudes (little-endian limb vectors without leading zeros)
    // ------------------------------------------------------------------------

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
    using DoubleLimb = unsigned __int128;
#pragma GCC diagnostic pop

    using Magnitude = std::vector<Limb>;

    template <typename Unsigned>
    void AssignMagnitude(Unsigned value) {
        limbs_.clear();
        while (value != 0) {
            limbs_.push_back(static_cast<Limb>(value));
            if constexpr (sizeof(Unsigned) > sizeof(Limb)) {
                value >>= 64;
            } else {
                value = 0;
            }
        }
    }

    Limb LowBits() const {
        return limbs_.empty() ? 0 : limbs_.front();
    }

    static void Trim(Magnitude& magnitude) {
        while (!magnitude.empty() && magnitude.back() == 0) {
            magnitude.pop_back();
        }
    }

    template <typename Shift>
    static void RequireNonNegativeShift(const Shift bits) {
        if constexpr (std::is_signed_v<Shift>) {
            if (bits < 0) {
                throw std::domain_error("BigInteger: negative shift count");
            }
        }
    }

    static std::strong_ordering CompareMagnitudes(const Magnitude& lhs, const Magnitude& rhs) {
        if (lhs.size() != rhs.size()) {
            return lhs.size() <=> rhs.size();
        }
        for (std::size_t i = lhs.size(); i > 0; --i) {
            if (lhs[i - 1] != rhs[i - 1]) {
                return lhs[i - 1] <=> rhs[i - 1];
            }
        }
        return std::strong_ordering::equal;
    }

    //! lhs += rhs (Knuth's Algorithm A).
    static void AddMagnitudes(Magnitude& lhs, const Magnitude& rhs) {
        if (lhs.size() < rhs.size()) {
            lhs.resize(rhs.size(), 0);
        }
        Limb carry = 0;
        for (std::size_t i = 0; i < lhs.size(); ++i) {
            const DoubleLimb sum = DoubleLimb{lhs[i]} + (i < rhs.size() ? rhs[i] : 0) + carry;
            lhs[i]               = static_cast<Limb>(sum);
            carry                = static_cast<Limb>(sum >> 64);
            if (carry == 0 && i >= rhs.size()) {
                break;
            }
        }
        if (carry != 0) {
            lhs.push_back(carry);
        }
    }

    //! lhs -= rhs for lhs >= rhs (Knuth's Algorithm S).
    static void SubtractMagnitudes(Magnitude& lhs, const Magnitude& rhs) {
        Limb borrow = 0;
        for (std::size_t i = 0; i < lhs.size(); ++i) {
            const Limb subtrahend = i < rhs.size() ? rhs[i] : 0;
            if (subtrahend == 0 && borrow == 0 && i >= rhs.size()) {
                break;
            }
            const Limb difference = lhs[i] - subtrahend;
            const Limb next       = (lhs[i] < subtrahend || difference < borrow) ? 1 : 0;
            lhs[i]                = difference - borrow;
            borrow                = next;
        }
        Trim(lhs);
    }

    //! *this += (negative ? -1 : 1) * |rhs|
    void AddSigned(const BigInteger& rhs, const bool rhs_negative) {
        if (rhs.limbs_.empty()) {
            return;
        }
        if (negative_ == rhs_negative || limbs_.empty()) {
            negative_ = rhs_negative;
            AddMagnitudes(limbs_, rhs.limbs_);
            return;
        }
        if (CompareMagnitudes(limbs_, rhs.limbs_) >= 0) {
            SubtractMagnitudes(limbs_, rhs.limbs_);
        } else {
            Magnitude result = rhs.limbs_;
            SubtractMagnitudes(result, limbs_);
            limbs_    = std::move(result);
            negative_ = rhs_negative;
        }
        if (limbs_.empty()) {
            negative_ = false;
        }
    }

    //! Schoolbook product (Knuth's Algorithm M).
    static Magnitude MultiplyMagnitudes(const Magnitude& lhs, const Magnitude& rhs) {
        if (lhs.empty() || rhs.empty()) {
            return {};
        }
        Magnitude product(lhs.size() + rhs.size(), 0);
        for (std::size_t i = 0; i < lhs.size(); ++i) {
            Limb carry = 0;
            for (std::size_t j = 0; j < rhs.size(); ++j) {
                const DoubleLimb term = DoubleLimb{lhs[i]} * rhs[j] + product[i + j] + carry;
                product[i + j]        = static_cast<Limb>(term);
                carry                 = static_cast<Limb>(term >> 64);
            }
            product[i + rhs.size()] = carry;
        }
        Trim(product);
        return product;
    }

    static void ShiftLeftMagnitude(Magnitude& magnitude, const std::size_t bits) {
        if (magnitude.empty() || bits == 0) {
            return;
        }
        const std::size_t limb_shift = bits / 64;
        const unsigned    bit_shift  = static_cast<unsigned>(bits % 64);
        if (bit_shift != 0) {
            Limb carry = 0;
            for (Limb& limb: magnitude) {
                const Limb next = limb >> (64 - bit_shift);
                limb            = (limb << bit_shift) | carry;
                carry           = next;
            }
            if (carry != 0) {
                magnitude.push_back(carry);
            }
        }
        magnitude.insert(magnitude.begin(), limb_shift, 0);
    }

    static void ShiftRightMagnitude(Magnitude& magnitude, const std::size_t bits) {
        const std::size_t limb_shift = bits / 64;
        if (limb_shift >= magnitude.size()) {
            magnitude.clear();
            return;
        }
        magnitude.erase(magnitude.begin(), magnitude.begin() + static_cast<std::ptrdiff_t>(limb_shift));
        const unsigned bit_shift = static_cast<unsigned>(bits % 64);
        if (bit_shift != 0) {
            for (std::size_t i = 0; i < magnitude.size(); ++i) {
                const Limb high = i + 1 < magnitude.size() ? magnitude[i + 1] << (64 - bit_shift) : 0;
                magnitude[i]    = (magnitude[i] >> bit_shift) | high;
            }
        }
        Trim(magnitude);
    }

    //! Quotient and remainder of magnitudes, dividend >= divisor > 0 (Knuth's Algorithm D).
    static void DivideMagnitudes(
        const Magnitude& dividend, const Magnitude& divisor, Magnitude& quotient, Magnitude& remainder) {
        const std::size_t n = divisor.size();

        if (n == 1) {
            // Short division by a single limb.
            quotient.assign(dividend.size(), 0);
            DoubleLimb rest = 0;
            for (std::size_t i = dividend.size(); i > 0; --i) {
                const DoubleLimb current = (rest << 64) | dividend[i - 1];
                quotient[i - 1]          = static_cast<Limb>(current / divisor[0]);
                rest                     = current % divisor[0];
            }
            Trim(quotient);
            remainder.assign(1, static_cast<Limb>(rest));
            Trim(remainder);
            return;
        }

        // D1: normalize so that the top limb of the divisor has its highest bit set.
        const unsigned shift = static_cast<unsigned>(std::countl_zero(divisor.back()));
        Magnitude      v     = divisor;
        Magnitude      u     = dividend;
        ShiftLeftMagnitude(v, shift);
        ShiftLeftMagnitude(u, shift);
        if (u.size() == dividend.size()) {
            u.push_back(0); // u needs one limb more than the dividend
        }

        const std::size_t m = u.size() - n - 1;
        quotient.assign(m + 1, 0);

        const DoubleLimb base      = DoubleLimb{1} << 64;
        const Limb       v_top     = v[n - 1];
        const Limb       v_next    = v[n - 2];

        for (std::size_t j = m + 1; j > 0;) {
            --j;

            // D3: estimate the quotient limb from the top two limbs of the current remainder.
            const DoubleLimb top = (DoubleLimb{u[j + n]} << 64) | u[j + n - 1];
            DoubleLimb       q   = top / v_top;
            DoubleLimb       r   = top % v_top;
            while (q >= base || q * v_next > ((r << 64) | u[j + n - 2])) {
                --q;
                r += v_top;
                if (r >= base) {
                    break;
                }
            }

            // D4: multiply and subtract q * v from u[j .. j + n].
            Limb mul_carry = 0;
            Limb borrow    = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const DoubleLimb product = q * v[i] + mul_carry;
                mul_carry                = static_cast<Limb>(product >> 64);
                const Limb low           = static_cast<Limb>(product);
                const Limb difference    = u[i + j] - low;
                const Limb next          = (u[i + j] < low || difference < borrow) ? 1 : 0;
                u[i + j]                 = difference - borrow;
                borrow                   = next;
            }
            const Limb difference = u[j + n] - mul_carry;
            const bool negative   = u[j + n] < mul_carry || difference < borrow;
            u[j + n]              = difference - borrow;

            // D5/D6: if the estimate was one too large, add v back once.
            if (negative) {
                --q;
                Limb carry = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    const DoubleLimb sum = DoubleLimb{u[i + j]} + v[i] + carry;
                    u[i + j]             = static_cast<Limb>(sum);
                    carry                = static_cast<Limb>(sum >> 64);
                }
                u[j + n] += carry; // wraps around, cancelling the borrow
            }

            quotient[j] = static_cast<Limb>(q);
        }
        Trim(quotient);

        // D8: unnormalize the remainder.
        u.resize(n);
        Trim(u);
        ShiftRightMagnitude(u, shift);
        remainder = std::move(u);
    }

    //! Truncating division; either output may alias the dividend.
    static void
    DivideTruncated(const BigInteger& dividend, const BigInteger& divisor, BigInteger* quotient, BigInteger* remainder) {
        if (divisor.limbs_.empty()) {
            throw std::overflow_error("BigInteger: division by zero");
        }

        const bool quotient_negative  = dividend.negative_ != divisor.negative_;
        const bool remainder_negative = dividend.negative_;

        Magnitude q;
        Magnitude r;
        if (CompareMagnitudes(dividend.limbs_, divisor.limbs_) < 0) {
            r = dividend.limbs_;
        } else {
            DivideMagnitudes(dividend.limbs_, divisor.limbs_, q, r);
        }

        quotient->limbs_     = std::move(q);
        quotient->negative_  = quotient_negative && !quotient->limbs_.empty();
        remainder->limbs_    = std::move(r);
        remainder->negative_ = remainder_negative && !remainder->limbs_.empty();
    }

    //! Rounds the magnitude to nearest (ties to even) at the precision of T.
    template <typename T>
    T ToFloatingPoint() const {
        const std::size_t bits = BitLength();
        T                 result;
        constexpr std::size_t digits = std::numeric_limits<T>::digits;
        if (bits <= 64) {
            // Integer-to-floating conversion rounds to nearest under the default rounding mode.
            result = static_cast<T>(LowBits());
        } else if (bits <= digits) {
            // Exactly representable (e.g. 113-bit quad-precision long double).
            result = 0;
            for (std::size_t i = limbs_.size(); i > 0; --i) {
                result = result * static_cast<T>(18446744073709551616.0L) + static_cast<T>(limbs_[i - 1]);
            }
        } else {
            std::size_t shift    = bits - digits;
            Magnitude   mantissa = limbs_;
            ShiftRightMagnitude(mantissa, shift);

            const bool round_bit = TestBit(shift - 1);
            bool       sticky    = false;
            for (std::size_t i = 0; i + 1 < shift && !sticky; ++i) {
                if (i % 64 == 0 && i + 64 < shift && limbs_[i / 64] == 0) {
                    i += 63; // skip a zero limb entirely
                    continue;
                }
                sticky = TestBit(i);
            }

            if (round_bit && (sticky || (!mantissa.empty() && (mantissa.front() & 1U) != 0))) {
                AddMagnitudes(mantissa, Magnitude{1});
                if (static_cast<std::size_t>(std::bit_width(mantissa.back())) + (mantissa.size() - 1) * 64 > digits) {
                    ShiftRightMagnitude(mantissa, 1);
                    ++shift;
                }
            }

            // The mantissa has at most `digits` bits, so this accumulation is exact.
            T value = 0;
            for (std::size_t i = mantissa.size(); i > 0; --i) {
                value = value * static_cast<T>(18446744073709551616.0L) + static_cast<T>(mantissa[i - 1]);
            }
            result = std::ldexp(value, static_cast<int>(std::min<std::size_t>(shift, std::numeric_limits<int>::max())));
        }
        return negative_ ? -result : result;
    }

    Magnitude limbs_;
    bool      negative_ = false;
};

//! Index of the most significant set bit of a positive value.
inline std::size_t msb(const BigInteger& value) {
    if (value <= 0) {
        throw std::domain_error("BigInteger: msb requires a positive value");
    }
    return value.BitLength() - 1;
}

} // namespace kagen

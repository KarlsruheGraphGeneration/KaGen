#include "kagen/tools/big_integer.h"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

using namespace kagen;

namespace {
// Reference values below were computed with Python's arbitrary-precision integers.

BigInteger Binomial(const std::uint64_t n, const std::uint64_t k) {
    BigInteger result = 1;
    for (std::uint64_t i = 1; i <= k; ++i) {
        result *= BigInteger(n - k + i);
        result /= BigInteger(i);
    }
    return result;
}

BigInteger PowerOfTwo(const std::size_t exponent) {
    return BigInteger(1) << exponent;
}

std::uint64_t SpecialOrRandomLimb(std::mt19937_64& rng) {
    static constexpr std::uint64_t kSpecial[] = {
        0, 1, 2, 0x7fffffffffffffffULL, 0x8000000000000000ULL, ~0ULL, ~0ULL - 1, 0x8000000000000001ULL};
    return rng() % 3 == 0 ? kSpecial[rng() % 8] : rng();
}

BigInteger RandomValue(std::mt19937_64& rng, const int max_limbs) {
    BigInteger value = 0;
    for (int i = static_cast<int>(rng() % (max_limbs + 1)); i > 0; --i) {
        value = (value << 64) + BigInteger(SpecialOrRandomLimb(rng));
    }
    return rng() % 3 == 0 ? -value : value;
}
} // namespace

TEST(BigIntegerTest, ConstructionAndHexString) {
    EXPECT_EQ(BigInteger().ToHexString(), "0x0");
    EXPECT_EQ(BigInteger(0).ToHexString(), "0x0");
    EXPECT_EQ(BigInteger(255).ToHexString(), "0xff");
    EXPECT_EQ(BigInteger(-255).ToHexString(), "-0xff");
    EXPECT_EQ(BigInteger(~0ULL).ToHexString(), "0xffffffffffffffff");
    EXPECT_EQ(BigInteger(std::numeric_limits<long long>::min()).ToHexString(), "-0x8000000000000000");
    EXPECT_EQ(PowerOfTwo(64).ToHexString(), "0x10000000000000000");
    EXPECT_FALSE((-BigInteger(0)).IsNegative());
}

TEST(BigIntegerTest, KnownCombinatorialValues) {
    EXPECT_EQ(Binomial(100, 50).ToHexString(), "0x145ff5d3b1070380dc8085568");

    BigInteger factorial = 1;
    for (int i = 2; i <= 30; ++i) {
        factorial *= i;
    }
    EXPECT_EQ(factorial.ToHexString(), "0xd13f6370f96865df5dd54000000");

    const BigInteger a = Binomial(1ULL << 20, 64);
    const BigInteger b = Binomial(1ULL << 16, 40);
    EXPECT_EQ(
        a.ToHexString(),
        "0x1005ea852772a309e9c0bb6a46a339da25345315fdc610e653cb55f68d41c491cd3fb91b69dc2829c9009b6a916c0fabe6c9fc60d4"
        "4ee6f264c4362a5ff6e9a0681c24a965edffdc241dab45a67ad03bf502378968db37da8ad34b7e06542fc2c15e0423366693bca60b6ad"
        "1578f872b67f42729c2030031fffc000");
    EXPECT_EQ(
        (a / b).ToHexString(),
        "0x90d686c3862c12029b460c9a851189024d3639677f2186cf4c6d923bbe5a265371284c9bbfbaf9982df9572aa42110723652b8cbd55"
        "cc432140872eef6e79c");
    EXPECT_EQ(
        (a % b).ToHexString(),
        "0x9275499e84c538b879216b3712fa137c74513da5d94f357761b6231cf20c048e04e47b894152cf05600f5620b4cfcf83e437513bc11"
        "c77acb4fd4000");
    EXPECT_EQ(
        (a - b).ToHexString(),
        "0x1005ea852772a309e9c0bb6a46a339da25345315fdc610e653cb55f68d41c491cd3fb91b69dc2829c9009b6a916c0fabe6c9fc60d4"
        "4ee6f264c4362a5ff6e98416018425ef8c4b7413756857c5d6df6ea7b3b4ddd72525b1133cb7522dbcf69088438b133f73b5fb171be6"
        "6f1589713240c093c729a26fafa996000");
    EXPECT_EQ(
        (a * b).ToHexString(),
        "0x1c5c93654b5b5a1600b802f8b7d96a83460651ffc6fadbbb97c0583aaa45943de20fed84a1b69ced857b96ebdaf4f32eea5434f55"
        "2053d856336f181efa23ae2d28ef25cc42f5b545183cf2c49ff892b34ce5d4165937f342a8b82a76f3fe7da3f5994d75390c2eb861f5b"
        "091864b5c38a8efd024c903e0632467ae38779705758d7e5b7cc503e9e4822f60c3b893e32a4b69f0712b8fdc9af0a1e20769cbe967e6"
        "f515097b24727a596986594ca827249de2a668000000");
}

TEST(BigIntegerTest, SignedArithmeticFollowsBuiltInIntegers) {
    EXPECT_EQ(BigInteger(-7) / 2, -3);
    EXPECT_EQ(BigInteger(-7) % 2, -1);
    EXPECT_EQ(BigInteger(7) / -2, -3);
    EXPECT_EQ(BigInteger(7) % -2, 1);
    EXPECT_EQ(BigInteger(-7) / -2, 3);
    EXPECT_EQ(BigInteger(-7) % -2, -1);
    EXPECT_EQ(BigInteger(3) - 5, -2);
    EXPECT_EQ(BigInteger(-3) * -5, 15);
    EXPECT_EQ(PowerOfTwo(128) - PowerOfTwo(128), 0);
    EXPECT_FALSE((PowerOfTwo(128) - PowerOfTwo(128)).IsNegative());
    EXPECT_EQ((PowerOfTwo(128) + 1) * (PowerOfTwo(128) - 1), PowerOfTwo(256) - 1);

    BigInteger value = PowerOfTwo(64);
    EXPECT_EQ(--value, BigInteger(~0ULL));
    EXPECT_EQ(value++, BigInteger(~0ULL));
    EXPECT_EQ(value, PowerOfTwo(64));
}

TEST(BigIntegerTest, ComparisonsWithBuiltInIntegers) {
    const BigInteger big = PowerOfTwo(100);
    EXPECT_TRUE(big > 0);
    EXPECT_TRUE(0 < big);
    EXPECT_TRUE(-big < 0);
    EXPECT_TRUE(-big < big);
    EXPECT_TRUE(big > std::numeric_limits<std::uint64_t>::max());
    EXPECT_TRUE(BigInteger(5) <= 5);
    EXPECT_TRUE(BigInteger(-5) >= -5);
    EXPECT_TRUE(BigInteger(-6) < -5);
    EXPECT_TRUE(-PowerOfTwo(100) < -PowerOfTwo(99));
}

TEST(BigIntegerTest, ShiftsAndBits) {
    EXPECT_EQ(BigInteger(1) << 0, 1);
    EXPECT_EQ((BigInteger(3) << 127).ToHexString(), "0x180000000000000000000000000000000");
    EXPECT_EQ(PowerOfTwo(200) >> 199, 2);
    EXPECT_EQ(PowerOfTwo(200) >> 201, 0);
    EXPECT_EQ((PowerOfTwo(64) + 5) & 1, 1);
    EXPECT_EQ(PowerOfTwo(64) & 1, 0);
    EXPECT_EQ(msb(BigInteger(1)), 0u);
    EXPECT_EQ(msb(PowerOfTwo(64)), 64u);
    EXPECT_EQ(msb(PowerOfTwo(200) - 1), 199u);
    EXPECT_THROW(msb(BigInteger(0)), std::domain_error);
    EXPECT_THROW(msb(BigInteger(-4)), std::domain_error);
    EXPECT_THROW(BigInteger(-4) >> 1, std::domain_error);
    EXPECT_THROW(BigInteger(4) << -1, std::domain_error);
}

TEST(BigIntegerTest, IntegerConversions) {
    EXPECT_EQ(BigInteger(12345).convert_to<std::uint64_t>(), 12345u);
    // Unsigned targets receive the low bits of the magnitude.
    EXPECT_EQ(PowerOfTwo(70).convert_to<std::uint64_t>(), 0u);
    EXPECT_EQ((PowerOfTwo(64) + 5).convert_to<unsigned long long>(), 5u);
    EXPECT_EQ(BigInteger(-12).convert_to<long long>(), -12);
    EXPECT_THROW((void)BigInteger(-5).convert_to<std::uint64_t>(), std::range_error);
}

TEST(BigIntegerTest, FloatingPointConversionRoundsToNearestEven) {
    // A double has 53 significand bits: at 2^100 its spacing is 2^48 and half of it 2^47.
    EXPECT_EQ(PowerOfTwo(100).convert_to<double>(), std::ldexp(1.0, 100));
    EXPECT_EQ((PowerOfTwo(100) + PowerOfTwo(47)).convert_to<double>(), std::ldexp(1.0, 100));    // tie, to even
    EXPECT_EQ((PowerOfTwo(100) + PowerOfTwo(47) + 1).convert_to<double>(),                       // above the tie
              std::ldexp(1.0, 100) + std::ldexp(1.0, 48));
    EXPECT_EQ((PowerOfTwo(100) + 3 * PowerOfTwo(47)).convert_to<double>(),                       // tie, to even
              std::ldexp(1.0, 100) + std::ldexp(1.0, 49));
    EXPECT_EQ((PowerOfTwo(101) - 1).convert_to<double>(), std::ldexp(1.0, 101));                 // carries into a new bit
    EXPECT_EQ((-PowerOfTwo(100)).convert_to<double>(), -std::ldexp(1.0, 100));
    EXPECT_EQ((PowerOfTwo(60) + 1).convert_to<double>(), std::ldexp(1.0, 60));
    EXPECT_TRUE(std::isinf(PowerOfTwo(2000).convert_to<double>()));

    // The same checks at the precision of float (24 bits): spacing 2^77, half 2^76 at 2^100.
    EXPECT_EQ((PowerOfTwo(100) + PowerOfTwo(76)).convert_to<float>(), std::ldexp(1.0f, 100));
    EXPECT_EQ((PowerOfTwo(100) + PowerOfTwo(76) + 1).convert_to<float>(),
              std::ldexp(1.0f, 100) + std::ldexp(1.0f, 77));

    // Long double: exact for values that fit its significand, otherwise within half a unit.
    const BigInteger  value     = Binomial(1ULL << 20, 64);
    const long double converted = value.convert_to<long double>();
    const long double reference = std::ldexp(static_cast<long double>((value >> (msb(value) - 63)).convert_to<std::uint64_t>()),
                                             static_cast<int>(msb(value) - 63));
    EXPECT_LE(std::fabs(converted - reference), std::ldexp(1.0L, static_cast<int>(msb(value)) - 52));
}

TEST(BigIntegerTest, DivisionByZeroThrows) {
    EXPECT_THROW(BigInteger(1) / BigInteger(0), std::overflow_error);
    EXPECT_THROW(BigInteger(1) % BigInteger(0), std::overflow_error);
}

TEST(BigIntegerTest, DivisionNeedingTheAddBackCorrection) {
    // Operands for which the trial quotient of Knuth's Algorithm D is one too large
    // and the divisor has to be added back (step D6).
    BigInteger dividend = 0;
    for (const std::uint64_t limb:
         {0x7fffffffffffffffULL, ~0ULL, ~0ULL, 0x7fffffffffffffffULL, ~0ULL, 0x7fffffffffffffffULL, ~0ULL}) {
        dividend = (dividend << 64) + BigInteger(limb);
    }
    const BigInteger divisor =
        (BigInteger(0x8000000000000000ULL) << 192) + (BigInteger(~0ULL) << 64) + BigInteger(0xfffffffffffffff3ULL);

    EXPECT_EQ((dividend / divisor).ToHexString(), "0xfffffffffffffffffffffffffffffffdffffffffffffffff");
    EXPECT_EQ((dividend % divisor).ToHexString(), "0xf00000000000000007fffffffffffffe5fffffffffffffff2");
}

TEST(BigIntegerTest, RandomDivisionSatisfiesTheDivisionIdentity) {
    std::mt19937_64 rng(42);
    for (int iteration = 0; iteration < 20000; ++iteration) {
        const BigInteger dividend = RandomValue(rng, iteration % 5 == 0 ? 30 : 6);
        const BigInteger divisor  = RandomValue(rng, iteration % 7 == 0 ? 30 : 4);
        if (divisor == 0) {
            continue;
        }
        const BigInteger quotient  = dividend / divisor;
        const BigInteger remainder = dividend % divisor;
        const BigInteger magnitude = divisor < 0 ? -divisor : divisor;

        ASSERT_EQ(quotient * divisor + remainder, dividend) << dividend << " / " << divisor;
        ASSERT_LT(remainder < 0 ? -remainder : remainder, magnitude);
        ASSERT_TRUE(remainder == 0 || remainder.IsNegative() == dividend.IsNegative());
    }
}

TEST(BigIntegerTest, RandomArithmeticIsConsistent) {
    std::mt19937_64 rng(7);
    for (int iteration = 0; iteration < 20000; ++iteration) {
        const BigInteger a = RandomValue(rng, 8);
        const BigInteger b = RandomValue(rng, 8);
        const BigInteger c = RandomValue(rng, 8);
        ASSERT_EQ((a + b) - b, a);
        ASSERT_EQ(a + b, b + a);
        ASSERT_EQ(a * b, b * a);
        ASSERT_EQ(a * (b + c), a * b + a * c);
        ASSERT_EQ(-(a - b), b - a);
        if (a >= 0) {
            const unsigned shift = static_cast<unsigned>(rng() % 200);
            ASSERT_EQ((a << shift) >> shift, a);
            ASSERT_EQ(a << shift, a * PowerOfTwo(shift));
        }
    }
}

TEST(BigIntegerTest, MatchesNativeArithmeticOnSmallValues) {
    // High 64 bits of a 64 x 64 bit product, from 32-bit halves.
    const auto multiply_high = [](const std::uint64_t x, const std::uint64_t y) {
        const std::uint64_t x_low = x & 0xffffffffULL, x_high = x >> 32;
        const std::uint64_t y_low = y & 0xffffffffULL, y_high = y >> 32;
        const std::uint64_t low_low   = x_low * y_low;
        const std::uint64_t high_low  = x_high * y_low;
        const std::uint64_t low_high  = x_low * y_high;
        const std::uint64_t high_high = x_high * y_high;
        const std::uint64_t middle    = (low_low >> 32) + (high_low & 0xffffffffULL) + (low_high & 0xffffffffULL);
        return high_high + (high_low >> 32) + (low_high >> 32) + (middle >> 32);
    };

    std::mt19937_64 rng(3);
    for (int iteration = 0; iteration < 20000; ++iteration) {
        const std::uint64_t x       = rng() >> (rng() % 64);
        const std::uint64_t y       = (rng() >> (rng() % 64)) | 1U;
        const BigInteger    product = BigInteger(x) * BigInteger(y);

        ASSERT_EQ((product >> 64).convert_to<std::uint64_t>(), multiply_high(x, y));
        ASSERT_EQ(product.convert_to<std::uint64_t>(), x * y);
        ASSERT_EQ(BigInteger(x) / BigInteger(y), BigInteger(x / y));
        ASSERT_EQ(BigInteger(x) % BigInteger(y), BigInteger(x % y));
    }
}

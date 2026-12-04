#include "kagen/tools/flat_hash_set.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <random>
#include <unordered_set>
#include <vector>

using namespace kagen;

namespace {
std::vector<std::uint64_t> Sorted(const FlatHashSet64& set) {
    std::vector<std::uint64_t> keys(set.begin(), set.end());
    std::sort(keys.begin(), keys.end());
    return keys;
}
} // namespace

TEST(FlatHashSet64Test, EmptySet) {
    FlatHashSet64 set;
    EXPECT_TRUE(set.empty());
    EXPECT_EQ(set.size(), 0u);
    EXPECT_FALSE(set.contains(0));
    EXPECT_FALSE(set.contains(~std::uint64_t{0}));
    EXPECT_EQ(set.begin(), set.end());
}

TEST(FlatHashSet64Test, InsertReportsWhetherKeyIsNew) {
    FlatHashSet64 set;
    EXPECT_TRUE(set.insert(42).second);
    EXPECT_FALSE(set.insert(42).second);
    EXPECT_TRUE(set.contains(42));
    EXPECT_FALSE(set.contains(43));
    EXPECT_EQ(set.size(), 1u);
}

TEST(FlatHashSet64Test, StoresEveryKeyValueIncludingEmptyMarker) {
    FlatHashSet64       set;
    const std::uint64_t max = ~std::uint64_t{0};

    for (const std::uint64_t key: {std::uint64_t{0}, std::uint64_t{1}, max - 1, max}) {
        EXPECT_TRUE(set.insert(key).second);
        EXPECT_FALSE(set.insert(key).second);
    }

    EXPECT_EQ(set.size(), 4u);
    EXPECT_TRUE(set.contains(max));
    EXPECT_EQ(Sorted(set), (std::vector<std::uint64_t>{0, 1, max - 1, max}));
}

TEST(FlatHashSet64Test, MatchesStdUnorderedSetUnderRandomInsertions) {
    std::mt19937_64                         rng(1);
    std::uniform_int_distribution<unsigned> small(0, 5000);
    FlatHashSet64                           set;
    std::unordered_set<std::uint64_t>       reference;

    for (int i = 0; i < 20000; ++i) {
        // Mix dense small keys (many duplicates) with arbitrary 64-bit keys.
        const std::uint64_t key = (i % 3 == 0) ? rng() : small(rng);
        EXPECT_EQ(set.insert(key).second, reference.insert(key).second);
    }

    EXPECT_EQ(set.size(), reference.size());
    for (const std::uint64_t key: reference) {
        EXPECT_TRUE(set.contains(key));
    }

    std::vector<std::uint64_t> expected(reference.begin(), reference.end());
    std::sort(expected.begin(), expected.end());
    EXPECT_EQ(Sorted(set), expected);
}

TEST(FlatHashSet64Test, ClearRemovesEverythingAndSetStaysUsable) {
    FlatHashSet64 set;

    // Large table that clear() releases, then a small table that it keeps.
    for (const std::size_t count: {std::size_t{100000}, std::size_t{10}}) {
        set.reserve(count);
        for (std::uint64_t key = 0; key < count; ++key) {
            set.insert(key * 7919);
        }
        EXPECT_EQ(set.size(), count);

        set.insert(~std::uint64_t{0});
        set.clear();

        EXPECT_TRUE(set.empty());
        EXPECT_FALSE(set.contains(0));
        EXPECT_FALSE(set.contains(7919));
        EXPECT_FALSE(set.contains(~std::uint64_t{0}));
        EXPECT_EQ(set.begin(), set.end());

        EXPECT_TRUE(set.insert(5).second);
        EXPECT_EQ(Sorted(set), std::vector<std::uint64_t>{5});
        set.clear();
    }
}

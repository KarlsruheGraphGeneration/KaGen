/*******************************************************************************
 * kagen/tools/flat_hash_set.h
 *
 * Open-addressing hash set for 64-bit integer keys with linear probing.
 *
 * Keys are spread over the table with the 64-bit finalizer "fmix64" of
 * MurmurHash3 by Austin Appleby. MurmurHash3 "was written by Austin Appleby,
 * and is placed in the public domain. The author hereby disclaims copyright to
 * this source code." (https://github.com/aappleby/smhasher,
 * src/MurmurHash3.cpp). The finalizer below reproduces its shifts and
 * multipliers; everything else in this file is original KaGen code.
 *
 * Published under the BSD-2 license in the LICENSE file.
 ******************************************************************************/
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <utility>
#include <vector>

namespace kagen {

//! Set of 64-bit keys stored in one flat array. Iteration order is unspecified.
//!
//! The table keeps its load factor at or below 1/2. One key value is used as the
//! marker for empty slots; that key is tracked by a separate flag, so every
//! 64-bit value can be stored.
class FlatHashSet64 {
public:
    using value_type = std::uint64_t;

    class const_iterator {
    public:
        using iterator_category = std::forward_iterator_tag;
        using value_type        = std::uint64_t;
        using difference_type   = std::ptrdiff_t;
        using pointer           = const std::uint64_t*;
        using reference         = std::uint64_t;

        const_iterator() = default;

        reference operator*() const {
            return position_ < set_->slots_.size() ? set_->slots_[position_] : kEmptySlot;
        }

        const_iterator& operator++() {
            ++position_;
            SkipEmptySlots();
            return *this;
        }

        const_iterator operator++(int) {
            const_iterator previous = *this;
            ++*this;
            return previous;
        }

        bool operator==(const const_iterator& other) const {
            return position_ == other.position_;
        }

        bool operator!=(const const_iterator& other) const {
            return position_ != other.position_;
        }

    private:
        friend class FlatHashSet64;

        // Positions 0 .. capacity-1 are slots; position capacity stands for the
        // key equal to the empty marker (if present); capacity + 1 is the end.
        const_iterator(const FlatHashSet64* set, const std::size_t position) : set_(set), position_(position) {
            SkipEmptySlots();
        }

        void SkipEmptySlots() {
            const std::size_t capacity = set_->slots_.size();
            while (position_ < capacity && set_->slots_[position_] == kEmptySlot) {
                ++position_;
            }
            if (position_ == capacity && !set_->contains_empty_marker_) {
                ++position_;
            }
        }

        const FlatHashSet64* set_      = nullptr;
        std::size_t          position_ = 0;
    };

    FlatHashSet64() = default;

    std::size_t size() const {
        return size_;
    }

    bool empty() const {
        return size_ == 0;
    }

    //! Ensures room for `count` keys without rehashing.
    void reserve(const std::size_t count) {
        const std::size_t required = CapacityFor(count);
        if (required > slots_.size()) {
            Rehash(required);
        }
    }

    //! Removes all keys. A table much larger than its contents is released, so
    //! clearing stays proportional to the number of stored keys.
    void clear() {
        if (slots_.size() > kShrinkThreshold && size_ * 8 < slots_.size()) {
            std::vector<std::uint64_t>().swap(slots_);
        } else {
            std::fill(slots_.begin(), slots_.end(), kEmptySlot);
        }
        contains_empty_marker_ = false;
        size_                  = 0;
    }

    bool contains(const std::uint64_t key) const {
        if (key == kEmptySlot) {
            return contains_empty_marker_;
        }
        if (slots_.empty()) {
            return false;
        }

        const std::size_t mask = slots_.size() - 1;
        for (std::size_t slot = Hash(key) & mask;; slot = (slot + 1) & mask) {
            if (slots_[slot] == key) {
                return true;
            }
            if (slots_[slot] == kEmptySlot) {
                return false;
            }
        }
    }

    //! Inserts `key`; `second` is true if it was not present before.
    std::pair<const_iterator, bool> insert(const std::uint64_t key) {
        if (key == kEmptySlot) {
            const bool inserted    = !contains_empty_marker_;
            contains_empty_marker_ = true;
            size_ += inserted ? 1 : 0;
            return {const_iterator(this, slots_.size()), inserted};
        }

        if (CapacityFor(size_ + 1) > slots_.size()) {
            Rehash(std::max(CapacityFor(size_ + 1), slots_.size() * 2));
        }

        const std::size_t mask = slots_.size() - 1;
        for (std::size_t slot = Hash(key) & mask;; slot = (slot + 1) & mask) {
            if (slots_[slot] == key) {
                return {const_iterator(this, slot), false};
            }
            if (slots_[slot] == kEmptySlot) {
                slots_[slot] = key;
                ++size_;
                return {const_iterator(this, slot), true};
            }
        }
    }

    const_iterator begin() const {
        return const_iterator(this, 0);
    }

    const_iterator end() const {
        return const_iterator(this, slots_.size() + 1);
    }

private:
    static constexpr std::uint64_t kEmptySlot       = ~std::uint64_t{0};
    static constexpr std::size_t   kMinCapacity     = 16;
    static constexpr std::size_t   kShrinkThreshold = 1024;

    //! MurmurHash3 fmix64 (public domain, see the file header).
    static std::uint64_t Hash(std::uint64_t key) {
        key ^= key >> 33;
        key *= 0xff51afd7ed558ccdULL;
        key ^= key >> 33;
        key *= 0xc4ceb9fe1a85ec53ULL;
        key ^= key >> 33;
        return key;
    }

    //! Smallest power-of-two capacity that keeps the load factor of `count` keys at or below 1/2.
    static std::size_t CapacityFor(const std::size_t count) {
        std::size_t capacity = kMinCapacity;
        while (capacity < 2 * count) {
            capacity *= 2;
        }
        return capacity;
    }

    void Rehash(const std::size_t capacity) {
        std::vector<std::uint64_t> old(capacity, kEmptySlot);
        old.swap(slots_);

        const std::size_t mask = slots_.size() - 1;
        for (const std::uint64_t key: old) {
            if (key == kEmptySlot) {
                continue;
            }
            std::size_t slot = Hash(key) & mask;
            while (slots_[slot] != kEmptySlot) {
                slot = (slot + 1) & mask;
            }
            slots_[slot] = key;
        }
    }

    std::vector<std::uint64_t> slots_;
    std::size_t                size_                  = 0;
    bool                       contains_empty_marker_ = false;
};

} // namespace kagen

#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_OPERATIONS_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_OPERATIONS_HPP
#include <cmath>
#include <string>
#include <vector>

#include "arithmetic/ia/if.hpp"
#include "debruijn.hpp"

namespace geometry_kernel {

template<class T>
    requires(std::is_same_v<T, double>)
T max(const T& lhs, const T& rhs) {
    return std::max(lhs, rhs);
}

template<class T>
    requires(std::is_same_v<T, double>)
T min(const T& lhs, const T& rhs) {
    return std::min(lhs, rhs);
}

template<class T>
    requires(std::is_same_v<T, double>)
T sign(const T& value) {
    return static_cast<T>((value > T{0}) - (value < T{0}));
}

template<class RetT>
struct Union {
    static constexpr std::string name = "||";
    static constexpr size_t arity = 2;

    // Union() = default;

    RetT operator()(RetT left, RetT right) const {
        return max(left, right);
        // if (std::is_same_v<RetT, RAAR>) {
        //     return r_union(left, right);
        // }
        // return left + right + sqrt(left * left + right * right);
        // return (left + right + sqrt(left * left + right * right)) * sqrt(left * left + right *
        // right); return (left + right + sqrt(left * left + right * right)) * (left * left + right
        // * right);
    }
};

template<class RetT>
struct Intersection {
    static constexpr std::string name = "&&";
    static constexpr size_t arity = 2;

    RetT operator()(RetT left, RetT right) const {
        // return min(left, right);
        // if (std::is_same_v<RetT, RAAR>) {
        //     return r_intersection(left, right);
        // }
        // return left + right - sqrt(left * left + right * right);
        return min(left, right);
        // return (left + right - sqrt(left * left + right * right)) * sqrt(left * left + right *
        // right); return (left + right - sqrt(left * left + right * right)) *
        //        sqrt(left * left + right * right) / (RetT{1} + sqrt(left * left + right * right));
    }
};

template<class RetT>
struct Negation {
    static constexpr std::string name = "!";
    static constexpr size_t arity = 1;

    RetT operator()(RetT operand) const { return -operand; }
};

// Pipe operation
template<typename T, typename Function>
    requires(std::invocable<Function, T>)
constexpr auto operator|(T&& t, Function&& f) -> typename std::invoke_result_t<Function, T> {
    return std::invoke(std::forward<Function>(f), std::forward<T>(t));
}

// Bitwise operations
inline size_t next_bit(const std::vector<uint32_t>& bitmask, size_t start) {
    // Find next bit after the 'start' index inclusive
    size_t n = start >> 5;
    size_t m = start & 31;
    // Check bounds
    if (n >= bitmask.size()) {
        return bitmask.size() * 32;
    }

    uint32_t b = bitmask[n];
    if (b & (1 << m)) {
        return start; // trivial case
    }

    b &= 0xFFFFFFFF << m; // mask out lower bits
    while (!b) {
        n++;
        if (n >= bitmask.size()) {
            return bitmask.size() * 32;
        }
        b = bitmask[n]; // find non-zero 32 bits
    }
    size_t result = (n << 5) + debruijn::get((b & -b) * 0x077CB531U >> 27);
    return result;
}

inline int prev_bit(const std::vector<uint32_t>& bitmask, size_t start) {
    // Handle edge case for start = 0
    if (start == 0) {
        return -1;
    }

    // Find previous bit before the 'start' index not inclusive
    size_t n = static_cast<size_t>((start - 1) >> 5); // Get the block index
    size_t m = static_cast<size_t>((start - 1) & 31); // Get the bit position within block

    // Check bounds
    if (n >= bitmask.size()) {
        n = bitmask.size() - 1;
        m = 31;
    }

    uint32_t b = bitmask[n];
    if (b & (1 << m)) {
        return static_cast<int>(start - 1); // trivial case
    }

    b &= ~(0xFFFFFFFF << m); // mask out higher bits
    while (!b) {
        if (n == 0) {
            return -1; // no previous bit found
        }
        n--;
        b = bitmask[n]; // find non-zero 32 bits in previous block
    }

    // For finding the highest bit, we first reverse the bits in the word
    b = ((b & 0xFFFF0000) >> 16) | ((b & 0x0000FFFF) << 16);
    b = ((b & 0xFF00FF00) >> 8) | ((b & 0x00FF00FF) << 8);
    b = ((b & 0xF0F0F0F0) >> 4) | ((b & 0x0F0F0F0F) << 4);
    b = ((b & 0xCCCCCCCC) >> 2) | ((b & 0x33333333) << 2);
    b = ((b & 0xAAAAAAAA) >> 1) | ((b & 0x55555555) << 1);

    // Now we can use the same de Bruijn technique as next_bit, since the highest bit
    // is now the lowest bit in the reversed number
    size_t position = debruijn::get((b & -b) * 0x077CB531U >> 27);

    // Convert the position back (31 - position) since we reversed the bits
    position = 31 - position;

    return static_cast<int>((n << 5) + position);
}

} // namespace geometry_kernel
#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_OPERATIONS_HPP
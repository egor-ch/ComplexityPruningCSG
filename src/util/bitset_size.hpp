#ifndef PAWEMM_SRC_UTIL_BITSET_SIZE_HPP
#define PAWEMM_SRC_UTIL_BITSET_SIZE_HPP

#include <bitset>      // for bitset
#include <cstddef>     // for size_t
#include <type_traits> // for integral_constant

namespace util {

template<class Bitset>
struct BitsetSize;

/// Class template providing access to the number of bits in a std::bitset.
/**
 * \tparam n Number of bits in a std::bitset.
 */
template<std::size_t n>
struct BitsetSize<std::bitset<n>> : std::integral_constant<std::size_t, n> {};

/// Number of bits in a std::bitset.
template<class T>
inline constexpr std::size_t bitset_size_v = BitsetSize<T>::value;

} // namespace util

#endif // PAWEMM_SRC_UTIL_BITSET_SIZE_HPP

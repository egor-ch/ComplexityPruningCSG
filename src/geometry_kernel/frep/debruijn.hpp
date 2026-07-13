#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_DEBRUIJN_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_DEBRUIJN_HPP

#include <array>

namespace geometry_kernel {
namespace debruijn {
namespace detail {
constexpr uint32_t deBruijn32 = 0x077CB531UL;
constexpr std::array<uint32_t, 32> table = []() {
    std::array<uint32_t, 32> t{};
    for (uint32_t i = 0; i < 32; ++i) {
        t[(deBruijn32 << i) >> 27] = i;
    }
    return t;
}();
} // namespace detail

constexpr uint32_t get(size_t index) { return detail::table[index]; }
} // namespace debruijn
} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_DEBRUIJN_HPP
#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_SETS_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_SETS_HPP

#include <ranges> // for transform
#include <vector> // for vector

#include <range/v3/range.hpp> // for to
#include <range/v3/view.hpp>  // for concat

#include "util/math.hpp" // for ipow

#include "wlt/container/index.hpp"               // for Vector
#include "wlt/container/index_order/lexical.hpp" // for Lexical

namespace wlt::index {
namespace detail {

template<int dim>
std::vector<Vector<dim>> unit_ijks() {
    return ranges::views::concat(
               ranges::views::iota(0, dim) | ranges::views::transform([](auto axis) {
                   return (Vector<dim>::Unit(axis)).eval();
               }),
               ranges::views::iota(0, dim) | ranges::views::transform([](auto axis) {
                   return (-Vector<dim>::Unit(axis)).eval();
               })) |
           ranges::to<std::vector>();
}

template<int dim>
std::vector<Vector<dim>> unit_ijks_inf() {
    constexpr auto n_max = util::ipow(3, dim);
    static const index_order::Lexical<dim> ordering(Vector<dim>::Ones() * 3);
    // For the lexical ordering, n_max/2 index corresponds to zero ijk which should be excluded.
    return std::views::iota(0, n_max) |
           std::views::filter([n_max](auto idx) { return idx != n_max / 2; }) |
           std::ranges::views::transform([&](auto idx) -> Vector<dim> {
               return ordering.i2ijk(idx) - ordering.i2ijk((n_max - 1) / 2);
           }) |
           ranges::to<std::vector>();
}

} // namespace detail

/// A vector of all multidimensional indexes with unit length.
template<int dim>
// NOLINTNEXTLINE(readability-identifier-naming)
inline const std::vector<Vector<dim>> unit_ijks = detail::unit_ijks<dim>();

/// A vector of all multidimensional indexes with unit length in the uniform norm.
template<int dim>
// NOLINTNEXTLINE(readability-identifier-naming)
inline const std::vector<Vector<dim>> unit_ijks_inf = detail::unit_ijks_inf<dim>();

} // namespace wlt::index

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_SETS_HPP

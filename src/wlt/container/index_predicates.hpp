#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATES_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATES_HPP

#include <functional>  // for bind_front, greater_equal
#include <type_traits> // for decay

#include <boost/hana/functional/overload.hpp> // for overload // IWYU pragma: export

#include "wlt/container/index.hpp" // for Level, Vector

namespace wlt::index {

/// Checks that a level is not greater than the given value.
inline constexpr auto level_less_equal = [](Level level_max) {
    return std::bind_front(std::greater_equal<>{}, level_max);
};

/// Checks that a multidimensional index is not greater than the given value.
inline constexpr auto ijk_less_equal = []<int dim>(const index::Vector<dim>& ijk_max) {
    return [&](const index::Vector<dim>& ijk) noexcept {
        return (ijk_max.array() >= ijk.array()).all();
    };
};

/// Checks that the multidimensional index and level are not greater than the given values.
inline constexpr auto ijk_level_less_equal =
    []<int dim>(const index::Vector<dim>& ijk_max, Level level_max) {
        return boost::hana::overload(
            [=](const index::Vector<dim>& ijk) { return ijk_less_equal(ijk_max)(ijk); },
            [=](Level level) { return level <= level_max; });
    };

} // namespace wlt::index

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATES_HPP

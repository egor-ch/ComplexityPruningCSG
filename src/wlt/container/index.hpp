#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_HPP

#include <algorithm>  // for for_each, transform
#include <array>      // for array
#include <bit>        // for countr_zero
#include <bitset>     // for bitset
#include <cassert>    // for assert
#include <cstddef>    // for size_t
#include <cstdint>    // for int64_t // IWYU pragma: export
#include <functional> // for bit_or
#include <numeric>    // for reduce
#include <stdexcept>  // for domain_error
#include <utility>    // for index_sequence, make_index_sequence

// Inclusion of "util/eigen_plugins.hpp" should always precede <Eigen/Core>.
#include "util/eigen_plugins.hpp" // for DenseBase::operator>>=, operator>> // IWYU pragma: export
#include <Eigen/Core>             // for Vector // IWYU pragma: export

#include "util/yaml_serialization.hpp" // for convert // IWYU pragma: export

namespace wlt {

/// Level of resolution.
using Level = unsigned;

/// Tools for multidimensional index manipulation.
namespace index {

/// Integer type for indexing.
using Int = int;

/// Vector of integers.
template<int dim>
using Vector = Eigen::Vector<Int, dim>;

/// Dimensionality of the vector.
template<class Vector>
inline constexpr int dimension = Vector::RowsAtCompileTime;

/// Nullifies a certain number of last bits in each component of a multidimensional index.
/**
 * \param ijk Multidimensional index.
 * \param n_bits Number of nullified last bits.
 * \returns Modified multidimensional index.
 */
template<int dim>
auto truncate(const Vector<dim>& ijk, unsigned n_bits) noexcept {
    assert((ijk.array() >= 0).all());
    return ijk >> n_bits << n_bits;
}

/// Nullifies all bits in each index vector component except for a certain number of last bits.
/**
 * \param ijk Multidimensional index.
 * \param n_bits Number of preserved last bits.
 * \returns Modified multidimensional index.
 */
template<int dim>
auto modulo(const Vector<dim>& ijk, unsigned n_bits) noexcept {
    return ijk - truncate(ijk, n_bits);
}

/// Checks that a multidimensional index is non-negative.
/**
 * \param ijk Multidimensional index.
 * \throws std::domain_error when `ijk` has at least one negative component.
 */
template<int dim>
void check_ijk(const Vector<dim>& ijk) {
    if ((ijk.array() < 0).any()) {
        throw std::domain_error("Multidimensional index must be non-negative.");
    }
}

/// Checks that a multidimensional index is non-negative and bounded.
/**
 * \param ijk Multidimensional index.
 * \param bounds Vector containing maximum value for each component of a multidimensional index.
 * \throws std::domain_error when `ijk` exceeds the bounds or has at least one negative component.
 */
template<int dim>
void check_ijk(const Vector<dim>& ijk, const Vector<dim>& bounds) {
    check_ijk(ijk);
    if ((ijk.array() >= bounds.array()).any()) {
        throw std::domain_error("Multidimensional index must not exceed the bounds.");
    }
}

/// Checks that dimension sizes are positive.
/**
 * \param shape Dimension sizes.
 * \throws std::domain_error when at least one of the dimension sizes is non-positive.
 */
template<int dim>
void check_shape(const Vector<dim>& shape) {
    if ((shape.array() <= 0).any()) {
        throw std::domain_error("Dimension sizes must be positive.");
    }
}

/**
 * \param ijk Multidimensional index.
 * \param level_max The finest level of resolution.
 * \returns Levels corresponding to a given multidimensional index in each dimension.
 */
template<int dim>
auto mdlevel(const Vector<dim>& ijk, Level level_max) noexcept {
    assert((ijk.array() >= 0).all());
    std::array<Level, dim> result;
    std::ranges::transform(ijk, result.begin(), [=](auto idx) {
        return level_max -
               static_cast<Level>(std::countr_zero((1U << level_max) | static_cast<unsigned>(idx)));
    });
    return result;
}

/**
 * \param ijk Multidimensional index.
 * \param level_max The finest level of resolution.
 * \returns Level associated with a given multidimensional index.
 */
template<int dim>
Level level(const Vector<dim>& ijk, Level level_max) noexcept {
    assert((ijk.array() >= 0).all());
    return level_max - static_cast<Level>(std::countr_zero(
                           std::reduce(ijk.begin(), ijk.end(), 1U << level_max, std::bit_or<>())));
}

/// Converts a bitset to a multidimensional index.
/**
 * \param bitset Bitset to be converted.
 * \returns A multidimensional index with elements set to 1 for true and 0 for false in the bitset.
 */
template<std::size_t dim>
auto bitset2ijk(const std::bitset<dim>& bitset) {
    return [&]<auto... idx>(std::index_sequence<idx...>) {
        return Vector<dim>(Int{bitset[idx]}...);
    }(std::make_index_sequence<dim>{});
}

/// Returns the signed distance along each axis from a point to the specified orthotope.
/**
 * Each `i`th value of the result is negative if the index lies between 0 and `ijk_max[i]`.
 */
inline constexpr auto orthotope_distance = []<int dim>(const Vector<dim>& ijk_max) {
    check_ijk(ijk_max);
    return [=](const Vector<dim>& ijk) noexcept {
        return (-ijk).array().max((ijk - ijk_max).array());
    };
};

} // namespace index

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_HPP

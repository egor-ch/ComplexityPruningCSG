#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_MORTON_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_MORTON_HPP

#include <bit>         // for bit_ceil, bit_width
#include <cassert>     // for assert
#include <limits>      // for numeric_limits
#include <stdexcept>   // for invalid_argument
#include <type_traits> // for make_unsigned_t

#include "wlt/container/index.hpp" // for Int, Vector, check_shape

#include "../index_order.hpp" // for IndexOrder

namespace wlt::index_order {

/// The %Morton order.
/**
 * Mapping of a multidimensional index in [the Morton
 * order](https://en.wikipedia.org/wiki/Z-order_curve).
 */
template<int dimension>
    requires(dimension < std::numeric_limits<index::Int>::digits)
class Morton {
public:
    /// Name of the mapping.
    static constexpr auto class_name = "Morton";

    /// Dimensionality of the index.
    static constexpr int dim = dimension;

    /**
     * \param shape Vector containing maximum sizes in each dimension.
     * \throws std::domain_error when at least one of the dimension sizes is non-positive.
     * \throws std::overflow_error when the shape is too big for the current integer type.
     */
    explicit Morton(const index::Vector<dim>& shape)
        : shape_(shape),
          n_bits_(std::bit_width(std::bit_ceil(u_cast(shape.maxCoeff()))) - 1),
          n_max_(static_cast<index::Int>(u_cast(1) << u_cast(n_bits_ * dim))) {
        index::check_shape(shape);
        // Prevents overflow by casting 1 to a wide enough type.
        if ((u_cast(1) << u_cast(n_bits_)) > u_cast(max_valid_size())) {
            throw std::overflow_error("The shape is too big for the Morton order.");
        }
    }

    /// Converts N-D index to 1-D.
    /**
     * \param ijk N-D index.
     * \returns 1-D index.
     */
    index::Int ijk2i(const index::Vector<dim>& ijk) const {
        assert((ijk.array() < shape_.array()).all() && (ijk.array() >= 0).all());
        index::Int index = 0;
        for (int i = 0; i < n_bits_; i++) {
            for (int j = 0; j < dim; j++) {
                // NOLINTNEXTLINE(hicpp-signed-bitwise)
                index |= i_cast((u_cast(ijk[j]) & (1 << i)) << ((dim - 1) * i + j));
            }
        }
        return index;
    }

    /// Converts 1-D index to N-D.
    /**
     * \param index 1-D index.
     * \returns N-D index.
     */
    index::Vector<dim> i2ijk(index::Int index) const {
        assert(index < n_max_ && index >= 0);
        index::Vector<dim> ijk = index::Vector<dim>::Zero();
        for (int i = 0; i < n_bits_; i++) {
            for (int j = 0; j < dim; j++) {
                // NOLINTNEXTLINE(hicpp-signed-bitwise)
                ijk[j] += (index & (i_cast(1) << (dim * i + j))) >> ((dim - 1) * i + j);
            }
        }
        return ijk;
    }

    /**
     * \returns Maximum valid size in one dimension.
     */
    static index::Int max_valid_size() {
        return i_cast(u_cast(1) << u_cast((std::numeric_limits<index::Int>::digits - 1) / dim - 1));
    }

private:
    [[gnu::always_inline]] static auto i_cast(std::make_unsigned_t<index::Int> value) {
        return static_cast<index::Int>(value);
    }

    [[gnu::always_inline]] static auto u_cast(index::Int value) {
        return static_cast<std::make_unsigned_t<index::Int>>(value);
    }

    index::Vector<dim> shape_;
    int n_bits_;
    index::Int n_max_;
};

static_assert(IndexOrder<Morton<1>>);

} // namespace wlt::index_order

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_MORTON_HPP

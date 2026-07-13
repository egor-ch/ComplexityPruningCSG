#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_COLEXICAL_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_COLEXICAL_HPP

#include <cassert>   // for assert
#include <limits>    // for numeric_limits
#include <stdexcept> // for invalid_argument

#include "wlt/container/index.hpp" // for Int, Vector, check_shape

#include "../index_order.hpp" // for IndexOrder

namespace wlt::index_order {

/// Co-lexicographic order.
/**
 * Mapping of a multidimensional index in [co-lexicographic
 * order](https://en.wikipedia.org/wiki/Lexicographic_order#Colexicographic_order).
 */
template<int dimension>
class Colexical {
public:
    /// Name of the mapping.
    static constexpr auto class_name = "Colexical";

    /// Dimensionality of the index.
    static constexpr int dim = dimension;

    /**
     * \param shape Vector containing maximum sizes in each dimension.
     * \throws std::domain_error when at least one of the dimension sizes is non-positive.
     * \throws std::overflow_error when the shape is too big for the current integer type.
     * */
    explicit Colexical(const index::Vector<dim>& shape) : shape_(shape), n_max_(shape.prod()) {
        index::check_shape(shape);
        shifts_[dim - 1] = shape_[dim - 1];
        strides_[dim - 1] = 1;
        for (int i = dim - 2; i >= 0; i--) {
            if (shifts_[i + 1] > (max_valid_size() / shape_[i])) {
                throw std::overflow_error("The shape is too big for the current integer type.");
            }
            shifts_[i] = shape_[i] * shifts_[i + 1];
            strides_[i] = shape_[i + 1] * strides_[i + 1];
        }
    }

    /// Converts N-D index to 1-D.
    /**
     * \param ijk N-D index.
     * \returns 1-D index.
     */
    index::Int ijk2i(const index::Vector<dim>& ijk) const {
        assert((ijk.array() < shape_.array()).all() && (ijk.array() >= 0).all());
        return ijk.dot(strides_);
    }

    /// Converts 1-D index to N-D.
    /**
     * \param index 1-D index.
     * \returns N-D index.
     */
    index::Vector<dim> i2ijk(index::Int index) const {
        assert(index < n_max_ && index >= 0);
        return (index - (index / shifts_.array()) * shifts_.array()) / strides_.array();
    }

    /**
     * \returns Maximum valid size in one dimension.
     */
    static index::Int max_valid_size() { return std::numeric_limits<index::Int>::max(); }

private:
    index::Vector<dim> shifts_;
    index::Vector<dim> strides_;
    index::Vector<dim> shape_;
    index::Int n_max_;
};

static_assert(IndexOrder<Colexical<1>>);

} // namespace wlt::index_order

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_COLEXICAL_HPP

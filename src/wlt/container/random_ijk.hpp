#ifndef PAWEMM_SRC_WLT_CONTAINER_RANDOM_IJK_HPP
#define PAWEMM_SRC_WLT_CONTAINER_RANDOM_IJK_HPP

#include <random> // for random_device, mt19937, uniform_int_distribution

#include "wlt/container/index.hpp"               // for Int, Vector
#include "wlt/container/index_order/lexical.hpp" // for Lexical

namespace wlt::index {

/// Generator of random multidimensional indexes.
template<int dim>
class RandomIJK {
public:
    /**
     * \param ijk_max The maximum multidimensional index.
     */
    explicit RandomIJK(const Vector<dim>& ijk_max)
        : index_order_(ijk_max + Vector<dim>::Ones()), distribution_(0, ijk_max.prod()) {}

    /**
     * \returns A random multidimensional index within the specified bounds.
     */
    Vector<dim> operator()() const { return index_order_.i2ijk(distribution_(mt1_)); }

private:
    index_order::Lexical<dim> index_order_;
    mutable std::uniform_int_distribution<Int> distribution_;
    mutable std::random_device dev_;
    mutable std::mt19937 mt1_{dev_()};
};

} // namespace wlt::index

#endif // PAWEMM_SRC_WLT_CONTAINER_RANDOM_IJK_HPP

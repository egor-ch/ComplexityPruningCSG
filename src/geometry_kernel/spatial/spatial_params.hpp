#ifndef SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_SPATIAL_PARAMS_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_SPATIAL_PARAMS_HPP

#include <Eigen/Dense>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/ia/simple_if.hpp"

namespace geometry_kernel {

using DomainRetT = arithmetic::SimpleIF;
template<int dim, class RetT = DomainRetT>
using Domain = Eigen::Vector<RetT, dim>;

template<int dim>
struct IJK : Eigen::Vector<size_t, dim> {
    using Eigen::Vector<size_t, dim>::Vector;

    size_t i() const { return this->operator[](0); }

    size_t& i() { return this->operator[](0); }

    size_t j() const { return this->operator[](1); }

    size_t& j() { return this->operator[](1); }

    size_t k() const { return this->operator[](2); }

    size_t& k() { return this->operator[](2); }

    bool is_valid(const Eigen::Vector<size_t, dim>& partition) const {
        bool result = true;
        for (size_t i = 0; result && i < dim; ++i) {
            result = result && this->operator[](i) < partition(i);
        }
        return result;
    }
};
} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_SPATIAL_PARAMS_HPP
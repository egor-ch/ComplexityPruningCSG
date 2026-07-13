#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_TERM_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_TERM_HPP

#include <iostream>
#include <memory>
#include <ostream>
#include <variant>

#include <Eigen/Dense>

#include "arithmetic/ia/if.hpp"
#include "geometry_kernel/frep/operations.hpp"
#include "geometry_kernel/frep/primitives.hpp"

namespace geometry_kernel {

// std::ostream& operator<<(std::ostream& os, const I& interval) {
//     os << "{" << interval.lower() << ", " << interval.upper() << "}";
//     return os;
// }

template<class RetT, int dim = 3>
class Term {
public:
    using FRepPrimitive = std::variant<
        HalfSpace<RetT, dim>, CircleXY<RetT, dim>, Sphere<RetT, dim>, Ellipsoid<RetT, dim>,
        Star<RetT, dim>, RectangleXY<RetT, dim>, LemniscateBernoulli<RetT, dim>,
        CassiniOval<RetT, dim>, Gyroid<RetT, dim>, Implicit<RetT, dim>, Mitchell<RetT, dim>,
        Bretzel<RetT, dim>, Decocube<RetT, dim>, SphereWithNoise<RetT, dim>>;
    using TermVariant =
        std::variant<FRepPrimitive, Union<RetT>, Intersection<RetT>, Negation<RetT>>;

    Term(FRepPrimitive frep) : term_(frep) {}

    Term(const Union<RetT>& op) : term_(op) {}

    Term(const Intersection<RetT>& op) : term_(op) {}

    Term(const Negation<RetT>& op) : term_(op) {}

    TermVariant get() const { return term_; }
    // const TermVariant& get() const { return term_; }

    TermVariant& get() { return term_; }

    void set_parent_i(uint32_t parent_i) { parent_i_ = parent_i; }

    uint32_t get_parent_i() const { return parent_i_; }

private:
    TermVariant term_;
    // It is local parent index of the node. So the global index equals to i + parent_i. Used only
    // in Lipcshitz pruning
    uint32_t parent_i_ = 0;
};

template<class RetT, int dim>
std::ostream& operator<<(std::ostream& os, const Term<RetT, dim>& term) {
    std::visit(
        [&os, &term]<class TermType>(TermType&&) {
            using TT = std::remove_cvref_t<TermType>;
            if constexpr (std::is_same_v<TT, typename Term<RetT, dim>::FRepPrimitive>) {
                std::visit(
                    [&os]<class FRepType>(FRepType&&) {
                        using FT = std::remove_cvref_t<FRepType>;
                        os << FT::name;
                    },
                    std::get<typename Term<RetT, dim>::FRepPrimitive>(term.get()));
            } else {
                os << TT::name;
            }
        },
        term.get());
    os << "(" << std::to_string(term.get_parent_i()) << ")";
    return os;
}
} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_TERM_HPP

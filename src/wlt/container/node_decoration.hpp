#ifndef PAWEMM_SRC_WLT_CONTAINER_NODE_DECORATION_HPP
#define PAWEMM_SRC_WLT_CONTAINER_NODE_DECORATION_HPP

#include <concepts>    // for convertible_to
#include <tuple>       // for apply, tuple
#include <type_traits> // for integral_constant, is_convertible, remove_reference
#include <utility>     // for index_sequence, make_index_sequence

#include <boost/mp11/list.hpp> // for mp_list

#include "util/function_traits.hpp" // for FunctionTraits

#include "wlt/container/index.hpp" // for Level, Vector

namespace wlt {

struct Node;

namespace node {

/// %Node decoration tag.
/**
 * \tparam value Bitmask value.
 */
template<unsigned value>
struct Decoration : public std::integral_constant<unsigned, value> {};

/// No decoration.
inline constexpr Decoration<0> no_decoration;

/// %Decoration with a multidimensional index.
inline constexpr Decoration<1> with_ijk;

/// %Decoration with a level of node location.
inline constexpr Decoration<2> with_level;

/// %Decoration with both an index and a level.
inline constexpr Decoration<3> with_ijk_level;

static_assert(no_decoration == 0);
static_assert((with_ijk & with_level) == 0);
static_assert((with_ijk | with_level) == with_ijk_level);

namespace detail {

template<int dim>
using DecorationTypes = boost::mp11::mp_list<Node&, const index::Vector<dim>&, Level>;

template<class T>
inline constexpr auto decoration = no_decoration;

template<>
inline constexpr auto decoration<Level> = with_level;

template<int dim>
inline constexpr auto decoration<const index::Vector<dim>&> = with_ijk;

} // namespace detail

/// %Node decorator for various decoration types.
template<int dim, unsigned decoration>
struct Decorator {
    /**
     * \param node %Node to be decorated.
     * \param level %Node level.
     * \param ijk %Node multidimensional index.
     * \returns Decorated node.
     */
    template<class T, class IJK>
    decltype(auto) operator()(T& node, Level level, const IJK& ijk) const {
        if constexpr (decoration == no_decoration) {
            return node;
        } else {
            const auto tuple0 = std::tuple<T&>(node);
            const auto tuple1 = PrependIf<(decoration & with_level), Level>{}(level, tuple0);
            const auto tuple2 =
                PrependIf<(decoration & with_ijk), const index::Vector<dim>&>{}(ijk, tuple1);
            return tuple2;
        }
    }

private:
    template<unsigned, class T>
    struct PrependIf {
        template<template<class...> class L, class... Args>
        auto operator()(T value, const L<Args...>& list) const {
            return std::apply([&](Args... args) { return L<T, Args...>(value, args...); }, list);
        }
    };

    template<class T>
    struct PrependIf<0, T> {
        template<class L>
        auto operator()(auto /*unused*/, const L& list) const {
            return list;
        }
    };
};

} // namespace node

/// Function object invocable with a node and/or its decorations.
template<class F, int dim>
concept DecoratedNodeInvocable =
    util::FunctionTraits<std::remove_reference_t<F>>::template has_parameters<
        node::detail::DecorationTypes<dim>, std::is_convertible> &&
    util::FunctionTraits<std::remove_reference_t<F>>::n_args > 0;

/// Predicate invocable with a node and/or its decorations.
template<class F, int dim>
concept DecoratedNodePredicate =
    DecoratedNodeInvocable<F, dim> &&
    std::convertible_to<
        typename util::FunctionTraits<std::remove_reference_t<F>>::ReturnType, bool>;

namespace node {

/// Default decoration.
template<class F>
inline constexpr auto function_decoration = no_decoration;

/// Minimal node decoration required to invoke the function object `F`.
template<class F>
    requires(util::FunctionTraits<F>::n_args > 0)
inline constexpr auto function_decoration<F> = []<auto... idx>(std::index_sequence<idx...>) {
    return Decoration<(
        node::detail::decoration<typename util::FunctionTraits<F>::template ArgType<idx>> | ...)>{};
}(std::make_index_sequence<util::FunctionTraits<F>::n_args>{});

} // namespace node

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_NODE_DECORATION_HPP

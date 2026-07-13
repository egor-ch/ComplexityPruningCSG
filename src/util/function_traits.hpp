#ifndef PAWEMM_SRC_UTIL_FUNCTION_TRAITS_HPP
#define PAWEMM_SRC_UTIL_FUNCTION_TRAITS_HPP

#include <cstddef>     // for size_t
#include <type_traits> // for is_same, type_identity

#include <boost/mp11/algorithm.hpp> // for mp_at_c
#include <boost/mp11/list.hpp>      // for mp_list

#include "util/meta.hpp" // for contains // IWYU pragma: keep

namespace util {

template<class>
struct FunctionTraits;

/// Metafunction for obtaining function object traits.
/**
 * \tparam R Type of the return value.
 * \tparam Args Types of function parameters.
 * \sa
 * https://www.boost.org/doc/libs/release/libs/type_traits/doc/html/boost_typetraits/reference/function_traits.html
 */
template<class R, class... Args, bool i>
struct FunctionTraits<R(Args...) noexcept(i)> {
    /// Function parameters types packed into a given variadic class template.
    template<template<class...> class Pack>
    using PackArgs = Pack<Args...>;

    /// Function return type.
    using ReturnType = R;

    /// Number of function parameters.
    static constexpr auto n_args = sizeof...(Args);

    /// Type of the `n`th function parameter.
    template<std::size_t n>
        requires(n < n_args)
#if defined(__cpp_pack_indexing) && __cplusplus > 202302L
    using ArgType = Args...[n];
#else
    using ArgType = boost::mp11::mp_at_c<boost::mp11::mp_list<Args...>, n>;
#endif

    /// True if the function does not throw exceptions.
    static constexpr bool is_noexcept = i;

    /// True if type list `L` contains each function parameter.
    /**
     * \tparam Comp Comparator to apply to the projected types.
     * \tparam Proj Projection to apply to the types.
     */
    template<
        class L, template<class, class> class Comp = std::is_same,
        template<class> class Proj = std::type_identity>
    static constexpr bool has_parameters = (meta::contains<L, Args, Comp, Proj> && ...);
};

template<class R, class... Args, bool i>
struct FunctionTraits<R (*)(Args...) noexcept(i)> : FunctionTraits<R(Args...) noexcept(i)> {};

template<class R, class T, class... Args, bool i>
struct FunctionTraits<R (T::*)(Args...) noexcept(i)> : FunctionTraits<R(Args...) noexcept(i)> {};

template<class R, class T, class... Args, bool i>
struct FunctionTraits<R (T::*)(Args...) const noexcept(i)>
    : FunctionTraits<R(Args...) noexcept(i)> {};

template<class F>
    requires requires { &F::operator(); }
struct FunctionTraits<F> : FunctionTraits<decltype(&F::operator())> {};

} // namespace util

#endif // PAWEMM_SRC_UTIL_FUNCTION_TRAITS_HPP

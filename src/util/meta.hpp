#ifndef PAWEMM_SRC_UTIL_META_HPP
#define PAWEMM_SRC_UTIL_META_HPP

#include <cstddef>     // for size_t
#include <type_traits> // for bool_constant, integral_constant, is_same, type_identity

/// A tiny metaprogramming library.
namespace util::meta {

namespace detail {

template<class, class, template<class, class> class, template<class> class>
struct Contains;

template<
    template<class...> class L, class T, class... Ts, template<class, class> class Comp,
    template<class> class Proj>
struct Contains<L<Ts...>, T, Comp, Proj>
    : std::bool_constant<(Comp<typename Proj<Ts>::type, typename Proj<T>::type>::value || ...)> {};

template<class, class, template<class> class>
struct Find;

template<template<class...> class L, class T, template<class> class Proj, class... Ts>
struct Find<L<Ts...>, T, Proj> : std::integral_constant<std::size_t, [] {
    std::size_t idx = 0; // NOLINT(misc-const-correctness) - false positive
    const bool is_found =
        ((++idx && std::is_same_v<typename Proj<T>::type, typename Proj<Ts>::type>) || ...);
    return idx - std::size_t{is_found};
}()> {};

} // namespace detail

/// True if the type `T` is in the type list `L`.
/**
 * \tparam Comp Comparator to apply to the projected types.
 * \tparam Proj Projector to apply to the types.
 * \sa WG21 paper [N4115](https://wg21.link/n4115).
 * \sa
 * [boost::mp11::mp_contains](https://www.boost.org/doc/libs/release/libs/mp11/doc/html/mp11.html#mp_containsl_v).
 */
template<
    class L, class T, template<class, class> class Comp = std::is_same,
    template<class> class Proj = std::type_identity>
inline constexpr bool contains = detail::Contains<L, T, Comp, Proj>::value;

/// Index of the first occurrence of `T` in the type list `L` or the list size if `T` is not in it.
/**
 * \tparam Proj Projector to apply to the types.
 * \sa
 * [boost::mp11::mp_find](https://www.boost.org/doc/libs/release/libs/mp11/doc/html/mp11.html#mp_findl_v).
 */
template<class L, class T, template<class> class Proj = std::type_identity>
inline constexpr std::size_t find = detail::Find<L, T, Proj>{}();

} // namespace util::meta

#endif // PAWEMM_SRC_UTIL_META_HPP

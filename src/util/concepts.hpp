#ifndef PAWEMM_SRC_UTIL_CONCEPTS_HPP
#define PAWEMM_SRC_UTIL_CONCEPTS_HPP

#include <concepts> // for convertible_to, derived_from, same_as
#include <ostream>  // for ostream

namespace util {

/// Specifies that a type is derived from another type using public inheritance.
template<class Derived, class Base>
concept InheritedFrom = std::derived_from<Derived, Base> && !std::same_as<Derived, Base>;

/// Specifies that an object of a type is streamable.
template<class T>
concept Streamable = requires(std::ostream& ostream, T value) {
    { ostream << value } -> std::convertible_to<std::ostream&>;
};

namespace detail {

template<class T, template<class...> class Template>
inline constexpr bool is_instantiation_of = false;
template<template<class...> class Template, class... Ts>
inline constexpr bool is_instantiation_of<Template<Ts...>, Template> = true;

} // namespace detail

/// Specifies that a type is an instantiation of a given class template.
/**
 * The current version is limited to class templates only.
 * \note Can be improved if P2989 is adopted.
 */
template<class T, template<class...> class Template>
concept InstantiationOf = detail::is_instantiation_of<T, Template>;

} // namespace util

#endif // PAWEMM_SRC_UTIL_CONCEPTS_HPP

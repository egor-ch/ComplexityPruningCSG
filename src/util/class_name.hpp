#ifndef PAWEMM_SRC_UTIL_CLASS_NAME_HPP
#define PAWEMM_SRC_UTIL_CLASS_NAME_HPP

#include <concepts>              // for convertible_to
#include <experimental/iterator> // for make_ostream_joiner
#include <sstream>               // for ostream, boolalpha, ios_base, ostringstream
#include <string>                // for string
#include <string_view>           // for string_view
#include <typeinfo>              // for type_info
#include <utility>               // for declval

#include <boost/core/demangle.hpp> // for demangle

#include "util/concepts.hpp" // for Streamable

namespace util {

/// Helper class for storing class name.
/**
 * It should be specialized with a defined `operator()`.
 */
template<class T>
struct ClassName {
    /**
     * \returns Class name.
     */
    std::string operator()() const = delete;
};

/// Retrieves the class name from some static data.
/**
 * If not specialized, it uses the demangled type name.
 * \tparam T Class type.
 * \returns String containing the class name.
 */
template<class T>
std::string class_name() {
    return boost::core::demangle(typeid(T).name());
}

namespace detail {

template<class T>
concept HasClassNameVariable = std::convertible_to<decltype(T::class_name), std::string_view> &&
                               !std::string_view(T::class_name).empty();

template<class T>
concept HasClassNameFunction = std::convertible_to<decltype(T::class_name()), std::string>;

template<class T>
concept HasClassNameSpecialized =
    std::convertible_to<decltype(std::declval<ClassName<T>>()()), std::string>;

} // namespace detail

template<detail::HasClassNameVariable T>
consteval std::string_view class_name() {
    return T::class_name;
}

template<detail::HasClassNameFunction T>
std::string class_name() {
    return T::class_name();
}

template<detail::HasClassNameSpecialized T>
std::string class_name() {
    return ClassName<T>{}();
}

/// Specifies that name is manually defined for a type.
template<class T>
concept HasClassName = detail::HasClassNameVariable<T> || detail::HasClassNameFunction<T> ||
                       detail::HasClassNameSpecialized<T>;

/// Specifies that types have different names.
template<class T1, class T2>
concept HaveDifferentClassNames = &T1::class_name != &T2::class_name;

/// Composes a name of a specific instantiation of a class template.
/**
 * \param template_name Name of the class template.
 * \param args Streamable representation of the template parameters.
 * \tparam Args Set of argument types.
 * \returns String containing the class name.
 */
template<Streamable... Args>
std::string class_name(std::string_view template_name, const Args&... args) {
    // The following one-line implementation is simpler, but increases compile time.
    // return fmt::format("{}<{}>", template_name, fmt::join(std::tuple{args...}, ", "));
#ifdef __cpp_lib_sstream_from_string_view
    std::ostringstream oss(template_name, std::ios_base::ate);
#else
    std::ostringstream oss(std::string{template_name}, std::ios_base::ate);
#endif
    oss << '<' << std::boolalpha;
    [[maybe_unused]] auto joiner = std::experimental::make_ostream_joiner(oss, ", ");
    // cppcheck-suppress redundantInitialization
    ((joiner = args), ...);
    oss << ">";
    return oss.str();
}

} // namespace util

#endif // PAWEMM_SRC_UTIL_CLASS_NAME_HPP

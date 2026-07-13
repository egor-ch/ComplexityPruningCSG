#ifndef PAWEMM_SRC_UTIL_TRY_PREDICATE_HPP
#define PAWEMM_SRC_UTIL_TRY_PREDICATE_HPP

#include <concepts> // for predicate
#include <utility>  // for forward

namespace util {

/// Invokes a predicate with given parameters if defined.
/**
 * \param func Callable object to be invoked.
 * \param args Arguments to pass to `func`.
 * \returns True if the predicate is satisfied or not defined.
 */
template<class Func, class... Args>
    requires std::predicate<Func, Args...>
constexpr bool try_predicate(Func&& func, Args&&... args) noexcept(
    std::is_nothrow_invocable_v<Func, Args...>) {
    return std::forward<Func>(func)(std::forward<Args>(args)...);
};

template<class Func, class... Args>
constexpr bool try_predicate(Func&& /*unused*/, Args&&... /*unused*/) noexcept {
    return true;
}

} // namespace util

#endif // PAWEMM_SRC_UTIL_TRY_PREDICATE_HPP

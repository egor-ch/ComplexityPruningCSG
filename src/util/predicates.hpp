#ifndef PAWEMM_SRC_UTIL_PREDICATES_HPP
#define PAWEMM_SRC_UTIL_PREDICATES_HPP

/// General-purpose predicates.
namespace util::predicate {

/// Always true predicate.
inline constexpr auto always = [](auto&&...) { return true; };

/// Always false predicate.
inline constexpr auto never = [](auto&&...) { return false; }; // GCOVR_EXCL_LINE

/// True if all the objects are equal.
inline constexpr auto all_equal = []<class... Args>(const Args&... args) {
    if constexpr (sizeof...(Args) == 0) {
        return true;
    } else {
        return [](const auto& first, const auto&... rest) {
            return ((first == rest) && ...);
        }(args...);
    }
};

} // namespace util::predicate

#endif // PAWEMM_SRC_UTIL_PREDICATES_HPP

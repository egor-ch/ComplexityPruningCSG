#ifndef CSGP_SRC_UTIL_ATOMIC_BITSET_HPP
#define CSGP_SRC_UTIL_ATOMIC_BITSET_HPP

#include <atomic>   // for atomic
#include <bitset>   // for bitset
#include <concepts> // for unsigned_integral
#include <cstddef>  // for size_t
#include <limits>   // for numeric_limits
#include <string>   // for string

#include <yaml-cpp/yaml.h> // for Node

#include "util/bitset_size.hpp" // for bitset_size // IWYU pragma: keep

// clang-format off
// NOLINTBEGIN(bugprone-macro-parentheses)
#define CSGP_DETAIL_DEFINE_ATOMIC_BITSET_BITWISE_OP(OP, NAME, NAME_CAPS)     \
    /** \brief Atomically performs bitwise NAME_CAPS. */                    \
    /** \param arg Argument for the bitwise NAME_CAPS operation. */         \
    /** \returns Reference to the resulting atomic bitset. */               \
    AtomicBitset& operator OP##=(const AtomicBitset& arg) noexcept {        \
        bits_.fetch_##NAME(arg.bits_, memory_order);                        \
        return *this;                                                       \
    }                                                                       \
                                                                            \
    /** \brief Atomically performs bitwise NAME_CAPS. */                    \
    /** \tparam n_bits Bitset size not greater than `n_bits_max`. */        \
    /** \param arg Argument for the bitwise NAME_CAPS operation. */         \
    /** \returns Reference to the resulting atomic bitset. */               \
    template<std::size_t n_bits>                                            \
        requires is_compatible_v<std::bitset<n_bits>>                       \
    AtomicBitset& operator OP##=(const std::bitset<n_bits>& arg) noexcept { \
        bits_.fetch_##NAME(static_cast<T>(arg.to_ullong()), memory_order);  \
        return *this;                                                       \
    }                                                                       \
                                                                            \
    /** \brief Performs bitwise NAME_CAPS. */                               \
    /** \returns New std::bitset containing the result. */                  \
    template<std::size_t n_bits>                                            \
        requires is_compatible_v<std::bitset<n_bits>>                       \
    friend std::bitset<n_bits> operator OP(                                 \
        const AtomicBitset& lhs, const std::bitset<n_bits>& rhs) noexcept { \
        return lhs.bits_.load() OP static_cast<T>(rhs.to_ullong());         \
    }                                                                       \
                                                                            \
    /** \brief Performs bitwise NAME_CAPS. */                               \
    /** \returns New std::bitset containing the result. */                  \
    template<std::size_t n_bits>                                            \
        requires is_compatible_v<std::bitset<n_bits>>                       \
    friend std::bitset<n_bits> operator OP(                                 \
        const std::bitset<n_bits>& lhs, const AtomicBitset& rhs) noexcept { \
        return static_cast<T>(lhs.to_ullong()) OP rhs.bits_.load();         \
    }
// clang-format on

#define CSGP_DETAIL_DEFINE_ATOMIC_BITSET_EQUALITY_OP(OP)                                         \
    /** \brief Compares two atomic bitsets. */                                                  \
    /** \returns True if they are identical. */                                                 \
    friend bool operator OP(const AtomicBitset& lhs, const AtomicBitset& rhs) noexcept {        \
        return lhs.bits_.load() OP rhs.bits_.load();                                            \
    }                                                                                           \
                                                                                                \
    /** \brief Compares atomic and non-atomic bitsets. */                                       \
    /** \returns True if they are equivalent. */                                                \
    template<std::size_t n_bits>                                                                \
        requires is_compatible_v<std::bitset<n_bits>>                                           \
    friend bool operator OP(const AtomicBitset& lhs, const std::bitset<n_bits>& rhs) noexcept { \
        return lhs.bits_.load() OP static_cast<T>(rhs.to_ullong());                             \
    }                                                                                           \
                                                                                                \
    /** \brief Compares atomic and non-atomic bitsets. */                                       \
    /** \returns True if they are equivalent. */                                                \
    template<std::size_t n_bits>                                                                \
        requires is_compatible_v<std::bitset<n_bits>>                                           \
    friend bool operator OP(const std::bitset<n_bits>& lhs, const AtomicBitset& rhs) noexcept { \
        return static_cast<T>(lhs.to_ullong()) OP rhs.bits_.load();                             \
    }

// NOLINTEND(bugprone-macro-parentheses)

namespace util {

/// Emulation of atomic std::bitset.
/**
 * \note Maximum number of bits is limited by `sizeof(T)`.
 * \tparam T Underlying type for data storage.
 * \tparam memory_order Memory order constraints enforced on atomic operations.
 */
// IWYU pragma: no_forward_declare util::AtomicBitset
template<std::unsigned_integral T, std::memory_order memory_order = std::memory_order::seq_cst>
class AtomicBitset {
public:
    /// Maximum number of bits stored.
    static constexpr std::size_t n_bits_max = std::numeric_limits<T>::digits;

    /// Indicator of compatibility with a std::bitset based on its size.
    template<class B>
    static constexpr bool is_compatible_v = n_bits_max == bitset_size_v<B>;

    /// Constructs an atomic bitset with all bits set to zero.
    AtomicBitset() = default;

    /// Constructs an atomic bitset with the contents of a non-atomic one.
    /**
     * \tparam n_bits Bitset size not greater than `n_bits_max`.
     * \param desired Non-atomic bitset.
     */
    template<std::size_t n_bits>
        requires is_compatible_v<std::bitset<n_bits>>
    // NOLINTNEXTLINE(google-explicit-constructor)
    AtomicBitset(const std::bitset<n_bits>& desired) noexcept
        : bits_(static_cast<T>(desired.to_ullong())) {}

    /// Constructs an atomic bitset from a string.
    /**
     * \param str String of ones and zeros.
     * \throws std::out_of_range when the string size is greater than `n_bits_max`.
     * \throws std::invalid_argument when the string contains characters other than one and zero.
     */
    explicit AtomicBitset(const std::string& str) : AtomicBitset(std::bitset<n_bits_max>(str)) {}

    AtomicBitset(const AtomicBitset&) = delete;

    AtomicBitset& operator=(const AtomicBitset&) = delete;

    AtomicBitset(AtomicBitset&&) = delete;

    AtomicBitset& operator=(AtomicBitset&&) = delete;

    ~AtomicBitset() = default;

    /// Atomically replaces the bitset value.
    /**
     * \tparam n_bits Bitset size not greater than `n_bits_max`.
     * \param desired Bitset to be stored.
     */
    template<std::size_t n_bits>
        requires is_compatible_v<std::bitset<n_bits>>
    void store(const std::bitset<n_bits>& desired) {
        bits_.store(static_cast<T>(desired.to_ullong()));
    }

    /// Atomically obtains the bitset value.
    /**
     * \returns Non-atomic bitset with the same contents.
     */
    std::bitset<n_bits_max> load() const noexcept {
        return std::bitset<n_bits_max>(bits_.load(memory_order));
    }

    /**
     * \returns False if all bits are zero, true otherwise.
     */
    explicit operator bool() const noexcept { return bits_.load(memory_order); }

    /// Performs binary NOT.
    /**
     * \returns Temporary copy of `*this` with all bits flipped.
     */
    AtomicBitset operator~() const noexcept { return AtomicBitset(~bits_.load(memory_order)); }

    CSGP_DETAIL_DEFINE_ATOMIC_BITSET_BITWISE_OP(|, or, OR)
    CSGP_DETAIL_DEFINE_ATOMIC_BITSET_BITWISE_OP(&, and, AND)
    CSGP_DETAIL_DEFINE_ATOMIC_BITSET_BITWISE_OP(^, xor, XOR)

    CSGP_DETAIL_DEFINE_ATOMIC_BITSET_EQUALITY_OP(==)
    CSGP_DETAIL_DEFINE_ATOMIC_BITSET_EQUALITY_OP(!=)

private:
    explicit AtomicBitset(T bits) : bits_(bits) {}

    std::atomic<T> bits_;
};

} // namespace util

namespace YAML {
// IWYU pragma: no_forward_declare YAML::convert
template<std::unsigned_integral T, std::memory_order memory_order>
struct convert<util::AtomicBitset<T, memory_order>> {
    static Node encode(const util::AtomicBitset<T, memory_order>& atomic_bitset) {
        return Node(atomic_bitset.load());
    }
};
} // namespace YAML

#undef CSGP_DETAIL_DEFINE_ATOMIC_BITSET_BITWISE_OP
#undef CSGP_DETAIL_DEFINE_ATOMIC_BITSET_EQUALITY_OP

#endif // CSGP_SRC_UTIL_ATOMIC_BITSET_HPP

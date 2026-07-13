#ifndef SAFREP_SRC_ARITHMETIC_IA_SIMPLE_IF_HPP
#define SAFREP_SRC_ARITHMETIC_IA_SIMPLE_IF_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <string_view>

#include "arithmetic/interval_params.hpp"

namespace arithmetic {

class SimpleIF {
public:
    static constexpr std::string_view name{"SimpleIA"};

    constexpr SimpleIF() = default;

    constexpr SimpleIF(double c) : lower_(c), upper_(c) {}

    // Does not check that high must be greater than low
    constexpr SimpleIF(double low, double high)
        // : lower_(std::min(low, high)), upper_(std::max(low, high)) {}
        : lower_(low), upper_(high) {}

    explicit constexpr SimpleIF(const IntervalParams& params) : SimpleIF(params.low, params.high) {}

    [[nodiscard]] constexpr double lower() const { return lower_; }

    [[nodiscard]] constexpr double upper() const { return upper_; }

    [[nodiscard]] constexpr double radius() const { return (upper_ - lower_) * 0.5; }

    constexpr SimpleIF operator-() const { return SimpleIF(-upper_, -lower_); }

    SimpleIF& operator+=(const SimpleIF& rhs) {
        lower_ += rhs.lower_;
        upper_ += rhs.upper_;
        return *this;
    }

    SimpleIF& operator-=(const SimpleIF& rhs) {
        lower_ -= rhs.upper_;
        upper_ -= rhs.lower_;
        normalize();
        return *this;
    }

    SimpleIF& operator*=(const SimpleIF& rhs) {
        const auto [lo, hi] = multiply_bounds(*this, rhs);
        lower_ = lo;
        upper_ = hi;
        return *this;
    }

    SimpleIF& operator/=(const SimpleIF& rhs) {
        const auto recip = reciprocal(rhs);
        const auto [lo, hi] = multiply_bounds(*this, recip);
        lower_ = lo;
        upper_ = hi;
        return *this;
    }

    SimpleIF& operator+=(double scalar) {
        lower_ += scalar;
        upper_ += scalar;
        return *this;
    }

    SimpleIF& operator-=(double scalar) {
        lower_ -= scalar;
        upper_ -= scalar;
        return *this;
    }

    SimpleIF& operator*=(double scalar) {
        const double a = lower_ * scalar;
        const double b = upper_ * scalar;
        lower_ = std::min(a, b);
        upper_ = std::max(a, b);
        return *this;
    }

    SimpleIF& operator/=(double scalar) { return (*this) *= (1.0 / scalar); }

private:
    static constexpr SimpleIF make_interval(double low, double high) { return SimpleIF(low, high); }

    static constexpr std::pair<double, double> multiply_bounds(
        const SimpleIF& lhs, const SimpleIF& rhs) {
        const double a = lhs.lower_;
        const double b = lhs.upper_;
        const double c = rhs.lower_;
        const double d = rhs.upper_;
        const std::array<double, 4> products{a * c, a * d, b * c, b * d};
        return {
            (*std::min_element(products.begin(), products.end())),
            (*std::max_element(products.begin(), products.end()))};
    }

    static SimpleIF reciprocal(const SimpleIF& interval) {
        const double low = interval.lower_;
        const double high = interval.upper_;
        if (low <= 0.0 && high >= 0.0) {
            const double inf = std::numeric_limits<double>::infinity();
            return SimpleIF(-inf, inf);
        }
        return SimpleIF(1.0 / high, 1.0 / low);
    }

    void normalize() {
        if (lower_ > upper_) {
            std::swap(lower_, upper_);
        }
    }

    double lower_ = 0.0;
    double upper_ = 0.0;

    friend SimpleIF operator+(SimpleIF lhs, const SimpleIF& rhs);
    friend SimpleIF operator-(SimpleIF lhs, const SimpleIF& rhs);
    friend SimpleIF operator*(SimpleIF lhs, const SimpleIF& rhs);
    friend SimpleIF operator/(SimpleIF lhs, const SimpleIF& rhs);
    friend SimpleIF operator+(SimpleIF lhs, double scalar);
    friend SimpleIF operator-(SimpleIF lhs, double scalar);
    friend SimpleIF operator*(SimpleIF lhs, double scalar);
    friend SimpleIF operator/(SimpleIF lhs, double scalar);
    friend SimpleIF operator+(double scalar, SimpleIF rhs);
    friend SimpleIF operator-(double scalar, SimpleIF rhs);
    friend SimpleIF operator*(double scalar, SimpleIF rhs);
    friend SimpleIF operator/(double scalar, SimpleIF rhs);
};

inline SimpleIF operator+(SimpleIF lhs, const SimpleIF& rhs) {
    lhs += rhs;
    return lhs;
}

inline SimpleIF operator-(SimpleIF lhs, const SimpleIF& rhs) {
    lhs -= rhs;
    return lhs;
}

inline SimpleIF operator*(SimpleIF lhs, const SimpleIF& rhs) {
    lhs *= rhs;
    return lhs;
}

inline SimpleIF operator/(SimpleIF lhs, const SimpleIF& rhs) {
    lhs /= rhs;
    return lhs;
}

inline SimpleIF operator+(SimpleIF lhs, double scalar) {
    lhs += scalar;
    return lhs;
}

inline SimpleIF operator-(SimpleIF lhs, double scalar) {
    lhs -= scalar;
    return lhs;
}

inline SimpleIF operator*(SimpleIF lhs, double scalar) {
    lhs *= scalar;
    return lhs;
}

inline SimpleIF operator/(SimpleIF lhs, double scalar) {
    lhs /= scalar;
    return lhs;
}

inline SimpleIF operator+(double scalar, SimpleIF rhs) {
    rhs += scalar;
    return rhs;
}

inline SimpleIF operator-(double scalar, SimpleIF rhs) {
    rhs = -rhs;
    rhs += scalar;
    return rhs;
}

inline SimpleIF operator*(double scalar, SimpleIF rhs) {
    rhs *= scalar;
    return rhs;
}

inline SimpleIF operator/(double scalar, SimpleIF rhs) {
    const SimpleIF numerator(scalar);
    return numerator / rhs;
}

inline SimpleIF max(const SimpleIF& lhs, const SimpleIF& rhs) {
    return SimpleIF(std::max(lhs.lower(), rhs.lower()), std::max(lhs.upper(), rhs.upper()));
}

inline SimpleIF min(const SimpleIF& lhs, const SimpleIF& rhs) {
    return SimpleIF(std::min(lhs.lower(), rhs.lower()), std::min(lhs.upper(), rhs.upper()));
}

inline SimpleIF sign(const SimpleIF& interval) {
    const double low = interval.lower();
    const double high = interval.upper();
    if (low > 0.0) {
        return SimpleIF(1.0);
    }
    if (high < 0.0) {
        return SimpleIF(-1.0);
    }
    const double sign_low = low < 0.0 ? -1.0 : 0.0;
    const double sign_high = high > 0.0 ? 1.0 : 0.0;
    return SimpleIF(sign_low, sign_high);
}

inline SimpleIF abs(const SimpleIF& interval) {
    const double low = interval.lower();
    const double high = interval.upper();
    if (low >= 0.0) {
        return SimpleIF(low, high);
    }
    if (high <= 0.0) {
        return SimpleIF(-high, -low);
    }
    return SimpleIF(0.0, std::max(-low, high));
}

inline SimpleIF sqrt(const SimpleIF& interval) {
    const double low = interval.lower();
    const double high = interval.upper();
    if (high <= 0.0) {
        return SimpleIF(0.0);
    }
    const double clamped_low = std::max(0.0, low);
    return SimpleIF(std::sqrt(clamped_low), std::sqrt(std::max(high, clamped_low)));
}

inline SimpleIF sin(const SimpleIF& interval) {
    const double low = interval.lower();
    const double high = interval.upper();
    const double two_pi = 2.0 * std::numbers::pi;

    const double sin_low = std::sin(low);
    const double sin_high = std::sin(high);
    double min_val = std::min(sin_low, sin_high);
    double max_val = std::max(sin_low, sin_high);

    const double k_min = std::ceil((low - std::numbers::pi / 2.0) / two_pi);
    const double k_max = std::floor((high - std::numbers::pi / 2.0) / two_pi);
    if (k_min <= k_max) {
        max_val = 1.0;
    }

    const double m_min = std::ceil((low + std::numbers::pi / 2.0) / two_pi);
    const double m_max = std::floor((high + std::numbers::pi / 2.0) / two_pi);
    if (m_min <= m_max) {
        min_val = -1.0;
    }

    return SimpleIF(min_val, max_val);
}

inline SimpleIF cos(const SimpleIF& interval) {
    const double low = interval.lower();
    const double high = interval.upper();
    const double two_pi = 2.0 * std::numbers::pi;

    const double cos_low = std::cos(low);
    const double cos_high = std::cos(high);
    double min_val = std::min(cos_low, cos_high);
    double max_val = std::max(cos_low, cos_high);

    const double k_min = std::ceil(low / two_pi);
    const double k_max = std::floor(high / two_pi);
    if (k_min <= k_max) {
        max_val = 1.0;
    }

    const double m_min = std::ceil((low - std::numbers::pi) / two_pi);
    const double m_max = std::floor((high - std::numbers::pi) / two_pi);
    if (m_min <= m_max) {
        min_val = -1.0;
    }

    return SimpleIF(min_val, max_val);
}

inline SimpleIF pow(SimpleIF base, int exponent) {
    if (exponent == 0) {
        return SimpleIF(1.0);
    }

    bool negative = exponent < 0;
    unsigned int e = static_cast<unsigned int>(negative ? -static_cast<long>(exponent) : exponent);

    SimpleIF result(1.0);
    while (e > 0) {
        if ((e & 1U) != 0U) {
            result *= base;
        }
        e >>= 1U;
        if (e > 0) {
            base *= base;
        }
    }

    if (negative) {
        result = SimpleIF(1.0) / result;
    }

    return result;
}

} // namespace arithmetic

#endif // SAFREP_SRC_ARITHMETIC_IA_SIMPLE_IF_HPP

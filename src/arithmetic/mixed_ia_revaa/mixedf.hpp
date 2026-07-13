#ifndef SAFREP_SRC_ARITHMETIC_MIXED_IA_REVAA_MIXEDF_HPP
#define SAFREP_SRC_ARITHMETIC_MIXED_IA_REVAA_MIXEDF_HPP

#include <array>
#include <cmath>
#include <concepts>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

#include "arithmetic/interval_params.hpp"
#include "arithmetic/ia/if.hpp"

namespace arithmetic {

/**
 * @brief Mixed Revised Affine and Interval form.
 *
 * This class implements mixed revised affine arithmetic and interval arithmetic operations.
 */
class MixedF {
public:
    static constexpr std::string_view name{"MixedF"};

    /**
     * @brief Arguments of mixed IA / RevAA form.
     */
    struct Args {
        double f = 0;
        double ex = 0;
        double ey = 0;
        double ez = 0;
        double e_err = 0;

        IF interval = 0; 

        bool operator==(const Args&) const = default;
    };

    MixedF() noexcept;

    /**
     * @brief Constructs MixedF from a constant value
     * @param c The constant value
     */
    MixedF(double c) noexcept;

    /**
     * @brief Constructs MixedF from interval parameters
     * @param params Interval parameters including bounds and dimension
     * @throws std::invalid_argument if dimension is invalid
     */
    explicit MixedF(const IntervalParams& params);

    /**
     * @brief Constructs MixedF from known revised affine form
     * @param mixed_f Revised affine form
     */
    explicit MixedF(const Args& args) noexcept;

    /**
     * @brief Constructs MixedF for non-affine operations
     * @param mixed_f Revised affine form
     */
    explicit MixedF(const MixedF& mixed_f, double alpha, double dzeta, double delta, const IF& interval) noexcept;

    // Copy and move operations
    MixedF(const MixedF&) = default;
    MixedF& operator=(const MixedF&) = default;
    MixedF(MixedF&&) noexcept = default;
    MixedF& operator=(MixedF&&) noexcept = default;
    ~MixedF() = default;

    Args args() const noexcept;

    // Interval methods
    double lower() const noexcept;

    double upper() const noexcept;

    double radius() const noexcept;

    // Arithmetic operators
    MixedF& operator+=(const MixedF& rhs) noexcept;
    friend MixedF operator+(MixedF lhs, const MixedF& rhs) noexcept;
    MixedF& operator-=(const MixedF& rhs) noexcept;
    friend MixedF operator-(MixedF lhs, const MixedF& rhs) noexcept;
    MixedF operator-() const noexcept;

    /**
     * @brief Multiplication operator
     * @param rhs - Right-hand side operand
     * @return Result of multiplication
     */
    MixedF operator*(const MixedF& rhs) const noexcept;

    /**
     * @brief Division operator ()
     * @param rhs - Right-hand side operand
     * @return Result of division
     * @throws std::domain_error if division by zero is possible
     */
    // TODO: rewrite to Chebyshev or min-range approximation
    MixedF operator/(const MixedF& rhs) const;
    MixedF& operator/=(const MixedF& rhs);

    // Comparison operators
    bool operator<(const MixedF& rhs) const noexcept;
    bool operator<=(const MixedF& rhs) const noexcept;
    bool operator>(const MixedF& rhs) const noexcept;
    bool operator>=(const MixedF& rhs) const noexcept;
    bool operator==(const MixedF& rhs) const noexcept;

    // Mathematical operations
    /**
     * @brief Square root function using Chebyshev approximation
     */
    MixedF sqrt() const;

    /**
     * @brief Sine function approximation
     */
    // TODO: rewrite to Chebyshev or min-range approximation
    MixedF sin() const;

    // Friend operators for mixed arithmetic
    template<detail::Numeric T>
    friend MixedF operator*(T scalar, const MixedF& mixed_f) {
        return mixed_f * MixedF(scalar);
    }

    template<detail::Numeric T>
    friend MixedF operator*(const MixedF& mixed_f, T scalar) {
        return scalar * mixed_f;
    }

    template<detail::Numeric T>
    friend MixedF operator+(T scalar, const MixedF& mixed_f) {
        return mixed_f + MixedF(scalar);
    }

    template<detail::Numeric T>
    friend MixedF operator+(const MixedF& mixed_f, T scalar) {
        return scalar + mixed_f;
    }

    template<detail::Numeric T>
    friend MixedF operator-(T scalar, const MixedF& mixed_f) {
        return scalar + (-mixed_f);
    }

    template<detail::Numeric T>
    friend MixedF operator-(const MixedF& mixed_f, T scalar) {
        return -scalar + mixed_f;
    }

private:
    Args args_;
};

// Stream operator
std::ostream& operator<<(std::ostream& os, const MixedF& mixed_f);

/**
 * @brief Square root function
 * @param mixed_f Input value
 * @return Square root approximation
 */
inline MixedF sqrt(const MixedF& mixed_f) { return mixed_f.sqrt(); }

/**
 * @brief Sine function
 * @param mixed_f Input value
 * @return Sine approximation
 */
inline MixedF sin(const MixedF& mixed_f) { return mixed_f.sin(); }

/**
 * @brief Cosine function
 * @param mixed_f Input value
 * @return Cosine approximation
 */
inline MixedF cos(const MixedF& mixed_f) { return (mixed_f + MixedF{constants::PI / 2}).sin(); }

// TODO: redo more optimal way
/**
 * @brief Power function
 * @param mixed_f Base value
 * @param degree Integer exponent
 * @return Power approximation
 * @throws std::invalid_argument if degree is negative
 */
inline MixedF pow(const MixedF& mixed_f, int degree) {
    // if (degree < 0) {
    //     throw std::invalid_argument("Negative degree not supported");
    // }
    // if (degree == 0) return MixedF(1.0);
    // if (degree == 1) return mixed_f;

    // double a = mixed_f.lower();
    // double b = mixed_f.upper();
    // const double fa = std::pow(a, degree);
    // const double fb = std::pow(b, degree);

    // double alpha, dzeta, delta;

    // if (degree % 2 == 0 && a <= 0 && b >= 0) {
    //     const double maxVal = std::max(fa, fb);
    //     alpha = 0;
    //     dzeta = maxVal / 2;
    //     delta = maxVal / 2;
    // } else if (a >= 0 || b <= 0) {
    //     // Same sign - use Chebyshev approximation
    //     alpha = (fb - fa) / (b - a);
    //     const double u = std::pow(alpha / degree, 1.0 / (degree - 1));

    //     if (u > a && u < b) {
    //         const double r = alpha * (u - a) + std::pow(a, degree);
    //         const double pu = std::pow(u, degree);
    //         dzeta = (pu + r) * 0.5 - alpha * u;
    //         delta = (pu - r) * 0.5;
    //     } else {
    //         dzeta = fa - alpha * a;
    //         delta = 0;
    //     }
    // } else {
    //     // Different signs - use interval arithmetic
    //     alpha = 0;
    //     dzeta = (fa + fb) / 2;
    //     delta = (fb - fa) / 2;
    // }

    // const IF interval = pow(mixed_f.args().interval, degree);

    // return MixedF(mixed_f, alpha, dzeta, delta, interval);

    if (degree == 0) return MixedF(1.0);
    if (degree == 1) return mixed_f;
    if (degree > 1) return mixed_f * pow(mixed_f, degree - 1);
    
    return MixedF(1.0) / pow(mixed_f, -degree);
}

/**
 * @brief Exponential function
 * @param mixed_f Input value
 * @return Exponential approximation
 */
inline MixedF exp(const MixedF& mixed_f) {
    double a = mixed_f.lower();
    double b = mixed_f.upper();
    const double ea = std::exp(a);
    const double eb = std::exp(b);

    const double alpha = (eb - ea) / (b - a);
    const double xs = std::log(alpha);
    const double maxdelta = alpha * (xs - 1 - a) + ea;
    const double dzeta = alpha * (1 - xs);
    const double delta = maxdelta / 2;

    const IF interval = exp(mixed_f.args().interval);

    return MixedF(mixed_f, alpha, dzeta, delta, interval);
}

/**
 * @brief Arc tangent function
 * @param mixed_f Input value
 * @return Arc tangent approximation
 */
inline MixedF atan(const MixedF& mixed_f) {
    double a = mixed_f.lower();
    double b = mixed_f.upper();
    const double fa = std::atan(a);
    const double fb = std::atan(b);

    double alpha, dzeta, delta;

    if (a >= 0 || b <= 0) {
        // Same sign - use Chebyshev approximation
        alpha = (fb - fa) / (b - a);
        const double u = a > 0 ? std::sqrt(1 / alpha - 1) : -std::sqrt(1 / alpha - 1);

        const double r = alpha * (u - a) + std::atan(a);
        dzeta = (std::atan(u) + r) * 0.5 - alpha * u;
        delta = (std::atan(u) - r) * 0.5;
    } else {
        // Different signs - use mid-range approximation
        alpha = (fb - fa) / (b - a);
        dzeta = fa - alpha * a;
        double maxerr = std::abs(dzeta);

        if (1 / alpha - 1 >= 0) {
            const double u1 = std::sqrt(1 / alpha - 1);
            const double u2 = -u1;

            if (u1 < b && u1 > a) {
                const double r = alpha * (u1 - a) + fa;
                maxerr = std::max(maxerr, std::abs(std::atan(u1) - r));
            }
            if (u2 < b && u2 > a) {
                const double r = alpha * (u2 - a) + fa;
                maxerr = std::max(maxerr, std::abs(std::atan(u2) - r));
            }
        }
        delta = maxerr;
    }

    const IF interval = atan(mixed_f.args().interval);

    return MixedF(mixed_f, alpha, dzeta, delta, interval);
}

/**
 * @brief Floor function for MixedF
 * @param mixed_f Input value
 * @return Floor approximation
 */
inline MixedF floor(const MixedF& mixed_f) {
    double a = mixed_f.lower();
    double b = mixed_f.upper();
    return MixedF(IntervalParams{std::floor(a), std::floor(b), 1});
}

} // namespace arithmetic

#endif // SAFREP_SRC_ARITHMETIC_MIXED_IA_REVAA_MIXEDF_HPP
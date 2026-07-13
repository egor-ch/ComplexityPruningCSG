#ifndef SAFREP_SRC_ARITHMETIC_REVAA_REVAF_HPP
#define SAFREP_SRC_ARITHMETIC_REVAA_REVAF_HPP

#include <array>
#include <cmath>
#include <concepts>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

#include "arithmetic/interval_params.hpp"

// #include "arithmetic/ia/if.hpp"

namespace arithmetic {

/**
 * @brief Revised Affine form (RevAF).
 *
 * This class implements revised affine arithmetic operations.
 */
class RevAF {
public:
    static constexpr std::string_view name{"RevAA"};

    /**
     * @brief Arguments of revised affine form.
     */
    struct Args {
        double f = 0;
        double ex = 0;
        double ey = 0;
        double ez = 0;
        double e_err = 0;

        bool operator==(const Args&) const noexcept = default;
    };

    RevAF() noexcept;

    /**
     * @brief Constructs RevAF from a constant value
     * @param c The constant value
     */
    RevAF(double c) noexcept;

    /**
     * @brief Constructs RevAF from explicit interval bounds
     * @param low Lower bound
     * @param high Upper bound
     */
    explicit RevAF(double low, double high) : RevAF(IntervalParams{low, high, 0}) {}

    /**
     * @brief Constructs RevAF from interval parameters
     * @param params Interval parameters including bounds and dimension
     * @throws std::invalid_argument if dimension is invalid
     */
    explicit RevAF(const IntervalParams& params);

    /**
     * @brief Constructs RevAF from known revised affine form
     * @param rev_af Revised affine form
     */
    explicit RevAF(const Args& args) noexcept;

    /**
     * @brief Constructs RevAF for non-affine operations
     * @param rev_af Revised affine form
     */
    explicit RevAF(const RevAF& rev_af, double alpha, double dzeta, double delta) noexcept;

    // Copy and move operations
    RevAF(const RevAF&) = default;
    RevAF& operator=(const RevAF&) = default;
    RevAF(RevAF&&) noexcept = default;
    RevAF& operator=(RevAF&&) noexcept = default;
    ~RevAF() = default;

    Args args() const noexcept;

    // Interval methods
    double lower() const noexcept;

    double upper() const noexcept;

    double radius() const noexcept;

    // Arithmetic operators
    RevAF& operator+=(const RevAF& rhs) noexcept;
    friend RevAF operator+(RevAF lhs, const RevAF& rhs) noexcept;
    RevAF& operator-=(const RevAF& rhs) noexcept;
    friend RevAF operator-(RevAF lhs, const RevAF& rhs) noexcept;
    RevAF operator-() const noexcept;

    /**
     * @brief Multiplication operator
     * @param rhs - Right-hand side operand
     * @return Result of multiplication
     */
    RevAF operator*(const RevAF& rhs) const noexcept;

    /**
     * @brief Division operator ()
     * @param rhs - Right-hand side operand
     * @return Result of division
     * @throws std::domain_error if division by zero is possible
     */
    // TODO: rewrite to Chebyshev or min-range approximation
    RevAF operator/(const RevAF& rhs) const;
    RevAF& operator/=(const RevAF& rhs);

    // Comparison operators
    bool operator<(const RevAF& rhs) const noexcept;
    bool operator<=(const RevAF& rhs) const noexcept;
    bool operator>(const RevAF& rhs) const noexcept;
    bool operator>=(const RevAF& rhs) const noexcept;
    bool operator==(const RevAF& rhs) const noexcept;

    // Mathematical operations
    /**
     * @brief Square root function using Chebyshev approximation
     */
    RevAF sqrt() const;

    /**
     * @brief Sine function approximation
     */
    // TODO: rewrite to Chebyshev or min-range approximation
    RevAF sin() const;

    // Friend operators for mixed arithmetic
    template<detail::Numeric T>
    friend RevAF operator*(T scalar, const RevAF& rev_af) {
        return rev_af * RevAF(scalar);
    }

    template<detail::Numeric T>
    friend RevAF operator*(const RevAF& rev_af, T scalar) {
        return scalar * rev_af;
    }

    template<detail::Numeric T>
    friend RevAF operator+(T scalar, const RevAF& rev_af) {
        return rev_af + RevAF(scalar);
    }

    template<detail::Numeric T>
    friend RevAF operator+(const RevAF& rev_af, T scalar) {
        return scalar + rev_af;
    }

    template<detail::Numeric T>
    friend RevAF operator-(T scalar, const RevAF& rev_af) {
        return scalar + (-rev_af);
    }

    template<detail::Numeric T>
    friend RevAF operator-(const RevAF& rev_af, T scalar) {
        return -scalar + rev_af;
    }

private:
    Args args_;
};

// Stream operator
std::ostream& operator<<(std::ostream& os, const RevAF& rev_af);

/**
 * @brief Square root function
 * @param rev_af Input value
 * @return Square root approximation
 */
inline RevAF sqrt(const RevAF& rev_af) { return rev_af.sqrt(); }

/**
 * @brief Sine function
 * @param rev_af Input value
 * @return Sine approximation
 */
inline RevAF sin(const RevAF& rev_af) { return rev_af.sin(); }

/**
 * @brief Cosine function
 * @param rev_af Input value
 * @return Cosine approximation
 */
inline RevAF cos(const RevAF& rev_af) { return (rev_af + RevAF{constants::PI / 2}).sin(); }

// TODO: redo more optimal way
/**
 * @brief Power function
 * @param rev_af Base value
 * @param degree Integer exponent
 * @return Power approximation
 * @throws std::invalid_argument if degree is negative
 */
inline RevAF pow(const RevAF& rev_af, int degree) {
    // if (degree < 0) {
    //     throw std::invalid_argument("Negative degree not supported");
    // }
    // if (degree == 0) return RevAF(1.0);
    // if (degree == 1) return rev_af;

    // double a = rev_af.lower();
    // double b = rev_af.upper();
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

    // return RevAF(rev_af, alpha, dzeta, delta);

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

    if (degree == 0) return RevAF(1.0);
    if (degree == 1) return rev_af;
    if (degree > 1) return rev_af * pow(rev_af, degree - 1);

    return RevAF(1.0) / pow(rev_af, -degree);
}

/**
 * @brief Exponential function
 * @param rev_af Input value
 * @return Exponential approximation
 */
inline RevAF exp(const RevAF& rev_af) {
    double a = rev_af.lower();
    double b = rev_af.upper();
    const double ea = std::exp(a);
    const double eb = std::exp(b);

    const double alpha = (eb - ea) / (b - a);
    const double xs = std::log(alpha);
    const double maxdelta = alpha * (xs - 1 - a) + ea;
    const double dzeta = alpha * (1 - xs);
    const double delta = maxdelta / 2;

    return RevAF(rev_af, alpha, dzeta, delta);
}

/**
 * @brief Arc tangent function
 * @param rev_af Input value
 * @return Arc tangent approximation
 */
inline RevAF atan(const RevAF& rev_af) {
    double a = rev_af.lower();
    double b = rev_af.upper();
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

    return RevAF(rev_af, alpha, dzeta, delta);
}

/**
 * @brief Floor function for RevAF
 * @param rev_af Input value
 * @return Floor approximation
 */
inline RevAF floor(const RevAF& rev_af) {
    double a = rev_af.lower();
    double b = rev_af.upper();
    return RevAF(IntervalParams{std::floor(a), std::floor(b), 1});
}

/**
 * @brief Absolute value using Chebyshev linear approximation
 */
inline RevAF abs(const RevAF& x) {
    const double a = x.lower();
    const double b = x.upper();
    if (a >= 0) return x;
    if (b <= 0) return -x;
    // min-range approximation on [a, b] with a < 0 < b:
    // f(t) ≈ alpha*t + dzeta, max error = delta = -a*b/(b-a)
    const double denom = b - a;
    const double alpha = (a + b) / denom;
    const double delta = -a * b / denom;
    return RevAF(x, alpha, delta, delta);
}

/**
 * @brief Min function via min(a,b) = (a + b - |a - b|) / 2
 */
inline RevAF min(const RevAF& lhs, const RevAF& rhs) {
    return (lhs + rhs - abs(lhs - rhs)) * 0.5;
}

/**
 * @brief Max function via max(a,b) = (a + b + |a - b|) / 2
 */
inline RevAF max(const RevAF& lhs, const RevAF& rhs) {
    return (lhs + rhs + abs(lhs - rhs)) * 0.5;
}

} // namespace arithmetic

#endif // SAFREP_SRC_ARITHMETIC_REVAA_REVAF_HPP
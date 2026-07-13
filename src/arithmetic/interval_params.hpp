#ifndef SAFREP_SRC_ARITHMETIC_INTERVAL_PARAMS_HPP
#define SAFREP_SRC_ARITHMETIC_INTERVAL_PARAMS_HPP

#include <Eigen/Dense>

namespace arithmetic {

/**
 * @brief Constants used throughout the implementation
 */
namespace constants {
constexpr double PI = 3.14159265359;
constexpr size_t DEFAULT_POINTS = 8;
constexpr double EPSILON = 1E-15;
} // namespace constants

namespace detail {
template<typename T>
constexpr int sgn(T val) noexcept {
    return (T(0) < val) - (val < T(0));
}

// Levi-Civita symbol in 3D with indexing from zero
constexpr double LC_sym(int i, int j, int k) noexcept {
    return ((i == 0 && j == 1 && k == 2) || (i == 2 && j == 0 && k == 1) ||
            (i == 1 && j == 2 && k == 0)) -
           ((i == 2 && j == 1 && k == 0) || (i == 0 && j == 2 && k == 1) ||
            (i == 1 && j == 0 && k == 2));
}

template<typename T>
concept Numeric = std::is_arithmetic_v<T>;
} // namespace detail

/**
 * @brief Parameter struct for construction of inclusion representation form.
 */
struct IntervalParams {
    double low = 0;
    double high = 0;
    size_t dimension = 0;
};

template<class RetT, int A_rows, int A_cols, int B_cols>
Eigen::Matrix<RetT, A_rows, B_cols> interval_matrix_multiply(
    const Eigen::Matrix<RetT, A_rows, A_cols>& a, const Eigen::Matrix<RetT, A_cols, B_cols>& b) {
    Eigen::Matrix<RetT, A_rows, B_cols> result;

    for (int i = 0; i < A_rows; ++i) {
        for (int j = 0; j < B_cols; ++j) {
            result(i, j) = RetT(0);
            for (int k = 0; k < A_cols; ++k) {
                result(i, j) += a(i, k) * b(k, j);
            }
        }
    }

    return result;
}

} // namespace arithmetic

#endif // SAFREP_SRC_ARITHMETIC_INTERVAL_PARAMS_HPP
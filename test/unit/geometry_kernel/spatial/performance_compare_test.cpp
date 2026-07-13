#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <iostream>
#include <utility>
#include <vector>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/ia/simple_if.hpp"
#include "arithmetic/interval_params.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "geometry_kernel/frep/expression.hpp"

namespace geometry_kernel {
namespace {

struct AxisBounds {
    double lower;
    double upper;
};

template<class RetT, int dim>
FRepExpression<RetT, dim> make_sphere_grid_expression(int grid_per_axis, double spacing) {
    FRepExpression<RetT, dim> base{Sphere<RetT, dim>(1.0)};
    FRepExpression<RetT, dim> result;
    bool first = true;

    const double half_extent = spacing * (grid_per_axis - 1) * 0.5;
    for (int ix = 0; ix < grid_per_axis; ++ix) {
        const double x = -half_extent + ix * spacing;
        for (int iy = 0; iy < grid_per_axis; ++iy) {
            const double y = -half_extent + iy * spacing;
            for (int iz = 0; iz < grid_per_axis; ++iz) {
                const double z = -half_extent + iz * spacing;

                Eigen::Vector<RetT, dim> shift;
                shift << RetT(x), RetT(y), RetT(z);

                FRepExpression<RetT, dim> translated = base | TranslateBy<RetT, dim>(shift);
                if (first) {
                    result = translated;
                    first = false;
                } else {
                    result = result || translated;
                }
            }
        }
    }

    return result;
}

template<class RetT, int dim>
XYZ<RetT, dim> make_interval_box(const std::array<AxisBounds, dim>& bounds, double shrink_ratio) {
    XYZ<RetT, dim> domain_vec = XYZ<RetT, dim>::Zero();
    for (size_t axis = 0; axis < bounds.size(); ++axis) {
        const auto& b = bounds[axis];
        const double center = (b.lower + b.upper) * 0.5;
        const double half_width = (b.upper - b.lower) * 0.5 * shrink_ratio;
        const Eigen::Index idx = static_cast<Eigen::Index>(axis);
        domain_vec(idx) = RetT{arithmetic::IntervalParams{
            center - half_width, center + half_width, static_cast<size_t>(axis + 1)}};
    }
    return domain_vec;
}

template<class RetT, int dim>
XYZ<RetT, dim> make_center_point(const std::array<AxisBounds, dim>& bounds) {
    XYZ<RetT, dim> point = XYZ<RetT, dim>::Zero();
    for (size_t axis = 0; axis < bounds.size(); ++axis) {
        const auto& b = bounds[axis];
        const double center = (b.lower + b.upper) * 0.5;
        point(static_cast<Eigen::Index>(axis)) = RetT(center);
    }
    return point;
}

template<class RetT, int f_dim>
std::pair<double, std::vector<uint32_t>> benchmark_prune(
    const FRepExpression<RetT, f_dim>& expr, const XYZ<RetT, f_dim>& domain_vec, int iterations) {
    const std::vector<uint32_t> base_mask = expr.full_bitmask();
    std::vector<uint32_t> last_mask = base_mask;
    size_t popcount_acc = 0;

    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        auto mask = base_mask;
        last_mask = expr.prune(domain_vec, mask);
        popcount_acc += expr.count(last_mask);
    }
    const auto end = std::chrono::steady_clock::now();

    EXPECT_GT(popcount_acc, 0U);

    const double total_us =
        std::chrono::duration_cast<std::chrono::duration<double, std::micro>>(end - start).count();
    return {total_us / iterations, last_mask};
}

template<class RetT, int f_dim>
double benchmark_eval(
    const FRepExpression<RetT, f_dim>& expr, const XYZ<RetT, f_dim>& point,
    const std::vector<uint32_t>& mask, int iterations) {
    RetT last_value{};
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        last_value = expr(point, mask);
    }
    const auto end = std::chrono::steady_clock::now();

    volatile double sink = last_value.radius();
    (void)sink;

    const double total_ns =
        std::chrono::duration_cast<std::chrono::duration<double, std::nano>>(end - start).count();
    return total_ns / iterations;
}

template<class RetT, int f_dim>
double benchmark_full_eval(
    const FRepExpression<RetT, f_dim>& expr, const XYZ<RetT, f_dim>& domain_vec, int iterations) {
    const std::vector<uint32_t> mask = expr.full_bitmask();
    RetT last_value{};
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        last_value = expr(domain_vec, mask);
    }
    const auto end = std::chrono::steady_clock::now();

    volatile double sink = last_value.radius();
    (void)sink;

    const double total_ns =
        std::chrono::duration_cast<std::chrono::duration<double, std::nano>>(end - start).count();
    return total_ns / iterations;
}

} // namespace

TEST(FRepPerformanceTest, IntervalVsRevAF) {
    using arithmetic::IF;
    using arithmetic::RevAF;

    constexpr int dim = 3;
    constexpr int f_dim = 3;
    constexpr std::array<AxisBounds, dim> kBounds{
        AxisBounds{-18.0, 18.0}, AxisBounds{-18.0, 18.0}, AxisBounds{-18.0, 18.0}};

    constexpr int grid_per_axis = 6;
    constexpr double spacing = 6.0;

    auto expr_if = make_sphere_grid_expression<IF, dim>(grid_per_axis, spacing);
    auto expr_revaf = make_sphere_grid_expression<RevAF, dim>(grid_per_axis, spacing);

    constexpr double shrink_ratio = 0.4;
    const auto domain_if = make_interval_box<IF, f_dim>(kBounds, shrink_ratio);
    const auto domain_revaf = make_interval_box<RevAF, f_dim>(kBounds, shrink_ratio);

    constexpr int prune_iterations = 5;
    const auto [prune_if_us, mask_if] = benchmark_prune(expr_if, domain_if, prune_iterations);
    const auto [prune_revaf_us, mask_revaf] =
        benchmark_prune(expr_revaf, domain_revaf, prune_iterations);

    const auto eval_point_if = make_center_point<IF, f_dim>(kBounds);
    const auto eval_point_revaf = make_center_point<RevAF, f_dim>(kBounds);

    constexpr int eval_iterations = 200;
    const double eval_if_ns = benchmark_eval(expr_if, eval_point_if, mask_if, eval_iterations);
    const double eval_revaf_ns =
        benchmark_eval(expr_revaf, eval_point_revaf, mask_revaf, eval_iterations);

    std::cout << "[RevAF vs IF] prune avg (us): IA=" << prune_if_us << " RevAF=" << prune_revaf_us
              << '\n';
    std::cout << "[RevAF vs IF] eval avg (ns): IA=" << eval_if_ns << " RevAF=" << eval_revaf_ns
              << std::endl;
}

TEST(FRepPerformanceTest, IntervalExtensionEvalOnly) {
    using arithmetic::IF;
    using arithmetic::RevAF;
    using arithmetic::SimpleIF;

    constexpr int dim = 3;
    constexpr int f_dim = 3;
    constexpr std::array<AxisBounds, dim> kBounds{
        AxisBounds{-18.0, 18.0}, AxisBounds{-18.0, 18.0}, AxisBounds{-18.0, 18.0}};

    constexpr int grid_per_axis = 6;
    constexpr double spacing = 6.0;

    auto expr_if = make_sphere_grid_expression<IF, dim>(grid_per_axis, spacing);
    auto expr_revaf = make_sphere_grid_expression<RevAF, dim>(grid_per_axis, spacing);
    auto expr_simple = make_sphere_grid_expression<SimpleIF, dim>(grid_per_axis, spacing);

    constexpr double shrink_ratio = 0.4;
    const auto domain_if = make_interval_box<IF, f_dim>(kBounds, shrink_ratio);
    const auto domain_revaf = make_interval_box<RevAF, f_dim>(kBounds, shrink_ratio);
    const auto domain_simple = make_interval_box<SimpleIF, f_dim>(kBounds, shrink_ratio);

    constexpr int eval_iterations = 200;
    const double eval_if_ns = benchmark_full_eval(expr_if, domain_if, eval_iterations);
    const double eval_revaf_ns = benchmark_full_eval(expr_revaf, domain_revaf, eval_iterations);
    const double eval_simple_ns = benchmark_full_eval(expr_simple, domain_simple, eval_iterations);

    std::cout << "[Interval extension] eval avg (ns): IA=" << eval_if_ns
              << " RevAF=" << eval_revaf_ns << " SimpleIF=" << eval_simple_ns << std::endl;
}

} // namespace geometry_kernel

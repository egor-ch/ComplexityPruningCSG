#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "arithmetic/ia/simple_if.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "data_output.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/spatial/spatial_params.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

using test_utils::ConsolePalette;
using test_utils::format_double;
using test_utils::make_console_palette;

constexpr int kXyzDim = 2;
constexpr int kFDim = 2;

void export_binary_field_2d(
    const Eigen::Vector<size_t, kXyzDim>& N_xyz,
    const Eigen::Vector<double, kXyzDim>& lower_bounds,
    const Eigen::Vector<double, kXyzDim>& delta_xyz,
    const FRepExpression<double, kFDim>& scene_fp_expr,
    const std::string& file_name) {
    std::ofstream outFile(file_name);
    for (size_t j = 0; j < N_xyz[1]; ++j) {
        for (size_t i = 0; i < N_xyz[0]; ++i) {
            Eigen::Vector<size_t, kXyzDim> ij{i, j};
            Eigen::Vector<double, kFDim> xyz = Eigen::Vector<double, kFDim>::Zero();
            xyz.template head<kXyzDim>() =
                lower_bounds + ij.template cast<double>().cwiseProduct(delta_xyz);
            double res_I = scene_fp_expr.eval_optimal(xyz, scene_fp_expr.full_indices()) >= 0;
            outFile << xyz[0] << " " << xyz[1] << " " << res_I << "\n";
        }
    }
}

template<int dim, int f_dim, class RetT>
Domain<f_dim, RetT> pad_domain(const Domain<dim, RetT>& domain_in) {
    Domain<f_dim, RetT> domain_out;
    domain_out.template head<dim>() = domain_in;
    domain_out.template tail<f_dim - dim>() =
        Eigen::Matrix<RetT, f_dim - dim, 1>::Constant(RetT{0});
    return domain_out;
}

TEST(Gears2DPruningTest, ComparePruningMethods) {
    using RetT = arithmetic::SimpleIF;

    SceneGears2D<RetT> scene;
    SceneGears2D<double> scene_fp;

    FRepExpression<RetT, kFDim> scene_expr = scene.create();
    FRepExpression<double, kFDim> scene_fp_expr = scene_fp.create();
    scene_expr.generate_global_parents();
    scene_fp_expr.generate_global_parents();

    const Domain<kXyzDim> initial_domain = {
        DomainRetT{0.38 - 0.2, 0.42 + 0.2},
        DomainRetT{-0.32 - 0.2, -0.28 + 0.2},
    };

    std::vector<Domain<kXyzDim>> voxel_domains = {initial_domain,
        {DomainRetT{0.38, 0.38 + 0.006},
        DomainRetT{-0.154, -0.154 + 0.006}},
        {DomainRetT{0.3, 0.3 + 0.03},
        DomainRetT{-0.225, -0.225 + 0.03}},
        {DomainRetT{0.38, 0.38 + 0.035},
        DomainRetT{-0.32, -0.32 + 0.035}},
        {DomainRetT{0.3, 0.3 + 0.04},
        DomainRetT{-0.37, -0.37 + 0.04}},
        {DomainRetT{0.37, 0.37 + 0.07},
        DomainRetT{-0.46, -0.46 + 0.07}},
        {DomainRetT{0.47, 0.47 + 0.11},
        DomainRetT{-0.51, -0.51 + 0.11}},
        {DomainRetT{0.44, 0.44 + 0.16},
        DomainRetT{-0.265, -0.265 + 0.16}}
    };

    constexpr bool to_export_binary_field = false;
    const std::filesystem::path output_dir = "../../../results/2d_gears_figure";
    if constexpr (to_export_binary_field) {
        std::filesystem::create_directories(output_dir);
    }

    using RevAFRetT = arithmetic::RevAF;
    SceneGears2D<RevAFRetT> scene_revaa;
    FRepExpression<RevAFRetT, kFDim> scene_revaa_expr = scene_revaa.create();
    scene_revaa_expr.generate_global_parents();
    const std::vector<uint32_t> full_indices_revaa = scene_revaa_expr.full_indices();

    const auto colors = make_console_palette();
    const std::vector<uint32_t> full_indices = scene_expr.full_indices();
    const size_t full_rpn_length = full_indices.size();

    for (size_t dom_idx = 0; dom_idx < voxel_domains.size(); ++dom_idx) {
        const Domain<kXyzDim>& dom = voxel_domains[dom_idx];
        // const Domain<kFDim, RetT> domain_ia = pad_domain<kXyzDim, kFDim, RetT>(dom);

        if constexpr (to_export_binary_field) {
            const Eigen::Vector<size_t, kXyzDim> N_xyz{1000, 1000};
            const Eigen::Vector<double, kXyzDim> lower_bounds{
                dom[0].lower(), dom[1].lower()};
            const Eigen::Vector<double, kXyzDim> upper_bounds{
                dom[0].upper(), dom[1].upper()};
            const Eigen::Vector<double, kXyzDim> delta_xyz =
                Eigen::Vector<double, kXyzDim>::NullaryExpr(kXyzDim, [&](Eigen::Index i) {
                    return (upper_bounds[i] - lower_bounds[i]) /
                           (N_xyz[i] > 1 ? static_cast<double>(N_xyz[i] - 1) : 1.0);
                });

            const std::filesystem::path binary_file =
                output_dir / (std::string(SceneGears2D<RetT>::name) + "_domain_" +
                              std::to_string(dom_idx) + "_binary.dat");
            export_binary_field_2d(
                N_xyz, lower_bounds, delta_xyz, scene_fp_expr, binary_file.string());
            std::cout << "Binary field exported to " << binary_file.string() << " ("
                      << N_xyz[0] << " x " << N_xyz[1] << ")\n";
        }

        std::cout << "\n" << colors.title
                  << "--- Voxel domain " << dom_idx
                  << ": x [" << dom[0].lower() << ", " << dom[0].upper()
                  << "], y [" << dom[1].lower() << ", " << dom[1].upper() << "] ---"
                  << colors.reset << "\n"
                  << colors.label << "Full RPN length: " << colors.value
                  << full_rpn_length << colors.reset << "\n\n";

        auto print_row = [&](const std::string& method,
                             size_t rpn_after,
                             long long us) {
            std::cout << colors.label << std::left << std::setw(12) << method << colors.reset
                      << " RPN_after=" << colors.value << std::setw(8) << rpn_after << colors.reset
                      << " reduction=" << colors.value << std::fixed << std::setprecision(2)
                      << (full_rpn_length == 0 ? 0.0
                                               : 100.0 * (1.0 - static_cast<double>(rpn_after) /
                                                                    static_cast<double>(full_rpn_length)))
                      << "%" << colors.reset
                      << " time=" << colors.value << us << " us" << colors.reset << "\n";
        };

        // Ours: IA-based prune_indices with PruningMethod::Ours
        {
            auto t0 = std::chrono::steady_clock::now();
            const std::vector<uint32_t> indices =
                scene_expr.template prune_indices<PruningMethod::Ours>(dom, full_indices);
            auto t1 = std::chrono::steady_clock::now();
            const auto us =
                std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
            print_row("Ours", indices.size(), us);
        }

        // Keeter: IA-based prune_indices with PruningMethod::Keeter
        {
            auto t0 = std::chrono::steady_clock::now();
            const std::vector<uint32_t> indices =
                scene_expr.template prune_indices<PruningMethod::Keeter>(dom, full_indices);
            auto t1 = std::chrono::steady_clock::now();
            const auto us =
                std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
            print_row("Keeter", indices.size(), us);
        }

        // Ours (RevAA): RevAF-based prune_indices with PruningMethod::Ours
        {
            Domain<kXyzDim, RevAFRetT> dom_revaa;
            for (Eigen::Index i = 0; i < kXyzDim; ++i)
                dom_revaa[i] = RevAFRetT(dom[i].lower(), dom[i].upper());
            auto t0 = std::chrono::steady_clock::now();
            const std::vector<uint32_t> indices =
                scene_revaa_expr.template prune_indices<PruningMethod::Ours>(
                    dom_revaa, full_indices_revaa);
            auto t1 = std::chrono::steady_clock::now();
            const auto us =
                std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
            print_row("Ours (RevAA)", indices.size(), us);
        }

        // Lipschitz: center+radius pruning on the double expression
        {
            auto t0 = std::chrono::steady_clock::now();
            const Eigen::Vector<double, kXyzDim> p = dom.unaryExpr(
                [](const arithmetic::SimpleIF& a) { return a.lower() + a.radius(); });
            const Eigen::Vector<double, kXyzDim> vr = dom.unaryExpr(
                [](const arithmetic::SimpleIF& a) { return a.radius(); });
            const double R = vr.norm();
            const std::vector<uint32_t> indices =
                scene_fp_expr.prune_indices(p, R, scene_fp_expr.full_indices());
            auto t1 = std::chrono::steady_clock::now();
            const auto us =
                std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
            print_row("Lipschitz", indices.size(), us);
        }
    }
}

} // namespace
} // namespace geometry_kernel

#include "geometry_kernel/spatial/voxel_tree.hpp"

#include <gtest/gtest.h>
#include <time.h> // for clock_gettime

#include <array>
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "arithmetic/aa/aa.h"
#include "arithmetic/ia/simple_if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "data_output.hpp"
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/debruijn.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/frep/term.hpp"
// #include "renderer/camera.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

using test_utils::ConsolePalette;
using test_utils::format_double;
using test_utils::kTableColumns;
using test_utils::make_console_palette;
using test_utils::merge_csv_by_key;
using test_utils::open_ofstream;
using test_utils::print_table_footer;
using test_utils::print_table_header;
using test_utils::print_table_row;
using test_utils::print_table_separator;

template<class T>
Eigen::Matrix3<T> generate_rotation_matrix(double theta) {
    return Eigen::Matrix3<T>{
        {std::cos(theta), -std::sin(theta), 0}, {std::sin(theta), std::cos(theta), 0}, {0, 0, 1}};
}

size_t randomSizeT(size_t N) {
    // Создаём источник энтропии (единожды)
    static std::random_device rd;
    // Инициируем генератор Mersenne Twister (единожды)
    // static std::mt19937 gen(rd());
    static std::mt19937 gen(rd());
    // Задаём равномерное распределение от 0 до N
    std::uniform_int_distribution<> dist(0, static_cast<int>(N - 1));
    // Возвращаем случайное число
    return static_cast<size_t>(dist(gen));
}

template<class RetT, int dim>
size_t count_primitives(const FRepExpression<RetT, dim>& expr) {
    size_t primitive_count = 0;
    for (const auto& term : expr.rpn()) {
        if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get())) {
            ++primitive_count;
        }
    }
    return primitive_count;
}

// void exportData2D(double x, double y, double value, std::ofstream& outFile) {
//     // std::ofstream outFile(filename);
//     // for (size_t i = 0; i < data.size(); i++) {
//     //     for (size_t j = 0; j < data[i].size(); j++) {
//     // double x = x_start + j * dx; // Convert grid indices to world coordinates
//     // double y = y_start + i * dy;
//     outFile << x << " " << y << " " << value << "\n";
//     // }
//     // }
// }

// template<int xyz_dim, int f_dim, bool useKeeter>
// void exportData(
//     const Eigen::Vector<size_t, xyz_dim>& N_xyz, const Eigen::Vector<double, xyz_dim>&
//     lower_bounds, const Eigen::Vector<double, xyz_dim>& delta_xyz, const FRepExpression<double,
//     f_dim>& scene_fp_expr, const std::string& file_name);

template<int f_dim, PruningMethod pruning_method>
void exportData(
    const Eigen::Vector<size_t, 3>& N_xyz, const Eigen::Vector<double, 3>& lower_bounds,
    const Eigen::Vector<double, 3>& delta_xyz, const FRepExpression<double, f_dim>& scene_fp_expr,
    const VoxelTree<3, f_dim, pruning_method>& voxel_tree, const std::string& file_name) {
    static constexpr int xyz_dim = 3;
    std::ofstream outFile = open_ofstream(file_name);
    for (size_t k = 0; k < N_xyz[2]; ++k) {
        for (size_t j = 0; j < N_xyz[1]; ++j) {
            for (size_t i = 0; i < N_xyz[0]; ++i) {
                Eigen::Vector<size_t, xyz_dim> ijk{i, j, k};
                Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
                xyz.template head<xyz_dim>() =
                    lower_bounds + ijk.template cast<double>().cwiseProduct(delta_xyz);
                auto bitmask_from_tree = voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());
                double res_I = scene_fp_expr(xyz, bitmask_from_tree) >= 0;
                outFile << xyz[0] << " " << xyz[1] << " " << xyz[2] << " " << res_I << "\n";
            }
        }
    }
    outFile.close();
    // std::cout << "Voxel tree domains exported successfully to " << file_name << std::endl;
}

template<int f_dim, PruningMethod pruning_method>
void exportData(
    const Eigen::Vector<size_t, 2>& N_xyz, const Eigen::Vector<double, 2>& lower_bounds,
    const Eigen::Vector<double, 2>& delta_xyz, const FRepExpression<double, f_dim>& scene_fp_expr,
    const VoxelTree<2, f_dim, pruning_method>& voxel_tree, const std::string& file_name) {
    static constexpr int xyz_dim = 2;
    std::ofstream outFile = open_ofstream(file_name);
    for (size_t j = 0; j < N_xyz[1]; ++j) {
        for (size_t i = 0; i < N_xyz[0]; ++i) {
            Eigen::Vector<size_t, xyz_dim> ijk{i, j};
            Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
            xyz.template head<xyz_dim>() =
                lower_bounds + ijk.template cast<double>().cwiseProduct(delta_xyz);
            // const auto& bitmask_from_tree = voxel_tree.get_bit_mask(xyz.template
            // head<xyz_dim>());
            // const auto& indices_from_tree = voxel_tree.get_indices(xyz.template head<xyz_dim>());
            // double res_I = scene_fp_expr(xyz, bitmask_from_tree) >= 0;
            // double res_I = scene_fp_expr.eval_optimal(xyz, indices_from_tree) >= 0;
            double res_I = scene_fp_expr.eval_optimal(xyz, scene_fp_expr.full_indices()) >= 0;
            outFile << xyz[0] << " " << xyz[1] << " " << res_I << "\n";
        }
    }
    outFile.close();
    // std::cout << "Voxel tree domains exported successfully to " << file_name << std::endl;
}

// enum class PruningMethod { Ours, Keeter, Lipschitz };

constexpr bool pruning_uses_keeter(PruningMethod m) { return m == PruningMethod::Keeter; }
constexpr bool pruning_is_lipschitz(PruningMethod m) { return m == PruningMethod::Lipschitz; }

constexpr const char* pruning_method_name(PruningMethod m) {
    switch (m) {
        case PruningMethod::Ours: return "Ours";
        case PruningMethod::Keeter: return "Keeter";
        case PruningMethod::Lipschitz: return "Lipschitz";
    }
    return "unknown";
}

template<class RetT, template<class> class SceneT, auto Mode, PruningMethod Pruning>
struct VoxelTreeParams {
    using RetType = RetT;
    static constexpr auto compression_mode = Mode;
    using SceneType = SceneT<RetT>;
    using SceneTypeFP = SceneT<double>;
    static constexpr PruningMethod pruning_method = Pruning;
};

template<class RetT, template<class> class SceneT, PruningMethod Pruning>
using VoxelTreeForScene =
    VoxelTree<SceneT<RetT>::dim, SceneT<RetT>::f_dim, Pruning>;

template<class RetT, template<class> class SceneT, PruningMethod Pruning>
using VoxelTreeParamsIndices = VoxelTreeParams<
    RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Indices, Pruning>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesOurs = VoxelTreeParamsIndices<RetT, SceneT, PruningMethod::Ours>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesKeeter = VoxelTreeParamsIndices<RetT, SceneT, PruningMethod::Keeter>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesLipschitz =
//     VoxelTreeParamsIndices<RetT, SceneT, PruningMethod::Lipschitz>;

template<class RetT, template<class> class SceneT, PruningMethod Pruning>
using VoxelTreeParamsBitmask = VoxelTreeParams<
    RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Bitmask, Pruning>;

using TestedVoxelTreeTypes = ::testing::Types<
    // VoxelTreeParamsIndicesOurs<arithmetic::SimpleIF, SceneGears2D>
    // VoxelTreeParamsIndicesKeeter<arithmetic::SimpleIF, SceneGears2D>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneGears2D>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Ours>,
    VoxelTreeParamsIndices<arithmetic::RevAF, SceneGears, PruningMethod::Ours>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Lipschitz>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::RevAF, SceneLipschitzMolecule, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Lipschitz>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::RevAF, SceneLipschitzTrees, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Lipschitz>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::RevAF, SceneManySpheres, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Lipschitz>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::RevAF, SceneManyGears, PruningMethod::Ours>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Lipschitz>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Ours>
    // VoxelTreeParamsIndices<arithmetic::RevAF, SceneLipschitzMonument, PruningMethod::Ours>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Keeter>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Lipschitz>
    >;

template<class Params>
class VoxelTreeTestT : public ::testing::Test {
public:
    using RetType = typename Params::RetType;
    using SceneType = typename Params::SceneType;
    using SceneTypeFP = typename Params::SceneTypeFP;
    static constexpr auto compression_mode = Params::compression_mode;
    static constexpr PruningMethod pruning_method = Params::pruning_method;
};

TYPED_TEST_SUITE(VoxelTreeTestT, TestedVoxelTreeTypes);

TYPED_TEST(VoxelTreeTestT, ConstructionAndEvaluation) {
    using RetT = typename TestFixture::RetType;

    typename TestFixture::SceneType scene;
    typename TestFixture::SceneTypeFP scene_fp;

    std::random_device rd;
    std::mt19937 rng(rd());

    constexpr int xyz_dim = scene.dim;
    constexpr int f_dim = scene.f_dim;

    FRepExpression<RetT, f_dim> scene_expr = scene.create();
    FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();
    const size_t primitive_count = count_primitives(scene_fp_expr);

    scene_expr.generate_global_parents();
    scene_fp_expr.generate_global_parents();

    // std::cout << scene_fp_expr << std::endl;

    // for (auto parent : scene_fp_expr.global_parents()) {
    //     std::cout << parent << ",";
    // }
    // std::cout << std::endl;
    // return;

    constexpr PruningMethod pruning_method = TestFixture::pruning_method;
    // constexpr bool use_keeter = pruning_uses_keeter(pruning_method);
    // constexpr bool is_Lipschitz = pruning_is_lipschitz(pruning_method);
    const char* pruning_name = pruning_method_name(pruning_method);

    constexpr bool to_export = false;
    // If true (and to_export is true), merge new rows into the existing CSV by the threshold
    // column instead of rewriting the file. Missing keys are inserted so the threshold column
    // stays in descending order.
    constexpr bool to_update_csv = false;
    bool to_export_binary_data = false;
    constexpr bool to_export_voxel_domains = false;
    constexpr bool filter_by_nonzero_rpn = false; // true = time only non-zero-RPN-length leaves
    // constexpr bool to_export_compl = false;
    constexpr auto compression_mode = TestFixture::compression_mode;
    constexpr bool bitmask_evals_enabled =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_method>::CompressionMode::Bitmask;
    const char* compression_mode_name =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_method>::CompressionMode::Indices
            ? "Indices"
            : "Bitmask";
    const auto colors = make_console_palette();
    std::vector<uint32_t> levels_max;
    for (uint32_t i = 10; i >= 10; i--) levels_max.push_back(i);
    // for (uint32_t i = 0; i >= 0 && i <= 0; i--) levels_max.push_back(i);
    // levels_max.push_back(0);
    // levels_max.push_back(1);
    // levels_max.push_back(2);

    std::string server_name = "dirac_june_12";

    for (uint32_t level_max : levels_max) {
        std::string out_file_path;
        // std::ofstream out_file_compl;
        if constexpr (to_export) {
            out_file_path =
                "../../../results/" + server_name + "/voxel_tree_test/" + std::string(RetT::name) +
                "/level_max_" + std::to_string(level_max) + "/" +
                std::string(scene.name) + "_" + compression_mode_name + "_pruning_" +
                pruning_name + ".csv";
        }
        // int num_primitives =
        std::cout << colors.title << "--------VoxelTree Test--------" << colors.reset << "\n\n";
        std::cout << colors.label << std::left << std::setw(20) << "Scene: " << colors.value
                  << std::string(scene.name) << " (" << scene_fp_expr.rpn().size() << " terms, "
                  << primitive_count << " primitives)\n"
                  << colors.label << std::left << std::setw(20) << "RetT: " << colors.value
                  << std::string(RetT::name) << "\n"
                  << colors.label << std::left << std::setw(20) << "Max depth: " << colors.value
                  << level_max << "\n"
                  << colors.label << std::left << std::setw(20)
                  << "CompressionMode: " << colors.value << compression_mode_name << "\n"
                  << colors.label << std::left << std::setw(20)
                  << "PruningMethod: " << colors.value << pruning_name << colors.reset << "\n\n";
        print_table_header(colors);

        // std::vector<int> thresholds;
        // std::vector<int> thresholds = {0};
        // std::vector<int> thresholds = {256, 128, 64, 32, 16, 8, 4, 2, 0};
        std::vector<int> thresholds = {64, 32, 16, 8, 4, 2};
        // if (!is_Lipschitz && !use_keeter) {
        // for (int i = 200; i > 50; i -= 10) thresholds.push_back(i);
        // for (int i = 50; i >= 0; i -= 2) thresholds.push_back(i);
        // for (int i = 50; i >= 0; i -= 2) thresholds.push_back(i);
        // } else {
        // for (int i = 0; i >= 0; i -= 2) thresholds.push_back(i);
        // }
        // for (int i = 0; i >= 0; i -= 4) thresholds.push_back(i);
        // for (int i = 7; i >= 7; i -= 1) thresholds.push_back(i);
        // for (int i = 10; i >= 2; i -= 1) thresholds.push_back(i);
        // thresholds.push_back(0);
        // thresholds.push_back(512);
        // thresholds.push_back(256);
        // thresholds.push_back(128);
        // thresholds.push_back(64);
        // thresholds.push_back(32);
        // thresholds.push_back(16);
        // thresholds.push_back(12);
        // thresholds.push_back(8);
        // thresholds.push_back(6);
        // thresholds.push_back(5);
        // thresholds.push_back(4);
        // thresholds.push_back(3);
        // thresholds.push_back(2);
        // thresholds.push_back(1);
        // thresholds.push_back(0);

        std::vector<std::array<std::string, kTableColumns.size()>> table_rows;
        table_rows.reserve(thresholds.size());

        for (int threshold : thresholds) {
            // std::cout << scene_fp_expr.count(scene_fp_expr.full_bitmask()) << std::endl;

            // std::cout << "\n--- VoxelTree Test (" << scene.name << ", XYZ dim = " << xyz_dim
            //           << ", RetT = " << std::string(RetT::name) << ") ---" << std::endl;
            (void)FRepExpression<RetT, f_dim>::consume_pruning_statistics();
            (void)FRepExpression<double, f_dim>::consume_pruning_statistics();
            auto start_pruning = std::chrono::steady_clock::now();
            VoxelTree<xyz_dim, f_dim, pruning_method> voxel_tree(
                scene.domain, level_max, threshold, scene_expr, scene_fp_expr, compression_mode);
            auto end_pruning = std::chrono::steady_clock::now();
            const auto pruning_duration = end_pruning - start_pruning;
            const auto pruning_time_us =
                std::chrono::duration_cast<std::chrono::microseconds>(pruning_duration).count();
            // const auto pruning_time_ns_total =
            //     std::chrono::duration_cast<std::chrono::nanoseconds>(pruning_duration).count();

            std::vector<wlt::VoxelNode<xyz_dim>*> voxels = voxel_tree.take_all_voxel_leaves();
            std::vector<wlt::VoxelNode<xyz_dim>*> voxel_nodes = voxel_tree.take_all_voxel_nodes();
            const auto expr_pruning_stats =
                FRepExpression<RetT, f_dim>::consume_pruning_statistics();
            const auto fp_pruning_stats =
                FRepExpression<double, f_dim>::consume_pruning_statistics();
            const long long prune_methods_ns =
                expr_pruning_stats.prune_bitmask_ns + expr_pruning_stats.prune_indices_ns +
                expr_pruning_stats.prune_lipschitz_ns + fp_pruning_stats.prune_bitmask_ns +
                fp_pruning_stats.prune_indices_ns + fp_pruning_stats.prune_lipschitz_ns;
            const double prune_methods_us = static_cast<double>(prune_methods_ns) / 1000.0;
            const double pruning_time_per_node_ns =
                voxel_nodes.empty() ? 0.0
                                    : static_cast<double>(prune_methods_ns) /
                                          static_cast<double>(voxel_nodes.size());
            int true_level_max = 0;
            double true_level_avg = 0;
            double true_level_weighted_avg = 0;
            int rpn_length_max = 0;
            double rpn_length_avg = 0;
            double rpn_length_weighted_avg = 0;
            double rpn_level_weighted_avg = 0;
            double true_octree_size = 0;
            double rpn_length_avg_non_zero = 0;
            double non_zero_leaf_count = 0;
            // double conserv_octree_size = 0;
            // double expr_compl = 0;
            // double get_bitmask_compl = 0;
            std::for_each(voxels.begin(), voxels.end(), [&](wlt::VoxelNode<xyz_dim>* node) {
                true_level_max = std::max(true_level_max, static_cast<int>(node->level));
                rpn_length_max = std::max(
                    rpn_length_max,
                    node->rpn_length); // Use full count if node->rpn_length is unreliable
                // rpn_length_avg += scene_expr.count(node->bit_mask);
                rpn_length_avg += node->rpn_length;
                // rpn_length_weighted_avg += scene_expr.count(node->bit_mask) /
                // static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                if (node->rpn_length >= 1) {
                    rpn_length_avg_non_zero += node->rpn_length;
                    non_zero_leaf_count += 1;
                }
                rpn_length_weighted_avg +=
                    node->rpn_length / static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                // std::clog << (uint64_t{1} << (xyz_dim * node->level)) << std::endl;
                true_level_weighted_avg +=
                    node->level / static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                true_level_avg += node->level;
                rpn_level_weighted_avg += (node->rpn_length * node->level) / static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                true_octree_size += node->rpn_length * 4;
                // uint64_t divisor = uint64_t{1} << (3 * node->level);
                // get_bitmask_compl += node->level / static_cast<double>(divisor);
                // if (node->level == 15) {
                    //     std::cout << 3 * node->level << " " << divisor << " " << node->level /
                    //     static_cast<double>(divisor) << std::endl;
                    // }
                    // expr_compl += node->rpn_length / static_cast<double>(divisor);
                });
            true_octree_size /= 1024. * 1024.;
            // conserv_octree_size += voxels.size() * rpn_length_max * 4;
            // std::cout << "True octree size: " << true_octree_size / 1024. / 1024. << " MB." << std::endl;
            // std::cout << "Conservative octree size: " << conserv_octree_size / 1024. / 1024. << " MB." << std::endl;

            rpn_length_avg /= voxels.size();
            true_level_avg /= voxels.size();
            rpn_length_avg_non_zero /= non_zero_leaf_count;
            // std::cout << "Threshold: " << threshold << std::endl;
            // std::cout << "Non-zero RPN length avg: " << rpn_length_avg_non_zero << std::endl;
            // std::cout << "Non-zero leaf count: " << non_zero_leaf_count << std::endl;
            // continue;
            // Compute variance of tree depth
            //     double true_level_var = 0;
            // std::for_each(
            //         voxels.begin(), voxels.end(),
            //         [&, true_level_avg, xyz_dim](wlt::VoxelNode<xyz_dim>* node) {
            //             true_level_var += std::pow(node->level - true_level_avg, 2);
            //         });
            //     true_level_var = sqrt(true_level_var / voxels.size());

            // Compute distribution of tree depth
            // std::vector<int> depth_dist(level_max + 1, 0);
            // std::for_each(
            //     voxels.begin(), voxels.end(),
            //     [&depth_dist](wlt::VoxelNode<xyz_dim>* node) { ++depth_dist[node->level]; });

            // std::cout << "------Tree Depth Distribution------" << std::endl;
            // for (int depth : depth_dist) std::cout << depth << ",";
            // std::cout << std::endl;
            // std::cout << "------Tree Depth Distribution------" << std::endl;

            // if constexpr (to_export_compl) {
            //     out_file_compl << threshold << "," << get_bitmask_compl << "," << expr_compl <<
            //     "\n";
            // }
            // std::cout << threshold << " " << get_bitmask_compl << " " << expr_compl << std::endl;
            // if (!to_export) continue;

            // std::cout << "Max original RPN length: "
            //           << scene_fp_expr.count(scene_fp_expr.full_bitmask()) << std::endl;
            if (to_export_voxel_domains) {
                try {
                    voxel_tree.export_domains(
                        "../../../results/" + server_name + "/voxel_tree_test/" +
                        std::string(RetT::name) + "/level_max_" + std::to_string(level_max) +
                        "/domains/" + std::string(scene.name) + "_" + compression_mode_name +
                        "_pruning_" + pruning_name + "_threshold_" + std::to_string(threshold) +
                        ".csv");
                } catch (const std::exception& e) {
                    std::cerr << "Error exporting voxel tree: " << e.what() << std::endl;
                }
            }

            // continue;

            // --- Performance Evaluation Setup ---
            const Eigen::Vector<size_t, xyz_dim> N_xyz =
                // 10 * Eigen::Vector<size_t, xyz_dim>::Ones(); // Test
            100 * Eigen::Vector<size_t, xyz_dim>::Ones();
            size_t total_points =
                std::accumulate(N_xyz.begin(), N_xyz.end(), 1U, std::multiplies<size_t>());
            const Eigen::Vector<double, xyz_dim> delta_xyz =
                Eigen::Vector<double, xyz_dim>::NullaryExpr(xyz_dim, [&](Eigen::Index i) {
                    return (scene.domain[i].upper() - scene.domain[i].lower()) /
                           (N_xyz[i] > 1 ? (N_xyz[i] - 1) : 1.0);
                });
            // std::vector<std::vector<double>> res_matrix(N_y, std::vector<double>(N_x));
            const Eigen::Vector<double, xyz_dim> lower_bounds =
                Eigen::Vector<double, xyz_dim>::NullaryExpr(
                    xyz_dim, [&](Eigen::Index i) { return scene.domain[i].lower(); });
            using BuildT = double; // Type for evaluation points

            // --- Warm-up Phase ---
            // std::cout << "Running warm-up..." << std::endl;
            const size_t warmup_points = std::min(static_cast<size_t>(10000), total_points);

            for (size_t k = 0; k < warmup_points; ++k) {
                Eigen::Vector<size_t, xyz_dim> rand_xyz =
                    Eigen::Vector<size_t, xyz_dim>::NullaryExpr(
                        xyz_dim, [&](Eigen::Index i) { return randomSizeT(N_xyz[i]); });
                Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
                xyz.template head<xyz_dim>() =
                    lower_bounds + rand_xyz.template cast<double>().cwiseProduct(delta_xyz);
                if constexpr (bitmask_evals_enabled) {
                    const std::vector<uint32_t>& bitmask_from_tree =
                        voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());
                    [[maybe_unused]] volatile double res_I = scene_fp_expr(xyz, bitmask_from_tree);
                } else {
                    const std::vector<uint32_t>& indices_from_tree =
                        voxel_tree.get_indices(xyz.template head<xyz_dim>());
                    [[maybe_unused]] volatile double res_I_opt =
                        scene_fp_expr.eval_optimal(xyz, indices_from_tree);
                }
            }
            // std::cout << "Warm-up complete." << std::endl;

            // --- Timed Evaluation with Averaging and Separate Timers ---
            const int num_runs = 5; // Number of times to run the evaluation for averaging
            // long long total_elapsed_us = 0;
            // long long total_traversal_ns = 0; // Accumulator for get_bit_mask time (nanoseconds)
            // long long total_eval_expr_ns = 0; // Accumulator for scene_fp_expr time (nanoseconds)
            // std::cout << "Starting timed evaluation (" << num_runs << " runs)..." << std::endl;

            // Original variant for calculating total time (without separate timers for traversal and expression evaluation)
            
            // auto start = std::chrono::high_resolution_clock::now();
            // for (int run = 0; run < num_runs; ++run) {
            //     long long run_traversal_ns = 0;
            //     long long run_eval_expr_ns = 0;
            //     // auto start_eval_run = std::chrono::steady_clock::now();

            //     for (size_t k = 0; k < total_points;
            //          ++k) { // Iterate total_points times with random indices
            //         // Pseudo random xyz

            //         // Eigen::Vector<size_t, xyz_dim> rand_xyz =
            //         //     Eigen::Vector<size_t, xyz_dim>::NullaryExpr(
            //         //         xyz_dim, [&](Eigen::Index i) { return randomSizeT(N_xyz[i]); });
            //         // Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
            //         // xyz.template head<xyz_dim>() =
            //         //     lower_bounds + rand_xyz.template cast<double>().cwiseProduct(delta_xyz);

            //         // Truly random xyz
            //         const Eigen::Vector<double, f_dim> xyz =
            //             Eigen::Vector<double, f_dim>::NullaryExpr(f_dim, [&](Eigen::Index i) {
            //                 return std::uniform_real_distribution<double>(
            //                     scene.domain[i].lower(), scene.domain[i].upper())(rng);
            //             });

            //         if constexpr (bitmask_evals_enabled) {
            //             const std::vector<uint32_t>& bitmask_from_tree =
            //                 voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());

            //             volatile BuildT res_I = scene_fp_expr(xyz, bitmask_from_tree);
            //         } else {
            //             const std::vector<uint32_t>& indices_from_tree =
            //                 voxel_tree.get_indices(xyz.template head<xyz_dim>());

            //             volatile BuildT res_I = scene_fp_expr.eval_optimal(xyz, indices_from_tree);
            //             // volatile double res_I = scene_fp_expr.eval_optimal(
            //             //     xyz,
            //             //     std::vector<uint32_t>{
            //             //         std::ceil(std::uniform_real_distribution<double>(0, 2500)(rng)) *
            //             //         2 + 1});
            //         }
            //     }
            // }
            // auto end = std::chrono::high_resolution_clock::now();

            // Another variant (GPT) for calculating total time

            using clock = std::chrono::steady_clock;

            // Precompute random points outside the timed region
            std::vector<Eigen::Vector<double, f_dim>> eval_points;
            eval_points.reserve(total_points);

            for (size_t k = 0; k < total_points; ++k) {
                Eigen::Vector<double, f_dim> xyz;

                for (int d = 0; d < f_dim; ++d) {
                    std::uniform_real_distribution<double> dist(
                        scene.domain[d].lower(),
                        scene.domain[d].upper()
                    );

                    xyz[d] = dist(rng);
                }

                eval_points.push_back(xyz);
            }

            std::vector<Eigen::Vector<double, f_dim>> active_eval_points;
            if constexpr (filter_by_nonzero_rpn && !bitmask_evals_enabled) {
                for (const auto& xyz : eval_points) {
                    if (!voxel_tree.get_indices(xyz.template head<xyz_dim>()).empty()) {
                        active_eval_points.push_back(xyz);
                    }
                }
            } else {
                active_eval_points = eval_points;
            }
            const size_t active_total = active_eval_points.size();
            // std::cout << "Active eval points: " << active_total
            //           << " / " << total_points << " (non-zero-RPN filter: "
            //           << (filter_by_nonzero_rpn ? "ON" : "OFF") << ")\n";

            std::uint64_t checksum = 0;
            double value_sink = 0.0;

            // Optional warm-up
            for (size_t k = 0; k < active_total; ++k) {
                const auto& xyz = active_eval_points[k];

                if constexpr (bitmask_evals_enabled) {
                    const std::vector<uint32_t>& bitmask_from_tree =
                        voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());

                    double res_I = scene_fp_expr(xyz, bitmask_from_tree);

                    checksum += bitmask_from_tree.size();
                    value_sink += res_I;
                } else {
                    const std::vector<uint32_t>& indices_from_tree =
                        voxel_tree.get_indices(xyz.template head<xyz_dim>());

                    double res_I =
                        scene_fp_expr.eval_optimal(xyz, indices_from_tree);

                    checksum += indices_from_tree.size();
                    value_sink += res_I;
                }
            }

            // Timed region
            auto start = clock::now();

            for (int run = 0; run < num_runs; ++run) {
                for (size_t k = 0; k < active_total; ++k) {
                    const auto& xyz = active_eval_points[k];

                    if constexpr (bitmask_evals_enabled) {
                        const std::vector<uint32_t>& bitmask_from_tree =
                            voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());

                        double res_I = scene_fp_expr(xyz, bitmask_from_tree);

                        checksum += bitmask_from_tree.size();
                        value_sink += res_I;
                    } else {
                        const std::vector<uint32_t>& indices_from_tree =
                            voxel_tree.get_indices(xyz.template head<xyz_dim>());

                        double res_I =
                            scene_fp_expr.eval_optimal(xyz, indices_from_tree);

                        checksum += indices_from_tree.size();
                        value_sink += res_I;
                    }
                }
            }

            auto end = clock::now();

            std::cerr << "value_sink = " << value_sink << "\n";
            std::cerr << "checksum = " << checksum << "\n";


            // Original variant for calculating traversal time (without separate timers for traversal and expression evaluation)

            // auto start_trav = std::chrono::high_resolution_clock::now();
            // for (int run = 0; run < num_runs; ++run) {
            //     long long run_traversal_ns = 0;
            //     long long run_eval_expr_ns = 0;
            //     // auto start_eval_run = std::chrono::steady_clock::now();

            //     for (size_t k = 0; k < total_points;
            //          ++k) { // Iterate total_points times with random indices
            //         // Pseudo random xyz

            //         // Eigen::Vector<size_t, xyz_dim> rand_xyz =
            //         //     Eigen::Vector<size_t, xyz_dim>::NullaryExpr(
            //         //         xyz_dim, [&](Eigen::Index i) { return randomSizeT(N_xyz[i]); });
            //         // Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
            //         // xyz.template head<xyz_dim>() =
            //         //     lower_bounds + rand_xyz.template cast<double>().cwiseProduct(delta_xyz);

            //         // Truly random xyz
            //         const Eigen::Vector<double, f_dim> xyz =
            //             Eigen::Vector<double, f_dim>::NullaryExpr(f_dim, [&](Eigen::Index i) {
            //                 return std::uniform_real_distribution<double>(
            //                     scene.domain[i].lower(), scene.domain[i].upper())(rng);
            //             });

            //         if constexpr (bitmask_evals_enabled) {
            //             const volatile std::vector<uint32_t>& bitmask_from_tree =
            //                 voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());
            //         } else {
            //             const volatile std::vector<uint32_t>& indices_from_tree =
            //                 voxel_tree.get_indices(xyz.template head<xyz_dim>());
            //         }
            //     }
            // }
            // auto end_trav = std::chrono::high_resolution_clock::now();

            // int timed_runs = std::max(1, num_runs); // Number of runs used for averaging
            // // Calculate average time per *point* in nanoseconds, then convert
            // double avg_traversal_ns_per_point =
            //     static_cast<double>(
            //         std::chrono::duration_cast<std::chrono::nanoseconds>(end_trav - start_trav)
            //             .count()) /
            //     (total_points * static_cast<size_t>(timed_runs));

            // Optional warm-up (traversal only)
            for (size_t k = 0; k < active_total; ++k) {
                const auto& indices = voxel_tree.get_indices(active_eval_points[k].template head<xyz_dim>());
                checksum += indices.size();
            }

            auto start_trav = clock::now();

            for (int run = 0; run < num_runs; ++run) {
                for (size_t k = 0; k < active_total; ++k) {
                    if constexpr (bitmask_evals_enabled) {
                        const auto& bitmask = voxel_tree.get_bit_mask(active_eval_points[k].template head<xyz_dim>());
                        checksum += bitmask.size();
                    } else {
                        const auto& indices = voxel_tree.get_indices(active_eval_points[k].template head<xyz_dim>());
                        checksum += indices.size();
                    }
                }
            }

            auto end_trav = clock::now();

            std::cerr << "checksum = " << checksum << "\n";

            double avg_traversal_ns_per_point =
                static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(end_trav - start_trav).count()) /
                static_cast<double>(num_runs * active_total);

            double avg_ns_per_point =
                static_cast<double>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count()) /
                (active_total * static_cast<size_t>(num_runs));
            double avg_expr_ns_per_point = avg_ns_per_point - avg_traversal_ns_per_point;

            // if constexpr (to_export) {
            //     out_file << threshold << "," << true_level_max << "," << true_level_avg << ","
            //              << true_level_var << "," << rpn_length_max << "," << rpn_length_avg <<
            //              ","
            //              << voxel_nodes.size() << "," << voxels.size() << "," << pruning_time_us
            //              << ","
            //              << avg_traversal_ns_per_point << "," << avg_expr_ns_per_point << ","
            //              << avg_ns_per_point;
            //     if constexpr (bitmask_evals_enabled) {
            //         out_file << "," << avg_expr_ns_per_point << "," << avg_ns_per_point;
            //     }
            //     out_file << "\n";
            // }

            std::array<std::string, kTableColumns.size()> row{};
            row[0] = std::to_string(threshold);
            row[1] = std::to_string(true_level_max);
            row[2] = format_double(true_level_weighted_avg);
            row[3] = std::to_string(rpn_length_max);
            row[4] = format_double(rpn_length_weighted_avg);
            row[5] = std::to_string(true_octree_size);
            row[6] = std::to_string(voxel_nodes.size());
            row[7] = std::to_string(voxels.size());
            row[8] = std::to_string(pruning_time_us);
            row[9] = format_double(prune_methods_us);
            row[10] = format_double(pruning_time_per_node_ns);
            row[11] = format_double(avg_traversal_ns_per_point);
            row[12] = format_double(avg_expr_ns_per_point);
            row[13] = format_double(avg_ns_per_point);
            table_rows.push_back(row);
            print_table_row(colors, row);
            // std::cout << "-------------------------------------------" << std::endl;
            // std::cout << "Average Total evaluation time (excluding first run): "
            //           << average_total_time_ms << " ms over " << timed_runs << " runs." <<
            //           std::endl;
            // std::cout << "Average time per point for get_bit_mask(): "
            //           << avg_bitmask_ns_per_point / 1000.0 << " us (" <<
            //           avg_bitmask_ns_per_point
            //           << " ns)" << std::endl;
            // std::cout << "Average time per point for scene_fp_expr(): "
            //           << avg_expr_ns_per_point / 1000.0 << " us (" << avg_expr_ns_per_point
            //           << " ns)"
            //           << std::endl;
            // std::cout << "-------------------------------------------" << std::endl;

            // --- Optional: Export results from a single sequential run ---

            if (to_export_binary_data) {
                try {
                    std::cout << "Running sequential evaluation for export..." << std::endl;
                    std::string export_data_str =
                        "../../../results/" + server_name + "/voxel_tree_test/" +
                        std::string(RetT::name) + "/level_max_" + std::to_string(level_max) +
                        "/binary/" + std::string(scene.name) + "_" + compression_mode_name +
                        "_pruning_" + pruning_name + ".dat";
                    exportData(
                        N_xyz * 25, lower_bounds, delta_xyz / 25, scene_fp_expr, voxel_tree,
                        export_data_str);
                    std::cout << "Sequential evaluation complete." << std::endl;
                } catch (const std::exception& e) {
                    std::cerr << "Error exporting binary voxel tree: " << e.what() << std::endl;
                }
                to_export_binary_data = false;
            }

            // std::cout << "--- VoxelTree Test End ---" << std::endl;
        }
        print_table_footer(colors);
        if constexpr (to_export) {
            if constexpr (to_update_csv) {
                merge_csv_by_key(out_file_path, table_rows);
            } else {
                std::ofstream out_file = open_ofstream(out_file_path);
                out_file << test_utils::table_rows_to_csv(table_rows);
            }
        }
    }
}

} // namespace
} // namespace geometry_kernel

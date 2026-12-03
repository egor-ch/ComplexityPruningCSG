#include "geometry_kernel/spatial/voxel_tree.hpp"

#include <time.h> // for clock_gettime

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <numeric>
#include <optional>
#include <ostream>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "arithmetic/aa/aa.h"
#include "arithmetic/ia/simple_if.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "data_output.hpp"
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/debruijn.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/frep/term.hpp"
#include "renderer/shading.hpp"
#include "renderer/camera.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

using test_utils::ConsolePalette;
using test_utils::format_double;
using test_utils::make_console_palette;
using test_utils::open_ofstream;
using test_utils::print_table_footer;
using test_utils::print_table_header;
using test_utils::print_table_row;
using test_utils::print_table_separator;
using test_utils::TableColumn;

// Columns reproduced from Table 2 of the paper (per-threshold metrics at fixed
// maximum depth), including the rendering column T_r (average first-hit
// ray-casting time per pixel), measured on the same octree.
inline constexpr std::array<TableColumn, 7> kResultsTableColumns{
    TableColumn{"L_t", 8, true},          // threshold
    TableColumn{"L_tilde", 9, true},      // maximum residual complexity
    TableColumn{"M (MB)", 12, true},      // index storage
    TableColumn{"#leaves", 12, true},     // number of leaves
    TableColumn{"T_c (ms)", 12, true},    // construction time
    TableColumn{"T_avg (ns)", 12, true},  // average query time
    TableColumn{"T_r (us)", 12, true}};   // average render time per pixel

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

// Force the optimizer to treat a value as observed, so the timed loops that only
// accumulate into a sink are not eliminated under -O3. Produces no output.
template<class T>
inline void do_not_optimize(const T& value) {
#if defined(_MSC_VER)
    volatile const T sink = value;
    (void)sink;
#else
    asm volatile("" : : "r,m"(value) : "memory");
#endif
}

// Shading used for both the T_r render and the saved reference image, selected
// at runtime via CSGP_RENDER_SHADING. Evaluation (default) measures normal
// computation only, matching the paper's reported T_r; Presentation adds
// materials and ambient occlusion, and T_r honestly reflects that extra cost.
enum class RenderShadingMode { Evaluation, Presentation };

inline RenderShadingMode parse_render_shading() {
    const char* env = std::getenv("CSGP_RENDER_SHADING");
    std::string value = env ? env : "evaluation";
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    if (value == "presentation") return RenderShadingMode::Presentation;
    return RenderShadingMode::Evaluation;
}

inline const char* render_shading_tag(RenderShadingMode m) {
    return m == RenderShadingMode::Presentation ? "presentation" : "evaluation";
}

// Absolute path for a scene's reference render, under data/renders/.
inline std::string render_image_path(std::string_view scene_name, const char* shading_tag) {
    return (std::filesystem::path(PROJECT_SOURCE_DIR) / "data" / "renders" /
            (std::string(scene_name) + "_" + shading_tag + ".ppm"))
        .string();
}

// enum class PruningCriterion { Boolean, Keeter, Lipschitz };

constexpr bool pruning_uses_keeter(PruningCriterion m) { return m == PruningCriterion::Keeter; }
constexpr bool pruning_is_lipschitz(PruningCriterion m) { return m == PruningCriterion::Lipschitz; }

constexpr const char* pruning_criterion_name(PruningCriterion m) {
    switch (m) {
        case PruningCriterion::Boolean: return "Boolean";
        case PruningCriterion::Keeter: return "Tape"; // shown to users as "tape"
        case PruningCriterion::Lipschitz: return "Lipschitz";
    }
    return "unknown";
}

// Parses a pruning criterion name given on the command line (case-insensitive).
inline std::optional<PruningCriterion> parse_pruning_criterion(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (value == "boolean") return PruningCriterion::Boolean;
    if (value == "tape") return PruningCriterion::Keeter;
    if (value == "lipschitz") return PruningCriterion::Lipschitz;
    return std::nullopt;
}

// Base name for a scene's output files (Table 2 CSV and render). The default
// Boolean criterion keeps the plain scene name, so the Table 2 outputs are
// unchanged; other criteria get a suffix so they do not overwrite them.
inline std::string output_stem(std::string_view scene_name, PruningCriterion criterion) {
    std::string stem(scene_name);
    if (criterion != PruningCriterion::Boolean) {
        std::string suffix = pruning_criterion_name(criterion);
        std::transform(suffix.begin(), suffix.end(), suffix.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        stem += "_" + suffix;
    }
    return stem;
}

template<class RetT, template<class> class SceneT, auto Mode, PruningCriterion Pruning>
struct VoxelTreeParams {
    using RetType = RetT;
    static constexpr auto compression_mode = Mode;
    using SceneType = SceneT<RetT>;
    using SceneTypeFP = SceneT<double>;
    static constexpr PruningCriterion pruning_criterion = Pruning;
};

template<class RetT, template<class> class SceneT, PruningCriterion Pruning>
using VoxelTreeForScene =
    VoxelTree<SceneT<RetT>::dim, SceneT<RetT>::f_dim, Pruning>;

template<class RetT, template<class> class SceneT, PruningCriterion Pruning>
using VoxelTreeParamsIndices = VoxelTreeParams<
    RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Indices, Pruning>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesOurs = VoxelTreeParamsIndices<RetT, SceneT, PruningCriterion::Boolean>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesKeeter = VoxelTreeParamsIndices<RetT, SceneT, PruningCriterion::Keeter>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesLipschitz =
//     VoxelTreeParamsIndices<RetT, SceneT, PruningCriterion::Lipschitz>;

template<class RetT, template<class> class SceneT, PruningCriterion Pruning>
using VoxelTreeParamsBitmask = VoxelTreeParams<
    RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Bitmask, Pruning>;

// Runs the full Table 2 threshold sweep for a single scene configuration
// (Params selects the scene, arithmetic type, pruning criterion, and
// compression mode). Prints the results table and writes the per-scene CSV.
template<class Params>
void run_scene() {
    using RetT = typename Params::RetType;

    typename Params::SceneType scene;
    typename Params::SceneTypeFP scene_fp;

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

    constexpr PruningCriterion pruning_criterion = Params::pruning_criterion;
    // constexpr bool use_keeter = pruning_uses_keeter(pruning_criterion);
    // constexpr bool is_Lipschitz = pruning_is_lipschitz(pruning_criterion);
    const char* pruning_name = pruning_criterion_name(pruning_criterion);
    const std::string output_name = output_stem(scene.name, pruning_criterion);

    constexpr bool filter_by_nonzero_rpn = false; // true = time only non-zero-RPN-length leaves
    constexpr auto compression_mode = Params::compression_mode;
    constexpr bool bitmask_evals_enabled =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_criterion>::CompressionMode::Bitmask;
    const char* compression_mode_name =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_criterion>::CompressionMode::Indices
            ? "Indices"
            : "Bitmask";
    const auto colors = make_console_palette();

    // Rendering config for the T_r column, fixed as in Table 2 of the paper
    // (shadows off; per-pixel time is resolution-independent, so the L_t = inf
    // baseline renders a small image to stay bounded). The shading is chosen at
    // runtime and drives both the reported T_r and the saved reference image.
    constexpr auto root_finding_alg = RootFindingAlg::Bisection;
    constexpr auto hit_method = HitMethod::RootFinding;
    constexpr bool add_shadows = false;
    constexpr size_t render_res_normal = 500;
    constexpr size_t render_res_baseline = 32;
    // Threshold whose (normal-resolution) render is saved as the reference image;
    // the surface is threshold-independent, so any non-baseline row would do.
    constexpr int kRenderImageThreshold = 4;
    const RenderShadingMode render_shading = parse_render_shading();

    // Fixed maximum octree depth K_max = 10, as in Table 2 of the paper.
    const std::vector<uint32_t> levels_max = {10};

    for (uint32_t level_max : levels_max) {
        std::cout << colors.title << "--------Results Test--------" << colors.reset << "\n\n";
        std::cout << colors.label << std::left << std::setw(20) << "Scene: " << colors.value
                  << std::string(scene.name) << " (" << scene_fp_expr.rpn().size() << " tokens, "
                  << primitive_count << " primitives)\n"
                  << colors.label << std::left << std::setw(20) << "RetT: " << colors.value
                  << std::string(RetT::name) << "\n"
                  << colors.label << std::left << std::setw(20) << "Max depth: " << colors.value
                  << level_max << "\n"
                  << colors.label << std::left << std::setw(20)
                  << "CompressionMode: " << colors.value << compression_mode_name << "\n"
                  << colors.label << std::left << std::setw(20)
                  << "PruningCriterion: " << colors.value << pruning_name << colors.reset << "\n\n";
        print_table_header(colors, kResultsTableColumns);

        // Threshold sweep L_t as reported in Table 2 of the paper, ending with
        // the unpruned L_t = inf baseline: a threshold this large stops
        // subdivision at the root, so a single leaf holds the full expression
        // and the query cost reflects unpruned evaluation.
        constexpr int kUnprunedBaselineThreshold = 100000;
        std::vector<int> thresholds = {64, 32, 16, 8, 4, 2, 0, kUnprunedBaselineThreshold};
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

        std::vector<std::array<std::string, kResultsTableColumns.size()>> table_rows;
        table_rows.reserve(thresholds.size());

        for (int threshold : thresholds) {
            // std::cout << scene_fp_expr.count(scene_fp_expr.full_bitmask()) << std::endl;

            // std::cout << "\n--- Results Test (" << scene.name << ", XYZ dim = " << xyz_dim
            //           << ", RetT = " << std::string(RetT::name) << ") ---" << std::endl;
            (void)FRepExpression<RetT, f_dim>::consume_pruning_statistics();
            (void)FRepExpression<double, f_dim>::consume_pruning_statistics();
            auto start_pruning = std::chrono::steady_clock::now();
            VoxelTree<xyz_dim, f_dim, pruning_criterion> voxel_tree(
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

            // --- Performance Evaluation Setup ---
            // The unpruned baseline evaluates the full expression at every
            // point, so sharply cut the sample count to keep it fast; the
            // per-point average stays representative.
            const bool is_unpruned_baseline = threshold >= kUnprunedBaselineThreshold;
            const size_t points_per_axis = is_unpruned_baseline ? 10 : 100;
            const Eigen::Vector<size_t, xyz_dim> N_xyz =
                points_per_axis * Eigen::Vector<size_t, xyz_dim>::Ones();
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

            do_not_optimize(value_sink);
            do_not_optimize(checksum);

            const double avg_ns_per_point =
                static_cast<double>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count()) /
                (active_total * static_cast<size_t>(num_runs));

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

            // Rendering metric T_r: first-hit ray-cast the same octree from the
            // scene's fixed viewpoint and read the average hit time per pixel,
            // using the runtime-selected shading (so T_r honestly reflects it).
            // Per-pixel time is resolution-independent, so the unpruned baseline
            // uses a smaller image to stay bounded.
            const size_t render_res =
                is_unpruned_baseline ? render_res_baseline : render_res_normal;
            renderer::Camera camera(renderer::Image{render_res, render_res}, scene.viewport);
            scene.set_camera(camera);

            // Save the reference render once per scene (the Boolean criterion
            // preserves the surface, so the image is identical across thresholds)
            // at a fixed normal-resolution row, in the selected shading.
            const bool save_image_now = (threshold == kRenderImageThreshold);
            std::ofstream render_csv_sink; // unused: CSV export handled below
            std::ofstream image_out;
            if (save_image_now)
                image_out =
                    open_ofstream(render_image_path(output_name, render_shading_tag(render_shading)));

            renderer::Camera::RenderProfiling render_profiling{};
            if (render_shading == RenderShadingMode::Presentation) {
                camera.render<
                    RetT, xyz_dim, f_dim, pruning_criterion, renderer::ShadingMethod::Presentation,
                    root_finding_alg, hit_method>(
                    render_csv_sink, image_out, /*to_export=*/false,
                    /*to_export_image=*/save_image_now, voxel_tree, scene_expr, scene_fp_expr,
                    add_shadows, &render_profiling);
            } else {
                camera.render<
                    RetT, xyz_dim, f_dim, pruning_criterion, renderer::ShadingMethod::Evaluation,
                    root_finding_alg, hit_method>(
                    render_csv_sink, image_out, /*to_export=*/false,
                    /*to_export_image=*/save_image_now, voxel_tree, scene_expr, scene_fp_expr,
                    add_shadows, &render_profiling);
            }

            // Columns mirror Table 2 of the paper: threshold L_t, maximum
            // residual complexity L_tilde, index storage M (MB), leaf count,
            // construction time T_c (ms), average query time T_avg (ns), and
            // average render time per pixel T_r (us).
            std::array<std::string, kResultsTableColumns.size()> row{};
            row[0] = std::to_string(threshold);
            row[1] = std::to_string(rpn_length_max);
            row[2] = format_double(true_octree_size);
            row[3] = std::to_string(voxels.size());
            row[4] = format_double(static_cast<double>(pruning_time_us) / 1000.0);
            row[5] = format_double(avg_ns_per_point);
            row[6] = format_double(render_profiling.avg_hit_us_per_pixel);
            table_rows.push_back(row);
            print_table_row(colors, kResultsTableColumns, row);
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
        }
        print_table_footer(colors, kResultsTableColumns);

        // Write the per-scene Table 2 CSV into the repository's data/ folder.
        const std::string out_file_path =
            (std::filesystem::path(PROJECT_SOURCE_DIR) / "data" / "table2" /
             (output_name + ".csv"))
                .string();
        std::ofstream out_file = open_ofstream(out_file_path);
        out_file << test_utils::table_rows_to_csv(kResultsTableColumns, table_rows);
    }
}

// Lower-cases a scene name and strips an optional "scene_" prefix, so that
// "Gears", "gears" and "Scene_Gears" all refer to the same scene.
inline std::string normalize_scene_name(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    constexpr std::string_view prefix = "scene_";
    if (s.starts_with(prefix)) {
        s.erase(0, prefix.size());
    }
    return s;
}

// Case-insensitive exact match of `name` against any of the selectors (the
// "Scene_" prefix is optional on both sides).
inline bool name_matches(const std::string& name, const std::vector<std::string>& selectors) {
    const std::string name_norm = normalize_scene_name(name);
    for (const std::string& sel : selectors) {
        if (name_norm == normalize_scene_name(sel)) {
            return true;
        }
    }
    return false;
}

// Interval arithmetic (SimpleIF) used for every benchmarked scene.
using BenchmarkRetT = arithmetic::SimpleIF;

// Runs one scene with the pruning criterion chosen at runtime. The criterion
// is a compile-time parameter of VoxelTree and the renderer, so each scene is
// instantiated once per criterion and dispatched here.
template<template<class> class SceneT>
void run_scene_with_criterion(PruningCriterion criterion) {
    switch (criterion) {
        case PruningCriterion::Boolean:
            run_scene<VoxelTreeParamsIndices<BenchmarkRetT, SceneT, PruningCriterion::Boolean>>();
            break;
        case PruningCriterion::Keeter:
            run_scene<VoxelTreeParamsIndices<BenchmarkRetT, SceneT, PruningCriterion::Keeter>>();
            break;
        case PruningCriterion::Lipschitz:
            run_scene<VoxelTreeParamsIndices<BenchmarkRetT, SceneT, PruningCriterion::Lipschitz>>();
            break;
    }
}

// The scenes benchmarked for Table 2, evaluated with interval arithmetic
// (SimpleIF) and, by default, the Boolean pruning criterion. Each is
// addressable on the command line by its exact scene name (case-insensitive,
// "Scene_" optional).
template<template<class> class... Scenes>
struct BenchmarkSuite {
    static void list(std::ostream& os) {
        ((os << "  " << std::string(Scenes<BenchmarkRetT>::name) << '\n'), ...);
    }

    static std::vector<std::string> names() {
        return {std::string(Scenes<BenchmarkRetT>::name)...};
    }

    // Runs every scene whose name matches one of the selectors (or all scenes
    // when no selector is given) with the given pruning criterion.
    static void run(const std::vector<std::string>& selectors, PruningCriterion criterion) {
        (run_one<Scenes>(selectors, criterion), ...);
    }

private:
    template<template<class> class SceneT>
    static void run_one(const std::vector<std::string>& selectors, PruningCriterion criterion) {
        if (selectors.empty() ||
            name_matches(std::string(SceneT<BenchmarkRetT>::name), selectors)) {
            run_scene_with_criterion<SceneT>(criterion);
        }
    }
};

using BenchmarkScenes = BenchmarkSuite<
    SceneGears, SceneMolecule, SceneTrees, SceneManySpheres, SceneManyGears, SceneMonument>;

} // namespace

int run_results_benchmark(int argc, char** argv) {
    std::vector<std::string> selectors;
    PruningCriterion criterion = PruningCriterion::Boolean;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            std::cout << "Usage: results_benchmark [-c CRITERION] [SCENE]...\n\n"
                         "Reproduces Table 2 of the paper. With no arguments, runs all\n"
                         "scenes in sequence. Each SCENE must be the exact name of one of\n"
                         "the scenes below (case-insensitive; the \"Scene_\" prefix is\n"
                         "optional).\n\n"
                         "Scenes:\n";
            BenchmarkScenes::list(std::cout);
            std::cout << "\nOptions:\n"
                         "  -c, --criterion CRITERION\n"
                         "                pruning criterion: boolean (default, as in\n"
                         "                Table 2), tape, or lipschitz. Non-Boolean runs\n"
                         "                write their outputs with a _<criterion> suffix.\n"
                         "  -l, --list    list the scene names and exit\n"
                         "  -h, --help    show this help and exit\n\n"
                         "The render shading is selected via the CSGP_RENDER_SHADING\n"
                         "environment variable (evaluation | presentation).\n";
            return 0;
        }
        if (arg == "-l" || arg == "--list") {
            BenchmarkScenes::list(std::cout);
            return 0;
        }
        if (arg == "-c" || arg == "--criterion" || arg.starts_with("--criterion=")) {
            std::string value;
            if (arg.starts_with("--criterion=")) {
                value = arg.substr(std::string_view("--criterion=").size());
            } else if (i + 1 < argc) {
                value = argv[++i];
            } else {
                std::cerr << "Missing value for " << arg
                          << " (expected boolean, tape, or lipschitz).\n";
                return 1;
            }
            const std::optional<PruningCriterion> parsed = parse_pruning_criterion(value);
            if (!parsed) {
                std::cerr << "Unknown pruning criterion \"" << value
                          << "\" (expected boolean, tape, or lipschitz).\n";
                return 1;
            }
            criterion = *parsed;
            continue;
        }
        selectors.push_back(arg);
    }

    // Reject unknown scene names up front so a typo does not silently run
    // nothing (or only the scenes that happened to be spelled right).
    const std::vector<std::string> scene_names = BenchmarkScenes::names();
    for (const std::string& sel : selectors) {
        if (!name_matches(sel, scene_names)) {
            std::cerr << "Unknown scene \"" << sel << "\". Available scenes:\n";
            BenchmarkScenes::list(std::cerr);
            return 1;
        }
    }

    BenchmarkScenes::run(selectors, criterion);
    return 0;
}

} // namespace geometry_kernel

int main(int argc, char** argv) {
    return geometry_kernel::run_results_benchmark(argc, argv);
}

#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <iomanip>
#include <numbers>
#include <numeric>
#include <string>
#include <string_view>
#include <vector>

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
#include "geometry_kernel/spatial/voxel_tree.hpp"
#include "renderer/camera.hpp"
#include "renderer/shading.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

using test_utils::ConsolePalette;
using test_utils::format_double;
using test_utils::make_console_palette;
using test_utils::merge_csv_by_key;
using test_utils::open_ofstream;
using test_utils::print_table_footer;
using test_utils::print_table_header;
using test_utils::print_table_row;
using test_utils::table_rows_to_csv;
using test_utils::TableColumn;

inline constexpr std::array<TableColumn, 17> kRenderTableColumns{
    TableColumn{"threshold", 10, true}, TableColumn{"true_level_max", 15, true},
    // TableColumn{"true_level_avg", 15, true},
    TableColumn{"true_level_w_avg", 17, true}, TableColumn{"rpn_length_max", 15, true},
    // TableColumn{"rpn_length_avg", 15, true},
    TableColumn{"rpn_length_w_avg", 17, true}, 
    TableColumn{"true_octree_size_mb", 20, true},
    TableColumn{"nodes_num", 10, true},
    TableColumn{"leaves_num", 11, true}, TableColumn{"voxel_tree_constr (us)", 23, true},
    TableColumn{"pruning (us)", 13, true}, TableColumn{"pruning_per_node (ns)", 22, true},
    TableColumn{"avg_us_render_per_pixel", 24, true}, TableColumn{"avg_us_trav", 12, true},
    TableColumn{"avg_us_bisect", 14, true}, TableColumn{"avg_trav_voxels", 16, true},
    // TableColumn{"avg_bisect_calls", 17, true},
    TableColumn{"avg_iters", 10, true},
    TableColumn{"ray_complexity_avg", 19, true}
};

template<class RootFindingAlg>
constexpr std::string_view root_finding_alg_to_string(RootFindingAlg alg) {
    switch (alg) {
        case RootFindingAlg::Bisection:
            return "Bisection";
        case RootFindingAlg::RegulaFalsiNew:
            return "RegulaFalsiNew";
        case RootFindingAlg::ITP:
            return "ITP";
    }
    return "unknown";
}

constexpr std::string_view hit_method_to_string(HitMethod method) {
    switch (method) {
        case HitMethod::RootFinding:
            return "RootFinding";
        case HitMethod::SphereTracing:
            return "SphereTracing";
        case HitMethod::LipschitzTracing:
            return "LipschitzTracing";
    }
    return "unknown";
}

template<class T>
Eigen::Matrix3<T> generate_rotation_matrix(double theta) {
    return Eigen::Matrix3<T>{
        {std::cos(theta), -std::sin(theta), 0}, {std::sin(theta), std::cos(theta), 0}, {0, 0, 1}};
}

size_t randomSizeT(size_t N) {
    // Создаём источник энтропии (единожды)
    static std::random_device rd;
    // Инициируем генератор Mersenne Twister (единожды)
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

constexpr const char* shading_method_name(renderer::ShadingMethod m) {
    switch (m) {
        case renderer::ShadingMethod::Evaluation: return "Evaluation";
        case renderer::ShadingMethod::Presentation: return "Presentation";
    }
    return "unknown";
}

template<
    class RetT, template<class> class SceneT, auto Mode, PruningMethod Pruning,
    auto RootFindingAlg, HitMethod HitMethodValue>
struct VoxelTreeParams {
    using RetType = RetT;
    static constexpr auto compression_mode = Mode;
    using SceneType = SceneT<RetT>;
    using SceneTypeFP = SceneT<double>;
    static constexpr PruningMethod pruning_method = Pruning;
    static constexpr auto root_finding_alg = RootFindingAlg;
    static constexpr auto hit_method = HitMethodValue;
};

template<class RetT, template<class> class SceneT, PruningMethod Pruning>
using VoxelTreeForScene =
    VoxelTree<SceneT<RetT>::dim, SceneT<RetT>::f_dim, Pruning>;

template<
    class RetT, template<class> class SceneT, PruningMethod Pruning,
    auto root_finding_alg, HitMethod hit_method>
using VoxelTreeParamsIndices = VoxelTreeParams<
    RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Indices,
    Pruning, root_finding_alg, hit_method>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesOursBisection = VoxelTreeParamsIndices<
//     RetT, SceneT, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesKeeterBisection = VoxelTreeParamsIndices<
//     RetT, SceneT, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::LipschitzTracing>;

// template<class RetT, template<class> class SceneT>
// using VoxelTreeParamsIndicesLipschitz = VoxelTreeParamsIndices<
//     RetT, SceneT, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::LipschitzTracing>;

// template<
//     class RetT, template<class> class SceneT, PruningMethod Pruning,
//     auto root_finding_alg, HitMethod hit_method>
// using VoxelTreeParamsBitmask = VoxelTreeParams<
//     RetT, SceneT, VoxelTreeForScene<RetT, SceneT, Pruning>::CompressionMode::Bitmask,
//     Pruning, root_finding_alg, hit_method>;

using TestedVoxelTreeTypes = ::testing::Types<
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, false, RootFindingAlg::Bisection>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, false,
    // RootFindingAlg::RegulaFalsiNew>, VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears,
    // false, RootFindingAlg::ITP>, VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, true>,
    // VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneGears, false>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneArchitecture, false,
    // RootFindingAlg::Bisection>, VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneArchitecture,
    // false, RootFindingAlg::RegulaFalsiNew>, VoxelTreeParamsIndices<arithmetic::SimpleIF,
    // SceneArchitecture, false, RootFindingAlg::ITP>, VoxelTreeParamsBitmask<arithmetic::SimpleIF,
    // SceneArchitecture, false> VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneArchitecture,
    // true>, VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneArchitecture, false>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Keeter, RootFindingAlg::Bisection, HitMethod::RootFinding>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Lipschitz, RootFindingAlg::Bisection, HitMethod::RootFinding>
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneGears>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneGears>,
    // VoxelTreeParamsIndicesOursBisection<arithmetic::SimpleIF, SceneLipschitzMolecule>,
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneLipschitzMolecule>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneLipschitzMolecule>,
    // VoxelTreeParamsIndicesOursBisection<arithmetic::SimpleIF, SceneLipschitzTrees>,
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneLipschitzTrees>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneLipschitzTrees>,
    // VoxelTreeParamsIndicesOursBisection<arithmetic::SimpleIF, SceneManySpheres>,
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneManySpheres>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneManySpheres>,
    // VoxelTreeParamsIndicesOursBisection<arithmetic::SimpleIF, SceneManyGears>,
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneManyGears>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneManyGears>,
    // VoxelTreeParamsIndicesOursBisection<arithmetic::SimpleIF, SceneLipschitzMonument>
    // VoxelTreeParamsIndicesKeeterBisection<arithmetic::SimpleIF, SceneLipschitzMonument>,
    // VoxelTreeParamsIndicesLipschitz<arithmetic::SimpleIF, SceneLipschitzMonument>
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneManySpheres, true, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneManySpheres, false, true, RootFindingAlg::Bisection,
    //     HitMethod::LipschitzTracing>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneManyGears, false, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneManyGears, true, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneManyGears, false, true, RootFindingAlg::Bisection,
    //     HitMethod::LipschitzTracing>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMolecule, false, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMolecule, true, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMolecule, false, true, RootFindingAlg::Bisection,
    //     HitMethod::LipschitzTracing>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzTrees, false, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzTrees, true, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzTrees, false, true, RootFindingAlg::Bisection,
    //     HitMethod::LipschitzTracing>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMonument, false, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>,
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMonument, true, false, RootFindingAlg::Bisection,
    //     HitMethod::RootFinding>
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMonument, false, true, RootFindingAlg::Bisection,
    //     HitMethod::LipschitzTracing>
    // VoxelTreeParamsIndices<
    //     arithmetic::SimpleIF, SceneLipschitzMonument, false, true, RootFindingAlg::Bisection,
    //     HitMethod::SphereTracing>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, false,
    // RootFindingAlg::RegulaFalsiNew>, VoxelTreeParamsIndices<arithmetic::SimpleIF,
    // SceneManySpheres, false, RootFindingAlg::ITP>, VoxelTreeParamsIndices<arithmetic::SimpleIF,
    // SceneManySpheres, true>, VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneManySpheres,
    // false>, VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, false,
    // RootFindingAlg::Bisection>, VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears,
    // false, RootFindingAlg::RegulaFalsiNew>, VoxelTreeParamsIndices<arithmetic::SimpleIF,
    // SceneManyGears, false, RootFindingAlg::ITP> VoxelTreeParamsIndices<arithmetic::SimpleIF,
    // SceneManyGears, true> VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneManyGears, false>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, false>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, true>
    // VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneLipschitzMolecule>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees ,false>
    // VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneLipschitzTrees>,
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, false>
    // VoxelTreeParamsBitmask<arithmetic::SimpleIF, SceneLipschitzMonument>
    // VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneMemorial, false>
    >;

template<class Params>
class RenderVoxelTreeTestT : public ::testing::Test {
public:
    using RetType = typename Params::RetType;
    using SceneType = typename Params::SceneType;
    using SceneTypeFP = typename Params::SceneTypeFP;
    static constexpr auto compression_mode = Params::compression_mode;
    static constexpr PruningMethod pruning_method = Params::pruning_method;
    static constexpr auto root_finding_alg = Params::root_finding_alg;
    static constexpr auto hit_method = Params::hit_method;
};

TYPED_TEST_SUITE(RenderVoxelTreeTestT, TestedVoxelTreeTypes);

TYPED_TEST(RenderVoxelTreeTestT, ConstructionAndEvaluation) {
    using RetT = typename TestFixture::RetType;

    typename TestFixture::SceneType scene;
    typename TestFixture::SceneTypeFP scene_fp;

    constexpr int xyz_dim = scene.dim;
    constexpr int f_dim = scene.f_dim;

    FRepExpression<RetT, f_dim> scene_expr = scene.create();
    FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();
    const size_t primitive_count = count_primitives(scene_fp_expr);

    // std::clog << scene_expr << std::endl;

    scene_expr.generate_global_parents();
    scene_fp_expr.generate_global_parents();
    // return;

    constexpr PruningMethod pruning_method = TestFixture::pruning_method;
    // constexpr bool use_keeter = pruning_uses_keeter(pruning_method);
    // constexpr bool is_Lipschitz = pruning_is_lipschitz(pruning_method);
    const char* pruning_name = pruning_method_name(pruning_method);
    constexpr bool add_shadows = false;
    constexpr renderer::ShadingMethod shading_method = renderer::ShadingMethod::Presentation;
    const char* shading_name = shading_method_name(shading_method);
    constexpr bool to_export = false; // Change C to 2
    // If true (and to_export is true), merge new rows into the existing CSV by the threshold
    // column instead of rewriting the file. Missing keys are inserted so the threshold column
    // stays in descending order.
    constexpr bool to_update_csv = false;
    constexpr bool to_export_image = false;
    constexpr renderer::Image image{200, 200};
    constexpr auto compression_mode = TestFixture::compression_mode;
    const char* compression_mode_name =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_method>::CompressionMode::Indices
            ? "Indices"
            : "Bitmask";
    constexpr auto root_finding_alg = TestFixture::root_finding_alg;
    constexpr auto hit_method = TestFixture::hit_method;
    // VoxelTree<xyz_dim, f_dim, use_keeter>::RootFindingAlg::Bisection;
    constexpr std::string_view root_finding_alg_name = root_finding_alg_to_string(root_finding_alg);
    constexpr std::string_view hit_method_name = hit_method_to_string(hit_method);
    const auto colors = make_console_palette();

    std::vector<uint32_t> levels_max;
    // if (hit_method == HitMethod::RootFinding && !use_keeter) {
    for (uint32_t i = 9; i >= 3; --i) levels_max.push_back(i);
    // } else {
    // for (uint32_t i = 8; i >= 8; --i) levels_max.push_back(i);
    // }
    // for (uint32_t i = 0; i >= 0 && i <= 0; i--) levels_max.push_back(i);
    // for (uint32_t i = 10; i >= 5; i--) levels_max.push_back(i);
    // levels_max.push_back(0);

    std::string server_name = "dirac_june_12";

    for (uint32_t level_max : levels_max) {
        // The CSV is only written after the render loop, so just remember the path here and
        // defer opening the file (which would truncate it) until then. out_file is passed into
        // camera.render() below, but render does not write to it (it is [[maybe_unused]] there).
        std::ofstream out_file;
        std::string out_file_path;
        if constexpr (to_export) {
            out_file_path =
                "../../../results/" + server_name + "/render_test/" + std::string(RetT::name) +
                "/level_max_" + std::to_string(level_max) + "/" + std::string(scene.name) + "_" +
                std::string(compression_mode_name) + "_pruning_" + pruning_name +
                "_shadows_" + std::to_string(add_shadows) + "_root_" +
                std::string(root_finding_alg_name) + "_hitMethod_" + std::string(hit_method_name) +
                ".csv";
        }

        // FRepExpression<RetT, f_dim> scene_expr = scene.create();
        // FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();

        std::cout << colors.title << "--------Render VoxelTree Test--------" << colors.reset
                  << "\n\n";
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
                  << "RootFindingAlg: " << colors.value << root_finding_alg_name << "\n"
                  << colors.label << std::left << std::setw(20) << "HitMethod: " << colors.value
                  << hit_method_name << "\n"
                  << colors.label << std::left << std::setw(20)
                  << "PruningMethod: " << colors.value << pruning_name << "\n"
                  << colors.label << std::left << std::setw(20) << "Image: " << colors.value
                  << image.width << "x" << image.height << colors.reset << "\n\n";
        print_table_header(colors, kRenderTableColumns);

        // std::vector<int> thresholds;
        std::vector<int> thresholds = {0};
        // std::vector<int> thresholds = {32, 16, 8, 4, 2, 0};
        // std::vector<int> thresholds = {200};
        // if (hit_method == HitMethod::RootFinding && !use_keeter) {
        // for (int i = 200; i > 50; i -= 10) thresholds.push_back(i);
        // for (int i = 50; i >= 0; i -= 2) thresholds.push_back(i);
        // } else {
        // for (int i = 10; i >= 2; i -= 2) thresholds.push_back(i);
        // }
        // for (int i = 0; i >= 0; i -= 10) thresholds.push_back(i);
        // for (int i = 50; i >= 2; i -= 2) thresholds.push_back(i);
        // thresholds.push_back(0);
        // thresholds.push_back(512);
        // thresholds.push_back(256);
        // thresholds.push_back(128);
        // thresholds.push_back(64);

        std::vector<std::array<std::string, kRenderTableColumns.size()>> table_rows;
        table_rows.reserve(thresholds.size());

        for (int threshold : thresholds) {
            (void)FRepExpression<RetT, f_dim>::consume_pruning_statistics();
            (void)FRepExpression<double, f_dim>::consume_pruning_statistics();
            auto start_pruning = std::chrono::steady_clock::now();
            VoxelTree<xyz_dim, f_dim, pruning_method> voxel_tree(
                scene.domain, level_max, threshold, scene_expr, scene_fp_expr, compression_mode);
            auto end_pruning = std::chrono::steady_clock::now();
            const auto pruning_time_us =
                std::chrono::duration_cast<std::chrono::microseconds>(end_pruning - start_pruning)
                    .count();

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
            double true_octree_size = 0;
            std::for_each(voxels.begin(), voxels.end(), [&](wlt::VoxelNode<xyz_dim>* node) {
                true_level_max = std::max(true_level_max, static_cast<int>(node->level));
                rpn_length_max = std::max(rpn_length_max, static_cast<int>(node->rpn_length));
                rpn_length_avg += node->rpn_length;
                rpn_length_weighted_avg +=
                    node->rpn_length / static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                true_level_weighted_avg +=
                    node->level / static_cast<double>(uint64_t{1} << (xyz_dim * node->level));
                true_level_avg += node->level;
                true_octree_size += node->rpn_length * 4;
            });
            if (!voxels.empty()) {
                rpn_length_avg /= voxels.size();
                true_level_avg /= voxels.size();
            }
            true_octree_size /= 1024. * 1024.;
            // std::cout << "True octree size: " << true_octree_size / 1024. / 1024. << " MB." << std::endl;

            const Eigen::Vector<size_t, xyz_dim> N_xyz =
                50 * Eigen::Vector<size_t, xyz_dim>::Ones();
            size_t total_points =
                std::accumulate(N_xyz.begin(), N_xyz.end(), size_t{1}, std::multiplies<size_t>());
            const Eigen::Vector<double, xyz_dim> delta_xyz =
                Eigen::Vector<double, xyz_dim>::NullaryExpr(xyz_dim, [&](Eigen::Index i) {
                    return (scene.domain[i].upper() - scene.domain[i].lower()) /
                           (N_xyz[i] > 1 ? (N_xyz[i] - 1) : 1.0);
                });
            const Eigen::Vector<double, xyz_dim> lower_bounds =
                Eigen::Vector<double, xyz_dim>::NullaryExpr(
                    xyz_dim, [&](Eigen::Index i) { return scene.domain[i].lower(); });
            const size_t warmup_points = std::min(static_cast<size_t>(1000), total_points);
            for (size_t k = 0; k < warmup_points; ++k) {
                Eigen::Vector<size_t, xyz_dim> rand_xyz =
                    Eigen::Vector<size_t, xyz_dim>::NullaryExpr(
                        xyz_dim, [&](Eigen::Index i) { return randomSizeT(N_xyz[i]); });
                Eigen::Vector<double, f_dim> xyz = Eigen::Vector<double, f_dim>::Zero();
                xyz.template head<xyz_dim>() =
                    lower_bounds + rand_xyz.template cast<double>().cwiseProduct(delta_xyz);
                auto bitmask_from_tree = voxel_tree.get_bit_mask(xyz.template head<xyz_dim>());
                (void)bitmask_from_tree;
            }

            std::string path =
                "../../../results/" + server_name + "/render_test/" + std::string(RetT::name) +
                "/level_max_" + std::to_string(level_max) + "/images/revision/" + shading_name + "/" + std::string(scene.name) +
                "_" + std::string(compression_mode_name) + "_pruning_" + pruning_name +
                "_threshold_" + std::to_string(threshold) +
                "_shadows_" + std::to_string(add_shadows) + "_root_" +
                std::string(root_finding_alg_name) + "_hitMethod_" + std::string(hit_method_name) +
                ".ppm";
            std::ofstream image_file;
            if constexpr (to_export_image) {
                image_file = open_ofstream(path);
            }

            // std::string path_sphere =
            //     "../../../results/render_test/" + std::string(RetT::name) + "/level_max_" +
            //     std::to_string(level_max) + "/images/" + std::string(scene.name) + "_" +
            //     std::string(compression_mode_name) + "_useKeeter_" + std::to_string(use_keeter) +
            //     "_threshold_" + std::to_string(threshold) + "_shadows_" +
            //     std::to_string(add_shadows) + "_sphere.ppm";
            // std::ofstream image_file_sphere{path_sphere};

            renderer::Camera camera;
            camera = renderer::Camera(image, scene.viewport);
            scene.set_camera(camera);

            renderer::Camera::RenderProfiling render_profiling{};
            camera.render<RetT, xyz_dim, f_dim, pruning_method, shading_method, root_finding_alg, hit_method>(
                out_file, image_file, to_export, to_export_image, voxel_tree, scene_expr,
                scene_fp_expr, add_shadows, &render_profiling);
            image_file.close();
            // std::cout << std::endl;
            // camera.render_sphere_tracing<RetT, xyz_dim, f_dim, use_keeter>(
            //     out_file, image_file_sphere, to_export, voxel_tree, scene_expr, scene_fp_expr,
            //     add_shadows);
            // image_file_sphere.close();
            // std::cout << std::endl;

            std::array<std::string, kRenderTableColumns.size()> row{};
            row[0] = std::to_string(threshold);
            row[1] = std::to_string(true_level_max);
            // row[2] = format_double(true_level_avg);
            row[2] = format_double(true_level_weighted_avg);
            row[3] = std::to_string(rpn_length_max);
            // row[5] = format_double(rpn_length_avg);
            row[4] = format_double(rpn_length_weighted_avg);
            row[5] = format_double(true_octree_size);
            row[6] = std::to_string(voxel_nodes.size());
            row[7] = std::to_string(voxels.size());
            row[8] = std::to_string(pruning_time_us);
            row[9] = format_double(prune_methods_us);
            row[10] = format_double(pruning_time_per_node_ns);
            row[11] = format_double(render_profiling.avg_hit_us_per_pixel);
            row[12] = format_double(render_profiling.avg_traversal_us_per_ray);
            row[13] = format_double(render_profiling.avg_bisection_us_per_ray);
            row[14] = format_double(render_profiling.avg_traversed_voxels_per_ray);
            // row[14] = format_double(render_profiling.avg_bisection_calls_per_ray);
            row[15] = format_double(render_profiling.avg_iterations_per_ray);
            row[16] = format_double(render_profiling.ray_complexity_avg);
            table_rows.push_back(row);
            print_table_row(colors, kRenderTableColumns, row);
        }

        print_table_footer(colors, kRenderTableColumns);
        if constexpr (to_export) {
            if constexpr (to_update_csv) {
                merge_csv_by_key(out_file_path, kRenderTableColumns, table_rows);
            } else {
                out_file = open_ofstream(out_file_path);
                out_file << table_rows_to_csv(kRenderTableColumns, table_rows);
            }
        }
    }
}

} // namespace
} // namespace geometry_kernel

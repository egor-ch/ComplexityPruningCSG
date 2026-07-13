#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <string>
#include <string_view>
#include <vector>

#include "arithmetic/aa/aa.h"
#include "arithmetic/ia/simple_if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "data_output.hpp"
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/frep/term.hpp"
#include "geometry_kernel/spatial/voxel_tree.hpp"
#include "renderer/camera.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

using test_utils::make_console_palette;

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

[[maybe_unused]] constexpr const char* pruning_method_name(PruningMethod method) {
    switch (method) {
        case PruningMethod::Ours: return "Ours";
        case PruningMethod::Keeter: return "Keeter";
        case PruningMethod::Lipschitz: return "Lipschitz";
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

using TestedVoxelTreeTypes = ::testing::Types<
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneGears, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMolecule, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzTrees, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManySpheres, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneManyGears, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>,
    VoxelTreeParamsIndices<arithmetic::SimpleIF, SceneLipschitzMonument, PruningMethod::Ours, RootFindingAlg::Bisection, HitMethod::RootFinding>>;

template<class Params>
class RenderComplexityVoxelTreeTestT : public ::testing::Test {
public:
    using RetType = typename Params::RetType;
    using SceneType = typename Params::SceneType;
    using SceneTypeFP = typename Params::SceneTypeFP;
    static constexpr auto compression_mode = Params::compression_mode;
    static constexpr PruningMethod pruning_method = Params::pruning_method;
    static constexpr auto root_finding_alg = Params::root_finding_alg;
    static constexpr auto hit_method = Params::hit_method;
};

TYPED_TEST_SUITE(RenderComplexityVoxelTreeTestT, TestedVoxelTreeTypes);

TYPED_TEST(RenderComplexityVoxelTreeTestT, ExportRayComplexityCsv) {
    using RetT = typename TestFixture::RetType;

    typename TestFixture::SceneType scene;
    typename TestFixture::SceneTypeFP scene_fp;

    constexpr int xyz_dim = scene.dim;
    constexpr int f_dim = scene.f_dim;

    FRepExpression<RetT, f_dim> scene_expr = scene.create();
    FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();

    scene_expr.generate_global_parents();
    scene_fp_expr.generate_global_parents();

    constexpr PruningMethod pruning_method = TestFixture::pruning_method;
    // constexpr bool use_keeter = pruning_uses_keeter(pruning_method);
    // constexpr bool is_Lipschitz = pruning_is_lipschitz(pruning_method);
    const char* pruning_name = pruning_method_name(pruning_method);
    constexpr bool to_export_csv = false; // Flag for exporting the per-pixel ray complexity CSV.
    constexpr renderer::Image image{500, 500};
    constexpr auto compression_mode = TestFixture::compression_mode;
    const char* compression_mode_name =
        compression_mode == VoxelTree<xyz_dim, f_dim, pruning_method>::CompressionMode::Indices
            ? "Indices"
            : "Bitmask";
    constexpr auto root_finding_alg = TestFixture::root_finding_alg;
    constexpr auto hit_method = TestFixture::hit_method;
    constexpr std::string_view root_finding_alg_name = root_finding_alg_to_string(root_finding_alg);
    constexpr std::string_view hit_method_name = hit_method_to_string(hit_method);
    const auto colors = make_console_palette();

    std::vector<uint32_t> levels_max;
    for (uint32_t i = 10; i >= 10; --i) levels_max.push_back(i);

    std::string server_name = "nerpa_may_20";

    for (uint32_t level_max : levels_max) {
        std::cout << colors.title << "--------Render Complexity VoxelTree Test--------"
                  << colors.reset << "\n\n";
        std::cout << colors.label << std::left << std::setw(20) << "Scene: " << colors.value
                  << std::string(scene.name) << "\n"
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

        std::vector<int> thresholds = {32, 16, 8, 4, 2, 0};

        for (int threshold : thresholds) {
            auto start_pruning = std::chrono::steady_clock::now();
            VoxelTree<xyz_dim, f_dim, pruning_method> voxel_tree(
                scene.domain, level_max, threshold, scene_expr, scene_fp_expr, compression_mode);
            auto end_pruning = std::chrono::steady_clock::now();
            const auto pruning_time_us =
                std::chrono::duration_cast<std::chrono::microseconds>(end_pruning - start_pruning)
                    .count();
            std::cout << "threshold=" << threshold << " pruning_us=" << pruning_time_us << '\n';

            renderer::Camera camera(image, scene.viewport);
            scene.set_camera(camera);

            std::ofstream csv_file;
            if constexpr (to_export_csv) {
                std::string csv_path =
                    "../../../results/" + server_name + "/render_test/" +
                    std::string(RetT::name) + "/level_max_" + std::to_string(level_max) +
                    "/ray_complexity/" + std::string(scene.name) + "_" +
                    std::string(compression_mode_name) + "_pruning_" + pruning_name +
                    "_threshold_" + std::to_string(threshold) +
                    "_root_" + std::string(root_finding_alg_name) + "_hitMethod_" +
                    std::string(hit_method_name) + ".csv";
                std::filesystem::create_directories(
                    std::filesystem::path(csv_path).parent_path());
                csv_file = std::ofstream{csv_path};
                ASSERT_TRUE(csv_file.is_open()) << "Failed to open " << csv_path;

                camera.render_complexity<
                    RetT, xyz_dim, f_dim, pruning_method, root_finding_alg, hit_method>(
                    csv_file, voxel_tree, scene_expr, scene_fp_expr);
                csv_file.close();
                std::cout << "Wrote " << csv_path << '\n';
            }
        }
    }
}

} // namespace
} // namespace geometry_kernel

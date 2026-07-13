#include <gtest/gtest.h>
#include <math.h>

#include <bitset>
#include <fstream>
#include <memory>
#include <numbers>
#include <string>

#include "../geometry_kernel/spatial/scenes.hpp"
#include "arithmetic/aa/aa.h"
#include "geometry_kernel/frep/expression.hpp"
// #include "arithmetic/revaa/libraffa.h"
// #include "arithmetic/revaa/raa3.hpp"
// #include <nanobind/nanobind.h>

#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/debruijn.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/frep/term.hpp"
#include "geometry_kernel/spatial/voxel_grid_3d.hpp"
#include "renderer/camera.hpp"

namespace geometry_kernel {
namespace {

template<int xyz_dim, int f_dim>
void exportData(
    const Eigen::Vector<size_t, xyz_dim>& N_xyz, const Eigen::Vector<double, xyz_dim>& lower_bounds,
    const Eigen::Vector<double, xyz_dim>& delta_xyz,
    const FRepExpression<double, f_dim>& scene_fp_expr, const std::string& file_name);

template<int f_dim>
void exportData(
    const Eigen::Vector<size_t, 3>& N_xyz, const Eigen::Vector<double, 3>& lower_bounds,
    const Eigen::Vector<double, 3>& delta_xyz, const FRepExpression<double, f_dim>& scene_fp_expr,
    const VoxelTree<3, f_dim>& voxel_tree, const std::string& file_name) {
    static constexpr int xyz_dim = 3;
    std::ofstream outFile(file_name);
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
}

template<class T>
Eigen::Matrix3<T> generate_rotation_matrix(double theta) {
    return Eigen::Matrix3<T>{
        {std::cos(theta), -std::sin(theta), 0}, {std::sin(theta), std::cos(theta), 0}, {0, 0, 1}};
}

// template<class RetT>
// struct SceneA {
//     static constexpr std::string_view name{"Scene_A"};

//     const Domain<3> domain = {arithmetic::IF{-2.5, 2.5}, arithmetic::IF{-2.5, 2.5},
//     arithmetic::IF{0, 1}}; const renderer::Image image{1000, 1000}; const renderer::Viewport
//     viewport{1, 1}; const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

//     FRepExpression<RetT> create() {
//         auto lem_1(LemniscateBernoulli<RetT>(2));
//         double theta = std::numbers::pi / 2;
//         auto lem_2(LemniscateBernoulli<RetT>(2, {0, 0, 0},
//         generate_rotation_matrix<RetT>(theta))); auto result = lem_1 || lem_2 ||
//         CircleXY<RetT>(0.4) || CircleXY<RetT>(0.4, {1.5, 1.5, 0}) ||
//                       CircleXY<RetT>(0.4, {-1.5, 1.5, 0}) || CircleXY<RetT>(0.4, {-1.5, -1.5, 0})
//                       || CircleXY<RetT>(0.4, {1.5, -1.5, 0});
//         return result;
//     }

//     void set_camera(renderer::Camera& camera) {}
// };

// template<class RetT>
// struct SceneB {
//     static constexpr std::string_view name{"Scene_B"};

//     const Domain<3> domain = {arithmetic::IF{-1.5, 1.5}, arithmetic::IF{-1.5, 1.5},
//     arithmetic::IF{0, 1}}; const renderer::Image image{1000, 1000}; const renderer::Viewport
//     viewport{1, 1}; const Eigen::Vector3<size_t> N_voxels = {20, 20, 1};

//     FRepExpression<RetT> create() {
//         using C = CircleXY<RetT>;
//         return RectangleXY<RetT>(2, 2) && !C(1, {1, 1, 0}) && !CircleXY<RetT>(1, {-1, 1, 0}) &&
//                    !CircleXY<RetT>(1, {-1, -1, 0}) && !CircleXY<RetT>(1, {1, -1, 0}) ||
//                CircleXY<RetT>(1, {-1.1, -1.1, 0}) || CircleXY<RetT>(1, {1.1, -1.1, 0}) ||
//                CircleXY<RetT>(1, {1.1, 1.1, 0}) || CircleXY<RetT>(1, {-1.1, 1.1, 0});
//     }

//     void set_camera(renderer::Camera& camera) {}
// };

// template<class RetT>
// struct SceneC {
//     static constexpr std::string_view name{"Scene_C"};

//     const Domain<3> domain = {arithmetic::IF{-2.5, 2.5}, arithmetic::IF{-2.5, 2.5},
//     arithmetic::IF{0, 1}}; const renderer::Image image{1000, 1000}; const renderer::Viewport
//     viewport{1, 1}; const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

//     FRepExpression<RetT> create() {
//         FRepExpression<RetT> result(CircleXY<RetT>(2));
//         for (double x = -2; x <= 2; x += 0.75) {
//             for (double y = -2; y <= 2; y += 0.75) {
//                 result = result && !CircleXY<RetT>(0.3, {x, y, 0});
//             }
//         }
//         return result;
//     }

//     void set_camera(renderer::Camera& camera) {}
// };

template<class RetT>
struct SceneD {
    static constexpr std::string_view name{"Scene_D"};

    const Domain<3> domain = {
        arithmetic::IF{-2.5, 2.5}, arithmetic::IF{-2.5, 2.5}, arithmetic::IF{0, 1}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() {
        FRepExpression<RetT> result(CircleXY<RetT>(0));
        for (double angle = 0; angle <= std::numbers::pi; angle += std::numbers::pi / 4) {
            result = result || CircleXY<RetT>(0.5, {1, 0, 0}) | Rotate<RetT>({0, 0, 1}, angle);
        }
        result =
            result | Rotate<RetT>({0, 0, 1}, std::numbers::pi / 6) | TranslateBy<RetT>({1, 1, 0});
        return result || result | Rotate<RetT>({0, 0, 1}, std::numbers::pi);
    }

    void set_camera(renderer::Camera& camera) {}
};

template<class RetT>
struct SceneF {
    static constexpr std::string_view name{"Scene_F"};

    const Domain<3> domain = {
        arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() {
        return Sphere<RetT>(0.5) && !Sphere<RetT>(0.5, {0.65, 0, 0}) &&
               !Sphere<RetT>(0.5, {-0.65, 0, 0}) && !Sphere<RetT>(0.5, {0, 0.65, 0}) &&
               !Sphere<RetT>(0.5, {0, -0.65, 0}) && !Sphere<RetT>(0.5, {0, 0, 0.65}) &&
               !Sphere<RetT>(0.5, {0, 0, -0.65});
        // return FRepExpression<RetT>(HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.3}));
        // return FRepExpression<RetT>(Sphere<RetT>(0.5));
    }

    void set_camera(renderer::Camera& camera) {}
};

template<class RetT>
struct SceneG {
    static constexpr std::string_view name{"Scene_G"};

    const Domain<3> domain = {
        arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() {
        // return BoxPrim<RetT>(0.5, 0.5, 0.5) || BoxPrim<RetT>(0.4, 0.4, 0.4, {0.15, 0, 0});
        return Box<RetT>(0.5, 0.5, 0.5)() || Box<RetT>(0.4, 0.4, 0.4, {0.15, 0, 0})();
    }

    void set_camera(renderer::Camera& camera) {}
};

template<class RetT>
struct SceneH {
    static constexpr std::string_view name{"Scene_H"};

    const Domain<3> domain = {arithmetic::IF{-2, 2}, arithmetic::IF{-2, 2}, arithmetic::IF{-2, 2}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() { return FRepExpression<RetT>(Star<RetT>()); }

    void set_camera(renderer::Camera& camera) {}
};

template<class RetT>
struct SceneI {
    static constexpr std::string_view name{"Scene_I"};

    const Domain<3> domain = {
        arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() {
        return PyramidZ<RetT>(0.3, 0.3, 0.4)() | Reflect<RetT>({0, 1, 1}, {0, 0, 0.2});
    }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 1});
        camera.rotate({1, 0, 0}, std::numbers::pi / 4);
        camera.rotate({0, 0, 1}, std::numbers::pi / 2 + std::numbers::pi / 6);
    }
};

// template<class RetT>
// struct SceneSphere {
//     static constexpr std::string_view name{"Scene_Sphere"};

//     const Domain<3> domain = {arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5},
//     arithmetic::IF{-0.5, 0.5}}; const renderer::Image image{500, 500}; const renderer::Viewport
//     viewport{2, 2}; const Eigen::Vector3<size_t> N_voxels = {99, 99, 99};

//     FRepExpression<RetT> create() {
//         return FRepExpression<RetT>(Sphere<RetT>(0.5, {0, 0, 0})) | Scale<RetT>(0.1);
//     }

//     void set_camera(renderer::Camera& camera) { camera.translate({0, 0.5, 1}); }
// };

template<class RetT>
struct SceneJ {
    static constexpr std::string_view name{"Scene_Sphere"};

    const Domain<3> domain = {
        arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}, arithmetic::IF{-0.5, 0.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT> create() {
        return Box<RetT>(0.5, 0.5, 0.5)() && !Box<RetT>(0.2, 0.5, 0.5)();
    }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 3});
        camera.rotate({1, 0, 0}, -std::numbers::pi / 6);
        camera.rotate({0, 1, 0}, -std::numbers::pi / 6);
    }
};

using RetT = arithmetic::RevAF;

// template<class T>
// using Scene = std::variant<
//     SceneA<T>, SceneB<T>, SceneC<T>, SceneD<T>, SceneF<T>, SceneG<T>, SceneH<T>, SceneI<T>,
//     SceneJ<T>, SceneSphere<T>, SceneGears<T>, SceneGyroid<T>, SceneArchitecture<T>>;

TEST(ResearchTest, Test) {
    // Scene<RetT> scene = SceneA<RetT>();
    // Scene<double> scene_fp = SceneA<double>();
    // FRepExpression<RetT> scene_expr;
    // FRepExpression<double> scene_fp_expr;
    // std::visit([&scene_expr](auto&& arg) { scene_expr = arg.create(); }, scene);
    // std::visit([&scene_fp_expr](auto&& arg) { scene_fp_expr = arg.create(); }, scene_fp);
    // std::cout << scene_expr << std::endl;
    // // std::cout << scene_fp_expr << std::endl;

    // // std::vector<uint32_t> bitmask = scene_expr.full_bitmask();

    // // Export data on number of active bits in RPN sequence for each voxel
    // size_t N_voxels_x = 100;
    // size_t N_voxels_y = 100;
    // double x_start = -2.5;
    // double x_end = 2.5;
    // double y_start = -2.5;
    // double y_end = 2.5;
    // double voxel_size_x = (x_end - x_start) / N_voxels_x;
    // double voxel_size_y = (y_end - y_start) / N_voxels_y;
    // std::vector<std::vector<size_t>> grid_data(N_voxels_y, std::vector<size_t>(N_voxels_x));
    // clock_t start = clock();
    // VoxelGrid3D bitmask_grid(
    //     {{x_start, x_end}, {y_start, y_end}, {0, 1}}, {N_voxels_x, N_voxels_y, 1}, scene_expr);
    // clock_t end = clock();
    // int sum = 0;
    // for (size_t i = 0; i < N_voxels_x; i++) {
    //     for (size_t j = 0; j < N_voxels_y; j++) {
    //         grid_data[j][i] = scene_expr.count(bitmask_grid({i, j, 0}));
    //         sum += grid_data[j][i];
    //     }
    // }
    // // std::string export_grid_str;
    // // std::visit(
    // //     [&export_grid_str, start, end, N_voxels_x, N_voxels_y](auto&& arg) {
    // //         using T = std::decay_t<decltype(arg)>;
    // //         std::cout << "Elapsed time on pruning (" + std::string(RetT::name) + "): "
    // //                   << double(end - start) / CLOCKS_PER_SEC * 1000 << " ms." << std::endl;
    // //         std::cout << "Average time on pruning per voxel (" + std::string(RetT::name) + "):
    // "
    // //                   << double(end - start) / CLOCKS_PER_SEC * 1000 / (N_voxels_x *
    // N_voxels_y)
    // //                   << " ms." << std::endl;
    // //         export_grid_str = "../../../../results/" + std::string(RetT::name) + "/" +
    // //                           std::string(T::name) + " " + std::to_string(N_voxels_x) + "x" +
    // //                           std::to_string(N_voxels_y) + ", voxels.dat";
    // //     },
    // // scene);
    // // exportGrid(grid_data, export_grid_str, x_start, y_start, voxel_size_x, voxel_size_y,
    // // scene_expr.count(scene_expr.full_bitmask()));

    // // Export SDF output
    // size_t N_x = 5000; // Number of points in x direction
    // size_t N_y = 5000; // Number of points in y direction
    // double delta_x = (x_end - x_start) / (N_x - 1);
    // double delta_y = (y_end - y_start) / (N_y - 1);

    // std::cout << sum << std::endl;

    // std::vector<std::vector<double>> res_matrix(N_y, std::vector<double>(N_x));
    // std::vector<uint32_t> bitmask = scene_fp_expr.full_bitmask();
    // start = clock();
    // for (size_t i = 0; i < N_x; i++) {
    //     for (size_t j = 0; j < N_y; j++) {
    //         // std::cout << "ERROR" << " " << bitmask_i << " " << bitmask_j << std::endl;
    //         using BuildT = double;
    //         BuildT res_I = scene_fp_expr(
    //             {BuildT{x_start + i * delta_x}, BuildT{y_start + j * delta_y}, BuildT{0}},
    //             // bitmask_grid.xyz({x_start + i * delta_x, y_start + j * delta_y, 0}));
    //             bitmask);
    //         res_matrix[j][i] = res_I >= 0;
    //     }
    // }
    // end = clock();
    // std::string export_data_str;
    // std::visit(
    //     [&export_data_str, start, end, N_x, N_y](auto&& arg) {
    //         using T = std::decay_t<decltype(arg)>;
    //         std::cout << "Elapsed time on building: " << double(end - start) / CLOCKS_PER_SEC *
    //         1000
    //                   << " ms." << std::endl;
    //         std::cout << "Average time on building per point: "
    //                   << double(end - start) / CLOCKS_PER_SEC * 1000 / (N_x * N_y) << " ms."
    //                   << std::endl;
    //         export_data_str = "../../../../results/" + std::string(RetT::name) + "/" +
    //                           std::string(T::name) + ", binary.dat";
    //     },
    //     scene);
    // // exportData(res_matrix, export_data_str, x_start, y_start, delta_x, delta_y);
}

TEST(ResearchTest, AffineMaxMin) {
    arithmetic::AAF x{1, 3};
    arithmetic::AAF y{-1, 3};
    arithmetic::AAF z = x * x;

    std::cout << x << std::endl;
    std::cout << y << std::endl;
    std::cout << z << std::endl;
}

TEST(ResearchTest, Rendering) {
    SceneManySpheres<RetT> scene;
    SceneManySpheres<double> scene_fp;

    constexpr int xyz_dim = scene.dim;
    constexpr int f_dim = scene.f_dim;
    constexpr int threshold = scene.threshold;
    constexpr int level_max = scene.level_max;

    FRepExpression<RetT> scene_expr = scene.create();
    FRepExpression<double> scene_fp_expr = scene_fp.create();
    std::cout << scene_fp_expr << std::endl;
    // std::vector<uint32_t> bitmask = scene_expr.full_bitmask();

    // Export data on number of active bits in RPN sequence for each voxel
    clock_t start = clock();
    // VoxelGrid3D voxel_grid_3d = VoxelGrid3D{scene.domain, scene.N_voxels, scene_expr};
    VoxelTree<xyz_dim, f_dim> voxel_tree(scene.domain, level_max, threshold, scene_expr);
    clock_t end = clock();
    std::cout << "Elapsed time on pruning (" + std::string(RetT::name) + "): "
              << double(end - start) / CLOCKS_PER_SEC * 1000 << " ms." << std::endl;

    std::vector<wlt::VoxelNode<xyz_dim>*> voxels = voxel_tree.take_all_voxel_leaves();

    int true_level_max = 0;
    int rpn_length_max = 0;
    double rpn_length_avg = 0;
    std::for_each(
        voxels.begin(), voxels.end(),
        [&true_level_max, &rpn_length_max, &rpn_length_avg,
         &scene_expr](wlt::VoxelNode<xyz_dim>* node) {
            true_level_max = std::max(true_level_max, static_cast<int>(node->level));
            rpn_length_max = std::max(
                rpn_length_max,
                (int)scene_expr.count(
                    node->bit_mask)); // Use full count if node->rpn_length is unreliable
            rpn_length_avg += scene_expr.count(node->bit_mask);
        });

    rpn_length_avg /= voxels.size();
              
    std::string path = "../../../../results/render_test/" + std::string(scene.name) + "_" +
                       std::string(RetT::name) + " voxel_tree, true level_max " +
                       std::to_string(true_level_max) + ", threshold " + std::to_string(threshold) +
                       ".ppm";
    std::ofstream file(path);

    std::cout << "Tree Construction Max Level: " << true_level_max << std::endl;
    std::cout << "Number of tree leaves: " << voxels.size() << std::endl;
    std::cout << "Max pruned RPN length: " << rpn_length_max << std::endl;
    std::cout << "Avg pruned RPN length: " << rpn_length_avg << std::endl;
    // std::cout << "Var pruned RPN length: " << rpn_length_var << std::endl;
    std::cout << "Max original RPN length: " << scene_fp_expr.count(scene_fp_expr.full_bitmask())
              << std::endl;

    // voxel_tree.export_domains(
    //     "../../../../results/" + std::string(RetT::name) + "/" + std::string(scene.name) +
    //     " voxel_tree, true level_max " + std::to_string(true_level_max) + ", threshold " +
    //     std::to_string(threshold) + ".csv");

    // Export SDF output
    const Eigen::Vector<size_t, xyz_dim> N_xyz = 100 * Eigen::Vector<size_t, xyz_dim>::Ones();
    size_t total_points = std::accumulate(N_xyz.begin(), N_xyz.end(), 1, std::multiplies<size_t>());
    const Eigen::Vector<double, xyz_dim> delta_xyz =
        Eigen::Vector<double, xyz_dim>::NullaryExpr(xyz_dim, [&](Eigen::Index i) {
            return (scene.domain[i].upper() - scene.domain[i].lower()) /
                   (N_xyz[i] > 1 ? (N_xyz[i] - 1) : 1.0);
        });
    // std::vector<std::vector<double>> res_matrix(N_y, std::vector<double>(N_x));
    const Eigen::Vector<double, xyz_dim> lower_bounds = Eigen::Vector<double, xyz_dim>::NullaryExpr(
        xyz_dim, [&](Eigen::Index i) { return scene.domain[i].lower(); });

    // std::string export_data_str = "../../../../results/" + std::string(RetT::name) + "/" +
    //                               std::string(scene.name) + ", voxel_tree binary.dat";
    // std::cout << "Running sequential evaluation for export..." << std::endl;
    // exportData(N_xyz, lower_bounds, delta_xyz, scene_fp_expr, voxel_tree, export_data_str);
    // std::cout << "Sequential evaluation complete." << std::endl;

    renderer::Camera camera;
    camera = renderer::Camera(scene.image, scene.viewport);
    scene.set_camera(camera);
    start = clock();
    camera.render(file, voxel_tree, scene_expr, scene_fp_expr);
    end = clock();

    std::cout << "Elapsed time on rendering (" + std::string(RetT::name) + "): "
              << double(end - start) / CLOCKS_PER_SEC * 1000 << " ms." << std::endl;
    // std::cout << "Average time on rendering per ray (" + std::string(RetT::name) + "): "
    //           << double(end - start) / CLOCKS_PER_SEC * 1000 / (N_voxels_x * N_voxels_y) << "
    //           ms."
    //           << std::endl;
}

} // namespace
} // namespace geometry_kernel
#include "geometry_kernel/spatial/voxel_grid.hpp"

#include <gtest/gtest.h>

#include <numbers>

#include "arithmetic/aa/aa.h"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/debruijn.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/frep/term.hpp"
#include "geometry_kernel/spatial/voxel_tree.hpp"
#include "renderer/camera.hpp"
#include "scenes.hpp"

namespace geometry_kernel {
namespace {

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

void exportData(
    const std::vector<std::vector<double>>& data, const std::string& filename, double x_start,
    double y_start, double dx, double dy) {
    std::ofstream outFile(filename);
    for (size_t i = 0; i < data.size(); i++) {
        for (size_t j = 0; j < data[i].size(); j++) {
            double x = x_start + j * dx; // Convert grid indices to world coordinates
            double y = y_start + i * dy;
            outFile << x << " " << y << " " << data[i][j] << "\n";
        }
    }
}

/**
 * @brief Exports the geometric data (position, size) of all voxels in a VoxelGridN to a CSV file.
 *
 * @tparam N The dimension of the VoxelGridN.
 * @param grid The VoxelGridN object to export.
 * @param filename The name of the output CSV file.
 */
template<int dim, int f_dim>
void exportVoxelGridData(const VoxelGrid<dim, f_dim>& grid, const std::string& filename) {
    std::ofstream outFile(filename);
    if (!outFile.is_open()) {
        throw std::runtime_error("Could not open file for writing: " + filename);
    }

    // Write CSV header
    for (int i = 0; i < dim; ++i) {
        outFile << "x_" << std::to_string(i) << ",";
    }
    for (int i = 0; i < dim; ++i) {
        outFile << "size_" << std::to_string(i) << ",";
    }
    // Optionally add header for bitmask info if needed later
    outFile << "rpn_length,level\n";
    // outFile << "flat_index\n"; // Add flat index for reference

    // outFile << std::fixed << std::setprecision(8);

    const Eigen::Vector<size_t, dim>& partition = grid.get_partition();
    size_t total_voxels = 1;
    for (int i = 0; i < dim; ++i) {
        total_voxels *= partition[i];
    }

    IJK<dim> current_ijk = IJK<dim>::Zero();

    // Helper function to calculate IJK from flat index
    auto calculate_ijk_from_flat = [&](size_t flat_index,
                                       const Eigen::Vector<size_t, dim>& part) -> IJK<dim> {
        IJK<dim> ijk_result = IJK<dim>::Zero();
        size_t current_index = flat_index;
        size_t stride = total_voxels; // Start with total size

        for (int d = 0; d < dim; ++d) {
            stride /= part[d];
            ijk_result[d] = current_index / stride;
            current_index %= stride;
        }
        // The above calculates assuming index increases fastest in last dimension.
        // Let's recalculate based on how calculate_flat_index works (fastest in dim N-1)
        current_index = flat_index;
        IJK<dim> ijk_correct = IJK<dim>::Zero();
        size_t current_stride = 1;
        for (int d = dim - 1; d >= 0; --d) {
            ijk_correct[d] = (current_index / current_stride) % part[d];
            current_stride *= part[d];
        }

        return ijk_correct;
    };

    for (size_t flat_idx = 0; flat_idx < total_voxels; ++flat_idx) {
        try {
            IJK<dim> ijk = calculate_ijk_from_flat(flat_idx, partition);
            Domain<dim> domain = grid.voxel_domain(ijk); // Get domain for this voxel
            int rpn_length = grid(ijk).rpn_length;       // Get mask if needed

            for (int i = 0; i < dim; ++i) {
                outFile << domain[i].lower() << ",";
            }
            for (int i = 0; i < dim; ++i) {
                outFile << (domain[i].upper() - domain[i].lower()) << ",";
            }

            // Example: Export number of active bits (requires FRepExpression)
            // If you pass the FRepExpression<double, N> expr_fp to this function:
            // size_t rpn_length = expr_fp.count(mask);
            outFile << rpn_length << "," << 0 << "\n";

            // outFile << flat_idx << "\n";

        } catch (const std::out_of_range& e) {
            std::cerr << "Error processing voxel at flat index " << flat_idx << ": " << e.what()
                      << std::endl;
            // Continue to the next voxel or handle error as needed
        }
    }

    outFile.close();
    std::cout << "Voxel grid data exported successfully to " << filename << std::endl;
}
} // namespace

// --- New Test for VoxelGrid ---
// TEST(VoxelGridTest, ConstructionAndEvaluation) {
//     SceneGears2D<RetT> scene;      // Choose scene (e.g., SceneC, SceneA, SceneSphere)
//     SceneGears2D<double> scene_fp; // Floating point version for comparison/eval

//     constexpr int xyz_dim = scene.dim;
//     constexpr int f_dim = scene.f_dim;
//     constexpr int threshold = scene.threshold;
//     constexpr int level_max = scene.level_max;

//     FRepExpression<RetT, f_dim> scene_expr = scene.create();
//     FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();

//     // Ensure scene dimension matches test dimension N
//     // static_assert(scene.dim == xyz_dim, "Scene dimension must match VoxelGridN dimension N for
//     // this test");

//     Eigen::Vector<size_t, xyz_dim> partition = scene.partition; // Use partition from scene

//     std::cout << "\n--- VoxelGrid Test (" << scene.name << ", XYZ dim = " << xyz_dim
//               << ", RetT = " << RetT::name << ") ---" << std::endl;
//     std::cout << "Partition: ";
//     for (int i = 0; i < xyz_dim; ++i) std::cout << partition[i] << (i == xyz_dim - 1 ? "" : "x");
//     std::cout << std::endl;

//     // Grid Construction Timing
//     auto start = std::chrono::steady_clock::now();
//     VoxelGrid<xyz_dim, f_dim> voxel_grid(scene.domain, partition, scene_expr);
//     auto end = std::chrono::steady_clock::now();
//     std::cout << "VoxelGrid Construction Time: "
//               << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "
//               ms." << std::endl;

//     // Basic Grid Info
//     ASSERT_EQ(voxel_grid.get_partition(), partition);
//     // Add more basic checks if needed (e.g., calculated voxel size)

//     // Export Grid Data (Optional)
//     try {
//         std::string export_grid_file = "../../../../results/" + std::string(RetT::name) + "/" +
//                                        std::string(scene.name) + " voxel_grid.csv";
//         exportVoxelGridData(voxel_grid, export_grid_file);
//     } catch (const std::exception& e) {
//         std::cerr << "Error exporting voxel grid: " << e.what() << std::endl;
//     }

//     // SDF Evaluation using Grid Timing
//     size_t N_x = 1000; // Reduced resolution for faster testing
//     size_t N_y = 1000;
//     double delta_x =
//         (scene.domain.x().upper() - scene.domain.x().lower()) / (N_x - 1);
//     double delta_y =
//         (scene.domain.y().upper() - scene.domain.y().lower()) / (N_y - 1);

//     std::vector<std::vector<double>> res_matrix_grid(N_y, std::vector<double>(N_x));
//     std::vector<uint32_t> bitmask = scene_fp_expr.full_bitmask();
//     int eval_count_grid = 0;
//     start = std::chrono::steady_clock::now();
//     for (size_t i = 0; i < N_x; ++i) {
//         for (size_t j = 0; j < N_y; ++j) { // Iterate y first for matrix row
//             using BuildT = double;
//             // Construct point based on dim
//             // size_t rand_i = randomSizeT(N_x);
//             // size_t rand_j = randomSizeT(N_y);
//             size_t rand_i = i;
//             size_t rand_j = j;
//             Eigen::Vector<BuildT, f_dim> xyz{
//                 BuildT{scene.domain.x().lower() + rand_i * delta_x},
//                 BuildT{scene.domain.y().lower() + rand_j * delta_y}, BuildT{0}};

//             double res_val = scene_fp_expr(xyz,
//             voxel_grid.get_bit_mask({xyz[0], xyz[1]}));
//             // bitmask);
//             res_matrix_grid[j][i] = res_val >= 0; // Store binary result
//             // eval_count_grid += voxel_grid.get_bit_mask({xyz[0], xyz[1]}).size();
//         }
//     }
//     end = std::chrono::steady_clock::now();
//     std::cout << eval_count_grid << std::endl;
//     // if (out_of_bounds_count > 0) {
//     //     std::cout << "Points outside grid bounds: " << out_of_bounds_count << std::endl;
//     // }
//     std::cout << "VoxelGrid Evaluation Time: (" + std::string(RetT::name) + "): "
//               << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "
//               ms."
//               << std::endl;

//     // Export SDF Result (Optional)
//     std::string export_sdf_grid_file = "../../../../results/" + std::string(RetT::name) + "/" +
//                                        std::string(scene.name) + ", voxel_grid binary.dat";
//     exportData(
//         res_matrix_grid, export_sdf_grid_file, scene.domain[0].lower(), scene.domain[1].lower(),
//         delta_x, delta_y);
//     std::cout << "--- VoxelGrid Test End ---" << std::endl;
// }

using RetT = arithmetic::RevAF;

// --- Modified Test for VoxelGrid ---
TEST(VoxelGridTest, ConstructionAndEvaluation) {
    SceneGears2D<RetT> scene;      // Choose scene (e.g., SceneC, SceneA, SceneSphere)
    SceneGears2D<double> scene_fp; // Floating point version for comparison/eval

    constexpr bool to_export = false;
    constexpr int xyz_dim = scene.dim;
    constexpr int f_dim = scene.f_dim;
    // Grid doesn't use threshold or level_max in the same way as VoxelTree
    // Use partition from the scene definition
    Eigen::Vector<size_t, xyz_dim> partition = scene.partition;

    FRepExpression<RetT, f_dim> scene_expr = scene.create();
    FRepExpression<double, f_dim> scene_fp_expr = scene_fp.create();

    std::cout << "\n--- VoxelGrid Test (" << scene.name << ", XYZ dim = " << xyz_dim
              << ", RetT = " << RetT::name << ") ---" << std::endl;
    std::cout << "Partition: ";
    for (int i = 0; i < xyz_dim; ++i) std::cout << partition[i] << (i == xyz_dim - 1 ? "" : "x");
    std::cout << std::endl;

    // Grid Construction Timing
    auto start_construct = std::chrono::steady_clock::now();
    // VoxelGrid<xyz_dim, f_dim> voxel_grid(scene.domain, partition, scene_expr);
    VoxelTree<xyz_dim, f_dim> voxel_grid(
        scene.domain, scene.level_max, scene.threshold, scene_expr);
    auto end_construct = std::chrono::steady_clock::now();
    std::cout << "VoxelGrid Construction Time: (" + std::string(RetT::name) + "): "
              << std::chrono::duration_cast<std::chrono::microseconds>(
                     end_construct - start_construct)
                     .count()
              << " us." << std::endl;

    // Export Grid Data (Optional)
    // try {
    //     std::string export_grid_file = "../../../../results/" + std::string(RetT::name) + "/" +
    //                                    std::string(scene.name) + " voxel_tree.csv"; // Changed
    //                                    filename slightly
    //     exportVoxelGridData(voxel_grid, export_grid_file);
    // } catch (const std::exception& e) {
    //     std::cerr << "Error exporting voxel grid: " << e.what() << std::endl;
    // }

    if constexpr (to_export) {
        try {
            voxel_grid.export_domains(
                "../../../../results/" + std::string(RetT::name) + "/" + std::string(scene.name) +
                " voxel_tree, true level_max " + std::to_string(scene.level_max) + ", threshold " +
                std::to_string(scene.threshold) + ".csv");
        } catch (const std::exception& e) {
            std::cerr << "Error exporting voxel tree: " << e.what() << std::endl;
        }
    }

    // --- Performance Evaluation Setup ---
    size_t N_x = 500; // Number of points in x direction
    size_t N_y = 500; // Number of points in y direction
    // Adjust N_z if dim == 3
    size_t total_points = N_x * N_y;
    if constexpr (xyz_dim == 3) total_points *= 100; // Example: N_z = 100 if 3D

    double delta_x =
        (scene.domain[0].upper() - scene.domain[0].lower()) / (N_x > 1 ? (N_x - 1) : 1.0);
    double delta_y =
        (scene.domain[1].upper() - scene.domain[1].lower()) / (N_y > 1 ? (N_y - 1) : 1.0);
    // Add delta_z if dim == 3

    std::vector<std::vector<double>> res_matrix_grid; // Only needed if exporting
    if constexpr (xyz_dim == 2) {
        res_matrix_grid.resize(N_y, std::vector<double>(N_x));
    } // Resize only if 2D export needed

    using BuildT = double; // Type for evaluation points

    // --- Warm-up Phase ---
    std::cout << "Running warm-up..." << std::endl;
    size_t warmup_points = std::min((size_t)1000, total_points);
    for (size_t k = 0; k < warmup_points; ++k) {
        size_t rand_i = randomSizeT(N_x);
        size_t rand_j = randomSizeT(N_y);
        // Add rand_k if dim == 3

        // Construct point based on dim
        Eigen::Vector<BuildT, f_dim> xyz = Eigen::Vector<BuildT, f_dim>::Zero();
        xyz[0] = BuildT{scene.domain[0].lower() + rand_i * delta_x};
        if (xyz_dim > 1) xyz[1] = BuildT{scene.domain[1].lower() + rand_j * delta_y};
        // if (xyz_dim > 2) xyz[2] = BuildT{scene.domain[2].lower() + rand_k * delta_z};

        // Get bitmask from grid
        std::vector<uint32_t> bitmask_from_grid;
        try {
            // Construct point for get_bit_mask (needs dim dimensions)
            Eigen::Vector<BuildT, xyz_dim> xyz_for_grid = Eigen::Vector<BuildT, xyz_dim>::Zero();
            for (int d = 0; d < std::min(xyz_dim, f_dim); ++d) xyz_for_grid[d] = xyz[d];
            bitmask_from_grid = voxel_grid.get_bit_mask(xyz_for_grid);
        } catch (const std::out_of_range& oor) {
            // Handle points outside the grid domain if necessary, maybe assign full bitmask
            bitmask_from_grid = scene_fp_expr.full_bitmask();
        }
        [[maybe_unused]] volatile BuildT res_I = scene_fp_expr(xyz, bitmask_from_grid);
    }
    std::cout << "Warm-up complete." << std::endl;

    // --- Timed Evaluation with Averaging and Separate Timers ---
    int num_runs = 5;
    long long total_elapsed_ms = 0;
    long long total_get_bitmask_ns = 0;
    long long total_eval_expr_ns = 0;

    std::cout << "Starting timed evaluation (" << num_runs << " runs)..." << std::endl;

    for (int run = 0; run < num_runs; ++run) {
        long long run_get_bitmask_ns = 0;
        long long run_eval_expr_ns = 0;
        auto start_eval_run = std::chrono::steady_clock::now();

        for (size_t k = 0; k < total_points; ++k) {
            size_t rand_i = randomSizeT(N_x);
            size_t rand_j = randomSizeT(N_y);
            // Add rand_k if dim == 3

            // Construct point based on f_dim for evaluation
            Eigen::Vector<BuildT, f_dim> xyz_for_eval = Eigen::Vector<BuildT, f_dim>::Zero();
            xyz_for_eval[0] = BuildT{scene.domain[0].lower() + rand_i * delta_x};
            if (xyz_dim > 1) xyz_for_eval[1] = BuildT{scene.domain[1].lower() + rand_j * delta_y};
            // if (xyz_dim > 2) xyz_for_eval[2] = BuildT{scene.domain[2].lower() + rand_k *
            // delta_z};

            // Construct point based on xyz_dim for grid lookup
            Eigen::Vector<BuildT, xyz_dim> xyz_for_grid = Eigen::Vector<BuildT, xyz_dim>::Zero();
            for (int d = 0; d < std::min(xyz_dim, f_dim); ++d) xyz_for_grid[d] = xyz_for_eval[d];

            // Time get_bit_mask
            std::vector<uint32_t> bitmask_from_grid;
            auto start_bitmask = std::chrono::steady_clock::now();
            try {
                bitmask_from_grid = voxel_grid.get_bit_mask(xyz_for_grid);
            } catch (const std::out_of_range& oor) {
                bitmask_from_grid = scene_fp_expr.full_bitmask(); // Default if out of bounds
            }
            auto end_bitmask = std::chrono::steady_clock::now();
            run_get_bitmask_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(end_bitmask - start_bitmask)
                    .count();

            // Time scene_fp_expr
            auto start_expr = std::chrono::steady_clock::now();
            BuildT res_I = scene_fp_expr(xyz_for_eval, bitmask_from_grid);
            auto end_expr = std::chrono::steady_clock::now();
            run_eval_expr_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(end_expr - start_expr).count();
        }
        auto end_eval_run = std::chrono::steady_clock::now();
        long long elapsed_ms =
            std::chrono::duration_cast<std::chrono::milliseconds>(end_eval_run - start_eval_run)
                .count();
        // std::cout << "Run " << run + 1 << " total elapsed time: " << elapsed_ms << " ms." <<
        // std::endl;

        if (run > 0) { // Exclude the first run from averaging
            total_elapsed_ms += elapsed_ms;
            total_get_bitmask_ns += run_get_bitmask_ns;
            total_eval_expr_ns += run_eval_expr_ns;
        }
    }

    int timed_runs = std::max(1, num_runs - 1);
    double average_total_time_ms = static_cast<double>(total_elapsed_ms) / timed_runs;
    double avg_bitmask_ns_per_point =
        static_cast<double>(total_get_bitmask_ns) / (total_points * timed_runs);
    double avg_expr_ns_per_point =
        static_cast<double>(total_eval_expr_ns) / (total_points * timed_runs);

    std::cout << "-------------------------------------------" << std::endl;
    std::cout << "Average Total evaluation time (excluding first run): " << average_total_time_ms
              << " ms over " << timed_runs << " runs." << std::endl;
    std::cout << "Average time per point for get_bit_mask(): " << avg_bitmask_ns_per_point / 1000.0
              << " us (" << avg_bitmask_ns_per_point << " ns)" << std::endl;
    std::cout << "Average time per point for scene_fp_expr(): " << avg_expr_ns_per_point / 1000.0
              << " us (" << avg_expr_ns_per_point << " ns)" << std::endl;
    std::cout << "Average total time per point: "
              << avg_expr_ns_per_point + avg_bitmask_ns_per_point << " ns" << std::endl;
    std::cout << "-------------------------------------------" << std::endl;

    std::vector<uint32_t> bitmask = scene_fp_expr.full_bitmask();

    // --- Optional: Export results from a single sequential run (if needed) ---
    if constexpr (to_export && xyz_dim == 2) { // Only export if 2D for this setup
        std::cout << "Running sequential evaluation for export..." << std::endl;
        for (size_t i = 0; i < N_x; ++i) {
            for (size_t j = 0; j < N_y; ++j) {
                // Construct point for eval
                Eigen::Vector<BuildT, f_dim> xyz_for_eval = Eigen::Vector<BuildT, f_dim>::Zero();
                xyz_for_eval[0] = BuildT{scene.domain[0].lower() + i * delta_x};
                xyz_for_eval[1] = BuildT{scene.domain[1].lower() + j * delta_y};

                // Construct point for grid
                Eigen::Vector<BuildT, xyz_dim> xyz_for_grid =
                    Eigen::Vector<BuildT, xyz_dim>::Zero();
                for (int d = 0; d < std::min(xyz_dim, f_dim); ++d)
                    xyz_for_grid[d] = xyz_for_eval[d];

                //  std::vector<uint32_t> bitmask_from_grid = voxel_grid.get_bit_mask(xyz_for_grid);

                //  BuildT res_I = scene_fp_expr(xyz_for_eval, bitmask_from_grid);
                BuildT res_I = scene_fp_expr(xyz_for_eval, bitmask);
                res_matrix_grid[j][i] = (res_I >= 0); // Store boolean result
            }
        }
        std::cout << "Sequential evaluation complete." << std::endl;
        std::string export_sdf_grid_file = "../../../../results/" + std::string(RetT::name) + "/" +
                                           std::string(scene.name) +
                                           ", voxel_grid binary.dat"; // Changed filename
        exportData(
            res_matrix_grid, export_sdf_grid_file, scene.domain[0].lower(), scene.domain[1].lower(),
            delta_x, delta_y);
    } // end if constexpr 2D

    std::cout << "--- VoxelGrid Test End ---" << std::endl;
}

} // namespace geometry_kernel
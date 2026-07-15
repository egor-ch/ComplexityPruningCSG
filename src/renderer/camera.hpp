#ifndef CSGP_SRC_RENDERER_CAMERA_HPP
#define CSGP_SRC_RENDERER_CAMERA_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <numbers>
#include <vector>

#include <Eigen/Dense>

#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/spatial/spatial_params.hpp"
#include "geometry_kernel/spatial/voxel_grid_3d.hpp"
#include "geometry_kernel/spatial/voxel_tree.hpp"

namespace renderer {

struct Viewport {
    double width;
    double height;
};

struct Image {
    size_t width;  // Pixels
    size_t height; // Pixels
};

struct Pixel {
    double width;
    double height;
};

using Color = Eigen::Vector3d;

inline void write_pixel_rgb(std::ofstream& out, const Color& color) {
    double r = color.x();
    double g = color.y();
    double b = color.z();

    // TranslateBy the [0,1] component values to the byte range [0,255].
    size_t rbyte = size_t(255.999 * r);
    size_t gbyte = size_t(255.999 * g);
    size_t bbyte = size_t(255.999 * b);

    // Write out the pixel color components.
    // std::cout << rbyte << ' ' << gbyte << ' ' << bbyte << '\n';
    out << rbyte << ' ' << gbyte << ' ' << bbyte << '\n';
}

void write_pixel_hsl(std::ofstream& out, const Color& color) {
    // Original RGB values in [0,1]
    double h = color.x();
    double s = color.y();
    double l = color.z();

    // Step 3: Convert back to RGB
    double c = (1 - std::abs(2 * l - 1)) * s;
    double x = c * (1 - std::abs(std::fmod(h / 60.0, 2) - 1));
    double m = l - c / 2;

    double r1 = 0, g1 = 0, b1 = 0;

    if (0 <= h && h < 60) {
        r1 = c;
        g1 = x;
        b1 = 0;
    } else if (60 <= h && h < 120) {
        r1 = x;
        g1 = c;
        b1 = 0;
    } else if (120 <= h && h < 180) {
        r1 = 0;
        g1 = c;
        b1 = x;
    } else if (180 <= h && h < 240) {
        r1 = 0;
        g1 = x;
        b1 = c;
    } else if (240 <= h && h < 300) {
        r1 = x;
        g1 = 0;
        b1 = c;
    } else {
        r1 = c;
        g1 = 0;
        b1 = x;
    }

    double r = r1 + m;
    double g = g1 + m;
    double b = b1 + m;

    // Clamp RGB values to [0,1] range
    r = std::clamp(r, 0.0, 1.0);
    g = std::clamp(g, 0.0, 1.0);
    b = std::clamp(b, 0.0, 1.0);

    // TranslateBy to byte range [0,255] and write out
    size_t rbyte = size_t(255.999 * r);
    size_t gbyte = size_t(255.999 * g);
    size_t bbyte = size_t(255.999 * b);

    out << rbyte << ' ' << gbyte << ' ' << bbyte << '\n';
}

class Camera {
public:
    // static constexpr double aspect_ratio_ = 16. / 9.;

    struct RenderProfiling {
        double avg_hit_us_per_pixel;
        double avg_traversal_us_per_ray;
        double avg_bisection_us_per_ray;
        double avg_traversed_voxels_per_ray;
        double avg_bisection_calls_per_ray;
        double avg_iterations_per_ray;
        double ray_complexity_avg;
    };

    Camera(
        const Image& image = {400, 225}, const Viewport& viewport = {1, 1},
        const Eigen::Vector3d& origin = Eigen::Vector3d::Zero(),
        const Eigen::Matrix3d& transform_matrix = Eigen::Matrix3d::Identity())
        : affine_matrix_(Eigen::Matrix4d::Identity()),
          image_(image),
          viewport_(
              {viewport.width, viewport.width * static_cast<double>(image_.height) / image_.width}),
          focal_length_(1.3) {
        affine_matrix_.template topLeftCorner<3, 3>() = transform_matrix;
        affine_matrix_.template block<3, 1>(0, 3) = origin;
    }

    template<
        class RetT, int xyz_dim = 3, int f_dim = 3, geometry_kernel::PruningCriterion pruning_criterion, ShadingMethod shading_method,
        geometry_kernel::RootFindingAlg root_alg,
        geometry_kernel::HitMethod hit_method>
    void render(
        [[maybe_unused]] std::ofstream& csv_out, std::ofstream& image_out, [[maybe_unused]] bool to_export, bool to_export_image,
        geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>& voxel_grid_3d,
        // const geometry_kernel::VoxelGrid3D& voxel_grid_3d,
        const geometry_kernel::FRepExpression<RetT>& expr,
        const geometry_kernel::FRepExpression<double>& expr_f, bool add_shadows,
        RenderProfiling* profiling_out = nullptr,
        const geometry_kernel::RayMarchingParams& marching_params =
            geometry_kernel::RayMarchingParams{}) {
        Eigen::Vector3d top_left_corner = Eigen::Vector3d::UnitX() * (-viewport_.width / 2.) +
                                          Eigen::Vector3d::UnitY() * viewport_.height / 2. -
                                          Eigen::Vector3d::UnitZ() * focal_length_;
        Pixel pixel{
            static_cast<double>(viewport_.width) / image_.width,
            static_cast<double>(viewport_.height) / image_.height};
        Eigen::Vector3d pixel00 = top_left_corner + 0.5 * pixel.width * Eigen::Vector3d::UnitX() -
                                  0.5 * pixel.height * Eigen::Vector3d::UnitY();
        Eigen::Vector3d light_dir = Eigen::Vector3d{0.1, -1, 0.5}.normalized();
        // bool to_add_shadows = true;
        if (to_export_image) {
            image_out << "P3\n" << image_.width << " " << image_.height << "\n255\n";
            // image_out << "P3\n" << 3 << " " << 3 << "\n255\n";
        }
        using VoxelTreeType = geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>;
        using RayHitResult = typename VoxelTreeType::RayHitResult;
        using HitProfiling = typename VoxelTreeType::HitProfiling;

        [[maybe_unused]] std::vector<uint32_t> full_indices;
        if constexpr (hit_method != geometry_kernel::HitMethod::RootFinding) {
            full_indices = expr_f.full_indices();
        }

        auto trace_ray = [&](const renderer::Ray& ray,
                             HitProfiling* profiling) -> RayHitResult {
            if constexpr (hit_method == geometry_kernel::HitMethod::RootFinding) {
                return voxel_grid_3d.template hit<RetT, root_alg, shading_method>(ray, expr, expr_f, profiling);
            } else if constexpr (hit_method == geometry_kernel::HitMethod::SphereTracing) {
                return voxel_grid_3d.template hit_sphere<RetT>(
                    ray, expr_f, profiling, marching_params, &full_indices);
            } else if constexpr (hit_method == geometry_kernel::HitMethod::LipschitzTracing) {
                return voxel_grid_3d.template hit_Lipschitz<RetT>(
                    ray, expr_f, profiling, marching_params, &full_indices);
            } else {
                static_assert(
                    hit_method == geometry_kernel::HitMethod::RootFinding,
                    "Unsupported hit method");
            }
        };

        long long total_elapsed_us = 0;
        long long total_traversal_ns = 0;
        long long total_bisection_ns = 0;
        long long total_traversed_voxels = 0;
        long long total_bisection_calls = 0;
        long long total_root_finding_iterations = 0;
        long long total_ray_complexity = 0;
        for (size_t j = 0; j < image_.height; ++j) {
            for (size_t i = 0; i < image_.width; ++i) {
                // for (size_t j = 701; j < 704; ++j) {
                //     for (size_t i = 555; i < 558; ++i) {
                // out << "P3\n" << 3 << " " << 3 << "\n255\n";
                // for (size_t j = 239; j < 242; ++j) {
                //     for (size_t i = 329; i < 332; ++i) {
                //         size_t rays_num = i + j * image_.width;
                // std::clog << "\rRays remaining: " << image_.height * image_.width - rays_num << '
                // '
                //           << std::flush;
                // std::cout << std::endl << "Ray " << i << " " << j << std::endl;
                Eigen::Vector3d pixel_vec = pixel00 - j * pixel.height * Eigen::Vector3d::UnitY() +
                                            i * pixel.width * Eigen::Vector3d::UnitX();
                const Eigen::Vector3d origin = affine_matrix_.template block<3, 1>(0, 3);
                const Eigen::Vector3d direction =
                    (affine_matrix_ *
                     Eigen::Vector4d{pixel_vec.x(), pixel_vec.y(), pixel_vec.z(), 0})
                        .template head<3>();
                // Shoot a ray from camera and write color to stream output
                renderer::Ray primary_ray{origin, direction};
                if constexpr (hit_method != geometry_kernel::HitMethod::RootFinding) {
                    primary_ray.direction_.normalize();
                }

                HitProfiling profiling{};
                HitProfiling profiling_shadows{};
                auto start_hit = std::chrono::steady_clock::now();
                RayHitResult hit = trace_ray(primary_ray, &profiling);
                Color color;
                bool is_in_shadow = false;
                if (hit.hit) {
                    if (add_shadows) {
                        renderer::Ray shadow_ray{hit.position + 1E-4 * hit.normal, light_dir};
                        if constexpr (hit_method != geometry_kernel::HitMethod::RootFinding) {
                            shadow_ray.direction_.normalize();
                        }
                        RayHitResult shadow_hit = trace_ray(shadow_ray, &profiling_shadows);
                        // std::cout << "HERE 2" << std::endl;
                        if (shadow_hit.hit) {
                            // std::cout << "HERE" << std::endl;
                            is_in_shadow = true;
                        }
                    }
                    Eigen::Vector3d view_dir = -primary_ray.direction_.normalized();
                    if constexpr (shading_method == ShadingMethod::Presentation) {
                        color = shade_surface(
                            hit.material, hit.normal, light_dir, view_dir, is_in_shadow,
                            hit.position, expr_f, voxel_grid_3d);
                    } else {
                        color = hit.normal;
                    }
                    // color = {hit.ray_complexity, profiling.traversed_voxels, hit.leaf_rpn_length};    // For revision plots
                    // std::cout << hit.ray_complexity << std::endl;
                } else {
                    color = Color::Ones();
                    // color = {hit.ray_complexity, profiling.traversed_voxels, 0};   // For revision plots
                }
                auto end_hit = std::chrono::steady_clock::now();
                total_elapsed_us +=
                    std::chrono::duration_cast<std::chrono::microseconds>(end_hit - start_hit)
                        .count();
                total_traversal_ns += profiling.traversal_ns + profiling_shadows.traversal_ns;
                total_bisection_ns += profiling.bisection_ns + profiling_shadows.bisection_ns;
                total_traversed_voxels +=
                    profiling.traversed_voxels + profiling_shadows.traversed_voxels;
                total_bisection_calls +=
                    profiling.bisection_calls + profiling_shadows.bisection_calls;
                total_root_finding_iterations +=
                    profiling.root_finding_iterations + profiling_shadows.root_finding_iterations;
                total_ray_complexity += hit.ray_complexity;
                // std::cout << color.x() << " " << color.y() << " " << color.z() << std::endl;
                if (to_export_image) write_pixel_rgb(image_out, color);
                // write_pixel_hsl(out, voxel_grid_3d.hit(Ray{origin, direction}, expr, expr_f));
            }
        }
        const double total_pixels = static_cast<double>(image_.height) * image_.width;
        double avg_hit_us_per_pixel = static_cast<double>(total_elapsed_us) / total_pixels;
        double avg_traversal_us_per_ray =
            static_cast<double>(total_traversal_ns) / total_pixels / 1000.0;
        double avg_bisection_us_per_ray =
            static_cast<double>(total_bisection_ns) / total_pixels / 1000.0;
        double avg_traversed_voxels_per_ray =
            static_cast<double>(total_traversed_voxels) / total_pixels;
        double avg_bisection_calls_per_ray =
            static_cast<double>(total_bisection_calls) / total_pixels;
        double avg_iterations_per_ray =
            static_cast<double>(total_root_finding_iterations) / total_pixels;
        double ray_complexity_avg = static_cast<double>(total_ray_complexity) / total_pixels;
        if (profiling_out) {
            *profiling_out = RenderProfiling{
                avg_hit_us_per_pixel,         avg_traversal_us_per_ray,    avg_bisection_us_per_ray,
                avg_traversed_voxels_per_ray, avg_bisection_calls_per_ray, avg_iterations_per_ray, ray_complexity_avg};
        } else {
            std::cout << avg_hit_us_per_pixel << std::setw(23) << avg_traversal_us_per_ray
                      << std::setw(20) << avg_bisection_us_per_ray << std::setw(20)
                      << avg_traversed_voxels_per_ray << std::setw(20)
                      << avg_bisection_calls_per_ray << std::endl;
        }
        // std::clog << "\rDone.                 \n";
    }

    template<
        class RetT, int xyz_dim = 3, int f_dim = 3, geometry_kernel::PruningCriterion pruning_criterion,
        geometry_kernel::RootFindingAlg root_alg = geometry_kernel::RootFindingAlg::Bisection,
        geometry_kernel::HitMethod hit_method = geometry_kernel::HitMethod::RootFinding>
    void render_complexity(
        std::ofstream& csv_out,
        geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>& voxel_grid_3d,
        const geometry_kernel::FRepExpression<RetT>& expr,
        const geometry_kernel::FRepExpression<double>& expr_f,
        const geometry_kernel::RayMarchingParams& marching_params =
            geometry_kernel::RayMarchingParams{}) {
        Eigen::Vector3d top_left_corner = Eigen::Vector3d::UnitX() * (-viewport_.width / 2.) +
                                          Eigen::Vector3d::UnitY() * viewport_.height / 2. -
                                          Eigen::Vector3d::UnitZ() * focal_length_;
        Pixel pixel{
            static_cast<double>(viewport_.width) / image_.width,
            static_cast<double>(viewport_.height) / image_.height};
        Eigen::Vector3d pixel00 = top_left_corner + 0.5 * pixel.width * Eigen::Vector3d::UnitX() -
                                  0.5 * pixel.height * Eigen::Vector3d::UnitY();

        using VoxelTreeType = geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>;
        using RayHitResult = typename VoxelTreeType::RayHitResult;
        using HitProfiling = typename VoxelTreeType::HitProfiling;

        [[maybe_unused]] std::vector<uint32_t> full_indices;
        if constexpr (hit_method != geometry_kernel::HitMethod::RootFinding) {
            full_indices = expr_f.full_indices();
        }

        auto trace_ray = [&](const renderer::Ray& ray,
                             HitProfiling* profiling) -> RayHitResult {
            if constexpr (hit_method == geometry_kernel::HitMethod::RootFinding) {
                return voxel_grid_3d.template hit<RetT, root_alg>(ray, expr, expr_f, profiling);
            } else if constexpr (hit_method == geometry_kernel::HitMethod::SphereTracing) {
                return voxel_grid_3d.template hit_sphere<RetT>(
                    ray, expr_f, profiling, marching_params, &full_indices);
            } else if constexpr (hit_method == geometry_kernel::HitMethod::LipschitzTracing) {
                return voxel_grid_3d.template hit_Lipschitz<RetT>(
                    ray, expr_f, profiling, marching_params, &full_indices);
            } else {
                static_assert(
                    hit_method == geometry_kernel::HitMethod::RootFinding,
                    "Unsupported hit method");
            }
        };

        csv_out << "width," << image_.width << ",height," << image_.height << "\n";
        csv_out << "i,j,hit,ray_complexity,traversed_voxels,leaf_rpn_length\n";

        const Eigen::Vector3d origin = affine_matrix_.template block<3, 1>(0, 3);

        for (size_t j = 0; j < image_.height; ++j) {
            for (size_t i = 0; i < image_.width; ++i) {
                Eigen::Vector3d pixel_vec = pixel00 - j * pixel.height * Eigen::Vector3d::UnitY() +
                                            i * pixel.width * Eigen::Vector3d::UnitX();
                const Eigen::Vector3d direction =
                    (affine_matrix_ *
                     Eigen::Vector4d{pixel_vec.x(), pixel_vec.y(), pixel_vec.z(), 0})
                        .template head<3>();
                renderer::Ray primary_ray{origin, direction};
                if constexpr (hit_method != geometry_kernel::HitMethod::RootFinding) {
                    primary_ray.direction_.normalize();
                }

                HitProfiling profiling{};
                RayHitResult hit = trace_ray(primary_ray, &profiling);

                csv_out << i << ',' << j << ',' << (hit.hit ? 1 : 0) << ','
                        << hit.ray_complexity << ',' << profiling.traversed_voxels << ','
                        << (hit.hit ? hit.leaf_rpn_length : 0) << '\n';
            }
        }
    }

    template<class RetT, int xyz_dim = 3, int f_dim = 3, geometry_kernel::PruningCriterion pruning_criterion>
    void render_sphere_tracing(
        std::ofstream& csv_out, std::ofstream& image_out, bool to_export,
        geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>& voxel_tree,
        const geometry_kernel::FRepExpression<RetT, f_dim>& expr_interval,
        const geometry_kernel::FRepExpression<double, f_dim>& expr_f, bool add_shadows = false,
        double max_distance = 100, int max_steps = 2048, double hit_epsilon = 1e-6,
        double normal_epsilon = 1e-5, double min_step = 1e-6) const {
        (void)csv_out;
        (void)to_export;
        (void)expr_interval;

        Eigen::Vector3d top_left_corner = Eigen::Vector3d::UnitX() * (-viewport_.width / 2.) +
                                          Eigen::Vector3d::UnitY() * viewport_.height / 2. -
                                          Eigen::Vector3d::UnitZ() * focal_length_;
        Pixel pixel{
            static_cast<double>(viewport_.width) / image_.width,
            static_cast<double>(viewport_.height) / image_.height};
        Eigen::Vector3d pixel00 = top_left_corner + 0.5 * pixel.width * Eigen::Vector3d::UnitX() -
                                  0.5 * pixel.height * Eigen::Vector3d::UnitY();

        image_out << "P3\n" << image_.width << " " << image_.height << "\n255\n";

        const Eigen::Vector3d origin = affine_matrix_.template block<3, 1>(0, 3);
        const Eigen::Vector3d light_dir = Eigen::Vector3d{0.1, -1.0, 0.5}.normalized();
        const std::vector<uint32_t> full_indices = expr_f.full_indices();
        const geometry_kernel::RayMarchingParams params{
            max_distance, max_steps, hit_epsilon, normal_epsilon, min_step};

        using VoxelTreeType = geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>;
        using HitProfiling = typename VoxelTreeType::HitProfiling;
        using RayHitResult = typename VoxelTreeType::RayHitResult;

        constexpr double kShadowBias = 1e-4;

        auto trace = [&](const renderer::Ray& ray, HitProfiling* profiling) -> RayHitResult {
            return voxel_tree.template hit_sphere<RetT>(
                ray, expr_f, profiling, params, &full_indices);
        };

        long long total_steps = 0;
        double total_travel = 0.0;
        int hit_count = 0;
        long long total_trace_ns = 0;

        for (size_t j = 0; j < image_.height; ++j) {
            for (size_t i = 0; i < image_.width; ++i) {
                Eigen::Vector3d pixel_vec = pixel00 - j * pixel.height * Eigen::Vector3d::UnitY() +
                                            i * pixel.width * Eigen::Vector3d::UnitX();
                Eigen::Vector3d direction =
                    (affine_matrix_ *
                     Eigen::Vector4d{pixel_vec.x(), pixel_vec.y(), pixel_vec.z(), 0})
                        .template head<3>()
                        .normalized();

                HitProfiling profiling{};
                RayHitResult trace_result = trace(renderer::Ray{origin, direction}, &profiling);
                total_trace_ns += profiling.traversal_ns;
                total_steps += profiling.root_finding_iterations;
                total_travel += std::min(trace_result.distance, max_distance);

                Color pixel_color;
                if (trace_result.hit) {
                    ++hit_count;
                    const Eigen::Vector3d view_dir = -direction;
                    bool is_in_shadow = false;
                    if (add_shadows) {
                        RayHitResult shadow_trace = trace(
                            renderer::Ray{trace_result.position + trace_result.normal * kShadowBias,
                                          light_dir},
                            nullptr);
                        is_in_shadow = shadow_trace.hit;
                    }
                    pixel_color = shade_surface(
                        trace_result.material, trace_result.normal, light_dir, view_dir,
                        is_in_shadow, trace_result.position, expr_f);
                } else {
                    pixel_color = Color::Ones() * 0.9;
                }

                write_pixel_rgb(image_out, pixel_color);
            }
        }

        const double total_pixels = static_cast<double>(image_.height) * image_.width;
        double avg_steps = static_cast<double>(total_steps) / total_pixels;
        double avg_travel = total_travel / total_pixels;
        double hit_ratio = static_cast<double>(hit_count) / total_pixels;
        double avg_trace_us = static_cast<double>(total_trace_ns) / total_pixels / 1000.0;

        std::cout << "Sphere tracing stats -> avg steps: " << avg_steps
                  << ", avg travel: " << avg_travel << ", hit ratio: " << hit_ratio
                  << ", avg trace time (us): " << avg_trace_us << std::endl;
    }

    template<int xyz_dim, int f_dim, geometry_kernel::PruningCriterion pruning_criterion>
    Color shade_surface(
        const geometry_kernel::Material& material, const Eigen::Vector3d& normal,
        const Eigen::Vector3d& light_dir,
        const Eigen::Vector3d& view_dir, bool in_shadow,
        const Eigen::Vector3d& position,
        const geometry_kernel::FRepExpression<double>& expr_f, 
        geometry_kernel::VoxelTree<xyz_dim, f_dim, pruning_criterion>& voxel_grid_3d) const {
        // SDF-based ambient occlusion (Inigo Quilez). March a few samples along
        // the outward normal: with no nearby geometry the distance to the
        // surface equals h, so (h - d) stays near zero; nearby occluders make d
        // smaller and raise the occlusion. The F-rep here is positive inside and
        // negative outside, so the free-space distance is d = -sdf.
        constexpr int kSamples = 20;
        constexpr double kStrength = 7.0;  // overall occlusion strength

        const Eigen::Vector3d unit_normal = normal.normalized();
        const std::vector<uint32_t> full_indices = expr_f.full_indices();

        double occlusion = 0.0;
        double scale = 1.0;
        for (int i = 0; i < kSamples; ++i) {
            const double h = 0.01 + 0.12 * static_cast<double>(i) / 19.0;
            const std::vector<uint32_t>& indices = voxel_grid_3d.get_indices(position + h * unit_normal);
            const double dist = -expr_f.eval_optimal(position + h * unit_normal, indices);
            occlusion += (h - dist) * scale;
            scale *= 0.7;
        }

        const double ao = std::clamp(1.0 - kStrength * occlusion, 0.0, 1.0);

        // Option 1: AO modulates only the ambient (indirect) term, while the
        // direct diffuse + specular terms reveal surface shape so open convex
        // regions are no longer flat. Direct light is gated by shadows.
        static const Color kLightIntensity{0.8, 0.8, 0.8};
        const Eigen::Vector3d unit_light = light_dir.normalized();
        const Eigen::Vector3d unit_view = view_dir.normalized();
        const Eigen::Vector3d reflect_light_dir =
            2.0 * unit_light.dot(unit_normal) * unit_normal - unit_light;

        const Color ambient =
            material.k_a * ao * material.color_base.cwiseProduct(material.I_a);
        const Color diffuse =
            material.k_d * material.color_base.cwiseProduct(kLightIntensity) *
            std::max(unit_normal.dot(unit_light), 0.0);
        const Color specular =
            material.k_s * material.color_spec.cwiseProduct(kLightIntensity) *
            std::pow(std::max(reflect_light_dir.dot(unit_view), 0.0), material.shininess);

        const double shadow_factor = in_shadow ? 0.0 : 1.0;
        Color shaded = ambient + (diffuse + specular) * shadow_factor;
        return shaded.cwiseMax(0.0).cwiseMin(1.0);
    }

    void rotate(const Eigen::Vector3d& axis, double angle) {
        Eigen::Matrix4d transform_matrix = Eigen::Matrix4d::Zero();
        // axis /= axis.norm();
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                // Rodrigues' rotation formula
                if (j == k) {
                    transform_matrix(j, k) =
                        std::pow(std::cos(angle / 2), 2) +
                        std::pow(std::sin(angle / 2), 2) * (2. * pow(axis(j), 2) - 1);
                } else {
                    double temp = 0;
                    for (int l = 0; l < 3; ++l)
                        temp += arithmetic::detail::LC_sym(j, k, l) * axis(l);
                    transform_matrix(j, k) =
                        2. * axis(j) * axis(k) * std::pow(std::sin(angle / 2), 2) -
                        std::sin(angle) * temp;
                }
            }
        }
        transform_matrix(3, 3) = 1;
        affine_matrix_ = transform_matrix * affine_matrix_;
    }

    void translate(const Eigen::Vector3d& translation_vec) {
        Eigen::Matrix4d translation_matrix = Eigen::Matrix4d::Identity();
        translation_matrix.template block<3, 1>(0, 3) = translation_vec;
        affine_matrix_ = translation_matrix * affine_matrix_;
    }

    // void look_from(const Eigen::Vector3d& loc) {
    //     affine_matrix_.template block<3, 1>(0, 3) = loc;
    // }

    // void look_at(const Eigen::Vector3d& loc) {
    //     Eigen::Vector3d camera_loc = affine_matrix_.template block<3, 1>(0, 3);
    //     Eigen::Vector3d new_Z_unit = (camera_loc - loc).normalized();
    //     translate(-camera_loc);
    //     // std::cout << affine_matrix_ << std::endl;
    //     double angle = std::acos(Eigen::Vector3d::UnitZ().dot(new_Z_unit));
    //     // std::cout << angle << std::endl;
    //     rotate((Eigen::Vector3d::UnitZ().cross(new_Z_unit)).normalized(), angle);
    //     // std::cout << affine_matrix_ << std::endl;
    //     translate(camera_loc);
    // }

private:
    Eigen::Matrix4d affine_matrix_; // Camera direction is -z
    Image image_;
    Viewport viewport_;
    double focal_length_;
};
} // namespace renderer

#endif // CSGP_SRC_RENDERER_CAMERA_HPP

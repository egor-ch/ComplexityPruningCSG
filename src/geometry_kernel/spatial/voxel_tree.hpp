#ifndef CSGP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_TREE_HPP
#define CSGP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_TREE_HPP

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <numbers>
#include <random>
#include <stack>
#include <vector>

#include "container/orth/node_stores.hpp" // for StdDeque
#include "container/orth/tree.hpp"        // for OrthTree

#include "geometry_kernel/frep/expression.hpp"
#include "renderer/ray.hpp"
#include "renderer/shading.hpp"
#include "spatial_params.hpp"

namespace geometry_kernel {

// All algorithms are stack-based
enum class RootFindingAlg {
    // Interval modification of bisection
    Bisection,
    // Modification of Regula falsi for finding first root of increasing function
    RegulaFalsiNew,
    // Modification of ITP method for finding first root of increasing function
    ITP
};

enum class HitMethod { RootFinding, SphereTracing, LipschitzTracing };

// enum class PruningCriterion { Boolean, Keeter, Lipschitz };

struct RayMarchingParams {
    double max_distance = 100.0;
    int max_steps = 5048;
    double hit_epsilon = 1e-7;
    double normal_epsilon = 1e-5;
    double min_step = 1e-10;
};

// constexpr std::array<std::array<int, 3>, 8> Lipschitz_table = {
//     {},
//     {},
//     {},
//     {},

// }

template<int dim, int f_dim, PruningCriterion pruning_criterion>
    requires(f_dim >= dim)
class VoxelTree {
public:
    struct HitProfiling {
        long long traversal_ns = 0;
        long long bisection_ns = 0;
        int traversed_voxels = 0;
        int bisection_calls = 0;
        int root_finding_iterations = 0;
    };

    struct RayHitResult {
        bool hit = false;
        double distance = std::numeric_limits<double>::infinity();
        XYZ<double> position = XYZ<double>::Zero();
        XYZ<double> normal = [] {
            XYZ<double> n = XYZ<double>::Zero();
            if constexpr (dim > 0) {
                n[dim - 1] = 1.0;
            }
            return n;
        }();
        int traversed_voxels = 0;
        int leaf_level = 0;
        int leaf_rpn_length = 0;
        double entry_distance = 0.0;
        double exit_distance = 0.0;
        Material material;
        int ray_complexity = 0;    // For revision of paper. Equal to sum of RPN lengths of traversed voxels.
    };

    enum class CompressionMode { Bitmask, Indices };

    VoxelTree() = default;

    CompressionMode compression_mode() const { return compression_mode_; }

    template<class RetT>
    VoxelTree(
        Domain<dim> domain, unsigned level_max, int threshold,
        const FRepExpression<RetT, f_dim>& expr, const FRepExpression<double, f_dim>& expr_f,
        CompressionMode compression_mode = CompressionMode::Indices)
        : domain_(domain),
          level_max_(level_max),
          threshold_(threshold),
          compression_mode_(compression_mode),
          voxel_size_(domain_.unaryExpr([level_max](DomainRetT axis_interval) {
              return axis_interval.radius() * 2. / (1U << level_max);
          })),
          voxel_tree_(wlt::OrthTree<dim, wlt::orth_node_store::StdDeque>(level_max)) {
        rpn_size_ = expr.rpn().size();
        wlt::VoxelNode<dim>* root = voxel_tree_.root();

        // if (is_Lipschitz) {
        //     root->indices = expr_f.full_indices();
        //     root->rpn_length = static_cast<int>(root->indices.size());
        //     root->parents = expr_f.global_parents();

        //     deep_refine_Lipschitz(voxel_tree_.root(), expr_f);
        // } else 
        // if (useKeeterPruning) {
        //     root->indices = expr.full_indices();
        //     root->rpn_length = static_cast<int>(root->indices.size());
        //     root->parents = expr.global_parents();
        //     deep_refine_Keeter(voxel_tree_.root(), expr);
        // } else {
        if (compression_mode_ == CompressionMode::Bitmask) {
            root->bit_mask = expr.full_bitmask();
            root->rpn_length = static_cast<int>(expr.count(root->bit_mask));
        } else {
            root->indices = expr.full_indices();
            root->rpn_length = static_cast<int>(root->indices.size());
        }
        deep_refine(voxel_tree_.root(), expr, expr_f);
        // }

        // if (compression_mode_ == CompressionMode::Bitmask) {
        //     optimize_compression(expr.rpn().size());
        // }
    }

    template<class RetT>
    void deep_refine(wlt::VoxelNode<dim>* node, const FRepExpression<RetT, f_dim>& expr, const FRepExpression<double, f_dim>& expr_f) {
        Domain<f_dim, RetT> domain;
        if constexpr (f_dim == dim) {
            domain = voxel_domain<RetT>(node, true);
        } else {
            Domain<dim, RetT> domain_t = voxel_domain<RetT>(node, true);
            domain.template head<dim>() = domain_t;
            domain.template tail<f_dim - dim>() =
                Eigen::Matrix<RetT, f_dim - dim, 1>::Constant(RetT{0});
        }
        if constexpr (pruning_criterion == PruningCriterion::Lipschitz) {  
            const XYZ<double, dim> p = domain.unaryExpr([](const arithmetic::SimpleIF& axis_interval) {
                return axis_interval.lower() + axis_interval.radius();
            });

            const XYZ<double, dim> vr = domain.unaryExpr(
                [](const arithmetic::SimpleIF& axis_interval) { return axis_interval.radius(); });

            const double R = sqrt(std::inner_product(vr.begin(), vr.end(), vr.begin(), 0.));      
            if (compression_mode_ == CompressionMode::Bitmask) {
                node->bit_mask = expr_f.prune(p, R, node->bit_mask);
                node->rpn_length = static_cast<int>(expr_f.count(node->bit_mask));
            } else {
                node->indices = expr_f.prune_indices(p, R, node->indices);
                node->rpn_length = static_cast<int>(node->indices.size());
                // release_node_bitmask(node);
            }
        } else {
            if (compression_mode_ == CompressionMode::Bitmask) {
                node->bit_mask = expr.template prune<pruning_criterion>(domain, node->bit_mask);
                node->rpn_length = static_cast<int>(expr.count(node->bit_mask));
            } else {
                node->indices = expr.template prune_indices<pruning_criterion>(domain, node->indices);
                node->rpn_length = static_cast<int>(node->indices.size());
                // if (node->rpn_length == 0) {
                //     std::cout << "HERE ERROR 1" << std::endl;
                // }
                // release_node_bitmask(node);
            }
        }

        if (node->level >= level_max_) {
            // if (node->rpn_length > 1) std::cout << "HERE" << std::endl;
            return;
        }
        if (node->rpn_length > threshold_) {
            std::vector<wlt::VoxelNode<dim>*> new_nodes = voxel_tree_.refine(node->ijk);
            std::for_each(
                new_nodes.begin(), new_nodes.end(),
                [this, &expr, &expr_f](wlt::VoxelNode<dim>* new_node) { deep_refine(new_node, expr, expr_f); });
            if (compression_mode_ == CompressionMode::Indices) {
                std::vector<uint32_t>().swap(node->indices);
            }
            // if (compression_mode_ == CompressionMode::Bitmask) release_node_bitmask(node);
        }
    }

    // Used for Lipschitz pruning only. Refinement proceeds until the finest resolution.
    // void deep_refine_Lipschitz(
    //     wlt::VoxelNode<dim>* node, const FRepExpression<double, f_dim>& expr_f) {
    //     // std::cout << "p = " << p << std::endl;
    //     // std::cout << "R = " << R << std::endl << std::endl;
    //     Domain<f_dim> domain;
    //     if constexpr (f_dim == dim) {
    //         domain = voxel_domain(node, true);
    //     } else {
    //         Domain<dim> domain_t = voxel_domain(node, true);
    //         domain.template head<dim>() = domain_t;
    //         domain.template tail<f_dim - dim>() =
    //             Eigen::Matrix<DomainRetT, f_dim - dim, 1>::Constant(DomainRetT{0});
    //     }
    //     // std::cout << "HERE Lipschitz" << std::endl;
    //     expr_f.prune_Lipschitz(domain, node->indices, node->parents, node->far_field_value);
    //     node->rpn_length = static_cast<int>(node->indices.size());
    //     // release_node_bitmask(node);

    //     if (node->level >= level_max_) {
    //         // if (node->rpn_length > 1) std::cout << "HERE" << std::endl;
    //         return;
    //     }

    //     if (node->rpn_length > threshold_) {
    //         std::vector<wlt::VoxelNode<dim>*> new_nodes = voxel_tree_.refine(node->ijk);
    //         // uint32_t i = 0;
    //         // Only works for cubic voxels in 3D
    //         // const double R_new = R / 2.;
    //         // const double new_side = R / sqrt(3)
    //         std::for_each(
    //             new_nodes.begin(), new_nodes.end(), [this, &expr_f](wlt::VoxelNode<dim>* new_node) {
    //                 // XYZ<double, dim> p_new = p + XYZ<double, dim>::Ones() * (-2 * R_new /
    //                 // sqrt(3)); for (uint32_t j : {0, 1, 2}) {
    //                 //     p_new[j] += (i >> j) % 2 * (2 * R) / sqrt(3);
    //                 // }
    //                 deep_refine_Lipschitz(new_node, expr_f);
    //                 // i++;
    //             });
    //         std::vector<uint32_t>().swap(node->indices);
    //         std::vector<uint32_t>().swap(node->parents);
    //     }
    //     // if (compression_mode_ == CompressionMode::Bitmask) release_node_bitmask(node);
    // }

    // Used for Keeter pruning only. Refinement proceeds until the finest resolution. Two pass Keeter pruning on the base of Lipschitz pruning.
    // template<class RetT>
    // void deep_refine_Keeter(
    //     wlt::VoxelNode<dim>* node, const FRepExpression<RetT, f_dim>& expr) {
    //     // std::cout << "p = " << p << std::endl;
    //     // std::cout << "R = " << R << std::endl << std::endl;
    //     // Domain<f_dim> domain;
    //     // if constexpr (f_dim == dim) {
    //     //     domain = voxel_domain(node, false);
    //     // } else {
    //     //     Domain<dim> domain_t = voxel_domain(node, false);
    //     //     domain.template head<dim>() = domain_t;
    //     //     domain.template tail<f_dim - dim>() =
    //     //         Eigen::Matrix<DomainRetT, f_dim - dim, 1>::Constant(DomainRetT{0});
    //     // }
    //     Domain<f_dim, RetT> domain;
    //     if constexpr (f_dim == dim) {
    //         domain = voxel_domain<RetT>(node, true);
    //     } else {
    //         Domain<dim, RetT> domain_t = voxel_domain<RetT>(node, true);
    //         domain.template head<dim>() = domain_t;
    //         domain.template tail<f_dim - dim>() =
    //             Eigen::Matrix<RetT, f_dim - dim, 1>::Constant(RetT{0});
    //     }
    //     // std::cout << "HERE Lipschitz" << std::endl;
    //     expr.prune_Keeter(domain, node->indices, node->parents, node->far_field_value);
    //     node->rpn_length = static_cast<int>(node->indices.size());
    //     // release_node_bitmask(node);

    //     if (node->level >= level_max_) {
    //         // if (node->rpn_length > 1) std::cout << "HERE" << std::endl;
    //         return;
    //     }

    //     if (node->rpn_length > threshold_) {
    //         std::vector<wlt::VoxelNode<dim>*> new_nodes = voxel_tree_.refine(node->ijk);
    //         // uint32_t i = 0;
    //         // Only works for cubic voxels in 3D
    //         // const double R_new = R / 2.;
    //         // const double new_side = R / sqrt(3)
    //         std::for_each(
    //             new_nodes.begin(), new_nodes.end(), [this, &expr](wlt::VoxelNode<dim>* new_node) {
    //                 // XYZ<double, dim> p_new = p + XYZ<double, dim>::Ones() * (-2 * R_new /
    //                 // sqrt(3)); for (uint32_t j : {0, 1, 2}) {
    //                 //     p_new[j] += (i >> j) % 2 * (2 * R) / sqrt(3);
    //                 // }
    //                 deep_refine_Keeter(new_node, expr);
    //                 // i++;
    //             });
    //         std::vector<uint32_t>().swap(node->indices);
    //         std::vector<uint32_t>().swap(node->parents);
    //     }
    //     // if (compression_mode_ == CompressionMode::Bitmask) release_node_bitmask(node);
    // }

    std::vector<wlt::VoxelNode<dim>*> take_all_voxel_leaves() const {
        return voxel_tree_.take_all_leaves();
    }

    std::vector<wlt::VoxelNode<dim>*> take_all_voxel_nodes() const {
        return voxel_tree_.take_all_nodes();
    }

    std::vector<Domain<dim>> take_all_voxel_domains() const {
        std::vector<wlt::VoxelNode<dim>*> voxel_nodes = take_all_voxel_leaves();
        std::vector<Domain<dim>> voxel_domains(voxel_nodes.size());
        std::transform(
            voxel_nodes.begin(), voxel_nodes.end(), voxel_domains.begin(),
            [this](wlt::VoxelNode<dim>* node) { return voxel_domain(node); });
        return voxel_domains;
    }

    template<class RetT = DomainRetT>
    Domain<dim, RetT> voxel_domain(const wlt::VoxelNode<dim>* node, bool oversized = false) const {
        Eigen::Vector<double, dim> domain_lower =
            domain_.unaryExpr(
                [](const DomainRetT& axis_interval) { return axis_interval.lower(); }) +
            node->ijk.template cast<double>().cwiseProduct(voxel_size_);

        Eigen::Vector<double, dim> domain_size = voxel_size_ * (1 << (level_max_ - node->level));

        Domain<dim, RetT> voxel_domain;

        for (Eigen::Index i = 0; i < dim; ++i) {
            voxel_domain[i] = RetT{arithmetic::IntervalParams{
                domain_lower[i] - (oversized ? domain_size[i] / 1000. : 0),
                domain_lower[i] + domain_size[i] + (oversized ? domain_size[i] / 1000. : 0),
                static_cast<size_t>(i + 1)}};
        }
        // std::transform(
        //     domain_lower.begin(), domain_lower.end(), domain_size.begin(), voxel_domain.begin(),
        //     [](double lower, double size) { return RetT{lower, lower + size}; });

        return voxel_domain;
    }

    const std::vector<uint32_t>& get_bit_mask(const Eigen::Vector<double, dim>& xyz) const {
        const wlt::VoxelNode<dim>* node = voxel_tree_.find(ijk_from_xyz(xyz), level_max_);
        // if (!node) {
        //     static const std::vector<uint32_t> empty;
        //     return empty;
        // }
        if (compression_mode_ == CompressionMode::Indices) {
            // static const std::vector<uint32_t> empty;
            // return empty;
            // ensure_bitmask_synced(node);
        }
        return node->bit_mask;
    }

    const wlt::VoxelNode<dim>* get_voxel_node(const Eigen::Vector<double, dim>& xyz) const {
        return voxel_tree_.find(ijk_from_xyz(xyz), level_max_);
    }

    const std::vector<uint32_t>& get_indices(const Eigen::Vector<double, dim>& xyz) const {
        return voxel_tree_.find(ijk_from_xyz(xyz), level_max_)->indices;
    }

    double get_far_field_value(const Eigen::Vector<double, dim>& xyz) const {
        return voxel_tree_.find(ijk_from_xyz(xyz), level_max_)->far_field_value;
    }

    template<class RetT>
    RayHitResult hit_sphere(
        const renderer::Ray& ray, const FRepExpression<double, f_dim>& expr_f,
        HitProfiling* profiling = nullptr, const RayMarchingParams& params = RayMarchingParams{},
        const std::vector<uint32_t>* full_indices_override = nullptr) const {
        // auto profiling_start = std::chrono::steady_clock::now();
        RayHitResult result;

        const std::vector<uint32_t>& full_indices =
            full_indices_override ? *full_indices_override : expr_f.full_indices();

        Eigen::Vector3d position = ray.origin_;
        double travel = 0.0;
        bool hit = false;
        int steps = 0;

        for (; steps < params.max_steps && travel <= params.max_distance; ++steps) {
            const double sdf = expr_f.eval_optimal(position, full_indices);
            if (std::abs(sdf) < params.hit_epsilon) {
                hit = true;
                break;
            }
            const double step_size = std::max(std::abs(sdf), params.min_step);
            travel += step_size;
            position = ray.origin_ + ray.direction_ * travel;
        }

        result.distance = travel;
        result.entry_distance = 0.0;
        result.exit_distance = travel;
        result.traversed_voxels = 0;

        if (hit) {
            result.hit = true;
            result.position = position;
            result.material = expr_f.eval_material(position, full_indices);

            auto evaluate = [&](const Eigen::Vector3d& p) {
                return expr_f.eval_optimal(p, full_indices);
            };

            Eigen::Vector3d grad{
                evaluate(position + Eigen::Vector3d{params.normal_epsilon, 0.0, 0.0}) -
                    evaluate(position - Eigen::Vector3d{params.normal_epsilon, 0.0, 0.0}),
                evaluate(position + Eigen::Vector3d{0.0, params.normal_epsilon, 0.0}) -
                    evaluate(position - Eigen::Vector3d{0.0, params.normal_epsilon, 0.0}),
                evaluate(position + Eigen::Vector3d{0.0, 0.0, params.normal_epsilon}) -
                    evaluate(position - Eigen::Vector3d{0.0, 0.0, params.normal_epsilon})};

            if (grad.isZero(1e-12)) {
                grad = Eigen::Vector3d{0.0, -1.0, 0.0};
            }
            result.normal = (-grad).normalized();
        }

        if (profiling) {
            profiling->traversal_ns = 0;
            profiling->bisection_ns = 0;
            profiling->traversed_voxels = 0;
            profiling->bisection_calls = 0;
            profiling->root_finding_iterations = steps;
        }

        return result;
    }

    template<class RetT>
        requires(dim == 3 && f_dim == 3)
    RayHitResult hit_Lipschitz(
        const renderer::Ray& ray, const FRepExpression<double, f_dim>& expr_f,
        HitProfiling* profiling = nullptr, const RayMarchingParams& params = RayMarchingParams{},
        const std::vector<uint32_t>* full_indices_override = nullptr) const {
        // auto profiling_start = std::chrono::steady_clock::now();
        RayHitResult result;

        const std::vector<uint32_t>& full_indices =
            full_indices_override ? *full_indices_override : expr_f.full_indices();

        DomainRetT root_t = voxel_t(voxel_tree_.root(), ray, 0);
        if (root_t.radius() < std::numeric_limits<double>::epsilon() || root_t.upper() < 0)
            return result;
        double travel = std::max(0.0, root_t.lower() + params.hit_epsilon);
        Eigen::Vector3d position = ray.origin_ + ray.direction_ * travel;
        // std::clog << root_t << " " << travel << std::endl;
        bool hit = false;
        int steps = 0;
        const wlt::VoxelNode<dim>* hit_leaf;
        for (; steps < params.max_steps && travel <= std::min(params.max_distance, root_t.upper());
             ++steps) {
            const wlt::VoxelNode<dim>* node_ptr = get_voxel_node(position);
            const auto& node_indices = node_ptr->indices;
            // std::cout << node_indices.size() << " ";
            double sdf = 0.0;
            if (node_indices.empty()) {
                sdf = get_far_field_value(position);
                // std::clog << "far_field : " << sdf << std::endl;
            } else {
                result.ray_complexity += node_ptr->rpn_length;
                sdf = expr_f.eval_optimal(position, node_indices);
                // std::clog << "near_field : " << sdf << ", indices_size : " << node_indices.size()
                        //   << std::endl;
            }
            if (std::abs(sdf) < params.hit_epsilon) {
                hit = true;
                hit_leaf = node_ptr;
                break;
            }
            const double step_size = std::max(std::abs(sdf), params.min_step);
            travel += step_size;
            position = ray.origin_ + ray.direction_ * travel;
        }

        result.distance = travel;
        result.entry_distance = 0.0;
        result.exit_distance = travel;
        result.traversed_voxels = steps;

        if (hit) {
            result.hit = true;
            result.position = position;

            const std::vector<uint32_t>& indices_at_hit = get_indices(position);
            const std::vector<uint32_t>& indices_to_use =
                indices_at_hit.empty() ? full_indices : indices_at_hit;

            auto evaluate = [&](const Eigen::Vector3d& p) {
                return expr_f.eval_optimal(p, indices_to_use);
            };

            Eigen::Vector3d grad{
                evaluate(position + Eigen::Vector3d{params.normal_epsilon, 0.0, 0.0}) -
                    evaluate(position - Eigen::Vector3d{params.normal_epsilon, 0.0, 0.0}),
                evaluate(position + Eigen::Vector3d{0.0, params.normal_epsilon, 0.0}) -
                    evaluate(position - Eigen::Vector3d{0.0, params.normal_epsilon, 0.0}),
                evaluate(position + Eigen::Vector3d{0.0, 0.0, params.normal_epsilon}) -
                    evaluate(position - Eigen::Vector3d{0.0, 0.0, params.normal_epsilon})};

            if (grad.isZero(1e-12)) {
                grad = Eigen::Vector3d{0.0, -1.0, 0.0};
            }

            result.normal = (-grad).normalized();
            result.material = expr_f.eval_material(position, indices_to_use);
            result.leaf_level = hit_leaf->level;
            result.leaf_rpn_length = hit_leaf->rpn_length;
        }

        if (profiling) {
            profiling->traversal_ns = 0;
            profiling->bisection_ns = 0;
            profiling->traversed_voxels = steps;
            profiling->bisection_calls = 0;
            profiling->root_finding_iterations = steps;
        }

        return result; 
    }

    template<class RetT, RootFindingAlg alg, renderer::ShadingMethod shading_method>
    RayHitResult hit(
        const renderer::Ray& ray, const FRepExpression<RetT, f_dim>& expr,
        const FRepExpression<double, f_dim>& expr_f, HitProfiling* profiling = nullptr) {
        // std::chrono::nanoseconds traversal_elapsed = std::chrono::nanoseconds::zero();
        // std::chrono::nanoseconds bisection_elapsed = std::chrono::nanoseconds::zero();
        int bisection_calls = 0;
        int num_trav_voxels = 0;
        int root_finding_iterations = 0;

        RayHitResult ray_result;

        auto finish_result = [&](RayHitResult result) {
            if (profiling) {
                // profiling->traversal_ns = traversal_elapsed.count();
                // profiling->bisection_ns = bisection_elapsed.count();
                profiling->traversed_voxels = num_trav_voxels;
                profiling->bisection_calls = bisection_calls;
                profiling->root_finding_iterations = root_finding_iterations;
            }
            return result;
        };

        auto find_root = [&]<class IntervalEvaluator, class DoubleEvaluator>(
                             IntervalEvaluator&& eval_interval, DoubleEvaluator&& eval_double,
                             const renderer::Ray& ray, const DomainRetT& t, double eps,
                             int* root_finding_iterations = nullptr) {
            if constexpr (alg == RootFindingAlg::Bisection) {
                return find_t_root_interval_bisection<RetT>(
                    eval_interval, eval_double, ray, t, eps, root_finding_iterations);
            } else if (alg == RootFindingAlg::RegulaFalsiNew) {
                return find_t_root_interval_falsi_new<RetT>(
                    eval_interval, eval_double, ray, t, eps, root_finding_iterations);
            } else if (alg == RootFindingAlg::ITP) {
                return find_t_root_interval_itp<RetT>(
                    eval_interval, eval_double, ray, t, eps, root_finding_iterations);
            }
        };

        // TODO: Change to SimpleIF for better performance
        DomainRetT t_x = (domain_.x() - ray.origin_.x()) / ray.direction_.x();
        if (std::isnan(t_x.lower()) && std::isnan(t_x.upper()))
            t_x = DomainRetT{
                -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
        DomainRetT t_y = (domain_.y() - ray.origin_.y()) / ray.direction_.y();
        if (std::isnan(t_y.lower()) && std::isnan(t_y.upper()))
            t_y = DomainRetT{
                -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
        DomainRetT t_z = (domain_.z() - ray.origin_.z()) / ray.direction_.z();
        if (std::isnan(t_z.lower()) && std::isnan(t_z.upper()))
            t_z = DomainRetT{
                -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
        const double eps = 1E-4;
        t_x = DomainRetT{t_x.lower() - eps, t_x.upper() + eps};
        t_y = DomainRetT{t_y.lower() - eps, t_y.upper() + eps};
        t_z = DomainRetT{t_z.lower() - eps, t_z.upper() + eps};
        // t_x.upper() += eps;
        // t_y.lower() -= eps;
        // t_y.upper() += eps;
        // t_z.lower() -= eps;
        // t_z.upper() += eps;

        DomainRetT t = {
            std::max(t_x.lower(), std::max(t_y.lower(), std::max(t_z.lower(), 0.))),
            std::min(t_x.upper(), std::min(t_y.upper(), t_z.upper()))};
        // std::cout << domain_.x() << " " << domain_.y() << " " << domain_.z() << std::endl;
        // std::cout << t_x << " " << t_y << " " << t_z << std::endl;
        // if (boost::numeric::empty(t) || t.upper() < 0) return finish_result(ray_result);
        if (t.radius() < std::numeric_limits<double>::epsilon() || t.upper() < 0)
            return finish_result(ray_result);
        renderer::Ray reversed_ray{ray.origin_, -ray.direction_};
        Eigen::Vector3d reversed_step = {
            (reversed_ray.direction_.x() >= 0) * 2. - 1,
            (reversed_ray.direction_.y() >= 0) * 2. - 1,
            (reversed_ray.direction_.z() >= 0) * 2. - 1};
        // std::stack<wlt::OrthNode<dim>*> traversal_stack;
        std::vector<wlt::OrthNode<dim>*> traversal_stack;
        traversal_stack.push_back(voxel_tree_.root());
        double t_root;
        bool root_found = false;
        wlt::OrthNode<dim>* hit_leaf = nullptr;
        while (traversal_stack.size() != 0 && !root_found) {
            // const auto iteration_start = std::chrono::steady_clock::now();
            // std::chrono::nanoseconds iteration_bisection = std::chrono::nanoseconds::zero();
            wlt::OrthNode<dim>* node_ptr = traversal_stack.back();
            // std::cout << "IJK: " << node_ptr->ijk << std::endl;
            // std::cout << "Leaf: " << node_ptr->is_leaf << std::endl;
            traversal_stack.pop_back();
            if (node_ptr->is_leaf) {
                ++num_trav_voxels;
                if (node_ptr->rpn_length != 0) {
                    ray_result.ray_complexity += node_ptr->rpn_length;
                    DomainRetT vt = voxel_t(node_ptr, ray, eps);
                    vt = DomainRetT{std::max(0., vt.lower()), vt.upper()};
                    if (vt.upper() >= 0) {
                        if (compression_mode_ == CompressionMode::Bitmask) {
                            const auto& bitmask = node_ptr->bit_mask;
                            auto eval_interval = [&](const XYZ<RetT>& r) {
                                return expr(r, bitmask);
                            };
                            auto eval_double = [&](const XYZ<double>& r) {
                                return expr_f(r, bitmask);
                            };
                            // const auto bisection_start = std::chrono::steady_clock::now();
                            // t_root = find_t_root_interval_bisection<RetT>(
                            t_root = find_t_root_interval_falsi_new<RetT>(
                                eval_interval, eval_double, ray, vt, eps, &root_finding_iterations);
                            // iteration_bisection =
                            //     std::chrono::steady_clock::now() - bisection_start;
                            // bisection_elapsed += iteration_bisection;
                            ++bisection_calls;
                        } else {
                            const auto& indices = node_ptr->indices;
                            auto eval_interval = [&](const XYZ<RetT>& r) {
                                return expr.eval_optimal(r, indices);
                            };
                            auto eval_double = [&](const XYZ<double>& r) -> double {
                                return expr_f.eval_optimal(r, indices);
                            };
                            // const auto bisection_start = std::chrono::steady_clock::now();
                            // t_root = find_t_root_interval_bisection<RetT>(
                            // t_root = find_t_root_interval_falsi_new<RetT>(
                            // t_root = find_t_root_interval_itp<RetT>(
                            t_root = find_root(
                                eval_interval, eval_double, ray, vt, eps, &root_finding_iterations);
                            // iteration_bisection =
                            //     std::chrono::steady_clock::now() - bisection_start;
                            // bisection_elapsed += iteration_bisection;
                            ++bisection_calls;
                        }
                    } else {
                        t_root = vt.lower() - 1;
                    }
                    // root_found = t_root != (vt.lower() - 1) && !boost::numeric::empty(vt);
                    root_found = t_root != (vt.lower() - 1) &&
                                 vt.radius() >= std::numeric_limits<double>::epsilon();
                    if (root_found) {
                        hit_leaf = node_ptr;
                    }
                    // std::cout << node_ptr->ijk[0] << " " << node_ptr->ijk[1] << " "
                    //           << node_ptr->ijk[2] << "\t" << vt << " " << vt.radius() << " "
                    //           << root_found << " " << t_root << "\t" << ray(t_root).x() << " " <<
                    //           ray(t_root).y() << " " << ray(t_root).z() << "\t" <<
                    //           expr_f.eval_optimal(ray(t_root), node_ptr->indices) << std::endl;
                    // Enable wireframes
                    // if (!root_found && vt.radius() < 1.8E-3 && node_ptr->rpn_length > 0) {
                    //     if (node_ptr->level <= 3) {
                    //         return Color{0,200,0} / 256.;
                    //     } else if (node_ptr->level <= 5) {
                    //         return Color{0,255,255} / 256.;
                    //     }
                    //     return Color{238,220,49} / 256.;
                    // }
                }
            } else {
                DomainRetT vt = voxel_t(node_ptr, reversed_ray, 0);
                wlt::index::Vector<dim> local_ijk = child_local_ijk_from_xyz(
                    node_ptr,
                    reversed_ray(vt.lower() + 1000 * std::numeric_limits<double>::epsilon()));
                // std::cout << "Traversal: " << (reversed_ray(vt.lower())[0] - 1) << std::endl;
                while (valid_local_ijk(local_ijk)) {
                    std::size_t child_index = flatten_local_ijk(local_ijk);
                    wlt::OrthNode<dim>* child_node_ptr =
                        voxel_tree_.child_pointer(node_ptr, child_index);
                    traversal_stack.push_back(child_node_ptr);
                    local_ijk = next_voxel(node_ptr, local_ijk, reversed_ray, reversed_step);
                }
            }
            // traversal_elapsed +=
            //     std::chrono::steady_clock::now() - iteration_start - iteration_bisection;
        }
        // return  Color{1, 1, 1} - Color{1, 1, 1} / 120. * num_trav_voxels;
        // std::cout << std::endl;
        if (!root_found) return finish_result(ray_result);
        // std::cout << "HERE hit" << std::endl;
        XYZ<double> r_root = ray(t_root);
        ray_result.hit = true;
        ray_result.position = r_root;
        ray_result.distance = t_root;
        ray_result.entry_distance = t.lower();
        ray_result.exit_distance = t.upper();
        double f_part_x;
        double f_part_y;
        double f_part_z;
        if (compression_mode_ == CompressionMode::Bitmask) {
            const auto& bitmask = hit_leaf->bit_mask;
            f_part_x = (expr_f(r_root + XYZ<double>{1E-8, 0, 0}, bitmask) -
                        expr_f(r_root - XYZ<double>{1E-8, 0, 0}, bitmask)) *
                       2E8;
            f_part_y = (expr_f(r_root + XYZ<double>{0, 1E-8, 0}, bitmask) -
                        expr_f(r_root - XYZ<double>{0, 1E-8, 0}, bitmask)) *
                       2E8;
            f_part_z = (expr_f(r_root + XYZ<double>{0, 0, 1E-8}, bitmask) -
                        expr_f(r_root - XYZ<double>{0, 0, 1E-8}, bitmask)) *
                       2E8;
        } else {
            const auto& indices = hit_leaf->indices;
            f_part_x = -(expr_f.eval_optimal(r_root + XYZ<double>{1E-8, 0, 0}, indices) -
                         expr_f.eval_optimal(r_root - XYZ<double>{1E-8, 0, 0}, indices)) *
                       2E8;
            f_part_y = -(expr_f.eval_optimal(r_root + XYZ<double>{0, 1E-8, 0}, indices) -
                         expr_f.eval_optimal(r_root - XYZ<double>{0, 1E-8, 0}, indices)) *
                       2E8;
            f_part_z = -(expr_f.eval_optimal(r_root + XYZ<double>{0, 0, 1E-8}, indices) -
                         expr_f.eval_optimal(r_root - XYZ<double>{0, 0, 1E-8}, indices)) *
                       2E8;
        }
        XYZ<double> grad{f_part_x, f_part_y, f_part_z};
        XYZ<double> normal;
        if (grad.norm() < 1e-12) {
            normal = XYZ<double>::Zero();
            if constexpr (dim > 0) {
                normal[std::min(dim - 1, 2)] = 1.0;
            }
        } else {
            normal = grad.normalized();
        }
        ray_result.normal = normal;
        ray_result.traversed_voxels = num_trav_voxels;
        ray_result.leaf_level = 0;
        ray_result.leaf_rpn_length = 0;
        if constexpr (shading_method == renderer::ShadingMethod::Presentation) {
            if (compression_mode_ == CompressionMode::Indices) ray_result.material = expr_f.eval_material(r_root, hit_leaf->indices);
        }
        if (hit_leaf) {
            if constexpr (requires { hit_leaf->level.load(); }) {
                ray_result.leaf_level = static_cast<int>(hit_leaf->level.load());
            } else {
                ray_result.leaf_level = static_cast<int>(hit_leaf->level);
            }
            ray_result.leaf_rpn_length = hit_leaf->rpn_length;
        }
        return finish_result(ray_result);
        // return  Color{1, 1, 1} - Color{1, 1, 1} / threshold * hit_leaf->rpn_length;
        // return (1 - expr.count(bit_mask) * 1. / expr.count(expr.full_bitmask())) *
        //        Color{1, 1, 1};

        // return {1, 1, 1};
    }

    /**
     * @brief Exports the domains (bounding boxes) of all leaf voxels in a VoxelTree to a CSV file.
     * @param filename The name of the output CSV file.
     */
    void export_domains(const std::string& filename) {
        std::ofstream outFile(filename);
        if (!outFile.is_open()) {
            throw std::runtime_error("Could not open file for writing: " + filename);
        }

        for (int i = 0; i < dim; ++i) {
            outFile << "x_" << std::to_string(i) << ",";
        }

        for (int i = 0; i < dim; ++i) {
            outFile << "size_" << std::to_string(i) << ",";
        }

        outFile << "rpn_length,level\n";

        // Get all voxel domains from the tree
        std::vector<wlt::VoxelNode<dim>*> voxel_leaves = take_all_voxel_leaves(); //

        // Process each domain
        for (const auto& node : voxel_leaves) {
            Domain<dim> domain = voxel_domain(node);

            std::for_each(domain.begin(), domain.end(), [&outFile](const DomainRetT& in) {
                outFile << in.lower() << ",";
            }); // Extract interval bounds for each dimension
            std::for_each(domain.begin(), domain.end(), [&outFile](const DomainRetT& in) {
                outFile << in.upper() - in.lower() << ",";
            });

            outFile << node->rpn_length << "," << node->level << "\n";
        }

        outFile.close();
        // std::cout << "Voxel tree domains exported successfully to " << filename << std::endl;
    }

private:
    /**
     * @brief Constructs optimized storage of compressed F-rep in every leaf voxel.
     */
    void optimize_compression(size_t rpn_size) {
        std::vector<wlt::VoxelNode<dim>*> voxel_leaves = take_all_voxel_leaves();

        for (auto& node : voxel_leaves) {
            std::vector<uint32_t>& bitmask = node->bit_mask;
            for (size_t i = next_bit(bitmask, 0); i < rpn_size; i = next_bit(bitmask, i + 1)) {
                node->indices.push_back(i);
            }
            // bitmask.clear();
            // bitmask.shrink_to_fit();
            // node->bit_mask.clear();
            // std::vector<uint32_t>().swap(node->bit_mask);
        }
    }

    size_t bitmask_word_count() const { return rpn_size_ == 0 ? size_t{1} : (rpn_size_ / 32 + 1); }

    void release_node_bitmask(wlt::VoxelNode<dim>* node) const {
        std::vector<uint32_t>().swap(node->bit_mask);
        // if (compression_mode_ == CompressionMode::Indices) {
        // }
    }

    void ensure_bitmask_synced(const wlt::VoxelNode<dim>* node) const {
        auto* mutable_node = const_cast<wlt::VoxelNode<dim>*>(node);
        const size_t required = bitmask_word_count();
        if (mutable_node->bit_mask.size() != required) {
            mutable_node->bit_mask.assign(required, 0U);
        } else {
            std::fill(mutable_node->bit_mask.begin(), mutable_node->bit_mask.end(), 0U);
        }
        for (uint32_t index : mutable_node->indices) {
            if (index >= rpn_size_) continue;
            mutable_node->bit_mask[index / 32] |= (1U << (index % 32));
        }
    }

    // Only for voxel tree in 3D
    size_t flatten_local_ijk(const wlt::index::Vector<dim>& local_ijk) const {
        return static_cast<size_t>(local_ijk[0] + 2 * local_ijk[1] + 4 * local_ijk[2]);
    }

    wlt::index::Vector<dim> ijk_from_xyz(const Eigen::Vector<double, dim>& xyz) const {
        Eigen::Vector<double, dim> domain_lower = domain_.unaryExpr(
            [](const DomainRetT& axis_interval) { return axis_interval.lower(); });
        Eigen::Vector<double, dim> domain_width = domain_.unaryExpr(
            [](const DomainRetT& axis_interval) { return axis_interval.radius() * 2.; });
        return ((xyz.cwiseMax(domain_lower + 1E-14 * Eigen::Vector<double, dim>::Ones()).cwiseMin(domain_lower + domain_width - 1E-14 * Eigen::Vector<double, dim>::Ones()) - domain_lower).cwiseQuotient(domain_width) * (1U << level_max_))
            .template cast<int>();
    }

    wlt::index::Vector<dim> child_local_ijk_from_xyz(
        const wlt::VoxelNode<dim>* node_ptr, const XYZ<double, dim>& xyz) const {
        Domain<dim> voxel_domain_ = voxel_domain(node_ptr);
        // std::cout << "Voxel domain: " << voxel_domain_[0] << " " << voxel_domain_[0] << " "
        //           << voxel_domain_[2] << std::endl;
        if (xyz.x() > voxel_domain_.x().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            xyz.x() < voxel_domain_.x().lower() - 1000 * std::numeric_limits<double>::epsilon() ||
            xyz.y() > voxel_domain_.y().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            xyz.y() < voxel_domain_.y().lower() - 1000 * std::numeric_limits<double>::epsilon() ||
            xyz.z() > voxel_domain_.z().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            xyz.z() < voxel_domain_.z().lower() - 1000 * std::numeric_limits<double>::epsilon()) {
            // std::cout << xyz << std::endl;
            // Wrong coordinates, return ijk right after the last valid ijk
            return {2, 2, 2};
            // throw std::domain_error("Wrong coordinates");
        }
        Eigen::Vector<double, dim> voxel_domain_lower = voxel_domain_.unaryExpr(
            [](const DomainRetT& axis_interval) { return axis_interval.lower(); });
        Eigen::Vector<double, dim> voxel_domain_width = voxel_domain_.unaryExpr(
            [](const DomainRetT& axis_interval) { return axis_interval.radius() * 2.; });
        wlt::index::Vector<dim> local_ijk =
            ((xyz - voxel_domain_lower).cwiseQuotient(voxel_domain_width) * (1U << 1))
                .template cast<int>();
        // if (!valid_local_ijk(local_ijk)) {
        //     std::cout << "XYZ: " << xyz << "\n";
        //     std::cout << "Local IJK: " << local_ijk << "\n\n";
        // }
        return local_ijk;
    }

    // Only for voxel tree in 3D
    bool valid_local_ijk(const wlt::index::Vector<dim>& local_ijk) const {
        bool result = local_ijk[0] >= 0 && local_ijk[1] >= 0 && local_ijk[2] >= 0 &&
                      local_ijk[0] < 2 && local_ijk[1] < 2 && local_ijk[2] < 2;
        // if (!result) std::cout << local_ijk << std::endl;
        return result;
    }

    wlt::index::Vector<dim> next_voxel(
        wlt::OrthNode<dim>* node_ptr, wlt::index::Vector<dim> local_ijk, const renderer::Ray& ray,
        const Eigen::Vector3d& step) {
        std::size_t child_index = flatten_local_ijk(local_ijk);
        wlt::VoxelNode<dim>* child_node_ptr = voxel_tree_.child_pointer(node_ptr, child_index);
        Domain<dim> vd = voxel_domain(child_node_ptr);

        Eigen::Vector<double, dim> vr =
            vd.unaryExpr([](const DomainRetT& axis_interval) { return axis_interval.radius(); });

        Eigen::Vector<double, dim> vc = vd.unaryExpr([](const DomainRetT& axis_interval) {
            return axis_interval.lower() + axis_interval.radius();
        });

        Eigen::Vector3d t_max =
            (vc + vr.cwiseProduct(step) - ray.origin_).cwiseQuotient(ray.direction_);
        // std::cout << "\nt_max: " << t_max << std::endl;
        // If step = -1 and one of the ijk components is equal to 1, we get a large number which
        // is definitely larger than our partition, that is why it works.
        if (t_max.x() < t_max.y()) {
            if (t_max.x() < t_max.z()) {
                local_ijk[0] += (step.x() > 0) * 2 - 1;
            } else {
                local_ijk[2] += (step.z() > 0) * 2 - 1;
            }
        } else {
            if (t_max.y() < t_max.z()) {
                local_ijk[1] += (step.y() > 0) * 2 - 1;
            } else {
                local_ijk[2] += (step.z() > 0) * 2 - 1;
            }
        }
        return local_ijk;
    }

    DomainRetT voxel_t(
        const wlt::VoxelNode<dim>* node_ptr, const renderer::Ray& ray, double eps) const {
        Domain<3> voxel_domain_ = voxel_domain(node_ptr);
        DomainRetT t_x = (voxel_domain_.x() - ray.origin_.x()) / ray.direction_.x();
        DomainRetT t_y = (voxel_domain_.y() - ray.origin_.y()) / ray.direction_.y();
        DomainRetT t_z = (voxel_domain_.z() - ray.origin_.z()) / ray.direction_.z();

        DomainRetT t{
            std::max(t_x.lower() - eps, std::max(t_y.lower() - eps, t_z.lower() - eps)),
            std::min(t_x.upper() + eps, std::min(t_y.upper() + eps, t_z.upper() + eps))};
        // arithmetic::IF t = boost::numeric::intersect(t_x, boost::numeric::intersect(t_y,
        // t_z));
        return t;
    }

    template<class RetT, class IntervalEvaluator, class DoubleEvaluator>
    double find_t_root_interval_bisection(
        IntervalEvaluator&& eval_interval, DoubleEvaluator&& eval_double, const renderer::Ray& ray,
        const DomainRetT& t, double eps, int* iteration_count = nullptr) const {
        std::vector<RetT> t_ranges;
        t_ranges.push_back(RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 1}});
        int iterations = 0;
        // Sphere tracing
        // double t_ray = t.lower();
        // double f_t = eval_double(ray(t_ray));
        // while (std::abs(f_t) > eps) {
        //     double dt = -f_t / ray.direction_.norm();
        //     t_ray += dt;
        //     if (t_ray > t.upper()) return t.lower() - 1;
        //     f_t = eval_double(ray(t_ray));
        // }
        // if (t_ray > t.upper()) return t.lower() - 1;
        // else return t_ray;

        // Bisection method
        while (t_ranges.size() != 0) {
            ++iterations;
            // const arithmetic::RevAF::Args t_args = t_ranges.top().args();
            const double lower = t_ranges.back().lower();
            const double upper = t_ranges.back().upper();
            if (upper < 0) {
                t_ranges.pop_back();
                // std::cout << "HERE" << std::endl;
                continue;
            }

            XYZ<RetT> r;
            for (typename XYZ<RetT>::Index i = 0; i < 3; ++i) {
                r(i) = RetT{ray.origin_(i)} + t_ranges.back() * ray.direction_(i);
            }
            const RetT f = eval_interval(r);
            // std::cout << r[0] << " " << r[1] << " " << r[2] << " " << f.lower() << " " <<
            // f.upper() << " " << expr.count(bit_mask) << std::endl;
            t_ranges.pop_back();
            if (f.lower() * f.upper() <= 10 * std::numeric_limits<double>::epsilon()) {
                // std::cout << "Bisection HERE" << std::endl;
                if (std::abs(upper - lower) < eps) {
                    // std::cout << "HERE " << lower - t.lower() << " ";
                    if (eval_double(ray(lower)) * eval_double(ray(upper)) <=
                        std::numeric_limits<double>::epsilon()) {
                        if (iteration_count) *iteration_count += iterations;
                        return lower;
                    }
                } else {
                    const double mid = (lower + upper) / 2;
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{mid, upper, 1}});
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{lower, mid, 1}});
                }
            }
        }
        if (iteration_count) *iteration_count += iterations;
        return t.lower() - 1;
    }

    template<class RetT, class IntervalEvaluator, class DoubleEvaluator>
    double find_t_root_interval_falsi_new(
        IntervalEvaluator&& eval_interval, DoubleEvaluator&& eval_double, const renderer::Ray& ray,
        const DomainRetT& t, double eps, int* iteration_count = nullptr) const {
        std::vector<RetT> t_ranges;
        t_ranges.push_back(RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 1}});
        int iterations = 0;

        // Regula falsi method with IA and new modification
        while (t_ranges.size() != 0) {
            ++iterations;
            // const arithmetic::RevAF::Args t_args = t_ranges.top().args();
            const double lower = t_ranges.back().lower();
            const double upper = t_ranges.back().upper();
            if (upper < 0) {
                t_ranges.pop_back();
                // std::cout << "HERE" << std::endl;
                continue;
            }

            XYZ<RetT> r;
            for (typename XYZ<RetT>::Index i = 0; i < 3; ++i) {
                r(i) = RetT{ray.origin_(i)} + t_ranges.back() * ray.direction_(i);
            }
            const RetT f = eval_interval(r);
            // std::cout << std::setprecision(17) << lower << " " << upper << " " << r[0] << " " <<
            // r[1] << " " << r[2] << " " << f.lower() << " " << f.upper() << " " <<
            // eval_double(ray(upper)) << " " << eval_double(ray(lower))
            //           << std::endl;
            t_ranges.pop_back();
            if (f.upper() > 0) {
                // std::cout << "Bisection HERE" << std::endl;
                if (std::abs(upper - lower) < eps) {
                    // std::cout << "HERE " << lower - t.lower() << " ";
                    if (eval_double(ray(lower)) * eval_double(ray(upper)) <=
                        std::numeric_limits<double>::epsilon()) {
                        if (iteration_count) *iteration_count += iterations;
                        return lower;
                    }
                } else {
                    const double f_lower = eval_double(ray(lower));
                    // const double f_lower = f.lower();
                    const double mid_1 = upper + (upper - lower) * (f_lower / 8. - f.upper()) /
                                                     (f.upper() - f_lower);
                    const double mid_2 = upper + (upper - lower) * (f.upper() / 8. - f.upper()) /
                                                     (f.upper() - f_lower);
                    // if (std::abs(mid_2 - upper) < eps || std::abs(mid_1 - lower) < eps) continue;
                    // std::cout << mid_1 << " " << mid_2 << " " << eval_double(ray(mid_1)) << " "
                    // << eval_double(ray(mid_2)) << std::endl; const double mid_2 = (lower + upper)
                    // / 2;
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{mid_2, upper, 1}});
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{mid_1, mid_2, 1}});
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{lower, mid_1, 1}});
                }
            }
        }
        if (iteration_count) *iteration_count += iterations;
        return t.lower() - 1;
    }

    template<class RetT, class IntervalEvaluator, class DoubleEvaluator>
    double find_t_root_interval_itp(
        IntervalEvaluator&& eval_interval, DoubleEvaluator&& eval_double, const renderer::Ray& ray,
        const DomainRetT& t, double eps, int* iteration_count = nullptr) const {
        const int n0 = 1;
        const double kappa1 = 0.1;
        const double kappa2 = 2;
        std::vector<RetT> t_ranges;
        std::vector<int> nmax_arr;
        std::vector<int> j_arr;
        t_ranges.push_back(RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 1}});
        nmax_arr.push_back(
            static_cast<int>(std::ceil(std::log2((t.upper() - t.lower()) / (2 * eps)))) + n0);
        j_arr.push_back(0);
        double lower = t.lower();
        double upper = t.upper();
        int iterations = 0;
        // Regula falsi method with IA and new modification
        while (t_ranges.size() != 0) {
            ++iterations;
            // const arithmetic::RevAF::Args t_args = t_ranges.top().args();
            lower = t_ranges.back().lower();
            upper = t_ranges.back().upper();
            const int nmax = nmax_arr.back();
            const int j = j_arr.back();
            if (upper < 0) {
                t_ranges.pop_back();
                nmax_arr.pop_back();
                j_arr.pop_back();
                // std::cout << "HERE" << std::endl;
                continue;
            }

            XYZ<RetT> r_pos;
            for (typename XYZ<RetT>::Index i = 0; i < 3; ++i) {
                r_pos(i) = RetT{ray.origin_(i)} + t_ranges.back() * ray.direction_(i);
            }
            const RetT f = eval_interval(r_pos);
            // std::cout << std::setprecision(17) << lower << " " << upper << " " << r[0] << " " <<
            // r[1] << " " << r[2] << " " << f.lower() << " " << f.upper() << " " <<
            // eval_double(ray(upper)) << " " << eval_double(ray(lower))
            //           << std::endl;
            t_ranges.pop_back();
            nmax_arr.pop_back();
            j_arr.pop_back();
            if (f.upper() > 0) {
                // std::cout << "Bisection HERE" << std::endl;
                if (std::abs(upper - lower) < 2 * eps) {
                    // std::cout << "HERE " << lower - t.lower() << " ";
                    if (eval_double(ray(lower)) * eval_double(ray(upper)) <=
                        std::numeric_limits<double>::epsilon()) {
                        if (iteration_count) *iteration_count += iterations;
                        return lower;
                    }
                } else {
                    const double xh = 0.5 * (lower + upper);
                    const double r = eps * (std::pow(2, nmax - j)) - (upper - lower) / 2.;
                    const double f_lower = eval_double(ray(lower));
                    // const double f_lower = f.lower();
                    // if (f_lower > eval_double(ray(lower))) std::cout << "ERROR " << f_lower -
                    // eval_double(ray(lower)) << std::endl;
                    const double xf = (upper * f_lower - lower * f.upper()) / (f_lower - f.upper());
                    // const double xf = upper + (upper - lower) * (f_lower / 8. - f.upper()) /
                    //                                  (f.upper() - f_lower);
                    const double sigma = xh != xf ? ((xh - xf) > 0 ? 1 : 0) : 1.0;
                    const double delta =
                        std::min(kappa1 * std::pow(upper - lower, kappa2), std::abs(xh - xf));
                    const double xt = delta > 0 ? xf + sigma * delta : xh;
                    const double x = std::abs(xt - xh) <= r ? xt : xh - sigma * r;

                    // const double mid_1 = upper + (upper - lower) * (f.lower() / 8. - f.upper()) /
                    //                                  (f.upper() - f.lower());
                    // const double mid_2 = upper + (upper - lower) * (f.upper() / 8. - f.upper()) /
                    //                                  (f.upper() - f.lower());
                    // if (std::abs(mid_2 - upper) < eps || std::abs(mid_1 - lower) < eps) continue;
                    // std::cout << mid_1 << " " << mid_2 << " " << eval_double(ray(mid_1)) << " "
                    // << eval_double(ray(mid_2)) << std::endl; const double mid_2 = (lower + upper)
                    // / 2;
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{x, upper, 1}});
                    // t_ranges.push_back(RetT{arithmetic::IntervalParams{mid_1, mid_2, 1}});
                    t_ranges.push_back(RetT{arithmetic::IntervalParams{lower, x, 1}});
                    nmax_arr.push_back(
                        static_cast<int>(std::ceil(std::log2((upper - x) / (2 * eps)))) + n0);
                    nmax_arr.push_back(nmax);
                    j_arr.push_back(0);
                    j_arr.push_back(j + 1);
                }
            }
        }
        if (iteration_count) *iteration_count += iterations;
        return t.lower() - 1;
    }

    Domain<dim> domain_;
    unsigned level_max_;
    int threshold_;
    size_t rpn_size_{0};
    CompressionMode compression_mode_{CompressionMode::Bitmask};
    // Eigen::Vector<size_t, dim> partition_;
    Eigen::Vector<double, dim> voxel_size_;
    wlt::OrthTree<dim, wlt::orth_node_store::StdDeque> voxel_tree_;
};

} // namespace geometry_kernel

#endif // CSGP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_TREE_HPP

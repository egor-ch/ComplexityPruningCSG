#ifndef SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_3D_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_3D_HPP

#include <cmath>
#include <functional>
#include <random>
#include <vector>

#include <boost/numeric/interval.hpp>

#include <Eigen/Dense>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "spatial_params.hpp"
#include "renderer/ray.hpp"

namespace geometry_kernel {

class VoxelGrid3D {
public:
    using BitMask = std::vector<uint32_t>;
    using Grid3D = std::vector<std::vector<std::vector<BitMask>>>;

    VoxelGrid3D() = default;

    template<class RetT>
    VoxelGrid3D(Domain<3> domain, Eigen::Vector3<size_t> partition, const FRepExpression<RetT>& expr)
        : domain_(domain),
          partition_(partition),
          voxel_size_(
              {domain.x().radius() * 2 / partition.x(), domain.y().radius() * 2 / partition.y(),
               domain.z().radius() * 2 / partition.z()}),
          bit_masks_(Grid3D(
              partition.x(),
              std::vector<std::vector<BitMask>>(
                  partition.y(), std::vector<BitMask>(partition.z(), expr.full_bitmask())))) {
        BitMask bitmask = expr.full_bitmask();
        for (size_t i = 0; i < partition_.x(); i++) {
            for (size_t j = 0; j < partition_.y(); j++) {
                for (size_t k = 0; k < partition_.z(); k++) {
                    // size_t voxels_num =
                    //     k + j * partition_.z() + i * partition_.y() * partition_.z();
                    // std::clog << "\rVoxels remaining: "
                    //           << partition_.x() * partition_.y() * partition_.z() - (voxels_num)
                    //           << ' ' << std::flush;
                    XYZ<RetT> voxel = {
                        RetT{arithmetic::IntervalParams{
                            domain_.x().lower() + i * voxel_size_.x() - voxel_size_.x() / 1000.,
                            domain_.x().lower() + (i + 1) * voxel_size_.x() + voxel_size_.x() / 1000.,
                            1}},
                        RetT{arithmetic::IntervalParams{
                            domain_.y().lower() + j * voxel_size_.y() - voxel_size_.y() / 1000.,
                            domain_.y().lower() + (j + 1) * voxel_size_.y() + voxel_size_.y() / 1000.,
                            2}},
                        RetT{arithmetic::IntervalParams{
                            domain_.z().lower() + k * voxel_size_.z() - voxel_size_.z() / 1000.,
                            domain_.z().lower() + (k + 1) * voxel_size_.z() + voxel_size_.z() / 1000.,
                            3}}};
                    operator()({i, j, k}) = expr.prune(voxel, bitmask);
                }
            }
        }
        // std::clog << "\rDone.                 \n";
    }

    BitMask operator()(IJK<3> ijk) const { return bit_masks_[ijk.i()][ijk.j()][ijk.k()]; }

    BitMask& operator()(IJK<3> ijk) { return bit_masks_[ijk.i()][ijk.j()][ijk.k()]; }

    BitMask xyz(const XYZ<double>& r) const {
        IJK<3> ijk = ijk_from_xyz(r);
        return operator()(ijk);
    }

    Domain<3> voxel(IJK<3> ijk) const {
        Eigen::Vector3d voxel_center_ijk = voxel_center(ijk);
        DomainRetT interval{-0.5, 0.5};
        return {
            voxel_center_ijk.x() + interval * voxel_size_.x(),
            voxel_center_ijk.y() + interval * voxel_size_.y(),
            voxel_center_ijk.z() + interval * voxel_size_.z()};
    }

    template<class RetT>
    Color hit(
        const renderer::Ray& ray, const FRepExpression<RetT>& expr,
        const FRepExpression<double>& expr_f) const {
        DomainRetT t_x = (domain_.x() - ray.origin_.x()) / ray.direction_.x();
        DomainRetT t_y = (domain_.y() - ray.origin_.y()) / ray.direction_.y();
        DomainRetT t_z = (domain_.z() - ray.origin_.z()) / ray.direction_.z();

        auto root_finding_method = std::mem_fn(&VoxelGrid3D::find_t_root_interval_bisection<RetT>);
        const double eps = 1E-4;

        DomainRetT t = {
            std::max(t_x.lower(), std::max(t_y.lower(), t_z.lower())),
            std::min(t_x.upper(), std::min(t_y.upper(), t_z.upper()))};
        // arithmetic::IF t = boost::numeric::intersect(t_x, boost::numeric::intersect(t_y, t_z));
        // std::cout << "ray_direction data: " << ray.direction_.x() << " " << ray.direction_.y()
        //           << " " << ray.direction_.z() << std::endl;
        // std::cout << "t data: " << t_x << " " << t_y << " " << t_z << " " << t << std::endl;
        if (t.radius() >= std::numeric_limits<double>::epsilon() && t.upper() >= 0) {
            // std::cout << t << std::endl;
            // std::cout << ray(t.lower()) << std::endl;
            IJK<3> ijk = ijk_from_xyz(ray(t.lower()));
            if (!ijk.is_valid(partition_)) return {1, 1, 1};
            Eigen::Vector3d step = {
                (ray.direction_.x() >= 0) * 2. - 1, (ray.direction_.y() >= 0) * 2. - 1,
                (ray.direction_.z() >= 0) * 2. - 1};
            DomainRetT vt = voxel_t(ijk, ray);
            BitMask bit_mask = operator()(ijk);
            double t_root;
            if (vt.upper() >= 0) {
                t_root = root_finding_method(this, expr, expr_f, bit_mask, ray, vt, eps);
            } else {
                t_root = vt.lower() - 1;
            }
            // const double f_eps = 1;
            bool root_found = t_root != (vt.lower() - 1) && vt.radius() >= std::numeric_limits<double>::epsilon();
            // std::cout << ijk.i() << " " << ijk.j() << " " << ijk.k() << "\t" << vt << " " << vt.radius()
            //           << " " << root_found << " " << t_root << "\t";
            while (!root_found) {
                ijk = next_voxel(ijk, ray, step);
                if (!ijk.is_valid(partition_)) return {1, 1, 1};
                if (expr.count(operator()(ijk)) != 0) {
                    vt = voxel_t(ijk, ray);
                    bit_mask = operator()(ijk);
                    if (vt.upper() >= 0) {
                        t_root = root_finding_method(this, expr, expr_f, bit_mask, ray, vt, eps);
                    } else {
                        t_root = vt.lower() - 1;
                    }
                    // t_root = find_t_root_bisection(expr, bit_mask, ray, vt);
                    root_found = t_root != (vt.lower() - 1) && vt.radius() >= std::numeric_limits<double>::epsilon();
                    // std::cout << ijk.i() << " " << ijk.j() << " " << ijk.k() << "\t" << vt << " "
                    //           << vt.radius() << " " << root_found << " " << t_root << "\t";
                }
            }

            XYZ<double> r_root = ray(t_root);
            double f_part_x = (expr_f(r_root + XYZ<double>{1E-6, 0, 0}, bit_mask) -
                               expr_f(r_root - XYZ<double>{1E-6, 0, 0}, bit_mask)) *
                              2E6;
            double f_part_y = (expr_f(r_root + XYZ<double>{0, 1E-6, 0}, bit_mask) -
                               expr_f(r_root - XYZ<double>{0, 1E-6, 0}, bit_mask)) *
                              2E6;
            double f_part_z = (expr_f(r_root + XYZ<double>{0, 0, 1E-6}, bit_mask) -
                               expr_f(r_root - XYZ<double>{0, 0, 1E-6}, bit_mask)) *
                              2E6;
            XYZ<double> grad{f_part_x, f_part_y, f_part_z};
            XYZ<double> normal = grad.normalized();
            // double angle = grad.normalized().dot(ray.direction_.normalized());
            // return Color{360, 0, std::cbrt(std::abs(angle) / std::numbers::pi)};
            // return Color{360, 0, (t_root - t.lower()) / (t.upper() - t.lower())};
            // return normal.cwiseAbs();
            return Eigen::Vector3d::Ones() -
                   0.5 * Color{normal.x() + 1, normal.y() + 1, normal.z() + 1};
            // return (1 - expr.count(bit_mask) * 1. / expr.count(expr.full_bitmask())) *
            //        Color{1, 1, 1};
        }
        return {1, 1, 1};
    }

private:
    IJK<3> ijk_from_xyz(XYZ<double> r) const {
        if (r.x() > domain_.x().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            r.x() < domain_.x().lower() - 1000 * std::numeric_limits<double>::epsilon() ||
            r.y() > domain_.y().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            r.y() < domain_.y().lower() - 1000 * std::numeric_limits<double>::epsilon() ||
            r.z() > domain_.z().upper() + 1000 * std::numeric_limits<double>::epsilon() ||
            r.z() < domain_.z().lower() - 1000 * std::numeric_limits<double>::epsilon()) {
            // std::cout << r << std::endl;
            // Wrong coordinates, return ijk right after the last valid ijk
            return {partition_.x(), partition_.y(), partition_.z()};
            // throw std::domain_error("Wrong coordinates");
        }
        return {
            std::min(
                static_cast<size_t>((r.x() - domain_.x().lower()) / voxel_size_.x()),
                partition_.x() - 1),
            std::min(
                static_cast<size_t>((r.y() - domain_.y().lower()) / voxel_size_.y()),
                partition_.y() - 1),
            std::min(
                static_cast<size_t>((r.z() - domain_.z().lower()) / voxel_size_.z()),
                partition_.z() - 1)};
    }

    XYZ<double> voxel_center(IJK<3> ijk) const {
        return {
            domain_.x().lower() + (ijk.i() + 0.5) * voxel_size_.x(),
            domain_.y().lower() + (ijk.j() + 0.5) * voxel_size_.y(),
            domain_.z().lower() + (ijk.k() + 0.5) * voxel_size_.z()};
    }

    double find_t_root_Newton(
        const FRepExpression<double>& expr_f, const BitMask& bit_mask, const renderer::Ray& ray,
        const arithmetic::IF& t_range_voxel) const {
        double t_i = t_range_voxel.lower();
        double delta_t = t_range_voxel.radius() / 1E3;
        size_t num_iterations = 10;
        for (size_t i = 0; i < num_iterations; ++i) {
            double f = expr_f(ray(t_i), bit_mask);
            double f_prime =
                (expr_f(ray(t_i + delta_t), bit_mask) - expr_f(ray(t_i), bit_mask)) / delta_t;
            t_i = t_i - f / (f_prime); // Newton Method
        }
        return t_i;
    }

    template<class RetT>
    double find_t_root_bisection(
        [[maybe_unused]] const FRepExpression<RetT>& expr, const FRepExpression<double>& expr_f,
        const BitMask& bit_mask, const renderer::Ray& ray, const arithmetic::IF& t,
        double eps) const {
        std::stack<RetT> t_ranges;
        t_ranges.push(RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 0}});
        while (t_ranges.size() != 0) {
            const double lower = t_ranges.top().lower();
            const double upper = t_ranges.top().upper();
            t_ranges.pop();
            if (upper >= 0) {
                if (std::abs(upper - lower) < eps) {
                    if (expr_f(ray(lower), bit_mask) * expr_f(ray(upper), bit_mask) <=
                        std::numeric_limits<double>::epsilon()) {
                        // std::cout << "HERE " << lower - t.lower() << " ";
                        return lower;
                    }
                } else {
                    const double mid = (lower + upper) / 2;
                    t_ranges.push(RetT{arithmetic::IntervalParams{mid, upper, 0}});
                    t_ranges.push(RetT{arithmetic::IntervalParams{lower, mid, 0}});
                }
            }
        }
        return t.lower() - 1;
    }

    template<class RetT>
    double find_t_root_interval_bisection(
        const FRepExpression<RetT>& expr, const FRepExpression<double>& expr_f,
        const BitMask& bit_mask, const renderer::Ray& ray, const arithmetic::IF& t,
        double eps) const {
        std::stack<RetT> t_ranges;
        t_ranges.push(RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 1}});
        while (t_ranges.size() != 0) {
            const arithmetic::RevAF::Args t_args = t_ranges.top().args();
            const double lower = t_ranges.top().lower();
            const double upper = t_ranges.top().upper();
            if (upper < 0) {
                t_ranges.pop();
                continue;
            }
            XYZ<RetT> r;
            for (typename XYZ<RetT>::Index i = 0; i < 3; ++i) {
                r(i) = RetT{ray.origin_(i)} + t_ranges.top() * ray.direction_(i);
            }
            const RetT f = expr(r, bit_mask);
            // std::cout << f.lower() << " " << f.upper() << " " << expr_f(ray(lower), bit_mask) << " "
            //           << expr_f(ray(upper), bit_mask) << std::endl;
            t_ranges.pop();
            if (f.lower() * f.upper() <= 100 * std::numeric_limits<double>::epsilon()) {
                if (std::abs(upper - lower) < eps) {
                    // std::cout << "HERE " << lower - t.lower() << " ";
                    if (expr_f(ray(lower), bit_mask) * expr_f(ray(upper), bit_mask) <=
                        std::numeric_limits<double>::epsilon()) {
                        return lower;
                    }
                } else {
                    const double mid = (lower + upper) / 2;
                    t_ranges.push(RetT{arithmetic::IntervalParams{mid, upper, 1}});
                    t_ranges.push(RetT{arithmetic::IntervalParams{lower, mid, 1}});
                }
            }
        }
        return t.lower() - 1;
    }

    template<class RetT>
    double find_t_root_interval_ITP(
        const FRepExpression<RetT>& expr, const FRepExpression<double>& expr_f,
        const BitMask& bit_mask, const renderer::Ray& ray, const arithmetic::IF& t,
        double eps) const {
        double k1 = 0.1;
        double k2 = 1.5;
        int n0 = 0;
        int n1_2 = static_cast<int>(std::ceil(log2((t.upper() - t.lower()) / (2 * eps))));
        int n_max = n1_2 + n0;
        std::stack<std::pair<RetT, int>> t_ranges;
        t_ranges.push({RetT{arithmetic::IntervalParams{t.lower(), t.upper(), 0}}, 0});
        while (t_ranges.size() != 0) {
            const double a = t_ranges.top().first.lower();
            const double b = t_ranges.top().first.upper();
            if (b < 0) {
                t_ranges.pop();
                continue;
            }
            const int j = t_ranges.top().second;
            const double y_a = expr_f(ray(a), bit_mask);
            const double y_b = expr_f(ray(b), bit_mask);
            XYZ<RetT> r_pos;
            for (typename XYZ<RetT>::Index i = 0; i < 3; ++i) {
                r_pos(i) = RetT{ray.origin_(i)} + t_ranges.top().first * ray.direction_(i);
            }
            const RetT f = expr(r_pos, bit_mask);
            // std::cout << r.x() << " " << r.y() << " " << r.z() << std::endl;
            t_ranges.pop();
            if (f.lower() * f.upper() <= std::numeric_limits<double>::epsilon()) {
                if (std::abs(b - a) < 2 * eps) {
                    if (y_a * y_b <= std::numeric_limits<double>::epsilon()) {
                        return a;
                    }
                } else {
                    const double x1_2 = (a + b) / 2;
                    const double r = eps * (1 << (n_max - j)) - (b - a) / 2;
                    const double delta = k1 * std::pow(b - a, k2);
                    const double x_f = (y_b * a - y_a * b) / (y_b - y_a);
                    const int sigma = arithmetic::detail::sgn(x1_2 - x_f);
                    const double x_t = delta <= std::abs(x1_2 - x_f) ? x_f + sigma * delta : x1_2;
                    const double x_itp = r >= std::abs(x_t - x1_2) ? x_t : x1_2 - sigma * r;
                    std::cout << a << " " << b << " " << x_itp << std::endl;
                    t_ranges.push({RetT{arithmetic::IntervalParams{x_itp, b, 0}}, j + 1});
                    t_ranges.push({RetT{arithmetic::IntervalParams{a, x_itp, 0}}, j + 1});
                }
            }
        }
        return t.lower() - 1;
    }

    IJK<3> next_voxel(IJK<3> ijk, const renderer::Ray& ray, const Eigen::Vector3d& step) const {
        XYZ<double> vc = voxel_center(ijk);
        Eigen::Vector3d t_max =
            (vc + voxel_size_.cwiseProduct(step) / 2. - ray.origin_).cwiseQuotient(ray.direction_);
        // std::cout << "\nt_max: " << t_max << std::endl;
        // If step = -1 and one of the ijk components is equal to 1, we get a large number which
        // is definitely larger than our partition, that is why it works.
        if (t_max.x() < t_max.y()) {
            if (t_max.x() < t_max.z()) {
                ijk.i() += (step.x() > 0) * 2 - 1;
            } else {
                ijk.k() += (step.z() > 0) * 2 - 1;
            }
        } else {
            if (t_max.y() < t_max.z()) {
                ijk.j() += (step.y() > 0) * 2 - 1;
            } else {
                ijk.k() += (step.z() > 0) * 2 - 1;
            }
        }
        return ijk;
    }

    DomainRetT voxel_t(IJK<3> ijk, const renderer::Ray& ray) const {
        Domain<3> voxel_domain = voxel(ijk);
        DomainRetT t_x = (voxel_domain.x() - ray.origin_.x()) / ray.direction_.x();
        DomainRetT t_y = (voxel_domain.y() - ray.origin_.y()) / ray.direction_.y();
        DomainRetT t_z = (voxel_domain.z() - ray.origin_.z()) / ray.direction_.z();

        DomainRetT t{
            std::max(t_x.lower(), std::max(t_y.lower(), t_z.lower())),
            std::min(t_x.upper(), std::min(t_y.upper(), t_z.upper()))};
        // arithmetic::IF t = boost::numeric::intersect(t_x, boost::numeric::intersect(t_y,
        // t_z));
        return t;
    }

    Domain<3> domain_;

    Eigen::Vector3<size_t> partition_;
    Eigen::Vector3d voxel_size_;
    Grid3D bit_masks_;
};

} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_3D_HPP
#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_PRIMITIVES_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_PRIMITIVES_HPP

#include <iostream>
#include <numeric>

#include <Eigen/Dense>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/interval_params.hpp"

namespace geometry_kernel {

template<class T, int dim = 3>
using XYZ = Eigen::Vector<T, dim>;

using Color = Eigen::Vector3<double>;

// Phong reflection model
struct Material {
    Color color_base = {1, 1, 1};
    Color color_spec = {1, 1, 1};
    double k_a = 0.4;
    double k_d = 0.75;
    double k_s = 0.25;
    Color I_a = {1, 1, 1};
    double shininess = 4;
};

template<class T, int d = 3>
struct Primitive {
    using RetT = T;
    static constexpr size_t arity = 0;
    static constexpr int dim = d;
    Eigen::Matrix<RetT, dim + 1, dim + 1> affine_matrix_;
    Material material;

    Primitive(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : affine_matrix_(Eigen::Matrix<T, dim + 1, dim + 1>::Zero()) {
        affine_matrix_.template topLeftCorner<dim, dim>() = transform_matrix;
        affine_matrix_.template block<dim, 1>(0, dim) = origin;
        affine_matrix_(dim, dim) = 1;
        affine_matrix_ = affine_matrix_.inverse().eval();
    }

    XYZ<T, dim> affine_transform(const XYZ<RetT, dim>& xyz) const {
        Eigen::Vector<T, dim + 1> xyz_augmented = Eigen::Vector<T, dim + 1>::Ones();
        xyz_augmented.template head<dim>() = xyz;
        return arithmetic::interval_matrix_multiply<T, dim + 1, dim + 1, 1>(
                   affine_matrix_, xyz_augmented)
            .template head<dim>();
    }
};

template<class T, int dim = 3>
struct HalfSpace : public Primitive<T, dim> {
    using RetT = T;
    // using Primitive<T, dim>::dim;

    static constexpr std::string_view name{"HalfSpace"};

    XYZ<double, dim> normal_;

    /**
     * @brief Construct a Half Space object defined by normal, which are headed in the region (f >
     * 0).
     * @param origin Optional 3D origin shift.
     * @param transform_matrix Optional rotation/transformation matrix.
     */
    HalfSpace(
        const XYZ<double, dim>& normal, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), normal_(normal) {}

    /**
     * @brief Construct a Half Space object defined by three points, which are ordered CCW.
     * @param p1 First point on the plane.
     * @param p2 Second point on the plane.
     * @param p3 Third point on the plane.
     * @param origin Optional 3D origin shift.
     * @param transform_matrix Optional rotation/transformation matrix.
     */
    HalfSpace(
        const XYZ<double, dim>& p1, const XYZ<double, dim>& p2, const XYZ<double, dim>& p3,
        [[maybe_unused]] const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(p1.template cast<RetT>(), transform_matrix) {
        XYZ<double, dim> v1 = p2 - p1;
        XYZ<double, dim> v2 = p3 - p1;
        // The normal vector orientation convention follows the right-hand rule.
        normal_ = v1.cross(v2);
        normal_.normalize();
    }

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        return std::inner_product(normal_.begin(), normal_.end(), xyz_new.begin(), RetT{0});
        // return normal_.x() * r_new.x() + normal_.y() * r_new.y() + normal_.z() * r_new.z();
    }
};

template<class T, int dim = 3>
struct CircleXY : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"CircleXY"};

    double radius_;

    CircleXY(
        double radius, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), radius_(radius) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        return radius_ -
               sqrt(std::inner_product(
                   xyz_new.begin(), std::next(xyz_new.begin(), 2), xyz_new.begin(), RetT{0}));
    }
};

template<class T, int dim = 3>
struct Sphere : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Sphere"};

    double radius_;

    Sphere(
        double radius, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), radius_(radius) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        return RetT{radius_} -
               sqrt(std::inner_product(xyz_new.begin(), xyz_new.end(), xyz_new.begin(), RetT{0}));
    }
};

template<class T, int dim = 3>
struct Ellipsoid : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Ellipsoid"};

    double radius_x_;
    double radius_y_;
    double radius_z_;

    Ellipsoid(
        double radius_x, double radius_y, double radius_z,
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix),
          radius_x_(radius_x),
          radius_y_(radius_y),
          radius_z_(radius_z) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        if constexpr (dim < 3) {
            XYZ<RetT, 3> xyz_new = XYZ<RetT, 3>::Zero();
            xyz_new.template head<dim>() = this->affine_transform(xyz);
            return RetT{1} - sqrt(
                                 xyz_new.x() * xyz_new.x() / (radius_x_ * radius_x_) +
                                 xyz_new.y() * xyz_new.y() / (radius_y_ * radius_y_) +
                                 xyz_new.z() * xyz_new.z() / (radius_z_ * radius_z_));
        } else {
            const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

            return RetT{1} - sqrt(
                                 xyz_new.x() * xyz_new.x() / (radius_x_ * radius_x_) +
                                 xyz_new.y() * xyz_new.y() / (radius_y_ * radius_y_) +
                                 xyz_new.z() * xyz_new.z() / (radius_z_ * radius_z_));
        }
    }
};

template<class T, int dim = 3>
struct RectangleXY : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"RectangleXY"};

    double x_side_;
    double y_side_;

    RectangleXY(
        double x_side, double y_side, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), x_side_(x_side), y_side_(y_side) {}

    RectangleXY(const arithmetic::IF& x, const arithmetic::IF& y)
        : RectangleXY(
              x.radius() * 2, y.radius() * 2, {x.lower() + x.radius(), y.lower() + y.radius(), 0}) {
    }

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        RetT f1 = x_side_ * x_side_ / 4 - xyz_new.x() * xyz_new.x();
        RetT f2 = y_side_ * y_side_ / 4 - xyz_new.y() * xyz_new.y();
        return f1 + f2 - sqrt(f1 * f1 + f2 * f2);
    }
};

template<class T, int dim = 3>
struct Gyroid : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Gyroid"};

    Gyroid(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        if constexpr (dim < 3) {
            XYZ<RetT, 3> xyz_new = XYZ<RetT, 3>::Zero();
            xyz_new.template head<dim>() = this->affine_transform(xyz);
            return (
                sin(RetT{2} * xyz_new.x()) * cos(RetT{2} * xyz_new.y()) +
                sin(RetT{2} * xyz_new.y()) * cos(RetT{2} * xyz_new.z()) +
                sin(RetT{2} * xyz_new.z()) * cos(RetT{2} * xyz_new.x()));
        } else {
            const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
            return (
                sin(RetT{2} * xyz_new.x()) * cos(RetT{2} * xyz_new.y()) +
                sin(RetT{2} * xyz_new.y()) * cos(RetT{2} * xyz_new.z()) +
                sin(RetT{2} * xyz_new.z()) * cos(RetT{2} * xyz_new.x()));
        }
    }
};

template<class T, int dim = 3>
struct Star : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Star"};

    Star(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        if constexpr (dim < 3) {
            XYZ<RetT, 3> xyz_new = XYZ<RetT, 3>::Zero();
            xyz_new.template head<dim>() = this->affine_transform(xyz);
            return -(
                pow(xyz_new.x(), 4) * pow(xyz_new.y(), 4) +
                RetT{2} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 6) +
                RetT{2} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 4) * pow(xyz_new.z(), 2) +
                pow(xyz_new.y(), 8) + RetT{2} * pow(xyz_new.y(), 6) * pow(xyz_new.z(), 2) +
                pow(xyz_new.y(), 4) * pow(xyz_new.z(), 4) -
                RetT{4} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 4) -
                RetT{4} * pow(xyz_new.y(), 4) * pow(xyz_new.z(), 2) -
                RetT{16} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 2) * pow(xyz_new.z(), 2) +
                RetT{16} * pow(xyz_new.x(), 2) * pow(xyz_new.z(), 2));
        } else {
            const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
            return -(
                pow(xyz_new.x(), 4) * pow(xyz_new.y(), 4) +
                RetT{2} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 6) +
                RetT{2} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 4) * pow(xyz_new.z(), 2) +
                pow(xyz_new.y(), 8) + RetT{2} * pow(xyz_new.y(), 6) * pow(xyz_new.z(), 2) +
                pow(xyz_new.y(), 4) * pow(xyz_new.z(), 4) -
                RetT{4} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 4) -
                RetT{4} * pow(xyz_new.y(), 4) * pow(xyz_new.z(), 2) -
                RetT{16} * pow(xyz_new.x(), 2) * pow(xyz_new.y(), 2) * pow(xyz_new.z(), 2) +
                RetT{16} * pow(xyz_new.x(), 2) * pow(xyz_new.z(), 2));
        }
    }
};

template<class T, int dim = 3>
struct LemniscateBernoulli : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Lemniscate of Bernoulli"};

    double par_;

    LemniscateBernoulli(
        double par, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), par_(par) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        return par_ * par_ * (pow(xyz_new.x(), 2) - pow(xyz_new.y(), 2)) -
               pow(pow(xyz_new.x(), 2) + pow(xyz_new.y(), 2), 2);
    }
};

template<class T, int dim = 3>
struct CassiniOval : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Cassini oval"};

    double a_, b_;

    CassiniOval(
        double a, double b, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), a_(a), b_(b) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);

        return pow(b_, 4) - (pow(xyz_new.x() - a_, 2) + pow(xyz_new.y(), 2)) *
                                (pow(xyz_new.x() + a_, 2) + pow(xyz_new.y(), 2));
    }
};

template<class T, int dim = 3>
struct Mitchell : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Mitchell"};

    Mitchell(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
        RetT z = 0;
        if constexpr (dim >= 3) {
            z = xyz_new.z();
        }

        return RetT{20} * (pow(xyz_new.x(), 2) + pow(xyz_new.y(), 2) + pow(z, 2)) -
               RetT{4} * (pow(xyz_new.x(), 4) + pow(pow(xyz_new.y(), 2) + pow(z, 2), 2)) -
               RetT{17} * pow(xyz_new.x(), 2) * (pow(xyz_new.y(), 2) + pow(z, 2)) -
               RetT{17};
        // return pow(b_, 4) - (pow(xyz_new.x() - a_, 2) + pow(xyz_new.y(), 2)) *
        //                         (pow(xyz_new.x() + a_, 2) + pow(xyz_new.y(), 2));
    }
};

template<class T, int dim = 3>
struct Bretzel : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Bretzel"};

    Bretzel(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
        const RetT x2 = pow(xyz_new.x(), 2);
        const RetT y2 = pow(xyz_new.y(), 2);
        RetT z2 = 0;
        if constexpr (dim >= 3) {
            z2 = pow(xyz_new.z(), 2);
        }

        const RetT polynomial =
            x2 * pow(RetT{1.21} - x2, 2) * pow(RetT{3.8} - x2, 3) - RetT{10} * y2;

        return RetT{2} - RetT{60} * z2 - pow(polynomial, 2);
    }
};

template<class T, int dim = 3>
struct Decocube : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Decocube"};

    Decocube(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
        const RetT x2 = pow(xyz_new.x(), 2);
        const RetT y2 = pow(xyz_new.y(), 2);
        RetT z2 = 0;
        if constexpr (dim >= 3) {
            z2 = pow(xyz_new.z(), 2);
        }

        const RetT term_xy = pow(x2 + y2 - RetT{0.82}, 2) + pow(z2 - RetT{1}, 2);
        const RetT term_yz = pow(y2 + z2 - RetT{0.82}, 2) + pow(x2 - RetT{1}, 2);
        const RetT term_xz = pow(x2 + z2 - RetT{0.82}, 2) + pow(y2 - RetT{1}, 2);

        return RetT{0.02} - term_xy * term_yz * term_xz;
    }
};

template<class T, int dim = 3>
struct SphereWithNoise : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"SphereWithNoise"};

    SphereWithNoise(
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix) {}

    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
        const RetT x = xyz_new.x();
        const RetT y = xyz_new.y();
        RetT z = 0;
        if constexpr (dim >= 3) {
            z = xyz_new.z();
        }

        const RetT base = RetT{81} - x * x - y * y - z * z;

        const RetT wave_x = RetT{3.8} * sin(RetT{1.5} * x) +
                            sin(RetT{1.111} * x + RetT{1.1} * sin(RetT{1.5} * x)) * RetT{1.624};
        const RetT wave_y = RetT{3.8} * sin(RetT{1.5} * y) +
                            sin(RetT{1.111} * y + RetT{1.1} * sin(RetT{1.5} * y)) * RetT{1.299};
        const RetT wave_z = RetT{3.8} * sin(RetT{1.5} * z) +
                            sin(RetT{1.111} * z + RetT{1.1} * sin(RetT{1.5} * z)) * RetT{2.598};

        return base + wave_x * wave_y * wave_z;
    }
};

template<class T, int dim = 3>
struct Implicit : public Primitive<T, dim> {
    using RetT = T;

    static constexpr std::string_view name{"Implicit"};

    // Store the function/lambda defining the shape f(x,y,z) >= 0
    std::function<RetT(const XYZ<RetT, dim>&)> func_;

    // Constructor takes the defining function
    Implicit(
        std::function<RetT(const XYZ<RetT, dim>&)> function,
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : Primitive<RetT, dim>(origin, transform_matrix), func_(std::move(function)) {}

    // Evaluate the function at a point r
    RetT operator()(const XYZ<RetT, dim>& xyz) const {
        // Apply the inverse affine transform to the point r
        const XYZ<RetT, dim> xyz_new = this->affine_transform(xyz);
        // Call the stored function with the transformed point
        return func_(xyz_new);
    }
};

} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_PRIMITIVES_HPP

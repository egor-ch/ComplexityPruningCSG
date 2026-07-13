#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_COMPOSITE_SHAPES_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_COMPOSITE_SHAPES_HPP

#include "expression.hpp"
#include "arithmetic/ia/simple_if.hpp"

namespace geometry_kernel {

// Old half-space-intersection Box (kept for future reference).
template<class T, int dim = 3>
struct Box {
    using RetT = T;

    FRepExpression<RetT, dim> box;

    Box(double x_side, double y_side, double z_side,
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
        box = (HalfSpace<RetT, dim>({1, 0, 0}, {-x_side / 2., 0, 0}) &&
               HalfSpace<RetT, dim>({-1, 0, 0}, {x_side / 2., 0, 0}) &&
               HalfSpace<RetT, dim>({0, 1, 0}, {0, -y_side / 2., 0}) &&
               HalfSpace<RetT, dim>({0, -1, 0}, {0, y_side / 2., 0}) &&
               HalfSpace<RetT, dim>({0, 0, 1}, {0, 0, -z_side / 2.}) &&
               HalfSpace<RetT, dim>({0, 0, -1}, {0, 0, z_side / 2.})) |
              TranslateBy<RetT>(origin) | Rotate<RetT>(transform_matrix);
    }

    Box(const arithmetic::SimpleIF& x, const arithmetic::SimpleIF& y, const arithmetic::SimpleIF& z)
        : Box(x.radius() * 2, y.radius() * 2, z.radius() * 2,
              {x.lower() + x.radius(), y.lower() + y.radius(), z.lower() + z.radius()}) {}

    FRepExpression<RetT, dim> operator()() const { return box; }
};

// Box defined via Inigo Quilez's exact box SDF (https://www.youtube.com/watch?v=62-pRVZuS5c):
//     float sdBox(vec3 p, vec3 b) {
//         vec3 q = abs(p) - b;
//         return length(max(q,0.0)) + min(max(q.x,max(q.y,q.z)),0.0);
//     }
// The SDF is negated because F-Rep convention is f > 0 inside the shape.
// template<class T, int dim = 3>
// struct Box {
//     using RetT = T;

//     FRepExpression<RetT, dim> box;

//     Box(double x_side, double y_side, double z_side,
//         const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
//         const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
//         const XYZ<double, dim> half_sides{x_side / 2., y_side / 2., z_side / 2.};
//         auto sdf = [half_sides](const XYZ<RetT, dim>& pos) -> RetT {
//             using std::abs;
//             const RetT zero{0};
//             const RetT q_x = abs(pos.x()) - RetT{half_sides.x()};
//             const RetT q_y = abs(pos.y()) - RetT{half_sides.y()};
//             const RetT q_z = abs(pos.z()) - RetT{half_sides.z()};
//             const RetT mqx = max(q_x, zero);
//             const RetT mqy = max(q_y, zero);
//             const RetT mqz = max(q_z, zero);
//             const RetT outside = sqrt(mqx * mqx + mqy * mqy + mqz * mqz);
//             const RetT inside = min(max(q_x, max(q_y, q_z)), zero);
//             return -(outside + inside);
//         };
//         box = FRepExpression<RetT, dim>(Implicit<RetT, dim>(sdf, origin, transform_matrix));
//     }

//     Box(const arithmetic::SimpleIF& x, const arithmetic::SimpleIF& y, const arithmetic::SimpleIF& z)
//         : Box(x.radius() * 2, y.radius() * 2, z.radius() * 2,
//               {x.lower() + x.radius(), y.lower() + y.radius(), z.lower() + z.radius()}) {}

//     FRepExpression<RetT, dim> operator()() const { return box; }
// };

template<class T, int dim = 3>
struct CylinderZ {
    using RetT = T;
    

    FRepExpression<RetT, dim> cylinder;

    CylinderZ(
        double radius, double height, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
        cylinder =
            (CircleXY<RetT, dim>(radius) && HalfSpace<RetT, dim>({0, 0, -1}, {0, 0, height}) &&
             HalfSpace<RetT, dim>({0, 0, 1})) |
            TranslateBy<RetT>(origin) | Rotate<RetT>(transform_matrix);
    }

    FRepExpression<RetT, dim> operator()() const { return cylinder; }
};

template<class T, int dim = 3>
struct RingXY {
    using RetT = T;
    

    FRepExpression<RetT, dim> ring;

    RingXY(
        double inner_radius, double outer_radius, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
        ring = (CircleXY<RetT, dim>(outer_radius) && !CircleXY<RetT, dim>(inner_radius)) |
               TranslateBy<RetT, dim>(origin) | Rotate<RetT, dim>(transform_matrix);
    }

    FRepExpression<RetT, dim> operator()() const { return ring; }
};

template<class T, int dim = 3>
struct ConvexPolygonXY {
    using RetT = T; // Use the template parameter T as RetT
    

    FRepExpression<RetT, dim> polygon; // Stores the final F-Rep expression

    /**
     * @brief Construct a new Convex Polygon 2D object
     *
     * @param points Vector of 2D points defining the polygon vertices in counter-clockwise order.
     * @param origin Optional 3D origin for the polygon's plane.
     * @param transform_matrix Optional rotation/transformation matrix for the polygon.
     */
    ConvexPolygonXY(
        const std::vector<Eigen::Vector2d>& points, const XYZ<RetT, dim>& origin = XYZ<RetT, dim>(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
        if (points.size() < 3) {
            // Handle invalid input: return an empty expression or throw
            // For simplicity, creating an expression that is always negative (empty set)
            // A better approach might be throwing an exception.
            throw std::invalid_argument("ConvexPolygonXY requires at least 3 points.");
            // polygon = FRepExpression<RetT>(HalfSpace<RetT>({1,0,0},{1,0,0})) &&
            //           FRepExpression<RetT>(HalfSpace<RetT>({-1,0,0},{-1,0,0})); // Intersection
            //           of disjoint sets = empty
            // return;
        }

        FRepExpression<RetT, dim> intersection_result; // Temporary expression

        for (size_t i = 0; i < points.size(); ++i) {
            const Eigen::Vector2d& p1_2d = points[i];
            const Eigen::Vector2d& p2_2d =
                points[(i + 1) % points.size()]; // Wrap around for the last edge

            // Calculate the outward normal for the edge (p1 -> p2) assuming CCW order
            double dx = p2_2d.x() - p1_2d.x();
            double dy = p2_2d.y() - p1_2d.y();
            Eigen::Vector2d normal_2d = {dy, -dx}; // Perpendicular vector pointing outwards for CCW

            // Normalize the normal (optional but recommended for consistent F-Rep values)
            double norm_mag =
                std::sqrt(normal_2d.x() * normal_2d.x() + normal_2d.y() * normal_2d.y());
            // Avoid division by zero if points are coincident
            if (std::abs(static_cast<double>(norm_mag)) > 1e-9) { // Use a tolerance check
                normal_2d /= norm_mag;
            } else {
                continue; // Skip degenerate edges where p1 == p2
            }

            // Create 3D normal and a point on the edge line (use p1)
            XYZ<double, dim> normal_3d = XYZ<double, dim>::Zero();
            XYZ<RetT, dim> point_on_line_3d = XYZ<RetT, dim>::Zero();
            normal_3d.template head<2>() = normal_2d; // Set x and y components, z remains 0
            point_on_line_3d.template head<2>() = p1_2d.template cast<RetT>();
            // normal_3d.x() = normal_2d.x();
            // normal_3d.y() = normal_2d.y();
            // XYZ<double, dim> normal_3d = {normal_2d.x(), normal_2d.y(), 0};
            // XYZ<RetT, dim> point_on_line_3d = {p1_2d.x(), p1_2d.y(), 0};

            // Define the half-space. HalfSpace defines normal*(r-p) >= 0.
            // We want the region *inside* the polygon, where normal*(r-p) <= 0 for the outward
            // normal. So, we need to negate the HalfSpace primitive.
            FRepExpression<RetT, dim> edge_half_space(
                HalfSpace<RetT, dim>(-normal_3d, point_on_line_3d));

            if (i == 0) {
                intersection_result = edge_half_space; // Initialize with the first half-space
            } else {
                intersection_result =
                    intersection_result && edge_half_space; // Intersect with subsequent half-spaces
            }
        }

        // Apply overall transformations like in Box and CylinderZ
        // The pipe operator applies transformations to the expression structure
        polygon = intersection_result | TranslateBy<RetT, dim>(origin) | Rotate<RetT, dim>(transform_matrix);
    }

    // Operator to get the F-Rep expression, similar to Box and CylinderZ
    FRepExpression<RetT, dim> operator()() const { return polygon; }
};

template<class T, int dim = 3>
struct PyramidZ {
    using RetT = T;
    

    FRepExpression<RetT, dim> pyramid; // Stores the final F-Rep expression

    /**
     * @brief Construct a new Pyramid object with a rectangular base on the XY plane (z=0) centered
     * at (0, 0, 0) and apex along the Z-axis.
     * @param base_x_side The width of the rectangular base along the X-axis.
     * @param base_y_side The depth of the rectangular base along the Y-axis.
     * @param height The height of the pyramid along the positive Z-axis.
     * @param origin Optional overall origin shift applied to the entire pyramid.
     * @param transform_matrix Optional overall rotation/transformation.
     */
    PyramidZ(
        double base_x_side, double base_y_side, double height,
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity()) {
        if (base_x_side <= 0 || base_y_side <= 0 || height <= 0) {
            throw std::invalid_argument("PyramidZ dimensions (sides, height) must be positive.");
        }

        const XYZ<double> b1{-base_x_side / 2., -base_y_side / 2., 0};
        const XYZ<double> b2{base_x_side / 2., -base_y_side / 2., 0};
        const XYZ<double> b3{base_x_side / 2., base_y_side / 2., 0};
        const XYZ<double> b4{-base_x_side / 2., base_y_side / 2., 0};
        const XYZ<double> b5{0, 0, height};

        pyramid =
            (RectangleXY<RetT, dim>(base_x_side, base_y_side) && HalfSpace<RetT, dim>({0, 0, 1}) &&
             HalfSpace<RetT, dim>(b2, b1, b5) && HalfSpace<RetT, dim>(b3, b2, b5) &&
             HalfSpace<RetT, dim>(b4, b3, b5) && HalfSpace<RetT, dim>(b1, b4, b5)) |
            TranslateBy<RetT>(origin) | Rotate<RetT>(transform_matrix);
    }

    PyramidZ(
        const arithmetic::IF& x, const arithmetic::IF& y, double height,
        const XYZ<RetT, dim>& origin = XYZ<RetT, dim>::Zero(),
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix = Eigen::Matrix<RetT, dim, dim>::Identity())
        : PyramidZ(
              x.radius() * 2, y.radius() * 2, height,
              XYZ<RetT, dim>{x.lower() + x.radius(), y.lower() + y.radius(), 0} + origin,
              transform_matrix) {}

    // Operator to get the final F-Rep expression
    FRepExpression<RetT, dim> operator()() const { return pyramid; }
};

} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_COMPOSITE_SHAPES_HPP
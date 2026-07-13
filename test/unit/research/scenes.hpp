
#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/spatial/voxel_grid_3d.hpp"
#include "renderer/camera.hpp"

namespace geometry_kernel {
namespace {

template<class RetT>
struct SceneGears {
    static constexpr std::string_view name{"Scene_Gears"};

    const Domain<3> domain = {arithmetic::IF{-1, 1}, arithmetic::IF{-1, 1}, arithmetic::IF{-0.1, 0.2}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector3<size_t> N_voxels = {140, 140, 20};

    FRepExpression<RetT> create() {
        // FRepExpression<RetT> big_ring = RingXY<RetT>(0.15, 0.5)();
        std::vector<Eigen::Vector2d> tooth_points = {
            {0.0, 0.0}, {1.0, 0.0}, {1.0, 0.8}, {0.8, 1.6}, {0.2, 1.6}, {0.0, 0.8} // CCW order
        };

        // Scale
        for (size_t i = 0; i < tooth_points.size(); ++i) {
            tooth_points[i] /= 10;
        }

        Eigen::Vector2d center{0, 0};
        for (size_t i = 0; i < tooth_points.size(); ++i) {
            center += tooth_points[i];
        }
        center /= tooth_points.size();

        FRepExpression<RetT> tooth =
            ConvexPolygonXY<RetT>(tooth_points, {-center(0), -center(1), 0})() |
            Rotate<RetT>({0, 0, 1}, -std::numbers::pi / 2);

        double inner_radius = 0.15;
        double outer_radius = 0.5;
        FRepExpression<RetT> big_gear = RingXY<RetT>(inner_radius, outer_radius)();
        int n = 20;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) / 2) * cos(angle);
            double y = (outer_radius + center(1) / 2) * sin(angle);
            big_gear =
                big_gear || (tooth | Rotate<RetT>({0, 0, 1}, angle) | TranslateBy<RetT>({x, y, 0}));
        }

        big_gear =
            big_gear && HalfSpace<RetT>({0, 0, 1}) && HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.1});

        // Second gear

        for (size_t i = 0; i < tooth_points.size(); ++i) {
            tooth_points[i] = tooth_points[i] * 3 / 4;
        }
        center = center * 3 / 4;

        FRepExpression<RetT> small_tooth =
            ConvexPolygonXY<RetT>(tooth_points, {-center(0), -center(1), 0})() |
            Rotate<RetT>({0, 0, 1}, -std::numbers::pi / 2);

        inner_radius = 0.13;
        outer_radius = 0.2;
        FRepExpression<RetT> gear_2 = RingXY<RetT>(inner_radius, outer_radius)();
        n = 10;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) * 5 / 6) * cos(angle);
            double y = (outer_radius + center(1) * 5 / 6) * sin(angle);
            gear_2 = gear_2 ||
                     (small_tooth | Rotate<RetT>({0, 0, 1}, angle) | TranslateBy<RetT>({x, y, 0}));
        }

        gear_2 = gear_2 && HalfSpace<RetT>({0, 0, 1}, {0, 0, -0.1}) &&
                 HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.2});

        // Third gear

        inner_radius = 0.16;
        outer_radius = 0.2;
        FRepExpression<RetT> gear_3 = RingXY<RetT>(inner_radius, outer_radius)();
        n = 10;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) * 5 / 6) * cos(angle);
            double y = (outer_radius + center(1) * 5 / 6) * sin(angle);
            gear_3 = gear_3 ||
                     (small_tooth | Rotate<RetT>({0, 0, 1}, angle) | TranslateBy<RetT>({x, y, 0}));
        }

        gear_3 = gear_3 && HalfSpace<RetT>({0, 0, 1}, {0, 0, 0.025}) &&
                 HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.075});

        // return gear_2;
        return (big_gear ||
                (gear_2 | Rotate<RetT>({0, 0, 1}, std::numbers::pi / 10) |
                 TranslateBy<RetT>({0.83, 0, 0})) ||
                (gear_3 | TranslateBy<RetT>({0, 0.87, 0}))) |
               TranslateBy<RetT>({-0.2, -0.27, 0});
    }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 3});
        camera.rotate({1, 0, 0}, -std::numbers::pi / 6);
        camera.rotate({0, 1, 0}, -std::numbers::pi / 6);
    }
};

template<class RetT>
struct SceneGyroid {
    static constexpr std::string_view name{"Scene_Gyroid"};

    const Domain<3> domain = {arithmetic::IF{-3, 3}, arithmetic::IF{-3, 3}, arithmetic::IF{-3, 3}};
    const renderer::Image image{2000, 2000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {30, 30, 30};

    FRepExpression<RetT> create() { return FRepExpression<RetT>(Gyroid<RetT>()); }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 12});
        camera.rotate({1, 0, 0}, -std::numbers::pi / 4);
        camera.rotate({0, 1, 0}, -std::numbers::pi / 4);
    }
};

template<typename RetT>
struct SceneArchitecture {
    static constexpr std::string_view name{"ArchitectureScene"};

    // Domain as set in the script: from [-50,-50,-20] to [50,50,20]
    const Domain<3> domain = {arithmetic::IF{-50, 50}, arithmetic::IF{-50, 50}, arithmetic::IF{-20, 20}};
    // Adjust image resolution as needed (here using placeholders)
    const renderer::Image image{300, 300};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 20};

private:
    //=======================================================================
    // 1. Create basic primitives and transformation helper functions
    //=======================================================================

    // Create arch: union of a rectangle and a circle.
    // The rectangle is defined via half-spaces (from [-r,0] to [r,h])
    // and the circle is centered at (0,h) with radius r.
    FRepExpression<RetT> create_arch() const {
        constexpr double h = 2.5;
        constexpr double r = 1.5;
        // Define rectangle as an intersection of half-spaces
        auto rectangle = RectangleXY<RetT>({-r, r}, {0, h});

        // CircleXY primitive as in the original script.
        auto circle = CircleXY<RetT>(r, {0, h, 0});
        return rectangle || circle;
    }

    // Create subpillar: union of a box, a scaled sphere (along z), a cylinder, and a small top
    // sphere.
    FRepExpression<RetT> create_subpillar() const {
        // --- Box component:
        arithmetic::IF box_x{5.7, 6.8};
        arithmetic::IF box_y{-0.2, 0.9};
        arithmetic::IF box_z{6, 8.3};
        auto box_shape = Box<RetT>(box_x, box_y, box_z)();

        // --- Scaled sphere along Z:
        Eigen::Vector3<RetT> sphere_center(6.25, 0.35, 8.1);
        // TranslateBy so that scaling along z happens about 8.3 (the intended base)
        auto scaled_sphere = Sphere<RetT>(0.5, sphere_center) | TranslateBy<RetT>({0, 0, -8.3}) |
                             Scale<RetT>(1.0, 1.0, 2.0) | TranslateBy<RetT>({0, 0, 8.3});

        // --- CylinderZ along z (base at 8.3, height 0.8)
        auto cylinder_shape = CylinderZ<RetT>(0.1, 0.8, {6.25, 0.35, 8.3})();

        // --- Small top sphere at (6.25, 0.35, 9.1)
        auto top_sphere = Sphere<RetT>(0.1, {6.25, 0.35, 9.1});

        return box_shape || scaled_sphere || cylinder_shape || top_sphere;
    }

    // Create railing cut: a box that is later subtracted (used also to create multiple cuts)
    FRepExpression<RetT> create_railing_cut() const {
        return Box<RetT>({0.1, 0.9}, {0, 1.0}, {6.9, 7.6})();
    }

    // Create railing multicut: union of copies of the railing cut translated along x.
    FRepExpression<RetT> create_railing_multicut() const {
        auto railing_cut_base = create_railing_cut();
        auto cut1 = railing_cut_base | TranslateBy<RetT>({2.9, 0, 0});
        auto cut2 = railing_cut_base | TranslateBy<RetT>({3.85, 0, 0});
        auto cut3 = railing_cut_base | TranslateBy<RetT>({4.8, 0, 0});
        return cut1 || cut2 || cut3;
    }

    FRepExpression<RetT> create_arches_tight() const {
        auto arch = create_arch();
        return extrude_z(
                   RectangleXY<RetT>({0, 12.5}, {0, 6}) && !(arch | TranslateBy<RetT>({2, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({5.5, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({9, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({12.5, 0, 0})),
                   0, 0.5) |
               Reflect<RetT>({0, -1, 1}) | Reflect<RetT>({1, 1, 0}) | TranslateBy<RetT>({6, 0, 0});
    }

    FRepExpression<RetT> stair_wall_cutouts() const {
        arithmetic::IF box_x{14, 14.8};
        arithmetic::IF box_y{-2.6, -0.6};
        arithmetic::IF box_z{5, 20};
        auto lambda_angled_cut = [](const XYZ<RetT>& p) -> RetT {
            return -((p.z() - RetT{5.0}) - (p.x() - RetT{14.0}) * RetT{0.8});
        };
        return Box<RetT>({14, 14.8}, {-2.6, -0.6}, {5, 20})() &&
                   !Implicit<RetT>(lambda_angled_cut) ||
               Box<RetT>({14, 14.8}, {1, 9.7}, {6.6, 9.5})() ||
               Box<RetT>({14, 15}, {1.2, 9.5}, {6.8, 9.3})();
    }

    FRepExpression<RetT> stairs_angle() const {
        auto lambda_stair_angle = [](const XYZ<RetT>& p) -> RetT {
            return -(RetT{3.0} * (p.z() - RetT{4.0}) - (p.y() + RetT{2.8}));
        };
        auto lambda_stair_cut_x1 = [](const XYZ<RetT>& p) -> RetT {
            return -(p.x() - RetT{14.5});
        };
        auto lambda_stair_cut_x2 = [](const XYZ<RetT>& p) -> RetT {
            return -(RetT{18.0} - p.x());
        };

        return Implicit<RetT>(lambda_stair_angle) && !Implicit<RetT>(lambda_stair_cut_x1) &&
               !Implicit<RetT>(lambda_stair_cut_x2);
    }

    FRepExpression<RetT> stairs() const {
        FRepExpression<RetT> stairs_angle_ = stairs_angle();
        auto lambda_cut_z37 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{3.7} - p.z()); };
        auto lambda_cut_y5 = [](const XYZ<RetT>& p) -> RetT { return -(p.y() + RetT{5.0}); };
        auto lambda_cut_z34 = [](const XYZ<RetT>& p) -> RetT { return -(p.z() - RetT{3.4}); };
        auto lambda_cut_z66 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{6.6} - p.z()); };

        auto seq_1 = stairs_angle_ | TranslateBy<RetT>({0, 0, 0.5});
        auto seq_diff = stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) ||
                        Implicit<RetT>(lambda_cut_z37) || Implicit<RetT>(lambda_cut_y5);

        auto seq_union =
            Box<RetT>({16, 18}, {-3.7, 0.3}, {3.4, 3.7})() ||
            Box<RetT>({0, 18}, {8.9, 12.5}, {6.3, 6.6})() ||
            ((stairs_angle_ | TranslateBy<RetT>({0, 0, 0.5}) &&
              !(stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) | Scale<RetT>(1, 1, 1))) |
             TranslateBy<RetT>({0, 5.25, 0.45})) &&
                !Implicit<RetT>(lambda_cut_z34) && !Implicit<RetT>(lambda_cut_z66);

        // Stair step generation
        auto generate_step_union = [&](int i_start, int i_end, const XYZ<RetT>& translation) {
            FRepExpression<RetT> result; // Start empty
            for (int i = i_start; i < i_end; ++i) {
                double i_d = static_cast<double>(i); // Use double for intermediate calc
                auto lambda_step_z = [i_d](const XYZ<RetT>& p) -> RetT {
                    return -(RetT{i_d * 0.171} - p.z()); // Construct T
                };
                auto lambda_step_y = [i_d](const XYZ<RetT>& p) -> RetT {
                    return -(p.y() - RetT{i_d / 2.0}); // Construct T
                };
                auto step_shape = FRepExpression<RetT>(Implicit<RetT>(lambda_step_z)) &&
                                  FRepExpression<RetT>(Implicit<RetT>(lambda_step_y));
                // Optimization: check if result is still logically empty if needed
                if (i == i_start /* && result represents empty */) {
                    result = step_shape;
                } else {
                    result = result || step_shape;
                }
            }
            return result | TranslateBy<RetT>(translation);
        };

        auto stair_steps_main = generate_step_union(0, 20, {0.0, 0.5, 3.7});
        auto stair_steps_cutout = generate_step_union(0, 5, {0.0, -5.7, 2.85});
        auto stairs_step_diff = stair_steps_main || stair_steps_cutout;

        auto stairs = (seq_1 && !seq_diff || seq_union) && !stairs_step_diff;
        return stairs;
    }

    FRepExpression<RetT> stair_wall() const {
        auto sw_box_base = Box<RetT>({14.5, 16}, {-5, 12.5}, {0, 10.0})();

        auto sw_diff_box1 = Box<RetT>({14, 18}, {-10, -0.6}, {7, 20})();
        auto sw_diff_box2 = Box<RetT>({14, 18}, {-5, -4}, {4, 20})();
        auto sw_diff_box3 = Box<RetT>({12, 18}, {10, 14}, {6.6, 10})();
        auto stair_wall_cutouts_ = stair_wall_cutouts();
        auto reflected_cutouts = stair_wall_cutouts_ | Reflect<RetT>({1, 0, 0}, {15.25, 0, 0});
        auto sw_difference = sw_box_base && !sw_diff_box1 && !sw_diff_box2 && !sw_diff_box3 &&
                             !stair_wall_cutouts_ && !reflected_cutouts;

        auto sw_union_box1 = Box<RetT>({14.7, 15.8}, {-3, -1.9}, {6.8, 7})();
        auto sw_union_box2 = Box<RetT>({14.3, 16.2}, {-0.8, 10}, {10, 10.2})();
        auto pyramid = PyramidZ<RetT>({14.5, 16}, {-4, -2.6}, 4, {0, 0, 6.8})();
        // auto pyramid = create_pyramid_z({14.5, -4.0}, {16.0, -2.6}, 6.8, 4.0);
        auto lambda_cut_z74 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{7.4} - p.z()); };
        auto pyramid_diff = pyramid && !Implicit<RetT>(lambda_cut_z74);

        auto circle1_seq = CircleXY<RetT>(1.5);
        auto extruded_circle1 = extrude_z(FRepExpression<RetT>(circle1_seq), -0.45, 0.45) |
                                Reflect<RetT>({1, 0, 1}) | TranslateBy<RetT>({15.25, -0.6, 6.8});

        auto ring_shape = RingXY<RetT>(1.3, 1.5)();
        auto lambda_z_positive = [](const XYZ<RetT>& p) -> RetT { return -p.z(); };
        auto extruded_ring_seq = (extrude_z(ring_shape, -0.55, 0.55) | Reflect<RetT>({1, 0, 1}) &&
                                  !Implicit<RetT>(lambda_z_positive)) |
                                 TranslateBy<RetT>({15.25, -0.6, 6.8});

        auto stair_wall = sw_difference || sw_union_box1 || sw_union_box2 || pyramid_diff ||
                          extruded_circle1 || extruded_ring_seq; // Sequence block
        return stair_wall;
    }

    FRepExpression<RetT> arches() const {
        // auto rect_arches_base =
        //     HalfSpace<RetT>({1, 0, 0}, {0, 0, 0}) && HalfSpace<RetT>({-1, 0, 0}, {15.0, 0, 0}) &&
        //     HalfSpace<RetT>({0, 1, 0}, {0, 0, 0}) && HalfSpace<RetT>({0, -1, 0}, {0, 7.9, 0});
        auto arch = create_arch();
        auto arches_diff = RectangleXY<RetT>({0, 15}, {0, 7.9}) && !arch &&
                           !(arch | TranslateBy<RetT>({3.5, 0, 0})) &&
                           !(arch | TranslateBy<RetT>({9.0, 0, 0})) &&
                           !(arch | TranslateBy<RetT>({12.5, 0, 0}));
        auto extruded_arches = extrude_z(arches_diff, 0.0, 0.5);             // Step 1
        auto reflected_arches = extruded_arches | Reflect<RetT>({0, -1, 1}); // Step 2

        auto railing_box = Box<RetT>({0, 14.5}, {-0.1, 0.1}, {6.8, 7.7})();
        auto railing_cut = create_railing_cut();
        auto railing_multicut = create_railing_multicut();

        // auto moved_railing_cut1 = railing_cut_base | TranslateBy<RetT>({0.95, 0, 0});
        // auto moved_multicut1 = railing_multicut_base | TranslateBy<RetT>({3.8, 0, 0});
        // auto moved_multicut2 = railing_multicut_base | TranslateBy<RetT>({7.6, 0, 0});
        auto railing = railing_box || railing_cut ||
                       (railing_cut | TranslateBy<RetT>({0.95, 0, 0})) || railing_multicut ||
                       (railing_multicut | TranslateBy<RetT>({3.8, 0, 0})) ||
                       (railing_multicut | TranslateBy<RetT>({7.6, 0, 0})); // Step 3 definition

        // return reflected_arches && !railing;

        auto floor_box = Box<RetT>({0, 16.0}, {-5, 12.5}, {-0.5, 0})();
        auto balcony_box1 = Box<RetT>({0, 16.0}, {-0.4, 12.5}, {5.5, 5.8})();
        auto balcony_box2 = Box<RetT>({0, 16.0}, {-0.3, 12.5}, {5.8, 6.6})();
        auto balcony_box3 = Box<RetT>({0, 16.0}, {-0.4, 0}, {6.4, 6.7})();

        auto pillar_box = Box<RetT>({5.7, 6.8}, {-0.2, 0.9}, {0, 10})();
        auto pillar_scaled_sphere = Sphere<RetT>(0.5, {6.25, 0.35, 9.8}) |
                                    TranslateBy<RetT>({0, 0, -10.0}) | Scale<RetT>(1.0, 1.0, 2.0) |
                                    TranslateBy<RetT>({0, 0, 10.0});
        auto pillar_cylinder = CylinderZ<RetT>(0.1, 0.9, {6.25, 0.35, 10.0})();
        auto pillar_top_sphere = Sphere<RetT>(0.1, {6.25, 0.35, 10.9});
        auto pillar_full =
            pillar_box || pillar_scaled_sphere || pillar_cylinder || pillar_top_sphere;

        auto subpillar = create_subpillar();
        auto subpillar1 = subpillar | TranslateBy<RetT>({-3.8, 0, 0});
        auto subpillar2 = subpillar | TranslateBy<RetT>({3.8, 0, 0});
        auto subpillar3 = subpillar | TranslateBy<RetT>({7.6, 0, 0});
        auto internal_arches1 = create_arches_tight();
        auto internal_arches2 = internal_arches1 | TranslateBy<RetT>({8.2, 0, 0});

        auto arches = (reflected_arches && !railing) || floor_box || balcony_box1 ||
                      balcony_box2 || balcony_box3 || pillar_full || subpillar1 || subpillar2 ||
                      subpillar3 || stair_wall() || internal_arches1 || internal_arches2 ||
                      stairs(); // Step 4 Union
        return arches;
    }

    // Extrude a 2D shape along z between min_z and max_z.
    FRepExpression<RetT> extrude_z(
        const FRepExpression<RetT>& shape2d, RetT min_z, RetT max_z) const {
        auto bottom = HalfSpace<RetT>({0, 0, 1}, {0, 0, min_z});
        auto top = HalfSpace<RetT>({0, 0, -1}, {0, 0, max_z});
        return shape2d && bottom && top;
    }

    // Reflection helpers: these mirror the shape about the specified plane.
    // FRepExpression<RetT> reflect_x(const FRepExpression<RetT>& shape, RetT origin_x) const {
    //     return shape | TranslateBy<RetT>({-origin_x, 0, 0}) | Scale<RetT>(-1.0, 1.0, 1.0) |
    //            TranslateBy<RetT>({origin_x, 0, 0});
    // }

    // static FRepExpression<RetT> reflect_yz(const FRepExpression<RetT>& shape) {
    //     // Reflect about the YZ plane (i.e. mirror x)
    //     return shape | Scale<RetT>(-1.0, 1.0, 1.0);
    // }

    // static FRepExpression<RetT> reflect_xy(const FRepExpression<RetT>& shape) {
    //     // Reflect about the XY plane (mirror z)
    //     return shape | Scale<RetT>(1.0, 1.0, -1.0);
    // }

    // static FRepExpression<RetT> reflect_xz(const FRepExpression<RetT>& shape) {
    //     // Reflect about the XZ plane (mirror y)
    //     return shape | Scale<RetT>(1.0, -1.0, 1.0);
    // }

public:
    FRepExpression<RetT> create() {
        // return extrude_z(create_arch(), 0, 5);
        // return create_railing_multicut(create_railing_cut() | TranslateBy<RetT>({0, 0, -7}));
        // return stairs_angle() | TranslateBy<RetT>({-14, -2, -10});
        auto arches_ = arches();
        return (arches_  || arches_ | Reflect<RetT>({1, 0, 0})) | Rotate<RetT>({0, 0, 1}, -0.2 / 180. * std::numbers::pi) |
               Rotate<RetT>({1, 0, 0}, -1 / 180. * std::numbers::pi) | Scale<RetT>(1) |
               TranslateBy<RetT>({0, -0.15, 0});
    }

    void set_camera(renderer::Camera& camera) const {
        // Place the camera far along the Z-axis and tilt down
        camera.translate({0, 0, 50});
        camera.rotate({1, 0, 0}, std::numbers::pi / 3);
        camera.rotate({0, 0, 1}, std::numbers::pi / 4);
    }
};

} // namespace
} // namespace geometry_kernel
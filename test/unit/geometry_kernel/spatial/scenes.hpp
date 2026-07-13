#include <array>
#include <filesystem>

#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/frep/lipschitz_serializer.hpp"
#include "geometry_kernel/frep/primitives.hpp"
#include "geometry_kernel/spatial/voxel_grid_3d.hpp"
#include "renderer/camera.hpp"

namespace geometry_kernel {

template<class RetT>
struct SceneGears {
    static constexpr std::string_view name{"Scene_Gears"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 5;
    static constexpr int level_max = 15;

    const Domain<dim> domain = {DomainRetT{-1, 1}, DomainRetT{-1, 1}, DomainRetT{-1, 1}};
    const renderer::Image image{50, 50};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector3<size_t> N_voxels = {140, 140, 20};

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 4});
        // camera.translate({0, 0, 1.6}); // 2x
        // camera.translate({0, 0, 0.85});      // 4x
        camera.rotate({1, 0, 0}, std::numbers::pi / 3);
        camera.rotate({0, 0, 1}, -std::numbers::pi / 6);
        // camera.translate({0, 0.2, 0.1}); // 2x
        // camera.translate({0, 0.25, 0.145});    // 4x
    }

    FRepExpression<RetT, dim> create() {
        // FRepExpression<RetT, dim> big_ring = RingXY<RetT>(0.15, 0.5)();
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

        FRepExpression<RetT, dim> tooth =
            ConvexPolygonXY<RetT>(tooth_points, {-center(0), -center(1), 0})() |
            Rotate<RetT>({0, 0, 1}, -std::numbers::pi / 2);

        double inner_radius = 0.15;
        double outer_radius = 0.5;
        FRepExpression<RetT, dim> big_gear = RingXY<RetT>(inner_radius, outer_radius)();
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
        Material big_gear_material{};
        big_gear_material.color_base = Color{99, 122, 185} / 255.;
        // big_gear_material.color_spec = Color{99, 122, 185} / 255.;
        big_gear = big_gear | ChangeMaterial<RetT>(big_gear_material);

        // Second gear

        for (size_t i = 0; i < tooth_points.size(); ++i) {
            tooth_points[i] = tooth_points[i] * 3 / 4;
        }
        center = center * 3 / 4;

        FRepExpression<RetT, dim> small_tooth =
            ConvexPolygonXY<RetT>(tooth_points, {-center(0), -center(1), 0})() |
            Rotate<RetT>({0, 0, 1}, -std::numbers::pi / 2);

        inner_radius = 0.13;
        outer_radius = 0.2;
        FRepExpression<RetT, dim> gear_2 = RingXY<RetT>(inner_radius, outer_radius)();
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
        Material gear_2_material{};
        gear_2_material.color_base = Color{79, 183, 179} / 255.;
        // gear_2_material.color_spec = Color{79, 183, 179} / 255.;
        gear_2 = gear_2 | ChangeMaterial<RetT>(gear_2_material);
        // Third gear

        inner_radius = 0.16;
        outer_radius = 0.2;
        FRepExpression<RetT, dim> gear_3 = RingXY<RetT>(inner_radius, outer_radius)();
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

        Material gear_3_material{};
        gear_3_material.color_base = Color{168, 251, 211} / 255.;
        // gear_3_material.color_spec = Color{168, 251, 211} / 255.;
        gear_3 = gear_3 | ChangeMaterial<RetT>(gear_3_material);

        // return gear_2;
        return (big_gear ||
                (gear_2 | Rotate<RetT>({0, 0, 1}, std::numbers::pi / 10) |
                 TranslateBy<RetT>({0.83, 0, 0})) ||
                (gear_3 | TranslateBy<RetT>({0, 0.87, 0}))) |
               TranslateBy<RetT>({-0.2, -0.27, 0}) | Rotate<RetT>({1, 0, 0}, std::numbers::pi / 2);
    }
};

template<class RetT>
struct SceneGears2D {
    static constexpr std::string_view name{"Scene_Gears2D"};
    static constexpr int dim = 2;
    static constexpr int f_dim = 2;
    static constexpr int threshold = 3;
    static constexpr int level_max = 10;

    const Domain<dim> domain = {DomainRetT{-1, 1}, DomainRetT{-1, 1}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector2<size_t> partition = {1U << level_max, 1U << level_max};

    // FRepExpression<RetT, f_dim> create() {
    //     return SceneGears<RetT>().create() | Rotate<RetT>({1, 0, 0}, -std::numbers::pi / 2) |
    //            TranslateBy<RetT, f_dim>({0, 0, -0.05});
    // }
    FRepExpression<RetT, dim> create() {
        // FRepExpression<RetT, dim> big_ring = RingXY<RetT>(0.15, 0.5)();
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

        FRepExpression<RetT, dim> tooth =
            ConvexPolygonXY<RetT, dim>(tooth_points, {-center(0), -center(1)})() |
            Rotate<RetT, dim>({0, 0, 1}, -std::numbers::pi / 2);

        double inner_radius = 0.15;
        double outer_radius = 0.5;
        FRepExpression<RetT, dim> big_gear = RingXY<RetT, dim>(inner_radius, outer_radius)();
        int n = 20;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) / 2) * cos(angle);
            double y = (outer_radius + center(1) / 2) * sin(angle);
            big_gear =
                big_gear || (tooth | Rotate<RetT, dim>({0, 0, 1}, angle) | TranslateBy<RetT, dim>({x, y}));
        }

        // big_gear =
        //     big_gear && HalfSpace<RetT>({0, 0, 1}) && HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.1});
        Material big_gear_material{};
        big_gear_material.color_base = Color{99, 122, 185} / 255.;
        // big_gear_material.color_spec = Color{99, 122, 185} / 255.;
        big_gear = big_gear | ChangeMaterial<RetT, dim>(big_gear_material);

        // Second gear

        for (size_t i = 0; i < tooth_points.size(); ++i) {
            tooth_points[i] = tooth_points[i] * 3 / 4;
        }
        center = center * 3 / 4;

        FRepExpression<RetT, dim> small_tooth =
            ConvexPolygonXY<RetT, dim>(tooth_points, {-center(0), -center(1)})() |
            Rotate<RetT, dim>({0, 0, 1}, -std::numbers::pi / 2);

        inner_radius = 0.13;
        outer_radius = 0.2;
        FRepExpression<RetT, dim> gear_2 = RingXY<RetT, dim>(inner_radius, outer_radius)();
        n = 10;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) * 5 / 6) * cos(angle);
            double y = (outer_radius + center(1) * 5 / 6) * sin(angle);
            gear_2 = gear_2 ||
                     (small_tooth | Rotate<RetT, dim>({0, 0, 1}, angle) | TranslateBy<RetT, dim>({x, y}));
        }

        // gear_2 = gear_2 && HalfSpace<RetT>({0, 0, 1}, {0, 0, -0.1}) &&
        //          HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.2});
        Material gear_2_material{};
        gear_2_material.color_base = Color{79, 183, 179} / 255.;
        // gear_2_material.color_spec = Color{79, 183, 179} / 255.;
        gear_2 = gear_2 | ChangeMaterial<RetT, dim>(gear_2_material);
        // Third gear

        inner_radius = 0.16;
        outer_radius = 0.2;
        FRepExpression<RetT, dim> gear_3 = RingXY<RetT, dim>(inner_radius, outer_radius)();
        n = 10;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) * 5 / 6) * cos(angle);
            double y = (outer_radius + center(1) * 5 / 6) * sin(angle);
            gear_3 = gear_3 ||
                     (small_tooth | Rotate<RetT, dim>({0, 0, 1}, angle) | TranslateBy<RetT, dim>({x, y}));
        }

        // gear_3 = gear_3 && HalfSpace<RetT>({0, 0, 1}, {0, 0, 0.025}) &&
        //          HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.075});

        Material gear_3_material{};
        gear_3_material.color_base = Color{168, 251, 211} / 255.;
        // gear_3_material.color_spec = Color{168, 251, 211} / 255.;
        gear_3 = gear_3 | ChangeMaterial<RetT, dim>(gear_3_material);

        // return gear_2;
        return (big_gear ||
                (gear_2 | Rotate<RetT, dim>({0, 0, 1}, std::numbers::pi / 10) |
                 TranslateBy<RetT, dim>({0.83, 0})) ||
                (gear_3 | TranslateBy<RetT, dim>({0, 0.87}))) |
               TranslateBy<RetT, dim>({-0.2, -0.27});
    }
};

// Scene from Lipschitz pruning paper for comparison of IA and Lipschitz pruning methods
template<class RetT>
struct SceneSpheres2D {
    static constexpr std::string_view name{"Scene_Spheres2D"};
    static constexpr int dim = 2;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 3;
    static constexpr int level_max = 10;

    const Domain<dim> domain = {DomainRetT{-1, 1}, DomainRetT{-1, 1}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector2<size_t> partition = {1U << level_max, 1U << level_max};

    FRepExpression<RetT, f_dim> create() {
        return Sphere<RetT>(0.17, {0.3, 0.7, 0}) || Sphere<RetT>(0.3, {-0.2, 0.6, 0}) ||
               Sphere<RetT>(0.3, {-0.35, 0.35, 0}) || Sphere<RetT>(0.25, {-1, 0, 0}) ||
               Sphere<RetT>(0.25, {-0.9, -0.3, 0}) || Sphere<RetT>(0.25, {-0.6, -0.3, 0}) ||
               Sphere<RetT>(0.25, {-0.5, -0.7, 0}) || Sphere<RetT>(0.25, {-0.6, -1, 0}) ||
               Sphere<RetT>(0.2, {0.2, -1, 0}) || Sphere<RetT>(0.25, {1, 0, 0});
    }
};

template<class RetT>
struct SceneCircle2D {
    static constexpr std::string_view name{"Scene_Circle2D"};
    static constexpr int dim = 2;
    static constexpr int f_dim = 2;
    static constexpr int threshold = 3;
    static constexpr int level_max = 10;

    const Domain<dim> domain = {DomainRetT{-1, 1}, DomainRetT{-1, 1}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector2<size_t> partition = {1U << level_max, 1U << level_max};

    FRepExpression<RetT, f_dim> create() { return RingXY<RetT, 2>(0.2, 0.6)(); }
};

template<class RetT>
struct SceneManyGears {
    static constexpr std::string_view name{"Scene_ManyGears"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 20;
    static constexpr int level_max = 15;

    const Domain<dim> domain = {DomainRetT{-22, 22}, DomainRetT{-2, 42}, DomainRetT{-22, 22}};
    const renderer::Image image{5, 5};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector3<size_t> N_voxels = {140, 140, 20};

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 3});
        camera.rotate({1, 0, 0}, std::numbers::pi / 2.35);
        camera.rotate({0, 0, 1}, -std::numbers::pi / 15);
    }

    FRepExpression<RetT, f_dim> create() {
        // FRepExpression<RetT, dim> big_ring = RingXY<RetT>(0.15, 0.5)();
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

        FRepExpression<RetT, f_dim> tooth =
            ConvexPolygonXY<RetT>(tooth_points, {-center(0), -center(1), 0})() |
            Rotate<RetT>({0, 0, 1}, -std::numbers::pi / 2);

        double inner_radius = 0.15;
        double outer_radius = 0.5;
        FRepExpression<RetT, f_dim> big_gear = RingXY<RetT>(inner_radius, outer_radius)();
        int n = 20;
        for (int i = 0; i < n; ++i) {
            double angle = 2 * std::numbers::pi * i / n;
            double x = (outer_radius + center(0) / 2) * cos(angle);
            double y = (outer_radius + center(1) / 2) * sin(angle);
            big_gear =
                big_gear || (tooth | Rotate<RetT>({0, 0, 1}, angle) | TranslateBy<RetT>({x, y, 0}));
        }

        big_gear =
            (big_gear && HalfSpace<RetT>({0, 0, 1}) && HalfSpace<RetT>({0, 0, -1}, {0, 0, 0.1})) |
            Rotate<RetT>({1, 0, 0}, std::numbers::pi / 2);

        FRepExpression<RetT, f_dim> many_gears;

        double x_min = -20;
        double x_max = 20;
        double y_min = 0;
        double y_max = 40;
        double N_x = 11;
        double N_y = 11;
        double delta_x = (x_max - x_min) / (N_x - 1);
        double delta_y = (y_max - y_min) / (N_y - 1);
        for (double x = x_min; x <= x_max; x += delta_x) {
            for (double y = y_min; y <= y_max; y += delta_y) {
                if (x == x_min && y == y_min) {
                    many_gears =
                        FRepExpression<RetT, f_dim>(big_gear | TranslateBy<RetT>({x, y, 0}));
                } else {
                    many_gears = many_gears || (big_gear | TranslateBy<RetT>({x, y, 0}));
                }
            }
        }

        Material material{};
        material.color_base = Color{99, 122, 185} / 255.;
        // material.color_spec = Color{99, 122, 185} / 255.;
        return many_gears | ChangeMaterial<RetT>(material);
    }
};

template<class RetT>
struct SceneCSG {
    static constexpr std::string_view name{"Scene_CSG"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 8;
    static constexpr int level_max = 10;

    const Domain<dim> domain = {
        DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}};
    const renderer::Image image{5, 5};
    const renderer::Viewport viewport{0.65, 0.65};

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 4});
        camera.rotate({1, 0, 0}, std::numbers::pi - std::numbers::pi / 12.0);
        camera.rotate({0, 1, 0}, -std::numbers::pi / 6.0);
    }

    FRepExpression<RetT, f_dim> create() {
        using Expr = FRepExpression<RetT, f_dim>;
        auto implicit_expr = [](auto&& fn) {
            return Expr(Implicit<RetT, f_dim>(std::forward<decltype(fn)>(fn)));
        };

        auto slab_x =
            implicit_expr([](const XYZ<RetT, f_dim>& p) { return RetT{0.36} - p.x() * p.x(); });
        auto slab_y =
            implicit_expr([](const XYZ<RetT, f_dim>& p) { return RetT{0.36} - p.y() * p.y(); });
        auto slab_z =
            implicit_expr([](const XYZ<RetT, f_dim>& p) { return RetT{0.36} - p.z() * p.z(); });
        Expr b = slab_x && slab_y && slab_z;

        auto s = implicit_expr([](const XYZ<RetT, f_dim>& p) {
            return RetT{1.4} - (p.x() * p.x() + p.y() * p.y() + p.z() * p.z());
        });

        auto c1 = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return RetT{0.09} - p.y() * p.y() - p.z() * p.z(); });
        auto c2 = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return RetT{0.09} - p.x() * p.x() - p.z() * p.z(); });
        auto c3 = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return RetT{0.25} - p.x() * p.x() - p.y() * p.y(); });

        // auto c1_minus_c2 = c1 && !c2;
        // auto c3_minus_c4 = c3 && !c4;
        // auto core = (c1_minus_c2 || c3_minus_c4);

        // return b || (s && core);
        // return (b && !c5) || (core && s);
        return (((c1 || c2) && s) || b) && !c3;
    }
};

template<class RetT>
struct SceneSphereMicrostructure {
    static constexpr std::string_view name{"Scene_SphereMicrostructure"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 5;
    static constexpr int level_max = 12;

    const Domain<dim> domain = {
        DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}};
    const renderer::Image image{5, 5};
    const renderer::Viewport viewport{0.65, 0.65};

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 5});
        camera.rotate({1, 0, 0}, std::numbers::pi / 4.0);
        camera.rotate({0, 0, 1}, std::numbers::pi / 3.0);
    }

    FRepExpression<RetT, f_dim> create() {
        using Expr = FRepExpression<RetT, f_dim>;
        auto implicit_expr = [](auto&& fn) {
            return Expr(Implicit<RetT, f_dim>(std::forward<decltype(fn)>(fn)));
        };

        auto sphere_outer = implicit_expr([](const XYZ<RetT, f_dim>& p) {
            return RetT{1} - (p.x() * p.x() + p.y() * p.y() + p.z() * p.z());
        });
        auto sphere_inner = implicit_expr([](const XYZ<RetT, f_dim>& p) {
            return RetT{0.75} - (p.x() * p.x() + p.y() * p.y() + p.z() * p.z());
        });
        auto sin_x = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return sin(RetT{40} * p.x()) - RetT{0.9}; });
        auto sin_y = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return sin(RetT{40} * p.y()) - RetT{0.9}; });
        auto sin_z = implicit_expr(
            [](const XYZ<RetT, f_dim>& p) { return sin(RetT{40} * p.z()) - RetT{0.9}; });
        auto half_space_neg_z = implicit_expr([](const XYZ<RetT, f_dim>& p) { return -p.z(); });

        auto lattice = sphere_outer && ((sin_y && sin_z) || (sin_x && sin_y) || (sin_x && sin_z)) &&
                       half_space_neg_z;
        auto lower_cap = (sphere_outer && !sphere_inner) && half_space_neg_z;

        return lattice || lower_cap;
    }
};

template<class RetT>
struct SceneA {
    static constexpr std::string_view name{"Scene_A"};
    static constexpr int dim = 2;
    static constexpr int f_dim = 2;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<dim> domain = {DomainRetT{-2.5, 2.5}, DomainRetT{-2.5, 2.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector2<size_t> partition = {1U << level_max, 1U << level_max};

    FRepExpression<RetT, f_dim> create() {
        auto lem_1(LemniscateBernoulli<RetT, f_dim>(2));
        double theta = std::numbers::pi / 2;
        auto lem_2(LemniscateBernoulli<RetT, f_dim>(
            2, {0, 0},
            generate_rotation_matrix<RetT>(theta).template topLeftCorner<f_dim, f_dim>()));
        auto result =
            lem_1 || lem_2 || CircleXY<RetT, f_dim>(0.4) ||
            CircleXY<RetT, f_dim>(0.4, {1.5, 1.5}) || CircleXY<RetT, f_dim>(0.4, {-1.5, 1.5}) ||
            CircleXY<RetT, f_dim>(0.4, {-1.5, -1.5}) || CircleXY<RetT, f_dim>(0.4, {1.5, -1.5});
        return result;
    }

    void set_camera([[maybe_unused]] renderer::Camera& camera) {}
};

template<class RetT>
struct SceneC {
    static constexpr std::string_view name{"Scene_C"};
    static constexpr int dim = 2;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<dim> domain = {DomainRetT{-2.5, 2.5}, DomainRetT{-2.5, 2.5}};
    const renderer::Image image{1000, 1000};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    FRepExpression<RetT, f_dim> create() {
        FRepExpression<RetT, f_dim> result(CircleXY<RetT, f_dim>(2));
        for (double x = -2; x <= 2; x += 0.75) {
            for (double y = -2; y <= 2; y += 0.75) {
                result = result && !CircleXY<RetT, f_dim>(0.3, {x, y, 0});
            }
        }
        return result;
    }

    void set_camera([[maybe_unused]] renderer::Camera& camera) {}
};

template<class RetT>
struct SceneSphere {
    static constexpr std::string_view name{"Scene_Sphere"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<3> domain = {DomainRetT{-0.5, 0.5}, DomainRetT{-0.5, 0.5}, DomainRetT{-0.5, 0.5}};
    const renderer::Image image{500, 500};
    const renderer::Viewport viewport{2, 2};
    const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() {
        return FRepExpression<RetT, dim>(Sphere<RetT, dim>(0.5, {0, 0, 0})) | Scale<RetT>(0.5);
    }

    void set_camera(renderer::Camera& camera) { camera.translate({0, 0.5, 1}); }
};

template<class RetT>
struct SceneMitchell {
    static constexpr std::string_view name{"Scene_Mitchell"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<3> domain = {DomainRetT{-2, 2}, DomainRetT{-2, 2}, DomainRetT{-2, 2}};
    const renderer::Image image{500, 500};
    const renderer::Viewport viewport{2, 2};
    const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() { return FRepExpression<RetT, dim>(Mitchell<RetT, dim>()); }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 3});
        // camera.translate({0, 0, 1.6}); // 2x
        // camera.translate({0, 0, 0.85});      // 4x
        camera.rotate({1, 0, 0}, std::numbers::pi / 3);
        camera.rotate({0, 0, 1}, -std::numbers::pi / 6);
        // camera.translate({0, 0.2, 0.1}); // 2x
        // camera.translate({0, 0.25, 0.145});    // 4x
    }
};

template<class RetT>
struct SceneBretzel {
    static constexpr std::string_view name{"Scene_Bretzel"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<3> domain = {DomainRetT{-2, 2}, DomainRetT{-2, 2}, DomainRetT{-2, 2}};
    const renderer::Image image{500, 500};
    const renderer::Viewport viewport{2, 2};
    const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() { return FRepExpression<RetT, dim>(Bretzel<RetT, dim>()); }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 3});
        camera.rotate({1, 0, 0}, -std::numbers::pi / 12.0);
        camera.rotate({0, 1, 0}, std::numbers::pi / 4.0);
    }
};

template<class RetT>
struct SceneLipschitzTest {
    static constexpr std::string_view name{"Scene_LipschitzTest"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 6;

    const Domain<dim> domain = {
        DomainRetT{-2.0, 2.0}, DomainRetT{-2.0, 2.0}, DomainRetT{-2.0, 2.0}};
    const renderer::Image image{300, 300};
    const renderer::Viewport viewport{1, 1};

    FRepExpression<RetT, f_dim> create() {
        static const auto scene_data = lipschitz::deserialize_scene<RetT>(
            std::filesystem::path(PROJECT_SOURCE_DIR) / "LipschitzPruning/scenes/test.json");
        return scene_data.expression;
    }

    void set_camera(renderer::Camera& camera) const {
        camera.translate({0, 0, 3});
        camera.rotate({1, 0, 0}, std::numbers::pi / 4.0);
        camera.rotate({0, 0, 1}, -std::numbers::pi / 4.0);
    }
};

template<class RetT>
struct SceneLipschitzTrees {
    static constexpr std::string_view name{"Scene_LipschitzTrees"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 6;

    const Domain<dim> domain = {DomainRetT{-1, 1}, DomainRetT{-1, 1}, DomainRetT{-1, 1}};
    const renderer::Image image{300, 300};
    const renderer::Viewport viewport{1, 1};

    FRepExpression<RetT, f_dim> create() {
        static const auto scene_data = lipschitz::deserialize_scene<RetT>(
            std::filesystem::path(PROJECT_SOURCE_DIR) / "LipschitzPruning/scenes/trees.json");
        return scene_data.expression | TranslateBy<RetT>({0, -1, 0}) |
               Rotate<RetT>({1, 0, 0}, std::numbers::pi / 2) | TranslateBy<RetT>({0, 0, 0.3});
    }

    void set_camera(renderer::Camera& camera) const {
        camera.translate({0, 0, 3.5});
        camera.rotate({1, 0, 0}, std::numbers::pi / 4.0);
        camera.rotate({0, 0, 1}, std::numbers::pi / 4.0);
        // camera.rotate({0, 0, 0}, -std::numbers::pi / 4.0);
    }
};

template<class RetT>
struct SceneLipschitzMolecule {
    static constexpr std::string_view name{"Scene_LipschitzMolecule"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 6;

    const Domain<dim> domain = {DomainRetT{-1.1, 1.1}, DomainRetT{-1.1, 1.1}, DomainRetT{-1.1, 1.1}};
    const renderer::Image image{300, 300};
    const renderer::Viewport viewport{1, 1};

    FRepExpression<RetT, f_dim> create() {
        static const auto scene_data = lipschitz::deserialize_scene<RetT>(
            std::filesystem::path(PROJECT_SOURCE_DIR) / "LipschitzPruning/scenes/molecule.json");
        return scene_data.expression;
    }

    void set_camera(renderer::Camera& camera) const {
        camera.translate({0, 0, 2.5});
        camera.rotate({1, 0, 0}, std::numbers::pi / 4.0);
        camera.rotate({0, 0, 1}, std::numbers::pi / 4.0);
        // camera.rotate({0, 0, 0}, -std::numbers::pi / 4.0);
    }
};

template<class RetT>
struct SceneLipschitzMonument {
    static constexpr std::string_view name{"Scene_LipschitzMonument"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 6;

    const Domain<dim> domain = {
        DomainRetT{-1.4, 1.4}, DomainRetT{-1.4, 1.4}, DomainRetT{-0.925, 1.875}};
    const renderer::Image image{300, 300};
    const renderer::Viewport viewport{1, 1};

    FRepExpression<RetT, f_dim> create() {
        static const auto scene_data = lipschitz::deserialize_scene<RetT>(
            std::filesystem::path(PROJECT_SOURCE_DIR) / "LipschitzPruning/scenes/monument.json");
        return scene_data.expression | Rotate<RetT>({1, 0, 0}, std::numbers::pi / 2);
    }

    void set_camera(renderer::Camera& camera) const {
        camera.translate({0, 0, 3.5});
        camera.rotate({1, 0, 0}, std::numbers::pi / 3.0);
        camera.rotate({0, 0, 1}, std::numbers::pi / 6.0);
        // camera.rotate({0, 0, 0}, -std::numbers::pi / 4.0);
    }
};

template<class RetT>
struct SceneDecocube {
    static constexpr std::string_view name{"Scene_Decocube"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<3> domain = {DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}, DomainRetT{-1.5, 1.5}};
    const renderer::Image image{500, 500};
    const renderer::Viewport viewport{2, 2};
    const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() { return FRepExpression<RetT, dim>(Decocube<RetT, dim>()); }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 2.5});
        camera.rotate({1, 0, 0}, -std::numbers::pi / 12.0);
        camera.rotate({0, 1, 0}, std::numbers::pi / 3.0);
    }
};

template<class RetT>
struct SceneSphereWithNoise {
    static constexpr std::string_view name{"Scene_SphereWithNoise"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 0;
    static constexpr int level_max = 5;

    const Domain<3> domain = {DomainRetT{-15, 15}, DomainRetT{-15, 15}, DomainRetT{-15, 15}};
    const renderer::Image image{500, 500};
    const renderer::Viewport viewport{2, 2};
    const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() {
        return FRepExpression<RetT, dim>(SphereWithNoise<RetT, dim>());
    }

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 20});
        camera.rotate({1, 0, 0}, std::numbers::pi / 3.0);
        camera.rotate({0, 0, 1}, -std::numbers::pi / 6.0);
    }
};

template<class RetT>
struct SceneManySpheres {
    static constexpr std::string_view name{"Scene_ManySpheres"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 5;
    static constexpr int level_max = 15;

    const Domain<3, DomainRetT> domain = {
        DomainRetT{-22, 22}, DomainRetT{-22, 22}, DomainRetT{-22, 22}};
    const renderer::Image image{10, 10};
    const renderer::Viewport viewport{2, 2};

    // const Eigen::Vector3<size_t> N_voxels = {100, 100, 100};

    FRepExpression<RetT, dim> create() {
        Material sphere_material{};
        // sphere_material.color_base = Color{143, 165, 190} / 255.;   // light blue
        // sphere_material.color_spec = Color{143, 165, 190} / 255.;   // light blue
        // sphere_material.color_base = Color{197, 143, 168} / 255.;   // light red
        // sphere_material.color_spec = Color{197, 143, 168} / 255.;   // light red
        // sphere_material.color_base = Color{150, 181, 178} / 255.;   // light green
        // sphere_material.color_spec = Color{150, 181, 178} / 255.;   // light green
        // sphere_material.color_base = Color{254, 174, 0} / 255.;   // yellow
        // sphere_material.color_spec = Color{254, 174, 0} / 255.;   // yellow
        // sphere_material.color_base = Color{210, 149, 139} / 255.;   // light red proper
        // sphere_material.color_spec = Color{210, 149, 139} / 255.;   // light red proper
        // sphere_material.color_base = Color{167, 88, 125} / 255.;   // darker light red
        // sphere_material.color_spec = Color{167, 88, 125} / 255.;   // darker light red
        // sphere_material.color_base = Color{151, 14, 83} / 255.;     // red
        // sphere_material.color_spec = Color{151, 14, 83} / 255.;      // red
        sphere_material.color_base = Color{79, 183, 179} / 255.;     // from gears
        // sphere_material.color_spec = Color{79, 183, 179} / 255.;      // red
        FRepExpression<RetT, f_dim> sphere{
            Sphere<RetT, f_dim>(1) 
            // Box<RetT, f_dim>(2, 2, 2)()
            | ChangeMaterial<RetT>(sphere_material)};

        FRepExpression<RetT, f_dim> many_spheres;

        double x_min = -20;
        double x_max = 20;
        double y_min = -20;
        double y_max = 20;
        double z_min = -20;
        double z_max = 20;
        double N_x = 15;
        double N_y = 15;
        double N_z = 15;
        double delta_x = (x_max - x_min) / (N_x - 1);
        double delta_y = (y_max - y_min) / (N_y - 1);
        double delta_z = (z_max - z_min) / (N_z - 1);
        for (double x = x_min; x <= x_max; x += delta_x) {
            for (double y = y_min; y <= y_max; y += delta_y) {
                for (double z = z_min; z <= z_max; z += delta_z) {
                    if (x == x_min && y == y_min && z == z_min) {
                        many_spheres =
                            FRepExpression<RetT, f_dim>(sphere | TranslateBy<RetT>({x, y, z}));
                    } else {
                        many_spheres = many_spheres || (sphere | TranslateBy<RetT>({x, y, z}));
                    }
                }
            }
        }

        return many_spheres;
    }

    void set_camera(renderer::Camera& camera) {
        // camera.translate({0, 0, 3.5});
        camera.translate({0, 0, 35});
        camera.rotate({1, 0, 0}, std::numbers::pi / 3);
        camera.rotate({0, 0, 1}, std::numbers::pi / 4);
    }
};

template<typename RetT>
struct SceneArchitecture {
    static constexpr std::string_view name{"Scene_Architecture"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 5;
    static constexpr int level_max = 15;

    // Domain as set in the script: from [-50,-50,-20] to [50,50,20]
    const Domain<3> domain = {DomainRetT{-20, 20}, DomainRetT{-12, 8}, DomainRetT{-5, 15}};
    // arithmetic::IF{-20, 20}, arithmetic::IF{-20, 20}, arithmetic::IF{-15, }};   // Better for
    // visualization
    // Adjust image resolution as needed (here using placeholders)
    const renderer::Image image{100, 100};
    const renderer::Viewport viewport{1, 1};
    const Eigen::Vector3<size_t> N_voxels = {50, 50, 50};

    void set_camera(renderer::Camera& camera) const {
        // Place the camera far along the Z-axis and tilt down
        camera.translate({0, 0, 60});
        camera.rotate({1, 0, 0}, std::numbers::pi / 3);
        camera.rotate({0, 0, 1}, std::numbers::pi / 4);
        // camera.translate({0, 0, 2});
    }

private:
    //=======================================================================
    // 1. Create basic primitives and transformation helper functions
    //=======================================================================

    // Create arch: union of a rectangle and a circle.
    // The rectangle is defined via half-spaces (from [-r,0] to [r,h])
    // and the circle is centered at (0,h) with radius r.
    FRepExpression<RetT, dim> create_arch() const {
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
    FRepExpression<RetT, dim> create_subpillar() const {
        // --- Box component:
        arithmetic::SimpleIF box_x{5.7, 6.8};
        arithmetic::SimpleIF box_y{-0.2, 0.9};
        arithmetic::SimpleIF box_z{6, 8.3};
        auto box_shape = Box<RetT>(box_x, box_y, box_z)();

        // --- Scaled sphere along Z:
        Eigen::Vector3<RetT> sphere_center(6.25, 0.35, 8.1);
        // TranslateBy so that scaling along z happens about 8.3 (the intended base)
        auto scaled_sphere = Sphere<RetT>(0.5, sphere_center) | TranslateBy<RetT>({0, 0, -8.3}) |
                             Scale<RetT>(Eigen::Vector<RetT, dim>{1.0, 1.0, 2.0}) |
                             TranslateBy<RetT>({0, 0, 8.3});

        // --- CylinderZ along z (base at 8.3, height 0.8)
        auto cylinder_shape = CylinderZ<RetT>(0.1, 0.8, {6.25, 0.35, 8.3})();

        // --- Small top sphere at (6.25, 0.35, 9.1)
        auto top_sphere = Sphere<RetT>(0.1, {6.25, 0.35, 9.1});

        return box_shape || scaled_sphere || cylinder_shape || top_sphere;
    }

    // Create railing cut: a box that is later subtracted (used also to create multiple cuts)
    FRepExpression<RetT, dim> create_railing_cut() const {
        return Box<RetT>({0.1, 0.9}, {0, 1.0}, {6.9, 7.6})();
    }

    // Create railing multicut: union of copies of the railing cut translated along x.
    FRepExpression<RetT, dim> create_railing_multicut() const {
        auto railing_cut_base = create_railing_cut();
        auto cut1 = railing_cut_base | TranslateBy<RetT>({2.9, 0, 0});
        auto cut2 = railing_cut_base | TranslateBy<RetT>({3.85, 0, 0});
        auto cut3 = railing_cut_base | TranslateBy<RetT>({4.8, 0, 0});
        return cut1 || cut2 || cut3;
    }

    FRepExpression<RetT, dim> create_arches_tight() const {
        auto arch = create_arch();
        return extrude_z(
                   RectangleXY<RetT>({0, 12.5}, {0, 6}) && !(arch | TranslateBy<RetT>({2, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({5.5, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({9, 0, 0})) &&
                       !(arch | TranslateBy<RetT>({12.5, 0, 0})),
                   0, 0.5) |
               Reflect<RetT>({0, -1, 1}) | Reflect<RetT>({1, 1, 0}) | TranslateBy<RetT>({6, 0, 0});
    }

    FRepExpression<RetT, dim> stair_wall_cutouts() const {
        // DomainRetT box_x{14, 14.8};
        // DomainRetT box_y{-2.6, -0.6};
        // DomainRetT box_z{5, 20};
        auto lambda_angled_cut = [](const XYZ<RetT>& p) -> RetT {
            return -((p.z() - RetT{5.0}) - (p.x() - RetT{14.0}) * RetT{0.8});
        };
        return Box<RetT>({14, 14.8}, {-2.6, -0.6}, {5, 20})() &&
                   !Implicit<RetT>(lambda_angled_cut) ||
               Box<RetT>({14, 14.8}, {1, 9.7}, {6.6, 9.5})() ||
               Box<RetT>({14, 15}, {1.2, 9.5}, {6.8, 9.3})();
    }

    FRepExpression<RetT, dim> stairs_angle() const {
        auto lambda_stair_angle = [](const XYZ<RetT>& p) -> RetT {
            return -(RetT{3.0} * (p.z() - RetT{4.0}) - (p.y() + RetT{2.8}));
        };
        auto lambda_stair_cut_x1 = [](const XYZ<RetT>& p) -> RetT { return -(p.x() - RetT{14.5}); };
        auto lambda_stair_cut_x2 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{18.0} - p.x()); };

        return Implicit<RetT>(lambda_stair_angle) && !Implicit<RetT>(lambda_stair_cut_x1) &&
               !Implicit<RetT>(lambda_stair_cut_x2);
    }

    FRepExpression<RetT, dim> stairs() const {
        FRepExpression<RetT, dim> stairs_angle_ = stairs_angle();
        auto lambda_cut_z37 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{3.7} - p.z()); };
        auto lambda_cut_y5 = [](const XYZ<RetT>& p) -> RetT { return -(p.y() + RetT{5.0}); };
        auto lambda_cut_z34 = [](const XYZ<RetT>& p) -> RetT { return -(p.z() - RetT{3.4}); };
        auto lambda_cut_z66 = [](const XYZ<RetT>& p) -> RetT { return -(RetT{6.6} - p.z()); };

        auto seq_1 = stairs_angle_ | TranslateBy<RetT>({0, 0, 0.5});
        auto seq_diff = stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) |
                            Scale<RetT>(Eigen::Vector<RetT, dim>{2, 1, 1}) |
                            TranslateBy<RetT>({-15, 0, 0}) ||
                        Implicit<RetT>(lambda_cut_z37) || Implicit<RetT>(lambda_cut_y5);
        // auto seq_diff = stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) | Scale<RetT>({1, 1,
        // 1})
        // ||
        //                 Implicit<RetT>(lambda_cut_z37) || Implicit<RetT>(lambda_cut_y5);

        auto seq_union =
            Box<RetT>({16, 18}, {-3.7, 0.3}, {3.4, 3.7})() ||
            Box<RetT>({0, 18}, {8.9, 12.5}, {6.3, 6.6})() ||
            ((stairs_angle_ | TranslateBy<RetT>({0, 0, 0.5}) &&
              !(stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) |
                Scale<RetT>(Eigen::Vector<RetT, dim>{2, 1, 1}) | TranslateBy<RetT>({-15, 0, 0}))) |
             //   !(stairs_angle_ | TranslateBy<RetT>({0, 0, -0.3}) | Scale<RetT>({1, 1, 1}))) |
             TranslateBy<RetT>({0, 5.25, 0.45})) &&
                !Implicit<RetT>(lambda_cut_z34) && !Implicit<RetT>(lambda_cut_z66);

        // Stair step generation
        auto generate_step_union = [&](int i_start, int i_end, const XYZ<RetT>& translation) {
            FRepExpression<RetT, dim> result; // Start empty
            for (int i = i_start; i < i_end; ++i) {
                double i_d = static_cast<double>(i); // Use double for intermediate calc
                auto lambda_step_z = [i_d](const XYZ<RetT>& p) -> RetT {
                    return -(RetT{i_d * 0.171} - p.z()); // Construct T
                };
                auto lambda_step_y = [i_d](const XYZ<RetT>& p) -> RetT {
                    return -(p.y() - RetT{i_d / 2.0}); // Construct T
                };
                auto step_shape = FRepExpression<RetT, dim>(Implicit<RetT>(lambda_step_z)) &&
                                  FRepExpression<RetT, dim>(Implicit<RetT>(lambda_step_y));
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

    FRepExpression<RetT, dim> stair_wall() const {
        auto sw_box_base = Box<RetT>({14.5, 16}, {-5, 12.5}, {0, 10.0})();

        auto sw_diff_box1 = Box<RetT>({14, 18}, {-10, -0.6}, {7, 20})();
        auto sw_diff_box2 = Box<RetT>({14, 18}, {-6, -4}, {4, 20})();
        auto sw_diff_box3 = Box<RetT>({12, 18}, {10, 14}, {6.6, 15})();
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
        auto extruded_circle1 = extrude_z(FRepExpression<RetT, dim>(circle1_seq), -0.45, 0.45) |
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

    FRepExpression<RetT, dim> arches() const {
        // auto rect_arches_base =
        //     HalfSpace<RetT>({1, 0, 0}, {0, 0, 0}) && HalfSpace<RetT>({-1, 0, 0}, {15.0, 0,
        //     0}) && HalfSpace<RetT>({0, 1, 0}, {0, 0, 0}) && HalfSpace<RetT>({0, -1, 0},
        //     {0, 7.9, 0});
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
        auto pillar_scaled_sphere =
            Sphere<RetT>(0.5, {6.25, 0.35, 9.8}) | TranslateBy<RetT>({0, 0, -10.0}) |
            Scale<RetT>(Eigen::Vector<RetT, dim>{1.0, 1.0, 2.0}) | TranslateBy<RetT>({0, 0, 10.0});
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

        auto arches = (reflected_arches && !railing) || floor_box || balcony_box1 || balcony_box2 ||
                      balcony_box3 || pillar_full || subpillar1 || subpillar2 || subpillar3 ||
                      stair_wall() || internal_arches1 || internal_arches2 ||
                      stairs(); // Step 4 Union
        return arches;
    }

    // Extrude a 2D shape along z between min_z and max_z.
    FRepExpression<RetT, dim> extrude_z(
        const FRepExpression<RetT, dim>& shape2d, RetT min_z, RetT max_z) const {
        auto bottom = HalfSpace<RetT>({0, 0, 1}, {0, 0, min_z});
        auto top = HalfSpace<RetT>({0, 0, -1}, {0, 0, max_z});
        return shape2d && bottom && top;
    }

    // Reflection helpers: these mirror the shape about the specified plane.
    // FRepExpression<RetT, dim> reflect_x(const FRepExpression<RetT, dim>& shape, RetT
    // origin_x) const {
    //     return shape | TranslateBy<RetT>({-origin_x, 0, 0}) | Scale<RetT>(-1.0, 1.0, 1.0) |
    //            TranslateBy<RetT>({origin_x, 0, 0});
    // }

    // static FRepExpression<RetT, dim> reflect_yz(const FRepExpression<RetT, dim>& shape) {
    //     // Reflect about the YZ plane (i.e. mirror x)
    //     return shape | Scale<RetT>(-1.0, 1.0, 1.0);
    // }

    // static FRepExpression<RetT, dim> reflect_xy(const FRepExpression<RetT, dim>& shape) {
    //     // Reflect about the XY plane (mirror z)
    //     return shape | Scale<RetT>(1.0, 1.0, -1.0);
    // }

    // static FRepExpression<RetT, dim> reflect_xz(const FRepExpression<RetT, dim>& shape) {
    //     // Reflect about the XZ plane (mirror y)
    //     return shape | Scale<RetT>(1.0, -1.0, 1.0);
    // }

public:
    FRepExpression<RetT, dim> create() {
        // return extrude_z(create_arch(), 0, 5);
        // return create_railing_multicut(create_railing_cut() | TranslateBy<RetT>({0, 0, -7}));
        // return stairs_angle() | TranslateBy<RetT>({-14, -2, -10});
        auto arches_ = arches();
        // auto arches_ = stairs();
        Material material{};
        material.color_base = Color{168, 251, 211} / 255.;
        // material.color_spec = Color{168, 251, 211} / 255.;
        return (arches_ | ChangeMaterial<RetT>(material) || arches_ | Reflect<RetT>({1, 0, 0})) |
               TranslateBy<RetT>({0, -7, 0});
        // return arches_ | ChangeMaterial<RetT>(material) | TranslateBy<RetT>({0, -7, 0});
        // return stair_wall() | TranslateBy<RetT>({0, -5, 0});
    }
};

template<class RetT>
struct SceneMemorial {
    static constexpr std::string_view name{"Scene_Memorial"};
    static constexpr int dim = 3;
    static constexpr int f_dim = 3;
    static constexpr int threshold = 5;
    static constexpr int level_max = 15;

    const Domain<dim> domain = {DomainRetT{-2, 2}, DomainRetT{-3, 3}, DomainRetT{-2, 2}};
    const renderer::Image image{50, 50};
    const renderer::Viewport viewport{0.65, 0.65};
    const Eigen::Vector3<size_t> N_voxels = {140, 140, 20};

    void set_camera(renderer::Camera& camera) {
        camera.translate({0, 0, 10});
        // camera.translate({0, 0, 1.6}); // 2x
        // camera.translate({0, 0, 0.85});      // 4x
        camera.rotate({1, 0, 0}, std::numbers::pi / 2.3);
        camera.rotate({0, 0, 1}, std::numbers::pi / 3);
        // camera.translate({0, 0.2, 0.1}); // 2x
        // camera.translate({0, 0.25, 0.145});    // 4x
    }

    FRepExpression<RetT, dim> create() {
        FRepExpression<RetT, dim> foundation =
            Box<RetT>({-1.2, 1.2}, {-2, 2}, {-1, -0.8})() &&
            !Box<RetT>({-1.15, 1.15}, {-1.95, 1.95}, {-0.85, -0.7})();
        // FRepExpression<RetT, dim> foundation = Box<RetT>({-1.2, 1.2}, {-2, 2}, {-1, -0.8})();
        foundation =
            foundation ||
            (Box<RetT>({-1.2, 1.2}, {-2, 2}, {-1, -0.8})() | Scale<RetT>({0.85, 0.85, 1})) ||
            (Box<RetT>({-1.2, 1.2}, {-2, 2}, {-1, -0.8})() | Scale<RetT>({0.83, 0.83, 1}) |
             TranslateBy<RetT>({0, 0, 0.05})) ||
            (Box<RetT>({-1.2, 1.2}, {-2, 2}, {-1, -0.8})() | Scale<RetT>({0.81, 0.81, 1}) |
             TranslateBy<RetT>({0, 0, 0.1}));

        // foundation = foundation ;
        // foundation = foundation && !(foundation | Scale<RetT>({0.95, 0.95, 1}) |
        // TranslateBy<RetT>({0, 0, 0.05}));

        FRepExpression<RetT, dim> stairs = Box<RetT>({1.2, 2}, {-0.5, 0.5}, {-1, -0.8})();

        int n_stairs = 25;
        double delta_x = 0.8 / n_stairs;
        double delta_z = 0.2 / n_stairs;

        FRepExpression<RetT, dim> sub_box = Box<RetT>({1.2, 2}, {-0.4, 0.4}, {-1, -0.8})();

        for (int i = 0; i < n_stairs; i++) {
            stairs =
                stairs &&
                !(sub_box | TranslateBy<RetT>({delta_x * (i + 1), 0, 0.2 - delta_z * (i + 1)}));
        }

        FRepExpression<RetT, dim> stairs_2 = Box<RetT>({0.8, 1.15}, {-0.5, 0.5}, {-0.9, -0.7})();

        foundation = foundation || stairs_2;

        int n_stairs_2 = 10;
        double delta_x_2 = 0.7 / n_stairs;
        double delta_z_2 = 0.25 / n_stairs;

        FRepExpression<RetT, dim> sub_box_2 = Box<RetT>({0.8, 1.05}, {-0.4, 0.4}, {-0.8, -0.7})();
        for (int i = 0; i < n_stairs_2; i++) {
            foundation = foundation &&
                         !(sub_box_2 |
                           TranslateBy<RetT>({delta_x_2 * (i + 1), 0, 0.1 - delta_z_2 * (i + 1)}));
        }

        foundation = foundation || stairs;

        FRepExpression<RetT> column = CylinderZ<RetT>(0.05, 1)() | TranslateBy<RetT>({0, 0, -0.7});

        int n_x = 7;
        int n_y = 12;
        double col_delta_x = 1.5 / n_x;
        double col_delta_y = 2.9 / n_y;

        for (double x = -0.75; x <= 0.751; x += col_delta_x) {
            for (double y = -1.45; y <= 1.451; y += col_delta_y) {
                if (x > -0.75 && x < 0.75 && y > -1.45 && y < 1.45) continue;
                foundation = foundation || column | TranslateBy<RetT>({x, y, 0});
            }
        }

        return foundation || Box<RetT>({-0.5, 0.5}, {-1.2, 1.2}, {-0.8, 0.35})();
    }
};

} // namespace geometry_kernel

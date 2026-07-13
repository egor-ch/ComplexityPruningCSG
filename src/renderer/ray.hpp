#ifndef SAFREP_SRC_RENDERER_RAY_HPP
#define SAFREP_SRC_RENDERER_RAY_HPP

#include <Eigen/Dense>

namespace renderer {

struct Ray {
    // Global coordinate system
    Ray(const Eigen::Vector3d& origin, const Eigen::Vector3d& direction)
        : origin_(origin), direction_(direction) {}

    Eigen::Vector3d operator()(double t) const { return origin_ + t * direction_; }

    Eigen::Vector3d origin_;
    Eigen::Vector3d direction_;
};
} // namespace renderer

#endif // SAFREP_SRC_RENDERER_RAY_HPP
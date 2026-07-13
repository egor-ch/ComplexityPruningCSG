#include "mixedf.hpp"

#include <array>
#include <cmath>
#include <concepts>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

namespace arithmetic {

MixedF::MixedF() noexcept : args_({0, 0, 0, 0, 0, 0}) {}

MixedF::MixedF(double c) noexcept {
    args_.f = c;
    args_.ex = 0;
    args_.ey = 0;
    args_.ez = 0;
    args_.e_err = 0;
    args_.interval = dummy::I(c);
}

MixedF::MixedF(
    const MixedF& mixed_f, double alpha, double dzeta, double delta, const IF& interval) noexcept {
    Args args = mixed_f.args();

    args_.f = alpha * args.f + dzeta;
    args_.ex = alpha * args.ex;
    args_.ey = alpha * args.ey;
    args_.ez = alpha * args.ez;
    args_.e_err = std::abs(alpha) * args.e_err + std::abs(delta);
    // args_.interval = IF(std::max(low, interval.lower()), std::min(high, interval.upper()));
    args_.interval = interval;
    if (interval.lower() != args_.interval.lower() || interval.upper() != args_.interval.upper()) {
        // std::cout << "YES" << std::endl;
    }
}

MixedF::MixedF(const IntervalParams& params) {
    if (params.dimension > 3) {
        throw std::invalid_argument("Invalid dimension parameter");
    }
    if (params.high < params.low) {
        throw std::invalid_argument("Invalid interval parameters");
    }

    double f = (params.low + params.high) / 2;

    const double half_width = (params.high - params.low) / 2;
    switch (params.dimension) {
        case 1:
            args_ = {f, half_width, 0, 0, 0, IF(params)};
            break;
        case 2:
            args_ = {f, 0, half_width, 0, 0, IF(params)};
            break;
        case 3:
            args_ = {f, 0, 0, half_width, 0, IF(params)};
            break;
        default:
            args_ = {f, 0, 0, 0, half_width, IF(params)};
    }
}

MixedF::MixedF(const Args& args) noexcept
    : args_({args.f, args.ex, args.ey, args.ez, std::abs(args.e_err), args.interval}) {}

double MixedF::lower() const noexcept {
    return std::max(
        args_.f - std::abs(args_.ex) - std::abs(args_.ey) - std::abs(args_.ez) -
            std::abs(args_.e_err),
        args_.interval.lower());
}

double MixedF::upper() const noexcept {
    return std::min(
        args_.f + std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez) +
            std::abs(args_.e_err),
        args_.interval.upper());
}

double MixedF::radius() const noexcept {
    return std::min(
        std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez) + std::abs(args_.e_err),
        (args_.interval.upper() - args_.interval.lower()) / 2.);
}

MixedF::Args MixedF::args() const noexcept { return args_; }

// Arithmetic operators
MixedF& MixedF::operator+=(const MixedF& rhs) noexcept {
    args_.f += rhs.args().f;
    args_.ex += rhs.args().ex;
    args_.ey += rhs.args().ey;
    args_.ez += rhs.args().ez;
    args_.e_err += rhs.args().e_err;
    args_.interval += rhs.args().interval;
    return *this;
}

MixedF operator+(MixedF lhs, const MixedF& rhs) noexcept {
    lhs += rhs;
    return lhs;
}

MixedF& MixedF::operator-=(const MixedF& rhs) noexcept {
    args_.f -= rhs.args().f;
    args_.ex -= rhs.args().ex;
    args_.ey -= rhs.args().ey;
    args_.ez -= rhs.args().ez;
    args_.e_err += rhs.args().e_err;
    args_.interval -= rhs.args().interval;
    return *this;
}

MixedF operator-(MixedF lhs, const MixedF& rhs) noexcept {
    lhs -= rhs;
    return lhs;
}

MixedF MixedF::operator-() const noexcept {
    return MixedF({-args_.f, -args_.ex, -args_.ey, -args_.ez, args_.e_err, -args_.interval});
}

MixedF MixedF::operator*(const MixedF& rhs) const noexcept {
    Args rhs_args = rhs.args();

    Args result_args;
    result_args.f = args_.f * rhs_args.f + 0.5 * (rhs_args.ex * args_.ex + rhs_args.ey * args_.ey +
                                                  rhs_args.ez * args_.ez);
    result_args.ex = args_.f * rhs_args.ex + args_.ex * rhs_args.f;
    result_args.ey = args_.f * rhs_args.ey + args_.ey * rhs_args.f;
    result_args.ez = args_.f * rhs_args.ez + args_.ez * rhs_args.f;

    const double u = std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez);
    const double v = std::abs(rhs_args.ex) + std::abs(rhs_args.ey) + std::abs(rhs_args.ez);

    result_args.e_err = args_.e_err * rhs_args.e_err + rhs_args.e_err * (std::abs(args_.f) + u) +
                        args_.e_err * (std::abs(rhs_args.f) + v) + u * v -
                        0.5 * (std::abs(rhs_args.ex * args_.ex) + std::abs(rhs_args.ey * args_.ey) +
                               std::abs(rhs_args.ez * args_.ez));

    result_args.interval = args_.interval * rhs_args.interval;

    // const double low = result_args.f - std::abs(result_args.ex) - std::abs(result_args.ey) -
    //                    std::abs(result_args.ez) - std::abs(result_args.e_err);
    // const double high = result_args.f + std::abs(result_args.ex) + std::abs(result_args.ey) +
    //                     std::abs(result_args.ez) + std::abs(result_args.e_err);
    // result_args.interval = IF(std::max(low, result_args.interval.lower()), std::min(high,
    // result_args.interval.upper()));

    return MixedF(result_args);
}

MixedF MixedF::operator/(const MixedF& rhs) const {
    double a = rhs.lower();
    double b = rhs.upper();

    if (std::abs(a) < constants::EPSILON || (a < 0 && b > 0)) {
        std::cout << *this << " " << rhs << std::endl;
        // TODO: add functionality of infinite affine form
        throw std::domain_error("Division by zero or interval containing zero");
    }

    // Args rhs_args = rhs.args();
    // Args result_args;
    // if (a > 0) {
    //     result_args.f = -1 / (a * b) * rhs_args.f + (a + b + 2 * std::sqrt(a * b)) / (2 * a * b);
    //     result_args.ex = -rhs_args.ex / (a * b);
    //     result_args.ey = -rhs_args.ey / (a * b);
    //     result_args.ez = -rhs_args.ez / (a * b);
    //     result_args.e_err = (a + b - 2 * std::sqrt(a * b)) / (2 * a * b);
    // } else {
    //     result_args.f = -1 / (a * b) * rhs_args.f + (a + b - 2 * std::sqrt(a * b)) / (2 * a * b);
    //     result_args.ex = -rhs_args.ex / (a * b);
    //     result_args.ey = -rhs_args.ey / (a * b);
    //     result_args.ez = -rhs_args.ez / (a * b);
    //     result_args.e_err = -(a + b + 2 * std::sqrt(a * b)) / (2 * a * b);
    // }
    const double t1 = std::abs(a);
    const double t2 = std::abs(b);

    a = std::min(t1, t2);
    b = std::max(t1, t2);

    // Derivative of 1/x is -1/x*x

    const double alpha = -1 / (b * b);

    const IF i((1 / a) - alpha * a, 2 / b);
    double dzeta = (i.upper() + i.lower()) / 2.;

    if (rhs.lower() < 0) dzeta = -dzeta;
    const double delta = i.radius();

    const IF interval = 1. / rhs.args().interval;

    return *this * MixedF(rhs, alpha, dzeta, delta, interval);
}

MixedF& MixedF::operator/=(const MixedF& rhs) {
    *this = *this / rhs;
    return *this;
}

// Comparison operators
bool MixedF::operator<(const MixedF& rhs) const noexcept {
    return (args_.f + radius()) < (rhs.args().f - rhs.radius());
}

bool MixedF::operator<=(const MixedF& rhs) const noexcept {
    return (args_.f + radius()) <= (rhs.args().f - rhs.radius());
}

bool MixedF::operator>(const MixedF& rhs) const noexcept {
    return (args_.f - radius()) > (rhs.args().f + rhs.radius());
}

bool MixedF::operator>=(const MixedF& rhs) const noexcept {
    return (args_.f - radius()) >= (rhs.args().f + rhs.radius());
}

bool MixedF::operator==(const MixedF& rhs) const noexcept {
    Args rhs_args = rhs.args();
    if (std::abs(args_.f) < 1 && std::abs(rhs_args.f) < 1) {
        if (std::abs(args_.f - rhs_args.f) > std::numeric_limits<double>::epsilon()) return false;
    } else {
        if (std::abs(args_.f - rhs_args.f) / (std::abs(args_.f) + std::abs(rhs_args.f)) >
            std::numeric_limits<double>::epsilon())
            return false;
    }

    return std::abs(args_.ex - rhs_args.ex) <= std::numeric_limits<double>::epsilon() &&
           std::abs(args_.ey - rhs_args.ey) <= std::numeric_limits<double>::epsilon() &&
           std::abs(args_.ez - rhs_args.ez) <= std::numeric_limits<double>::epsilon() &&
           std::abs(args_.e_err - rhs_args.e_err) <= std::numeric_limits<double>::epsilon() &&
           abs(args_.interval - rhs_args.interval) <= std::numeric_limits<double>::epsilon();
}

// Mathematical operations
MixedF MixedF::sqrt() const {
    double a = lower();
    double b = upper();

    if (a == 0 && b == 0) return MixedF(0);
    if (a < 0) a = 0;
    if (b < 0) throw std::domain_error("Square root of negative function");

    const double sqa = std::sqrt(a);
    const double sqb = std::sqrt(b);
    const double alpha = 1 / (sqa + sqb);
    const double dzeta = (sqa + sqb) / 8 + 0.5 * sqa * sqb / (sqa + sqb);
    const double delta = (sqb - sqa) * (sqb - sqa) / (8 * (sqa + sqb));

    const IF interval = boost::numeric::sqrt(args_.interval);

    return MixedF(*this, alpha, dzeta, delta, interval);
}

MixedF MixedF::sin() const {
    double a = lower();
    double b = upper();

    if (b - a >= 2 * constants::PI) {
        return MixedF(IntervalParams{-1, 1, 0});
    }

    std::array<double, constants::DEFAULT_POINTS> x{};
    std::array<double, constants::DEFAULT_POINTS> y{};

    x[0] = a;
    y[0] = std::sin(a);
    x[constants::DEFAULT_POINTS - 1] = b;
    y[constants::DEFAULT_POINTS - 1] = std::sin(b);

    const double step = (b - a) / (constants::DEFAULT_POINTS - 1);

    for (size_t i = 1; i < constants::DEFAULT_POINTS - 1; ++i) {
        x[i] = x[i - 1] + step;
        y[i] = std::sin(x[i]);
    }

    double xm = 0, ym = 0;
    for (size_t i = 0; i < constants::DEFAULT_POINTS; ++i) {
        xm += x[i];
        ym += y[i];
    }

    xm /= constants::DEFAULT_POINTS;
    ym /= constants::DEFAULT_POINTS;

    double num = 0, den = 0;
    for (size_t i = 0; i < constants::DEFAULT_POINTS; ++i) {
        const double temp = x[i] - xm;
        num += y[i] * temp;
        den += temp * temp;
    }

    const double alpha = num / den;
    const double dzeta = ym - alpha * xm;

    double delta = std::abs(y[0] - (dzeta + alpha * x[0]));
    for (size_t i = 1; i < constants::DEFAULT_POINTS; ++i) {
        delta = std::max(delta, std::abs(y[i] - (dzeta + alpha * x[i])));
    }

    const IF interval = boost::numeric::sqrt(args_.interval);

    return MixedF(*this, alpha, dzeta, delta, interval);
}

// Stream operator
std::ostream& operator<<(std::ostream& os, const MixedF& mixed_f) {
    os << mixed_f.args().f << " + " << mixed_f.args().ex << "ex" << " + " << mixed_f.args().ey
       << "ey" << " + " << mixed_f.args().ez << "ez" << " + " << mixed_f.args().e_err << "e_err "
       << mixed_f.args().interval;

    double a = mixed_f.lower();
    double b = mixed_f.upper();
    os << " [" << a << ";" << b << "]";
    return os;
}

} // namespace arithmetic
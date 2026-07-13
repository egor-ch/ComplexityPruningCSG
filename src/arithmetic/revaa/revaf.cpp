#include "revaf.hpp"

#include <array>
#include <cmath>
#include <concepts>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

#include "arithmetic/ia/if.hpp"

namespace arithmetic {

RevAF::RevAF() noexcept : args_({0, 0, 0, 0, 0}) {}

RevAF::RevAF(double c) noexcept : args_({c, 0, 0, 0, 0}) {}

RevAF::RevAF(const RevAF& rev_af, double alpha, double dzeta, double delta) noexcept {
    Args args = rev_af.args();

    args_.f = alpha * args.f + dzeta;
    args_.ex = alpha * args.ex;
    args_.ey = alpha * args.ey;
    args_.ez = alpha * args.ez;
    args_.e_err = std::abs(alpha) * args.e_err + std::abs(delta);
}

RevAF::RevAF(const IntervalParams& params) {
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
            args_ = {f, half_width, 0, 0, 0};
            break;
        case 2:
            args_ = {f, 0, half_width, 0, 0};
            break;
        case 3:
            args_ = {f, 0, 0, half_width, 0};
            break;
        default:
            args_ = {f, 0, 0, 0, half_width};
    }
}

RevAF::RevAF(const Args& args) noexcept
    : args_({args.f, args.ex, args.ey, args.ez, std::abs(args.e_err)}) {}

double RevAF::lower() const noexcept {
    // if (std::abs(args_.f) + std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez) <
    //     1000 * std::numeric_limits<double>::epsilon()) {
    //     std::cout << "YES!!!" << " " << *this << std::endl;
    // }
    return args_.f - std::abs(args_.ex) - std::abs(args_.ey) - std::abs(args_.ez) -
           std::abs(args_.e_err);
}

double RevAF::upper() const noexcept {
    return args_.f + std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez) +
           std::abs(args_.e_err);
}

double RevAF::radius() const noexcept {
    return std::abs(args_.ex) + std::abs(args_.ey) + std::abs(args_.ez) + std::abs(args_.e_err);
}

RevAF::Args RevAF::args() const noexcept { return args_; }

// Arithmetic operators
RevAF& RevAF::operator+=(const RevAF& rhs) noexcept {
    args_.f += rhs.args().f;
    args_.ex += rhs.args().ex;
    args_.ey += rhs.args().ey;
    args_.ez += rhs.args().ez;
    args_.e_err += rhs.args().e_err;
    return *this;
}

RevAF operator+(RevAF lhs, const RevAF& rhs) noexcept {
    lhs += rhs;
    return lhs;
}

RevAF& RevAF::operator-=(const RevAF& rhs) noexcept {
    args_.f -= rhs.args().f;
    args_.ex -= rhs.args().ex;
    args_.ey -= rhs.args().ey;
    args_.ez -= rhs.args().ez;
    args_.e_err += rhs.args().e_err;
    return *this;
}

RevAF operator-(RevAF lhs, const RevAF& rhs) noexcept {
    lhs -= rhs;
    return lhs;
}

RevAF RevAF::operator-() const noexcept {
    return RevAF({-args_.f, -args_.ex, -args_.ey, -args_.ez, args_.e_err});
}

RevAF RevAF::operator*(const RevAF& rhs) const noexcept {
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

    return RevAF(result_args);
}

RevAF RevAF::operator/(const RevAF& rhs) const {
    double a = rhs.lower();
    double b = rhs.upper();

    if (std::abs(a) < constants::EPSILON || (a < 0 && b > 0)) {
        // TODO: add functionality of infinite affine form
        std::cout << a << " " << b << std::endl;
        throw std::domain_error("Division by zero or interval containing zero");
    }

    // std::cout << "HERE" << std::endl;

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

    // return *this * RevAF(result_args);

    const double t1 = std::abs(a);
    const double t2 = std::abs(b);

    a = std::min(t1, t2);
    b = std::max(t1, t2);

    // Derivative of 1/x is -1/x*x

    const double alpha = -1 / (b * b);

    // const IF i((1 / a) - alpha * a, 2 / b);
    const double d_max = (1 / a) - alpha * a;
    const double d_min = 2 / b;
    double dzeta = (d_max + d_min) / 2.;

    if (rhs.lower() < 0) dzeta = -dzeta;
    const double delta = (d_max - d_min) / 2;

    // std::cout << alpha << " " << (1 / a) - alpha * a << " " << 2 / b << std::endl;

    return *this * RevAF(rhs, alpha, dzeta, delta);
}

RevAF& RevAF::operator/=(const RevAF& rhs) {
    *this = *this / rhs;
    return *this;
}

// Comparison operators
bool RevAF::operator<(const RevAF& rhs) const noexcept {
    return (args_.f + radius()) < (rhs.args().f - rhs.radius());
}

bool RevAF::operator<=(const RevAF& rhs) const noexcept {
    return (args_.f + radius()) <= (rhs.args().f - rhs.radius());
}

bool RevAF::operator>(const RevAF& rhs) const noexcept {
    return (args_.f - radius()) > (rhs.args().f + rhs.radius());
}

bool RevAF::operator>=(const RevAF& rhs) const noexcept {
    return (args_.f - radius()) >= (rhs.args().f + rhs.radius());
}

bool RevAF::operator==(const RevAF& rhs) const noexcept {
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
           std::abs(args_.e_err - rhs_args.e_err) <= std::numeric_limits<double>::epsilon();
}

// Mathematical operations
RevAF RevAF::sqrt() const {
    double a = lower();
    double b = upper();

    if (a == 0 && b == 0) return RevAF(0);
    if (a < 0) a = 0;
    if (b < 0) throw std::domain_error("Square root of negative function");
    ;

    const double sqa = std::sqrt(a);
    const double sqb = std::sqrt(b);
    const double alpha = 1 / (sqa + sqb);
    const double dzeta = (sqa + sqb) / 8 + 0.5 * sqa * sqb / (sqa + sqb);
    const double delta = (sqb - sqa) * (sqb - sqa) / (8 * (sqa + sqb));

    return RevAF(*this, alpha, dzeta, delta);
}

RevAF RevAF::sin() const {
    double a = lower();
    double b = upper();

    if (b - a >= 2 * constants::PI) {
        return RevAF(IntervalParams{-1, 1, 0});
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

    return RevAF(*this, alpha, dzeta, delta);
}

// Stream operator
std::ostream& operator<<(std::ostream& os, const RevAF& rev_af) {
    os << rev_af.args().f << " + " << rev_af.args().ex << "ex" << " + " << rev_af.args().ey << "ey"
       << " + " << rev_af.args().ez << "ez" << " + " << rev_af.args().e_err << "e_err";

    double a = rev_af.lower();
    double b = rev_af.upper();
    os << " [" << a << ";" << b << "]";
    return os;
}

} // namespace arithmetic
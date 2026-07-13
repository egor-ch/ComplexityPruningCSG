#ifndef SAFREP_SRC_ARITHMETIC_IA_IF_HPP
#define SAFREP_SRC_ARITHMETIC_IA_IF_HPP

#include <iostream>

#include <boost/numeric/interval.hpp>

#include <Eigen/Dense>

#include "arithmetic/interval_params.hpp"

namespace arithmetic {

namespace dummy {
using namespace boost;
using namespace numeric;
using namespace interval_lib;

typedef boost::numeric::interval<
    double, policies<save_state<rounded_transc_opp<double>>, checking_base<double>>>
    I;
}; // namespace dummy

class IF : public dummy::I {
public:
    static constexpr std::string_view name{"IA"};

    explicit IF(const IntervalParams& params) : dummy::I(params.low, params.high) {}

    IF() : dummy::I(0) {}
    IF(const dummy::I& base) : dummy::I(base) {}

    IF(double c) : dummy::I(c) {}
    IF(double low, double high) : dummy::I(low, high) {}

    

    double radius() const { return width(*this) / 2.; }
};

inline std::ostream& operator<<(std::ostream& os, const IF& if_) {
    double a = if_.lower();
    double b = if_.upper();
    os << "[" << a << ";" << b << "]";
    return os;
}

} // namespace arithmetic

// namespace Eigen {

// namespace /*file-static*/ {
// template<typename A, typename B>
// struct NumericProductImpl {
//     using ReturnType = arithmetic::dummy::I;
// };
// } // namespace

// template<typename A, typename B>
// struct ScalarBinaryOpTraits<
//     A, B,
//     std::enable_if_t<
//         std::is_same_v<A, arithmetic::dummy::I> && std::is_same_v<A, arithmetic::dummy::I>,
//         internal::scalar_product_op<A, B>>> : NumericProductImpl<A, B> {};
// } // namespace Eigen

#endif // SAFREP_SRC_ARITHMETIC_IA_IF_HPP
EIGEN_DEVICE_FUNC Derived& operator<<=(unsigned s) {
    call_assignment(
        derived(), PlainObject::Constant(rows(), cols(), s),
        internal::shift_left_assign_op<Scalar>());
    return derived();
}

EIGEN_DEVICE_FUNC Derived& operator>>=(unsigned s) {
    call_assignment(
        derived(), PlainObject::Constant(rows(), cols(), s),
        internal::shift_right_assign_op<Scalar>());
    return derived();
}

// Class template T is used instead of DenseBase to resolve ambiguity in overload resolution.
template<std::derived_from<DenseBase> T>
EIGEN_DEVICE_FUNC friend const auto operator<<(const T& a, unsigned s) {
    return CwiseBinaryOp<internal::shift_left_op<Scalar>, const T, const ConstantReturnType>(
        a.derived(), Constant(a.rows(), a.cols(), s));
}

// Class template T is used instead of DenseBase to resolve ambiguity in overload resolution.
template<std::derived_from<DenseBase> T>
EIGEN_DEVICE_FUNC friend const auto operator>>(const T& a, unsigned s) {
    return CwiseBinaryOp<internal::shift_right_op<Scalar>, const T, const ConstantReturnType>(
        a.derived(), Constant(a.rows(), a.cols(), s));
}

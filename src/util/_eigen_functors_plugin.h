#if defined EIGEN_VECTORIZE_AVX512
EIGEN_STRONG_INLINE Packet16i pshift_left(Packet16i a, Packet16i s) {
    return _mm512_slli_epi32(a, _mm_cvtsi128_si32(_mm512_castsi512_si128(s)));
}
EIGEN_STRONG_INLINE Packet16i pshift_right(Packet16i a, Packet16i s) {
    return _mm512_srli_epi32(a, _mm_cvtsi128_si32(_mm512_castsi512_si128(s)));
}
#endif

#if defined EIGEN_VECTORIZE_AVX
EIGEN_STRONG_INLINE Packet8i pshift_left(Packet8i a, Packet8i s) {
#ifdef EIGEN_VECTORIZE_AVX2
    return _mm256_slli_epi32(a, _mm_cvtsi128_si32(_mm256_castsi256_si128(s)));
#else
    int b = _mm_cvtsi128_si32(_mm256_castsi256_si128(s));
    __m128i lo = _mm_slli_epi32(_mm256_extractf128_si256(a, 0), b);
    __m128i hi = _mm_slli_epi32(_mm256_extractf128_si256(a, 1), b);
    return _mm256_insertf128_si256(_mm256_castsi128_si256(lo), (hi), 1);
#endif
}
EIGEN_STRONG_INLINE Packet8i pshift_right(Packet8i a, Packet8i s) {
#ifdef EIGEN_VECTORIZE_AVX2
    return _mm256_srli_epi32(a, _mm_cvtsi128_si32(_mm256_castsi256_si128(s)));
#else
    int b = _mm_cvtsi128_si32(_mm256_castsi256_si128(s));
    __m128i lo = _mm_srli_epi32(_mm256_extractf128_si256(a, 0), b);
    __m128i hi = _mm_srli_epi32(_mm256_extractf128_si256(a, 1), b);
    return _mm256_insertf128_si256(_mm256_castsi128_si256(lo), (hi), 1);
#endif
}
#endif

#if defined EIGEN_VECTORIZE_SSE
EIGEN_STRONG_INLINE Packet4i pshift_left(Packet4i a, Packet4i s) {
    return _mm_slli_epi32(a, _mm_cvtsi128_si32(s));
}
EIGEN_STRONG_INLINE Packet4i pshift_right(Packet4i a, Packet4i s) {
    return _mm_srli_epi32(a, _mm_cvtsi128_si32(s));
}

#elif defined(EIGEN_VECTORIZE_ALTIVEC) || defined(EIGEN_VECTORIZE_VSX)
EIGEN_STRONG_INLINE Packet4i pshift_left(Packet4i a, Packet4i s) {
    return vec_sl(a, reinterpret_cast<Packet4ui>(s));
}
EIGEN_STRONG_INLINE Packet4i pshift_right(Packet4i a, Packet4i s) {
    return vec_rl(a, reinterpret_cast<Packet4ui>(s));
}

#elif defined EIGEN_VECTORIZE_NEON
EIGEN_STRONG_INLINE Packet2i pshift_left(Packet2i a, Packet2i s) { return vshl_s32(a, s); }
EIGEN_STRONG_INLINE Packet2i pshift_right(Packet2i a, Packet2i s) { return vshl_s32(a, -s); }
EIGEN_STRONG_INLINE Packet4i pshift_left(Packet4i a, Packet4i s) { return vshlq_s32(a, s); }
EIGEN_STRONG_INLINE Packet4i pshift_right(Packet4i a, Packet4i s) { return vshlq_s32(a, -s); }

#elif defined EIGEN_VECTORIZE_SVE
EIGEN_STRONG_INLINE PacketXi pshift_left(PacketXi a, PacketXi s) {
    return svlsl_s32_z(svptrue_b32(), a, svreinterpret_u32_s32(s));
}
EIGEN_STRONG_INLINE PacketXi pshift_right(PacketXi a, PacketXi s) {
    return svreinterpret_s32_u32(
        svlsr_z(svptrue_b32(), svreinterpret_u32_s32(a), svreinterpret_u32_s32(s)));
}
#endif

//
// Logical shift left
//

template<class Scalar>
struct shift_left_assign_op {
    EIGEN_EMPTY_STRUCT_CTOR(shift_left_assign_op)
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE void assignCoeff(Scalar& a, unsigned s) const { a <<= s; }

    template<int Alignment, class Packet>
    EIGEN_STRONG_INLINE void assignPacket(Scalar* a, const Packet& b) const {
        internal::pstoret<Scalar, Packet, Alignment>(
            a, internal::pshift_left(internal::ploadt<Packet, Alignment>(a), b));
    }
};

template<class Scalar>
struct functor_traits<shift_left_assign_op<Scalar>> {
    enum {
        Cost = NumTraits<Scalar>::ReadCost + NumTraits<Scalar>::AddCost,
        PacketAccess = packet_traits<Scalar>::HasShift
    };
};

template<class Scalar>
struct shift_left_op {
    EIGEN_EMPTY_STRUCT_CTOR(shift_left_op)
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE const Scalar
    operator()(const Scalar& a, unsigned s) const {
        return a << s;
    }
    template<class Packet>
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE const Packet
    packetOp(const Packet& a, const Packet& b) const {
        return internal::pshift_left(a, b);
    }
};

template<class Scalar>
struct functor_traits<shift_left_op<Scalar>> {
    enum { Cost = NumTraits<Scalar>::AddCost, PacketAccess = packet_traits<Scalar>::HasShift };
};

//
// Logical shift right
//

template<class Scalar>
struct shift_right_assign_op {
    EIGEN_EMPTY_STRUCT_CTOR(shift_right_assign_op)
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE void assignCoeff(Scalar& a, unsigned s) const { a >>= s; }

    template<int Alignment, class Packet>
    EIGEN_STRONG_INLINE void assignPacket(Scalar* a, const Packet& b) const {
        internal::pstoret<Scalar, Packet, Alignment>(
            a, internal::pshift_right(internal::ploadt<Packet, Alignment>(a), b));
    }
};

template<class Scalar>
struct functor_traits<shift_right_assign_op<Scalar>> {
    enum {
        Cost = NumTraits<Scalar>::ReadCost + NumTraits<Scalar>::AddCost,
        PacketAccess = packet_traits<Scalar>::HasShift
    };
};

template<class Scalar>
struct shift_right_op {
    EIGEN_EMPTY_STRUCT_CTOR(shift_right_op)
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE const Scalar
    operator()(const Scalar& a, unsigned s) const {
        return a >> s;
    }
    template<class Packet>
    EIGEN_DEVICE_FUNC EIGEN_STRONG_INLINE const Packet
    packetOp(const Packet& a, const Packet& b) const {
        return internal::pshift_right(a, b);
    }
};

template<class Scalar>
struct functor_traits<shift_right_op<Scalar>> {
    enum { Cost = NumTraits<Scalar>::AddCost, PacketAccess = packet_traits<Scalar>::HasShift };
};

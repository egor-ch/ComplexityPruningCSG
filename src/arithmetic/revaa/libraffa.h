#ifndef SAFREP_SRC_ARITHMETIC_REVAA_LIBRAFFA_H
#define SAFREP_SRC_ARITHMETIC_REVAA_LIBRAFFA_H

#include "float.h"

#ifndef NPTS
#define NPTS 8
#endif

#ifndef M_PI
#define M_PI 3.14159265359
#endif

#define AA_USE_PROXY_FUNCTIONS
#define AA_RIGOROUS

#ifndef MIN
#define MIN(a, b) a < b ? a : b
#endif

#ifndef MAX
#define MAX(a, b) a > b ? a : b
#endif

// template<typename T>
// int sgn(T val) {
//     return (T(0) < val) - (val < T(0));
// }

////////////////////////////////////////////////////////////////////
// RAA
////////////////////////////////////////////////////////////////////

class RAA {
public:
    double f;
    double e1;
    double e2;
    double e3;

public:
    RAA();
    RAA(const RAA& P);
    RAA(double _c);
    RAA(double _lo, double _hi, int dim);
    RAA(double f_, double e1_, double e2_, double e3_);
    ~RAA();

    void getInterval(double& o_min, double& o_max) const;

    double lower() const { return f - fabs(e1) - fabs(e2) - fabs(e3); }

    double upper() const { return f + fabs(e1) + fabs(e2) + fabs(e3); }

    RAA& operator=(const RAA& P);
    RAA operator+(const RAA& P) const;
    RAA operator+(double c) const;
    RAA operator-(const RAA& P) const;
    RAA operator*(const RAA& P) const;
    RAA operator/(const RAA& P) const;

    RAA sqr() const;
    RAA sin() const;

    RAA operator-() const;
    RAA operator*(double) const;
    RAA operator/(double) const;
};

inline RAA::RAA() : f(0), e1(0), e2(0), e3(0) {}

inline RAA::RAA(double _lo, double _hi, int dim) {
    f = (_lo + _hi) / 2;
    e3 = 0;
    if (dim == 1) {
        e1 = (_hi - _lo) / 2;
        e2 = 0;
    } else if (dim == 2) {
        e1 = 0;
        e2 = (_hi - _lo) / 2;
    } else {
        throw std::runtime_error("Dimension is not given");
    }
}

inline RAA::RAA(double f_, double e1_, double e2_, double e3_) : f(f_), e1(e1_), e2(e2_), e3(e3_) {}

inline RAA::~RAA() {}

inline RAA::RAA(const RAA& P) {
    f = P.f;
    e1 = P.e1;
    e2 = P.e2;
    e3 = P.e3;
}

inline RAA::RAA(double c) : f(c), e1(0), e2(0), e3(0) {}

inline void RAA::getInterval(double& o_min, double& o_max) const {
    double radius = fabs(e1) + fabs(e2) + fabs(e3);
    o_min = f - radius;
    o_max = f + radius;
}

inline RAA& RAA::operator=(const RAA& P) {
    f = P.f;
    e1 = P.e1;
    e2 = P.e2;
    e3 = P.e3;
    return *this;
}

inline RAA RAA::operator+(const RAA& P) const {
    RAA temp;
    temp.f = f + P.f;
    temp.e1 = e1 + P.e1;
    temp.e2 = e2 + P.e2;
    temp.e3 = e3 + P.e3;
    return temp;
}

inline RAA RAA::operator+(double c) const {
    RAA temp(*this);
    temp.f = f + c;
    return temp;
}

inline RAA RAA::operator-(const RAA& P) const {
    RAA temp;
    temp.f = f - P.f;
    temp.e1 = e1 - P.e1;
    temp.e2 = e2 - P.e2;
    temp.e3 = e3 - P.e3;
    return temp;
}

inline RAA RAA::operator*(const RAA& P) const {
    RAA temp;
    temp.f = f * P.f;
    // temp.f = f * P.f + 0.5 * (P.e1 * e1 + P.e2 * e2); // RAAR
    temp.e1 = f * P.e1 + e1 * P.f;
    temp.e2 = f * P.e2 + e2 * P.f;
    temp.e3 = f * P.e3 + e3 * P.f;
    // std::cout << (fabs(e1) + fabs(e2) + fabs(e3)) * (fabs(P.e1) + fabs(P.e2) + fabs(P.e3))
    //           << std::endl;
    // temp.e3 += (2. * int{temp.e3 >= 0} - 1.) * (fabs(e1) + fabs(e2) + fabs(e3)) *
    //            (fabs(P.e1) + fabs(P.e2) + fabs(P.e3));
    // double u = fabs(e1) + fabs(e2);     // RAAR
    // double v = fabs(P.e1) + fabs(P.e2); // RAAR
    // temp.e3 = e3 * P.e3 + P.e3 * (fabs(f) + u) + e3 * (fabs(P.f) + v) + u * v -
    //           0.5 * (fabs(e1 * P.e1) + fabs(e2 * P.e2)); // RAAR
    // if ((P.f == f) && (P.e1 == e1) && (P.e2 == e2) && (P.e3 == e3)) {
    //     double radius = fabs(temp.e1) + fabs(temp.e2) + fabs(temp.e3);
    //     double min = temp.f - radius;
    //     if (min < 0) {
    //         temp.e3 = e3 + fabs(min);
    //     }
    // }
    // std::cout << temp.e1 << std::endl;
    return temp;
}

inline RAA inv(const RAA& P) {
    double a, b;
    P.getInterval(a, b);

    const double t1 = fabs(a);
    const double t2 = fabs(b);

    a = MIN(t1, t2);
    b = MAX(t1, t2);

    const double alpha = -1 / (b * b);

    double a1, b1;
    a1 = (1 / a) - alpha * a;
    b1 = 2 / b;
    double dzeta = (a1 + b1) / 2;

    P.getInterval(a, b);
    if (a < 0) dzeta = -dzeta;

    double delta = (b1 - a1) / 2;

    RAA temp;
    temp.f = alpha * P.f + dzeta;
    temp.e1 = alpha * P.e1;
    temp.e2 = alpha * P.e2;
    temp.e3 = alpha * P.e3;
    temp.e3 += (2. * int{temp.e3 >= 0} - 1.) * delta;
    return temp;
}

inline RAA RAA::operator/(const RAA& P) const { return (*this) * inv(P); }

inline RAA RAA::operator-() const {
    RAA temp;
    temp.f = -f;
    temp.e1 = -e1;
    temp.e2 = -e2;
    temp.e3 = -e3;
    return temp;
}

inline RAA RAA::operator*(double x) const {
    RAA temp;
    temp.f = f * x;
    temp.e1 = e1 * x;
    temp.e2 = e2 * x;
    temp.e3 = e3 * x;
    return temp;
}

inline RAA RAA::operator/(double x) const {
    RAA temp;
    temp.f = f / x;
    temp.e1 = e1 / x;
    temp.e2 = e2 / x;
    temp.e3 = e3 / x;
    return temp;
}

inline RAA RAA::sqr() const {
    RAA temp;
    double a, b;
    getInterval(a, b);
    if (a < 0) {
        a = 0;
        std::cout << "FINALLY" << std::endl;
    }
    if (b < 0) {
        b = 0;
        throw std::runtime_error("Square root of negative function");
        return RAA(0);
    }
    double sqa = sqrt(a), sqb = sqrt(b);
    double alpha = 1. / (sqa + sqb);
    double delta = (sqb - sqa) * (sqb - sqa) / (8 * (sqa + sqb));
    double dzeta = (sqa + sqb) / 8 + 0.5 * sqa * sqb / (sqa + sqb);
    // double alpha = 1 / (2 * sqb);
    // double delta = (sqb - sqa) * (sqb - sqa) / (2 * sqb);
    // double dzeta = sqb / 2;
    temp.f = alpha * f + dzeta;
    temp.e1 = alpha * e1;
    temp.e2 = alpha * e2;
    temp.e3 = alpha * e3;
    temp.e3 += (2. * int{temp.e3 >= 0} - 1.) * delta;
    return temp;
}

/*
inline RAA RAA::sin() const
{
        double a, b, a1, b1, delta = 0;
        getInterval(a,b);
        IA ia_o = IA(a,b);
        IA ia_sin = ia_o.sin();
        a = ia_sin.lower();
        b = ia_sin.upper();

        RAA temp;
        temp.f = ::sin(f);
        temp.e1 = ::cos(f)*e1;
        temp.e2 = ::cos(f)*e2;
        temp.getInterval(a1, b1);
        if (b1 > b)
                delta = fabs(b1-b);
        if (a1 < a)
                delta = MAX(delta, fabs(a1-a));
        temp.e2 = fabs(temp.e2)+delta;
        return temp;
}
*/
/*
inline RAA RAA::sin() const
{
        double a, b;
        getInterval(a,b);
        IA ia_in(a,b);
        IA ia_out = ia_in.sin();
        RAA temp(ia_out.lower(), ia_out.upper());
        return temp;
}
*/

inline RAA RAA::sin() const {
    double a, b;
    getInterval(a, b);
    // if (b-a >= 2*M_PI)
    // {
    // 	return RAA(-1,1);
    // }

    double x[NPTS];
    double y[NPTS];
    double r[NPTS]; // residues, r[i] = y[i]-y'[i]
    double alpha, dzeta, delta;

    x[0] = a;
    y[0] = ::sin(a);
    x[NPTS - 1] = b;
    y[NPTS - 1] = ::sin(b);

    double pas = (b - a) / (NPTS - 1);

    for (unsigned i = 1; i < NPTS - 1; i++) {
        x[i] = x[i - 1] + pas;
        y[i] = ::sin(x[i]);
    }
    double xm = 0;
    double ym = 0;

    for (unsigned i = 0; i < NPTS; i++) {
        xm = xm + x[i];
        ym = ym + y[i];
    }

    xm = xm / NPTS;
    ym = ym / NPTS;

    // Calculation of alpha and dzeta

    double temp2 = 0;
    alpha = 0;

    for (unsigned i = 0; i < NPTS; i++) {
        const double temp1 = x[i] - xm;
        alpha += y[i] * temp1;
        temp2 += temp1 * temp1;
    }

    alpha = alpha / temp2;   // final alpha
    dzeta = ym - alpha * xm; // final dzeta

    // Calculation of the residues
    // We use the absolute value of the residues!

    for (unsigned i = 0; i < NPTS; i++) {
        r[i] = fabs(y[i] - (dzeta + alpha * x[i]));
        if (i == 0)
            delta = r[i];
        else
            delta = MAX(delta, r[i]);
    }

    RAA temp;
    temp.f = alpha * f + dzeta;
    temp.e1 = alpha * e1;
    temp.e2 = fabs(delta) + fabs(alpha * e2);

    return temp;
}

static RAA ifbb(const RAA& t) {
    double a, b;
    t.getInterval(a, b);
    if (a >= 0) {
        return t * t;
    } else if (b < 0) {
        return RAA(0);
    } else // a < 0, b > 0
    {
        double alpha = b * b / (b - a);
        double xs = alpha / 2.0;
        if (xs < 0) xs = 0;
        double r = alpha * (xs - a);
        double dzeta = (xs * xs + r) * 0.5 - alpha * xs;
        double delta = (xs * xs - r) * 0.5;
        RAA temp;
        temp.f = alpha * t.f + dzeta;
        temp.e1 = alpha * t.e1;
        temp.e2 = fabs(delta) + fabs(alpha * t.e2);

        return temp;
    }
}

static RAA operator*(double p, const RAA& t1) { return t1 * p; }

static RAA operator+(double p, const RAA& t1) { return t1 * p; }

static RAA operator-(double p, const RAA& t1) { return -t1 + p; }

static RAA operator/(double p, const RAA& t1) { return inv(t1) * p; }

static RAA sqrt(const RAA& t) { return t.sqr(); }

static RAA sin(const RAA& t) { return t.sin(); }

static RAA cos(const RAA& t) { return (t + M_PI / 2).sin(); }

static RAA pow(const RAA& P, int exp) {
    // handle_infinity(P);
    if (exp == 0) {
        return 1.;
    } else if (exp > 0) {
        if (exp & 1)
            return pow(P, exp >> 1) * pow(P, exp >> 1) * P;
        else
            return pow(P, exp >> 1) * pow(P, exp >> 1);
    } else {
        return inv(pow(P, -exp));
    }
}

// static RAA pow(const RAA& t, int degree)
// {
// 	double a, b;
// 	double fa, fb;
// 	double alpha, dzeta, delta;
// 	double u, r;
// 	if (degree == 1)
// 		return t;
// 	if (degree == 0)
// 	{
// 		return RAA(1.0);
// 	}
// 	t.getInterval(a,b);
// 	double w = b-a;
// 	fa = ::pow(a, degree);
// 	fb = ::pow(b, degree);
// 	if (degree%2 == 0 && a <= 0 && b >= 0)
// 	{
// 		fb = MAX(fa, fb);
// 		fa = 0;
// 	}
// 	if (a >= 0 || b <= 0)
// 	{
// 		//same sign - chebyshev
// 		alpha = (fb-fa)/(b-a);
// 		dzeta = fa-alpha*a;
// 		delta = 0;
// 		u = ::pow(alpha/degree, 1.0/(degree-1));
// 		if (u > a && u < b)
// 		{
// 			r = alpha*(u-a) + ::pow(a, degree);
// 			dzeta = (::pow(u, degree)+r)*0.5 - alpha*u;
// 			delta = (::pow(u, degree)-r)*0.5;
// 		}
// 	}
// 	else
// 	{
// 		//not the same sign - interval
// 		alpha = 0; dzeta = (fa+fb)/2; delta = (fb-fa)/2;
// 	}

// 	RAA temp;
// 	temp.f = alpha*t.f+dzeta;
// 	temp.e1 = alpha*t.e1;
// 	temp.e2 = fabs(delta)+fabs(alpha*t.e2);

// 	return temp;
// }

static RAA exp(const RAA& t) {
    double a, b;
    t.getInterval(a, b);
    double ea = ::exp(a);
    double eb = ::exp(b);
    double alpha = (eb - ea) / (b - a);
    double xs = ::log(alpha);
    double maxdelta = alpha * (xs - 1 - a) + ea;

    // dzeta calculation:
    double dzeta = alpha * (1 - xs);

    // Calculation of the error
    double delta = maxdelta / 2;
    RAA temp;
    temp.f = alpha * t.f + dzeta;
    temp.e1 = alpha * t.e1;
    temp.e2 = fabs(delta + alpha * t.e2);
    return temp;
}

static RAA atan(const RAA& t) {
    double a, b;
    double fa, fb;
    double alpha, dzeta, delta;
    double u, r, maxerr;
    t.getInterval(a, b);
    double w = b - a;
    fa = ::atan(a);
    fb = ::atan(b);
    if (a >= 0 || b <= 0) {
        // same sign - chebyshev
        alpha = (fb - fa) / (b - a);
        if (a > 0)
            u = ::sqrt(1 / alpha - 1);
        else
            u = -::sqrt(1 / alpha - 1);
        r = alpha * (u - a) + ::atan(a);
        dzeta = (::atan(u) + r) * 0.5 - alpha * u;
        delta = (::atan(u) - r) * 0.5;
    } else {
        // not the same sign - mid-range
        alpha = (fb - fa) / (b - a);
        dzeta = fa - alpha * a;
        maxerr = fabs(dzeta); // 0
        if (1 / alpha - 1 >= 0) {
            u = ::sqrt(1 / alpha - 1);
            if (u < b && u > a) {
                r = alpha * (u - a) + fa;
                maxerr = MAX(maxerr, fabs(::atan(u) - r));
            }
            u = -::sqrt(1 / alpha - 1);
            if (u < b && u > a) {
                r = alpha * (u - a) + fa;
                maxerr = MAX(maxerr, fabs(::atan(u) - r));
            }
        }
        delta = maxerr;
    }

    RAA temp;
    temp.f = alpha * t.f + dzeta;
    temp.e1 = alpha * t.e1;
    temp.e2 = fabs(delta) + fabs(alpha * t.e2);

    return temp;
}

// static RAA floor (const RAA& t)
// {
// 	double xa, xb;
// 	t.getInterval(xa, xb);
// 	return RAA(::floor(xa), ::floor(xb));
// }

class RAAR {
public:
    double f;
    double e1;
    double e2;

public:
    RAAR();
    RAAR(const RAAR& P);
    RAAR(double _c);
    RAAR(double _lo, double _hi);
    RAAR(const RAAR& P, double alpha, double dzeta, double delta);
    RAAR(const RAAR& P1, const RAAR& P2, double alpha, double beta, double dzeta, double delta);
    ~RAAR();

    void getInterval(double& o_min, double& o_max) const;
    bool include0(void) const;

    double lower() const { return f - fabs(e1) - fabs(e2); }

    double upper() const { return f + fabs(e1) + fabs(e2); }

    RAAR& operator=(const RAAR& P);
    RAAR operator+(const RAAR& P) const;
    RAAR operator+(double c) const;
    RAAR operator-(const RAAR& P) const;
    RAAR operator*(const RAAR& P) const;
    RAAR operator/(const RAAR& P) const;

    RAAR operator-() const;
    RAAR operator*(double) const;
    RAAR operator/(double) const;
};

inline RAAR::RAAR() : f(0), e1(0), e2(0) {}

inline RAAR::RAAR(double _lo, double _hi) {
    f = (_lo + _hi) / 2;
    e1 = (_hi - _lo) / 2;
    e2 = 0;
}

inline RAAR::~RAAR() {}

inline RAAR::RAAR(const RAAR& P) {
    f = P.f;
    e1 = P.e1;
    e2 = P.e2;
}

inline RAAR::RAAR(const RAAR& P, double alpha, double dzeta, double delta) {
    f = alpha * P.f + dzeta;
    e1 = alpha * P.e1;
    e2 = fabs(alpha) * P.e2 + fabs(delta);
}

inline RAAR::RAAR(
    const RAAR& x, const RAAR& y, double alpha, double beta, double dzeta, double delta) {
    f = alpha * x.f + beta * y.f + dzeta;
    e1 = alpha * x.e1 + beta * y.e1;
    e2 = fabs(alpha) * x.e2 + fabs(beta) * y.e2 + fabs(delta);
}

inline RAAR::RAAR(double c) : f(c), e1(0), e2(0) {}

inline void RAAR::getInterval(double& o_min, double& o_max) const {
    double radius = fabs(e1) + fabs(e2);
    o_min = f - radius;
    o_max = f + radius;
}

inline bool RAAR::include0() const {
    double radius = fabs(e1) + fabs(e2);
    double o_min = f - radius;
    double o_max = f + radius;
    if (o_min <= 0 && o_max >= 0) return true;
    return false;
}

inline RAAR& RAAR::operator=(const RAAR& P) {
    f = P.f;
    e1 = P.e1;
    e2 = P.e2;
    return *this;
}

inline RAAR RAAR::operator+(const RAAR& P) const {
    RAAR temp;
    temp.f = f + P.f;
    temp.e1 = e1 + P.e1;
    temp.e2 = e2 + P.e2;
    return temp;
}

inline RAAR RAAR::operator+(double c) const {
    RAAR temp(*this);
    temp.f = f + c;
    return temp;
}

inline RAAR RAAR::operator-(const RAAR& P) const {
    RAAR temp;
    temp.f = f - P.f;
    temp.e1 = e1 - P.e1;
    temp.e2 = e2 + P.e2;
    return temp;
}

inline RAAR RAAR::operator*(const RAAR& P) const {
    RAAR temp;
    temp.f = f * P.f + 0.5 * (e1 * P.e1); // RAAR
    // temp.f = f*P.f; 					 // RAA
    temp.e1 = f * P.e1 + e1 * P.f;
    // temp.e2 = fabs(f*P.e2 + e2*P.f) + (fabs(e1)+fabs(e2))*(fabs(P.e1)+fabs(P.e2)); // RAA
    //	temp.e2 = e2*P.e2 + P.e2*(fabs(f)+fabs(e1)) + e2*(fabs(P.f) + fabs(P.e1)) +
    // fabs(e1)*fabs(P.e1) - 0.5*fabs(e1*P.e1);
    temp.e2 = e2 * P.e2 + P.e2 * (fabs(f) + fabs(e1)) + e2 * (fabs(P.f) + fabs(P.e1)) +
              0.5 * fabs(e1 * P.e1); // RAAR
    // temp.e2 = fabs(f*P.e2 + e2*P.f) + fabs(e1 * P.e1) + fabs(e2 * P.e2) + fabs(e1 * P.e2 + e2 *
    // P.e1);     // Improved
    return temp;
}

inline RAAR inv(const RAAR& P) {
    double a, b;
    P.getInterval(a, b);

    if (a < 0 && b > 0) {
        return RAAR(-1e10, 1e10);
    }

    const double t1 = fabs(a);
    const double t2 = fabs(b);

    a = MIN(t1, t2);
    b = MAX(t1, t2);

    const double alpha = -1 / (b * b);

    double a1, b1;
    a1 = (1 / a) - alpha * a;
    b1 = 2 / b;
    double dzeta = (a1 + b1) / 2;

    P.getInterval(a, b);
    if (a < 0) dzeta = -dzeta;

    double delta = (b1 - a1) / 2;

    return RAAR(P, alpha, dzeta, delta);
}

inline RAAR RAAR::operator/(const RAAR& P) const { return (*this) * inv(P); }

inline RAAR RAAR::operator-() const {
    RAAR temp;
    temp.f = -f;
    temp.e1 = -e1;
    temp.e2 = e2;
    return temp;
}

inline RAAR RAAR::operator*(double x) const {
    RAAR temp;
    temp.f = f * x;
    temp.e1 = e1 * x;
    temp.e2 = fabs(e2 * x);
    return temp;
}

inline RAAR RAAR::operator/(double x) const {
    RAAR temp;
    temp.f = f / x;
    temp.e1 = e1 / x;
    temp.e2 = fabs(e2 / x);
    return temp;
}

static RAAR operator*(double p, const RAAR& t1) { return t1 * p; }

static RAAR operator+(double p, const RAAR& t1) { return t1 * p; }

static RAAR operator-(double p, const RAAR& t1) { return -t1 + p; }

static RAAR operator/(double p, const RAAR& t1) { return inv(t1) * p; }

static RAAR sqrt(const RAAR& t) {
    RAAR temp;
    double a, b;
    t.getInterval(a, b);
    if (a < 0) a = 0;
    if (b < 0) {
        b = 0;
        return RAAR(0);
    }
    double sqa = sqrt(a), sqb = sqrt(b);
    double alpha = 1 / (sqa + sqb);
    double dzeta = (sqa + sqb) / 8 + 0.5 * sqa * sqb / (sqa + sqb);
    double delta = (sqb - sqa) * (sqb - sqa) / (8 * (sqa + sqb));
    // double alpha = 1 / (2 * sqb);
    // double delta = (sqb - sqa) * (sqb - sqa) / (2 * sqb);
    // double dzeta = sqb / 2;
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR pow(const RAAR& t, int degree) {
    double a, b;
    double fa, fb;
    double alpha, dzeta, delta;
    double u, r;
    if (degree == 1) return t;
    if (degree == 0) {
        return RAAR(1.0);
    }
    t.getInterval(a, b);
    double w = b - a;
    if (fabs(w) < FLT_EPSILON) {
        return RAAR(::pow(a, degree));
    }
    fa = ::pow(a, degree);
    fb = ::pow(b, degree);
    if (degree % 2 == 0 && a <= 0 && b >= 0) {
        fb = MAX(fa, fb);
        fa = 0;
    }
    if (a >= 0 || b <= 0) {
        // same sign - chebyshev
        alpha = (fb - fa) / (b - a);
        dzeta = fa - alpha * a;
        delta = 0;
        u = ::pow(alpha / degree, 1.0 / (degree - 1));
        if (u > a && u < b) {
            r = alpha * (u - a) + ::pow(a, degree);
            dzeta = (::pow(u, degree) + r) * 0.5 - alpha * u;
            delta = (::pow(u, degree) - r) * 0.5;
        }
    } else {
        // not the same sign - interval
        alpha = 0;
        dzeta = (fa + fb) / 2;
        delta = (fb - fa) / 2;
    }
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR fastpow(const RAAR& t, int degree) {
    if (degree == 0) return RAAR(1.0);
    if (degree == 1) return t;
    if (degree > 1) return t * fastpow(t, degree - 1);
    if (degree < 0) return 1.0 / fastpow(t, -degree);
}

static RAAR sin(const RAAR& t) {
    double a, b;
    t.getInterval(a, b);

    if (b - a >= 2 * M_PI) {
        return RAAR(-1, 1);
    }

    double x[NPTS];
    double y[NPTS];
    double r[NPTS]; // residues, r[i] = y[i]-y'[i]
    double alpha, dzeta, delta;

    x[0] = a;
    y[0] = ::sin(a);
    x[NPTS - 1] = b;
    y[NPTS - 1] = ::sin(b);

    double pas = (b - a) / (NPTS - 1);

    for (unsigned i = 1; i < NPTS - 1; i++) {
        x[i] = x[i - 1] + pas;
        y[i] = ::sin(x[i]);
    }
    double xm = 0;
    double ym = 0;

    for (unsigned i = 0; i < NPTS; i++) {
        xm = xm + x[i];
        ym = ym + y[i];
    }

    xm = xm / NPTS;
    ym = ym / NPTS;

    // Calculation of alpha and dzeta

    double temp2 = 0;
    alpha = 0;

    for (unsigned i = 0; i < NPTS; i++) {
        const double temp1 = x[i] - xm;
        alpha += y[i] * temp1;
        temp2 += temp1 * temp1;
    }

    alpha = alpha / temp2;   // final alpha
    dzeta = ym - alpha * xm; // final dzeta

    // Calculation of the residues
    // We use the absolute value of the residues!

    for (unsigned i = 0; i < NPTS; i++) {
        r[i] = fabs(y[i] - (dzeta + alpha * x[i]));
        if (i == 0)
            delta = r[i];
        else
            delta = MAX(delta, r[i]);
    }
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR cos(const RAAR& t) { return sin(t + M_PI / 2); }

/*
static RAAR pow(const RAAR& t, int degree)
{
        if (degree == 0)
                return RAAR(1.0);
        if (degree == 1)
                return t;
        if (degree > 1)
                return t*pow(t, degree-1);
        else
                return 1.0/pow(t, degree+1);
}
*/

static RAAR exp(const RAAR& t) {
    double a, b;
    t.getInterval(a, b);
    double ea = ::exp(a);
    double eb = ::exp(b);
    double alpha = (eb - ea) / (b - a);
    double xs = ::log(alpha);
    double maxdelta = alpha * (xs - 1 - a) + ea;

    // dzeta calculation:
    double dzeta = alpha * (1 - xs);

    // Calculation of the error
    double delta = maxdelta / 2;
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR ifbb(const RAAR& t) {
    double a, b;
    t.getInterval(a, b);
    if (a >= 0) {
        return t * t;
    } else if (b < 0) {
        return RAAR(0);
    } else // a < 0, b > 0
    {
        double alpha = b * b / (b - a);
        double xs = alpha / 2.0;
        if (xs < 0) xs = 0;
        double r = alpha * (xs - a);
        double dzeta = (xs * xs + r) * 0.5 - alpha * xs;
        double delta = (xs * xs - r) * 0.5;
        return RAAR(t, alpha, dzeta, delta);
    }
}

static RAAR if2(const RAAR& t) {
    double a, b;
    t.getInterval(a, b);
    if (a > 0)
        return RAAR(1.0);
    else if (b < 0)
        return RAAR(0.0);
    else {
        return RAAR(t, 0, 0.5, 0.5);
    }
}

static RAAR ifx(const RAAR& t) {
    double a, b;
    t.getInterval(a, b);
    if (a >= 0) return t;
    if (b <= 0) return 0;
    // else a < 0 && b > 0)
    double alpha = b / (b - a);
    double dzeta = -0.5 * a * alpha;
    double delta = 0.5 * a * alpha;
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR atan(const RAAR& t) {
    double a, b;
    double fa, fb;
    double alpha, dzeta, delta;
    double u, r;
    t.getInterval(a, b);
    double w = b - a;
    fa = ::atan(a);
    fb = ::atan(b);
    /*
            if (a >= 0 || b <= 0)
            {
                    //same sign - chebyshev
                    alpha = (fb - fa)/w;
                    if (a > 0)
                            u = ::sqrt(1/alpha-1);
                    else
                            u = -::sqrt(1/alpha-1);
                    r = alpha*(u-a) + ::atan(a);
                    dzeta = (::atan(u)+r)*0.5 - alpha*u;
                    delta = (::atan(u)-r)*0.5;
            }
            else
    */
    {
        // not the same sign - mid-range
        /*
                        alpha = (fb - fa)/w;
                        dzeta = fa - alpha*a;
                        double maxerr = fabs(dzeta); //0
                        if (1/alpha-1 >= 0)
                        {
                                u = ::sqrt(1/alpha-1);
                                if (u < b && u > a){
                                        r = alpha*(u-a) + fa;
                                        maxerr = MAX(maxerr, fabs(::atan(u)-r));
                                }
                                u = -::sqrt(1/alpha-1);
                                if (u < b && u > a){
                                        r = alpha*(u-a) + fa;
                                        maxerr = MAX(maxerr, fabs(::atan(u)-r));
                                }
                        }
                        delta = maxerr;
        */
        // interval
        alpha = 0.0;
        dzeta = (fa + fb) * 0.5;
        delta = (fb - fa) * 0.5;
    }
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR floor(const RAAR& t) {
    double xa, xb;
    t.getInterval(xa, xb);
    double fa = ::floor(xa);
    double fb = ::floor(xb);
    if (fa == fb)
        return RAAR(fa);
    else
        return RAAR(fa, fb);
}

static RAAR clamp(const RAAR& t, double xmin, double xmax) {
    double a, b;
    t.getInterval(a, b);
    if (a > xmax) return RAAR(xmax);
    if (b < xmin) return RAAR(xmin);
    if (a >= xmin && b <= xmax) return RAAR(t);

    double alpha, dzeta, delta;

    if (a > xmin && b > xmax) {
        // case  _
        //      /
        alpha = (xmax - a) / (b - a);
        dzeta = (a + xmax) * (1.0 - alpha) * 0.5;
        delta = (xmax - a) * (1.0 - alpha) * 0.5;
        return RAAR(t, alpha, dzeta, delta);
    }
    if (a < xmin && b < xmax) {
        // case _/
        alpha = (b - xmin) / (b - a);
        dzeta = (b + xmin) * (1.0 - alpha) * 0.5;
        delta = (b - xmin) * (1.0 - alpha) * 0.5;
        return RAAR(t, alpha, dzeta, delta);
    }
    // general case
    alpha = (xmax - xmin) / (b - a);
    dzeta = (xmax + xmin) * (1.0 - alpha) * 0.5;
    delta = (xmax - xmin) * (1.0 - alpha) * 0.5;
    return RAAR(t, alpha, dzeta, delta);
}

static RAAR sawtooth(const RAAR& t, double period) {
    double xa, xb;
    t.getInterval(xa, xb);
    // normalize
    xa /= period;
    xb /= period;
    if ((xb - xa) >= 1.0) return RAAR(t, 0.0, 0, 1);
    xa += 0.5;
    xb += 0.5;
    int ixa = (int)xa, ixb = (int)xb;
    xa -= 0.5;
    xb -= 0.5;
    if (ixa != ixb) {
        return RAAR(t, 0.0, 0, 1);
    }
    double x1 = 2.0 * (0.5 - atan(1.0 / tan(M_PI * (xa / period - 0.5))) / M_PI) - 1.0;
    double x2 = 2.0 * (0.5 - atan(1.0 / tan(M_PI * (xb / period - 0.5))) / M_PI) - 1.0;
    return RAAR(t, 0.0, (x1 + x2) * 0.5, fabs(x2 - x1) * 0.5);
}

#ifdef AA_USE_PROXY_FUNCTIONS

static RAAR r_union(const RAAR& x, const RAAR& y) {
    double xa, xb;
    double ya, yb;
    x.getInterval(xa, xb);
    y.getInterval(ya, yb);
    // plane
    double nx, ny, nz, d;
    double alpha, beta, dzeta, delta;
    if (xa == 0.0 && ya == 0.0) {
        // interval
        double fmax = xb + yb + sqrt(xb * xb + yb * yb);
        double fmin = xa + ya + sqrt(xa * xa + ya * ya);
        alpha = 0;
        beta = 0;
        dzeta = (fmax + fmin) / 2.0;
        delta = (fmax - fmin) / 2.0;
    } else {
        // mid-range
        double xy = sqrt(xa * xa + ya * ya);
        nx = 1.0 + xa / xy;
        ny = 1.0 + ya / xy;
        nz = -1;
        double d1 = fabs(nx * xb + ny * yb - xb - yb - sqrt(xb * xb + yb * yb));
        double d2 = fabs(nx * xa + ny * yb - xa - yb - sqrt(xa * xa + yb * yb));
        double d3 = fabs(nx * xb + ny * ya - xb - ya - sqrt(xb * xb + ya * ya));
        d = MAX(MAX(d1, d2), d3);
        alpha = nx;
        beta = ny;
        dzeta = d * 0.5;
        delta = d * 0.5;
    }
    return RAAR(x, y, alpha, beta, dzeta, delta);
}

static RAAR r_intersection(const RAAR& x, const RAAR& y) {
    double xa, xb;
    double ya, yb;
    x.getInterval(xa, xb);
    y.getInterval(ya, yb);
    // plane
    double nx, ny, nz, d;
    double alpha, beta, dzeta, delta;
    if (xb == 0.0 && yb == 0.0) {
        // interval
        double fmax = xb + yb - sqrt(xb * xb + yb * yb);
        double fmin = xa + ya - sqrt(xa * xa + ya * ya);
        alpha = 0.0;
        beta = 0.0;
        dzeta = (fmax + fmin) / 2.0;
        delta = (fmax - fmin) / 2.0;
    } else {
        // mid-range
        double xy = sqrt(xb * xb + yb * yb);
        nx = 1.0 - xb / xy;
        ny = 1.0 - yb / xy;
        nz = -1;
        double d1, d2, d3;
        d1 = fabs(nx * xa + ny * ya - xa - ya + sqrt(xa * xa + ya * ya));
        d2 = fabs(nx * xa + ny * yb - xa - yb + sqrt(xa * xa + yb * yb));
        d3 = fabs(nx * xb + ny * ya - xb - ya + sqrt(xb * xb + ya * ya));
        d = MAX(MAX(d1, d2), d3);
        alpha = nx;
        beta = ny;
        dzeta = -d * 0.5;
        delta = d * 0.5;
    }
    return RAAR(x, y, alpha, beta, dzeta, delta);
}

static RAAR r_subtraction(const RAAR& x, const RAAR& y) { return r_intersection(x, -y); }

static RAAR blend_d_interval(const RAAR& x, const RAAR& y, double _a0, double _a1, double _a2) {
    double xa, xb;
    double ya, yb;
    x.getInterval(xa, xb);
    y.getInterval(ya, yb);

    double f1, f2, f3, f4, fmin, fmax;

    double a0 = fabs(_a0);
    double a1 = 1.0 / (_a1 * _a1);
    double a2 = 1.0 / (_a2 * _a2);

    f1 = a0 / (1.0 + a1 * xa * xa + a2 * ya * ya);
    f2 = a0 / (1.0 + a1 * xa * xa + a2 * yb * yb);
    f3 = a0 / (1.0 + a1 * xb * xb + a2 * ya * ya);
    f4 = a0 / (1.0 + a1 * xb * xb + a2 * yb * yb);
    fmin = MIN(MIN(MIN(f1, f2), f3), f4);

    if (xa <= 0 && xb >= 0) {
        if (ya <= 0 && yb >= 0) {
            fmax = a0;
        } else {
            f1 = a0 / (1.0 + a2 * ya * ya);
            f2 = a0 / (1.0 + a2 * yb * yb);
            fmax = MAX(f1, f2);
        }
    } else {
        if (ya <= 0 && yb >= 0) {
            f1 = a0 / (1.0 + a1 * xa * xa);
            f2 = a0 / (1.0 + a1 * xb * xb);
            fmax = MAX(f1, f2);
        } else {
            fmax = MAX(MAX(MAX(f1, f2), f3), f4);
        }
    }

    double alpha = 0.0;
    double beta = 0.0;
    double dzeta = (fmax + fmin) / 2.0;
    double delta = (fmax - fmin) / 2.0;
    RAAR d = RAAR(x, y, alpha, beta, dzeta, delta);
    if (_a0 > 0)
        return d;
    else
        return -d;
}

static RAAR blend_d_midrange(const RAAR& x, const RAAR& y, double _a0, double _a1, double _a2) {
    double xa, xb;
    double ya, yb;
    x.getInterval(xa, xb);
    y.getInterval(ya, yb);

    if (xa <= 0 && xb >= 0) return blend_d_interval(x, y, _a0, _a1, _a2);
    if (ya <= 0 && yb >= 0) return blend_d_interval(x, y, _a0, _a1, _a2);

    double a0 = fabs(_a0);
    double a1 = 1.0 / (_a1 * _a1);
    double a2 = 1.0 / (_a2 * _a2);

    RAAR test1 = 6 * a1 * x * x - 2 * a1 - 2 * a1 * a2 * y * y;
    RAAR test2 = 6 * a2 * y * y - 2 * a2 - 2 * a1 * a2 * x * x;
    if (test1.include0() || test2.include0()) return blend_d_interval(x, y, _a0, _a1, _a2);

    double det, det2, f, nx, ny, d, d1;
    if (xa < 0 && ya < 0) {
        det = 1.0 + a1 * xa * xa + a2 * ya * ya;
        det2 = det * det;
        f = a0 / det;
        nx = -2 * a0 * a1 * xa / det2;
        ny = -2 * a0 * a2 * ya / det2;
        d = -nx * xa - ny * ya + f;
        d1 = nx * xb + ny * yb - a0 / (1.0 + a1 * xb * xb + a2 * yb * yb) + d;
    } else if (xa < 0 && ya > 0) {
        det = 1.0 + a1 * xa * xa + a2 * yb * yb;
        det2 = det * det;
        f = a0 / det;
        nx = -2 * a0 * a1 * xa / det2;
        ny = -2 * a0 * a2 * yb / det2;
        d = -nx * xa - ny * yb + f;
        d1 = nx * xb + ny * ya - a0 / (1.0 + a1 * xb * xb + a2 * ya * ya) + d;
    } else if (xa > 0 && ya > 0) {
        det = 1.0 + a1 * xb * xb + a2 * yb * yb;
        det2 = det * det;
        f = a0 / det;
        nx = -2 * a0 * a1 * xb / det2;
        ny = -2 * a0 * a2 * yb / det2;
        d = -nx * xb - ny * yb + f;
        d1 = nx * xa + ny * ya - a0 / (1.0 + a1 * xa * xa + a2 * ya * ya) + d;
    } else {
        det = 1.0 + a1 * xb * xb + a2 * ya * ya;
        det2 = det * det;
        f = a0 / det;
        nx = -2 * a0 * a1 * xb / det2;
        ny = -2 * a0 * a2 * ya / det2;
        d = -nx * xb - ny * ya + f;
        d1 = nx * xa + ny * yb - a0 / (1.0 + a1 * xa * xa + a2 * yb * yb) + d;
    }
    double alpha = nx;
    double beta = ny;
    double dzeta = d + d1 * 0.5;
    double delta = d1 * 0.5;
    RAAR res = RAAR(x, y, alpha, beta, dzeta, delta);
    if (_a0 > 0)
        return res;
    else
        return -res;
}

static RAAR blend_d_chebyshev(const RAAR& x, const RAAR& y, double _a0, double _a1, double _a2) {
    double xa, xb;
    double ya, yb;
    x.getInterval(xa, xb);
    y.getInterval(ya, yb);

    double a0 = fabs(_a0);
    double a1 = 1.0 / (_a1 * _a1);
    double a2 = 1.0 / (_a2 * _a2);

    double faa, fab, fba, fbb;
    faa = a0 / (1.0 + xa * xa * a1 + ya * ya * a2);
    fab = a0 / (1.0 + xa * xa * a1 + yb * yb * a2);
    fba = a0 / (1.0 + xb * xb * a1 + ya * ya * a2);
    fbb = a0 / (1.0 + xb * xb * a1 + yb * yb * a2);

    double nx, ny, nz;

    double na1 = 0, na2 = yb - ya, na3 = fab - faa;
    double nb1 = xb - xa, nb2 = 0, nb3 = fba - faa;

    nx = na2 * nb3 - na3 * nb2;
    ny = na3 * nb1 - na1 * nb3;
    nz = na1 * nb2 - na2 * nb1;
    if (nx == 0.0 || ny == 0.0) return blend_d_interval(x, y, _a0, _a1, _a2);

    double nabs = sqrt(nx * nx + ny * ny + nz * nz);
    if (nabs != 0.0) {
        nx /= nabs;
        ny /= nabs;
        nz /= nabs;
    }
    double a4 = a1 + a1 * ny * a1 * ny / (a2 * nx * a2 * nx);
    double a5 = 2.0 * a0 * a1 / (nx * a4 * a4);
    double a6 = 1.0 / a4;

    double dmin = 0.0, dmax = 0.0;
    double d = faa - nx * xa - ny * ya;
    double d1 = nx * xb + ny * yb - fbb + d;
    if (d1 > 0)
        dmax = d1;
    else
        dmin = fabs(d1);
    double res[4];
    // int nn = solve4d(1.0, 0.0, 2*a6, a5, a6, res);
    int nn = 5;
    for (int i = 0; i < nn; i++) {
        double xx = res[i];
        double yy = a1 * ny * xx / (a2 * nx);
        if (xx > xa && xx < xb && yy > ya && yy < yb) {
            double ff = a0 / (1.0 + xx * xx * a1 + yy * yy * a2);
            d1 = nx * xx + ny * yy - ff + d;
            if (d1 > 0)
                dmax = MAX(dmax, d1);
            else
                dmin = MIN(dmin, d1);
        }
    }
    double alpha = nx;
    double beta = ny;
    double dzeta = d + (dmax + dmin) * 0.5;
    double delta = (dmax - dmin) * 0.5;
    RAAR result = RAAR(x, y, alpha, beta, dzeta, delta);
    if (_a0 > 0)
        return result;
    else
        return -result;
}

static RAAR hfBlendInt(const RAAR& x, const RAAR& y, double _a0, double _a1, double _a2) {
    return r_intersection(x, y) + blend_d_interval(x, y, _a0, _a1, _a2);
}

static RAAR hfBlendUni(const RAAR& x, const RAAR& y, double _a0, double _a1, double _a2) {
    return r_union(x, y) + blend_d_interval(x, y, _a0, _a1, _a2);
}

static RAAR hfSphere_proxy(
    const RAAR& t, double x, double y, double z, double dx, double dy, double dz, double cx,
    double cy, double cz, double r) {
    double tmin, tmax;
    t.getInterval(tmin, tmax);
    // solve quadric
    double a = -dx * dx - dy * dy - dz * dz;
    double b = -2 * dx * x - 2 * dy * y - 2 * dz * z;
    double c = r * r - x * x - y * y - z * z;
    double ext = -0.5 * b / a;
    double alpha, dzeta, delta;

    double fb = a * tmax * tmax + b * tmax + c;
    double fa = a * tmin * tmin + b * tmin + c;
    alpha = (fb - fa) / (tmax - tmin);
    double u = 0.5 * (alpha - b) / a;
    double fu = a * u * u + b * u + c;
    dzeta = (fb + fu - alpha * (tmax + u)) * 0.5;
    delta = fabs(fb - fu + alpha * (u - tmax)) * 0.5;

    return RAAR(t, alpha, dzeta, delta);
}

static RAAR hfCylinderX_proxy(
    const RAAR& t, double x, double y, double z, double dx, double dy, double dz, double cx,
    double cy, double cz, double r) {
    double tmin, tmax;
    t.getInterval(tmin, tmax);
    // solve quadric
    double a = -dy * dy - dz * dz;
    double b = -2 * dy * y - 2 * dz * z;
    double c = r * r - y * y - z * z;
    double ext = -0.5 * b / a;
    double alpha, dzeta, delta;

    double fb = a * tmax * tmax + b * tmax + c;
    double fa = a * tmin * tmin + b * tmin + c;
    alpha = (fb - fa) / (tmax - tmin);
    double u = 0.5 * (alpha - b) / a;
    double fu = a * u * u + b * u + c;
    dzeta = (fb + fu - alpha * (tmax + u)) * 0.5;
    delta = fabs(fb - fu + alpha * (u - tmax)) * 0.5;

    return RAAR(t, alpha, dzeta, delta);
}

static RAAR hfCylinderY_proxy(
    const RAAR& t, double x, double y, double z, double dx, double dy, double dz, double cx,
    double cy, double cz, double r) {
    double tmin, tmax;
    t.getInterval(tmin, tmax);
    // solve quadric
    double a = -dx * dx - dz * dz;
    double b = -2 * dx * x - 2 * dz * z;
    double c = r * r - x * x - z * z;
    double ext = -0.5 * b / a;
    double alpha, dzeta, delta;

    double fb = a * tmax * tmax + b * tmax + c;
    double fa = a * tmin * tmin + b * tmin + c;
    alpha = (fb - fa) / (tmax - tmin);
    double u = 0.5 * (alpha - b) / a;
    double fu = a * u * u + b * u + c;
    dzeta = (fb + fu - alpha * (tmax + u)) * 0.5;
    delta = fabs(fb - fu + alpha * (u - tmax)) * 0.5;

    return RAAR(t, alpha, dzeta, delta);
}

static RAAR hfCylinderZ_proxy(
    const RAAR& t, double x, double y, double z, double dx, double dy, double dz, double cx,
    double cy, double cz, double r) {
    double tmin, tmax;
    t.getInterval(tmin, tmax);
    // solve quadric
    double a = -dx * dx - dy * dy;
    double b = -2 * dx * x - 2 * dy * y;
    double c = r * r - x * x - y * y;
    double ext = -0.5 * b / a;
    double alpha, dzeta, delta;

    double fb = a * tmax * tmax + b * tmax + c;
    double fa = a * tmin * tmin + b * tmin + c;
    alpha = (fb - fa) / (tmax - tmin);
    double u = 0.5 * (alpha - b) / a;
    double fu = a * u * u + b * u + c;
    dzeta = (fb + fu - alpha * (tmax + u)) * 0.5;
    delta = fabs(fb - fu + alpha * (u - tmax)) * 0.5;

    return RAAR(t, alpha, dzeta, delta);
}

#endif // AA_USE_PROXY_FUNCTIONS

#endif // SAFREP_SRC_ARITHMETIC_REVAA_LIBRAFFA_H

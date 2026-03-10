// LiangWuNoblesseWaveTerm.cpp — translated from LiangWuNoblesseWaveTerm.f90
// Deep-water free-surface Green function (Liang, Wu, Noblesse 2017)

#include "LiangWuNoblesseWaveTerm.hpp"
#include <cmath>
#include <complex>

namespace capytaine {

// =====================================================================
// Bessel function approximations (must precede GF_Func_W / StruveH*)
// =====================================================================

template <typename Real>
Real BesselJ0(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real yy = (xx / Real(3)) * (xx / Real(3));
        return Real(+0.999999999) + (Real(-2.249999879) + (Real(+1.265623060) +
               (Real(-0.316394552) + (Real(+0.044460948) + (Real(-0.003954479) +
               Real(+0.000212950) * yy) * yy) * yy) * yy) * yy) * yy;
    } else {
        Real yy = Real(3) / xx;
        Real y2 = yy * yy;
        Real f0 = Real(+0.79788454) + (Real(-0.00553897) + (Real(+0.00099336) +
                  (Real(-0.00044346) + (Real(+0.00020445) + Real(-0.00004959) * y2) * y2) * y2) * y2) * y2;
        Real theta0 = xx - Real(0.25) * pi
                     + (Real(-0.04166592) + (Real(+0.00239399) + (Real(-0.00073984) +
                       (Real(+0.00031099) + Real(-0.00007605) * y2) * y2) * y2) * y2) * yy;
        return f0 * std::cos(theta0) / std::sqrt(xx);
    }
}

template <typename Real>
Real BesselJ1(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real yy = xx / Real(3);
        Real y2 = yy * yy;
        Real r = Real(+0.500000000) + (Real(-0.562499992) + (Real(+0.210937377) +
                 (Real(-0.039550040) + (Real(+0.004447331) + (Real(-0.000330547) +
                 Real(+0.000015525) * y2) * y2) * y2) * y2) * y2) * y2;
        return r * xx;
    } else {
        Real yy = Real(3) / xx;
        Real y2 = yy * yy;
        Real f1 = Real(+0.79788459) + (Real(+0.01662008) + (Real(-0.00187002) +
                  (Real(+0.00068519) + (Real(-0.00029440) + Real(+0.00006952) * y2) * y2) * y2) * y2) * y2;
        Real theta1 = xx - Real(0.75) * pi
                     + (Real(+0.12499895) + (Real(-0.00605240) + (Real(+0.00135825) +
                       (Real(-0.00049616) + Real(+0.00011531) * y2) * y2) * y2) * y2) * yy;
        return f1 * std::cos(theta1) / std::sqrt(xx);
    }
}

template <typename Real>
Real BesselY0(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real t = xx / Real(3);
        return (Real(2) / pi) * std::log(xx / Real(2)) * BesselJ0<Real>(xx)
               + Real(0.367466907)
               + Real(0.605593797) * t*t
               - Real(0.743505078) * t*t*t*t
               + Real(0.253005481) * t*t*t*t*t*t
               - Real(0.042619616) * std::pow(t, 8)
               + Real(0.004285691) * std::pow(t, 10)
               - Real(0.000250716) * std::pow(t, 12);
    } else {
        Real yy = Real(3) / xx;
        Real y2 = yy * yy;
        Real f0 = Real(+0.79788454) + (Real(-0.00553897) + (Real(+0.00099336) +
                  (Real(-0.00044346) + (Real(+0.00020445) + Real(-0.00004959) * y2) * y2) * y2) * y2) * y2;
        Real theta0 = xx - Real(0.25) * pi
                     + (Real(-0.04166592) + (Real(+0.00239399) + (Real(-0.00073984) +
                       (Real(+0.00031099) + Real(-0.00007605) * y2) * y2) * y2) * y2) * yy;
        return f0 * std::sin(theta0) / std::sqrt(xx);
    }
}

template <typename Real>
Real BesselY1(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real t = xx / Real(3);
        return (Real(2) / pi) * (std::log(xx / Real(2)) * BesselJ1<Real>(xx) - Real(1) / xx)
               + Real(0.07373571) * t
               + Real(0.72276433) * t*t*t
               - Real(0.43885620) * t*t*t*t*t
               + Real(0.10418264) * std::pow(t, 7)
               - Real(0.01340825) * std::pow(t, 9)
               + Real(0.00094249) * std::pow(t, 11);
    } else {
        Real yy = Real(3) / xx;
        Real y2 = yy * yy;
        Real f1 = Real(+0.79788459) + (Real(+0.01662008) + (Real(-0.00187002) +
                  (Real(+0.00068519) + (Real(-0.00029440) + Real(+0.00006952) * y2) * y2) * y2) * y2) * y2;
        Real theta1 = xx - Real(3) * pi / Real(4)
                     + (Real(+0.12499895) + (Real(-0.00605240) + (Real(+0.00135825) +
                       (Real(-0.00049616) + Real(+0.00011531) * y2) * y2) * y2) * y2) * yy;
        return f1 * std::sin(theta1) / std::sqrt(xx);
    }
}

// =====================================================================
// Struve function approximations (must precede GF_Func_W)
// =====================================================================

template <typename Real>
Real StruveH0(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real yy = (xx / Real(3)) * (xx / Real(3));
        Real r = Real(+1.909859164) + (Real(-1.909855001) + (Real(+0.687514637) +
                 (Real(-0.126164557) + (Real(+0.013828813) + Real(-0.000876918) * yy) * yy) * yy) * yy) * yy;
        return r * (xx / Real(3));
    } else {
        Real yy = (Real(3) / xx) * (Real(3) / xx);
        Real a0 = Real(0.99999906), a1 = Real(4.77228920), a2 = Real(3.85542044), a3 = Real(0.32303607);
        Real b1 = Real(4.88331068), b2 = Real(4.28957333), b3 = Real(0.52120508);
        Real c1 = Real(2) * (a0 + (a1 + (a2 + a3*yy)*yy)*yy);
        Real c2 = pi * xx * (Real(1) + (b1 + (b2 + b3*yy)*yy)*yy);
        return c1 / c2 + BesselY0<Real>(xx);
    }
}

template <typename Real>
Real StruveH1(Real xx) {
    const Real pi = Real(3.141592653589793);
    if (xx <= Real(3)) {
        Real yy = (xx / Real(3)) * (xx / Real(3));
        return (Real(+1.909859286) + (Real(-1.145914713) + (Real(+0.294656958) +
               (Real(-0.042070508) + (Real(+0.003785727) + Real(-0.000207183) * yy) * yy) * yy) * yy) * yy) * yy;
    } else {
        Real yy = (Real(3) / xx) * (Real(3) / xx);
        Real a0 = Real(1.00000004), a1 = Real(3.92205313), a2 = Real(2.64893033), a3 = Real(0.27450895);
        Real b1 = Real(3.81095112), b2 = Real(2.26216956), b3 = Real(0.10885141);
        Real c1 = Real(2) * (a0 + (a1 + (a2 + a3*yy)*yy)*yy);
        Real c2 = pi * (Real(1) + (b1 + (b2 + b3*yy)*yy)*yy);
        return c1 / c2 + BesselY1<Real>(xx);
    }
}

// =====================================================================
// Polynomial coefficient functions (Horner form)
// =====================================================================

template <typename Real>
static Real GF_FuncA(Real tt) {
    const Real A[10] = {+1.21, -13.328, +215.896, -1763.96, +8418.94,
                        -24314.21, +42002.57, -41592.9, 21859.0, -4838.6};
    Real r = (A[8] + A[9]*tt)*tt;
    for (int i = 7; i >= 1; i--) r = (A[i] + r)*tt;
    return A[0] + r;
}

template <typename Real>
static Real GF_FuncB(Real tt) {
    const Real B[10] = {+0.938, +5.737, -67.92, +796.534, -4780.77,
                        +17137.74, -36618.81, +44894.06, -29030.24, +7671.22};
    Real r = (B[8] + B[9]*tt)*tt;
    for (int i = 7; i >= 1; i--) r = (B[i] + r)*tt;
    return B[0] + r;
}

template <typename Real>
static Real GF_FuncC(Real tt) {
    const Real C[8] = {+1.268, -9.747, +209.653, -1397.89,
                       +5155.67, -9844.35, +9136.4, -3272.62};
    Real r = (C[6] + C[7]*tt)*tt;
    for (int i = 5; i >= 1; i--) r = (C[i] + r)*tt;
    return C[0] + r;
}

template <typename Real>
static Real GF_FuncD(Real tt) {
    const Real D[10] = {+0.632, -40.97, +667.16, -6072.07, +31127.39,
                        -96293.05, +181856.75, -205690.43, +128170.2, -33744.6};
    Real r = (D[8] + D[9]*tt)*tt;
    for (int i = 7; i >= 1; i--) r = (D[i] + r)*tt;
    return D[0] + r;
}

template <typename Real>
static Real GF_dFuncA(Real tt) {
    const Real A[10] = {+2.948, -24.53, +249.69, -754.85, -1187.71,
                        +16370.75, -48811.41, +68220.87, -46688.0, +12622.25};
    Real r = (A[8] + A[9]*tt)*tt;
    for (int i = 7; i >= 1; i--) r = (A[i] + r)*tt;
    return A[0] + r;
}

template <typename Real>
static Real GF_dFuncB(Real tt) {
    const Real B[10] = {+1.11, +2.894, -76.765, +1565.35, -11336.19,
                        +44270.15, -97014.11, +118879.26, -76209.82, +19923.28};
    Real r = (B[8] + B[9]*tt)*tt;
    for (int i = 7; i >= 1; i--) r = (B[i] + r)*tt;
    return B[0] + r;
}

template <typename Real>
static Real GF_dFuncC(Real tt) {
    const Real C[6] = {+14.19, -148.24, +847.8, -2318.58, +3168.35, -1590.27};
    Real r = (C[4] + C[5]*tt)*tt;
    for (int i = 3; i >= 1; i--) r = (C[i] + r)*tt;
    return C[0] + r;
}

// =====================================================================
// GF_Func_Lp: far-field local-flow component
// =====================================================================

template <typename Real>
static Real GF_Func_Lp(Real hh, Real vv, Real dd, Real alpha, Real beta, Real rho) {
    Real A = GF_FuncA<Real>(rho);
    Real B = GF_FuncB<Real>(rho);
    Real C = GF_FuncC<Real>(rho);
    Real D = GF_FuncD<Real>(rho);

    Real RR = (Real(1) - beta) * A;
    RR -= beta * B;
    RR -= alpha * C / (Real(1) + Real(6) * alpha * rho * (Real(1) - rho));
    RR += beta * (Real(1) - beta) * D;

    return rho * (Real(1) - rho) * (Real(1) - rho) * (Real(1) - rho) * RR;
}

// =====================================================================
// GF_Func_L0: near-field local-flow component
// =====================================================================

template <typename Real>
static Real GF_Func_L0(Real hh, Real vv, Real dd, Real alpha, Real beta, Real rho) {
    const Real gama = Real(0.5772156649);

    Real PP = std::log(Real(0.5) * (dd - vv)) + gama - Real(2) * dd * dd;
    PP = std::exp(vv) * PP;
    PP = PP + dd * dd - vv;

    Real Lp = GF_Func_Lp<Real>(hh, vv, dd, alpha, beta, rho);

    return Real(2) * PP / (Real(1) + dd*dd*dd) + Real(2) * Lp;
}

// =====================================================================
// GF_Func_Lsp: derivative of Lp w.r.t. hh
// =====================================================================

template <typename Real>
static Real GF_Func_Lsp(Real hh, Real vv, Real dd, Real alpha, Real beta, Real rho) {
    Real A = GF_dFuncA<Real>(rho);
    Real B = GF_dFuncB<Real>(rho);
    Real C = GF_dFuncC<Real>(rho);

    Real RR = beta * A;
    RR -= (Real(1) - alpha) * B;
    RR += beta * (Real(1) - beta) * rho * (Real(1) - Real(2) * rho) * C;

    return rho * (Real(1) - rho) * (Real(1) - rho) * (Real(1) - rho) * RR;
}

// =====================================================================
// GF_Func_Ls: derivative of L0 w.r.t. hh
// =====================================================================

template <typename Real>
static Real GF_Func_Ls(Real hh, Real vv, Real dd, Real alpha, Real beta, Real rho) {
    Real PS = (beta + hh) / (dd - vv);
    PS = PS - Real(2) * beta + Real(2) * std::exp(vv) * dd - hh;

    Real QS = std::exp(-dd) * (Real(1) - beta);
    QS = QS * (Real(1) + dd / (Real(1) + dd*dd*dd));

    Real Lsp = GF_Func_Lsp<Real>(hh, vv, dd, alpha, beta, rho);

    return Real(2) * PS / (Real(1) + dd*dd*dd) - Real(4) * QS + Real(2) * Lsp;
}

// =====================================================================
// Wave components
// =====================================================================

template <typename Real>
static std::complex<Real> GF_Func_W(Real hh, Real vv) {
    const Real pi = Real(3.141592653589793);
    const std::complex<Real> Im(Real(0), Real(1));
    Real H0 = StruveH0<Real>(hh);
    Real J0 = BesselJ0<Real>(hh);
    return Real(2) * pi * (H0 - Im * J0) * std::exp(vv);
}

template <typename Real>
static std::complex<Real> GF_Func_Wh(Real hh, Real vv) {
    const Real pi = Real(3.141592653589793);
    const std::complex<Real> Im(Real(0), Real(1));
    Real H1 = StruveH1<Real>(hh);
    Real J1 = BesselJ1<Real>(hh);
    return Real(2) * pi * (Real(2) / pi - H1 + Im * J1) * std::exp(vv);
}

// =====================================================================
// HavelockGF: main entry point
// =====================================================================

template <typename Real>
void HavelockGF(Real hh, Real vv, std::complex<Real>& GF, std::complex<Real>& GFh) {
    Real dd = std::sqrt(hh*hh + vv*vv);
    Real alpha = -vv / dd;
    Real beta  =  hh / dd;
    Real rho   =  dd / (Real(1) + dd);

    GF  = GF_Func_L0<Real>(hh, vv, dd, alpha, beta, rho) + GF_Func_W<Real>(hh, vv);
    GFh = GF_Func_Ls<Real>(hh, vv, dd, alpha, beta, rho) + GF_Func_Wh<Real>(hh, vv);
}

// =====================================================================
// Explicit template instantiations
// =====================================================================

template void HavelockGF<double>(double, double, std::complex<double>&, std::complex<double>&);
template void HavelockGF<float>(float, float, std::complex<float>&, std::complex<float>&);

template double BesselJ0<double>(double);
template float  BesselJ0<float>(float);
template double BesselJ1<double>(double);
template float  BesselJ1<float>(float);
template double BesselY0<double>(double);
template float  BesselY0<float>(float);
template double BesselY1<double>(double);
template float  BesselY1<float>(float);
template double StruveH0<double>(double);
template float  StruveH0<float>(float);
template double StruveH1<double>(double);
template float  StruveH1<float>(float);

} // namespace capytaine

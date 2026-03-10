// FinGreen3D.cpp — translated from FinGreen3D.f90
// Eigenfunction expansion for finite-depth Green's function
// Original author: Yingyi Liu (2013), modified by Matthieu Ancellin
// C++ translation preserves all numerical constants and algorithm structure.

#include "FinGreen3D.hpp"
#include <cmath>
#include <complex>
#include <algorithm>
#include <cstdlib>

namespace capytaine {

// =====================================================================
// Forward declarations of all internal helpers
// =====================================================================

// Third-party special functions
template<typename Real> static void error_func(Real x, Real& err);
template<typename Real> static void enxa_func(int n, Real x, Real& en);
template<typename Real> static void e1xa_func(Real x, Real& e1);
template<typename Real> static void eix_func(Real x, Real& ei);
template<typename Real> static void lgama_func(int kf, Real x, Real& gl);
template<typename Real> static void limes_func(int n, Real* s, Real& rlimes, int& i_pade, int& k_pade, Real& err);
template<typename Real> static void ik01a_func(Real x, Real& bk0, Real& bk1);
template<typename Real> static void jy01b_func(Real x, Real& bj0, Real& bj1, Real& by0, Real& by1);
template<typename Real> static void jy01bj_func(Real x, Real& bj0, Real& bj1);
template<typename Real> static void jy01by0_func(Real x, Real& by0);
template<typename Real> static void jy01by1_func(Real x, Real& by1);

// Level-3 helpers
template<typename Real> static Real rs_func(Real r, Real z);
template<typename Real> static Real erfcc_func(Real x);
template<typename Real> static Real derfcc_func(Real x);
template<typename Real> static std::complex<Real> nm_func(Real h, std::complex<Real> wvn);
template<typename Real> static void chi_func(Real zf, Real zp, Real h, Real* val);
template<typename Real> static void dchi_func(Real* dval);
template<typename Real> static void rchi_func(Real r, Real zf, Real zp, Real h, Real* ro, Real* dror, Real* droz);

template<typename Real> static Real imgs_func(Real r, Real zf, Real zp, Real h);
template<typename Real> static Real dgsr_func(Real r, Real zf, Real zp, Real h);
template<typename Real> static Real dgsz_func(Real r, Real zf, Real zp, Real h);

template<typename Real> static Real f1_func(Real r, Real wvn, int no, Real t);
template<typename Real> static Real f2_func(Real r, Real wvn, int no, Real t);
template<typename Real> static Real fun_func(Real r, Real wvn, int no, Real t, int funtag);

template<typename Real> static Real g1_func(Real v, Real r, Real zf, Real zp, Real h, Real t);
template<typename Real> static Real g2_func(Real v, Real r, Real zf, Real zp, Real h, Real t);
template<typename Real> static Real g3_func(Real v, Real r, Real zf, Real zp, Real h, Real t);
template<typename Real> static Real funf_func(Real v, Real r, Real zf, Real zp, Real h, Real t, int funtag);

template<typename Real> static void gk_integ_func(Real r, Real wvn, int no, Real a, Real b, Real& gk_int, Real& err, int funtag);
template<typename Real> static Real aquad_func(Real r, Real wvn, int no, Real a, Real b, Real eps, int funtag);
template<typename Real> static void gk_integf_func(Real v, Real r, Real zf, Real zp, Real h, Real a, Real b, Real& gk_int, Real& err, int funtag);
template<typename Real> static Real aquadf_func(Real v, Real r, Real zf, Real zp, Real h, Real a, Real b, Real eps, int funtag);

template<typename Real> static Real sa0_func(Real r, Real pa, Real wk);
template<typename Real> static Real dsa0_func(Real r, Real pa, Real wk);
template<typename Real> static Real sam_func(Real r, Real pa, Real wvn);
template<typename Real> static Real dsam_func(Real r, Real pa, Real wvn);
template<typename Real> static void coef_func(Real r, Real pa, Real a, int m, const Real* wvno, Real wk, Real* cof);
template<typename Real> static void dcoef_func(Real r, Real pa, Real a, int m, const Real* wvno, Real wk, Real* dcof);

// Level-2 methods
template<typename Real> static void eigen_func(Real r, Real zf, Real zp, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn);
template<typename Real> static void eigene_func(Real r, Real zf, Real zp, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn);
template<typename Real> static void pidcock_func(Real r, Real zf, Real zp, Real v, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn);
template<typename Real> static void linton_func(Real r, Real zf, Real zp, Real v, Real wk, const Real* wvno, int nk, Real h, std::complex<Real>* grn);


// =====================================================================
// Third-party special functions
// =====================================================================

template<typename Real>
static void error_func(Real x, Real& err) {
    const Real EPS = Real(1.0e-15);
    const Real PI = Real(3.141592653589793);
    Real x2 = x * x;
    if (std::abs(x) < Real(3.5)) {
        Real er = Real(1);
        Real r = Real(1);
        for (int k = 1; k <= 50; k++) {
            r = r * x2 / (k + Real(0.5));
            er = er + r;
            if (std::abs(r) <= std::abs(er) * EPS) break;
        }
        Real c0 = Real(2) / std::sqrt(PI) * x * std::exp(-x2);
        err = c0 * er;
    } else {
        Real er = Real(1);
        Real r = Real(1);
        for (int k = 1; k <= 12; k++) {
            r = -r * (k - Real(0.5)) / x2;
            er = er + r;
        }
        Real c0 = std::exp(-x2) / (std::abs(x) * std::sqrt(PI));
        err = Real(1) - c0 * er;
        if (x < Real(0)) err = -err;
    }
}

template<typename Real>
static void e1xa_func(Real x, Real& e1) {
    if (x == Real(0)) {
        e1 = Real(1.0e300);
    } else if (x <= Real(1)) {
        e1 = -std::log(x) + ((((Real(1.07857e-3)*x - Real(9.76004e-3))*x + Real(5.519968e-2))*x
             - Real(0.24991055))*x + Real(0.99999193))*x - Real(0.57721566);
    } else {
        Real es1 = (((x + Real(8.5733287401))*x + Real(18.059016973))*x + Real(8.6347608925))*x + Real(0.2677737343);
        Real es2 = (((x + Real(9.5733223454))*x + Real(25.6329561486))*x + Real(21.0996530827))*x + Real(3.9584969228);
        e1 = std::exp(-x) / x * es1 / es2;
    }
}

template<typename Real>
static void enxa_func(int n, Real x, Real& en) {
    Real e0 = std::exp(-x) / x;
    Real e1;
    e1xa_func<Real>(x, e1);
    if (n == 0) {
        en = e0;
    } else if (n == 1) {
        en = e1;
    } else {
        for (int k = 2; k <= n; k++) {
            en = (std::exp(-x) - x * e1) / (k - Real(1));
            e1 = en;
        }
    }
}

template<typename Real>
static void eix_func(Real x, Real& ei) {
    const Real GA = Real(0.5772156649015328);
    if (x == Real(0)) {
        ei = Real(-1.0e300);
    } else if (x <= Real(40)) {
        ei = Real(1);
        Real r = Real(1);
        for (int k = 1; k <= 100; k++) {
            r = r * k * x / ((k + Real(1)) * (k + Real(1)));
            ei = ei + r;
            if (std::abs(r / ei) <= Real(1.0e-15)) break;
        }
        ei = GA + std::log(x) + x * ei;
    } else {
        ei = Real(1);
        Real r = Real(1);
        for (int k = 1; k <= 20; k++) {
            r = r * k / x;
            ei = ei + r;
        }
        ei = std::exp(x) / x * ei;
    }
}

template<typename Real>
static void lgama_func(int kf, Real x, Real& gl) {
    const Real A[10] = {
        Real(8.333333333333333e-02), Real(-2.777777777777778e-03),
        Real(7.936507936507937e-04), Real(-5.952380952380952e-04),
        Real(8.417508417508418e-04), Real(-1.917526917526918e-03),
        Real(6.410256410256410e-03), Real(-2.955065359477124e-02),
        Real(1.796443723688307e-01), Real(-1.39243221690590e+00)
    };
    Real x0 = x;
    if (x == Real(1) || x == Real(2)) {
        gl = Real(0);
        if (kf == 1) gl = std::exp(gl);
    } else if (x <= Real(7)) {
        int n = int(Real(7) - x);
        x0 = x + n;
        Real x2 = Real(1) / (x0 * x0);
        Real gl0 = A[9];
        for (int k = 8; k >= 0; k--)
            gl0 = gl0 * x2 + A[k];
        gl = gl0 / x0 + Real(0.5) * std::log(Real(6.283185307179586477))
             + (x0 - Real(0.5)) * std::log(x0) - x0;
        if (x <= Real(7)) {
            for (int k = 1; k <= n; k++) {
                gl = gl - std::log(x0 - Real(1));
                x0 = x0 - Real(1);
            }
        }
        if (kf == 1) gl = std::exp(gl);
    }
}

template<typename Real>
static void limes_func(int n, Real* s, Real& rlimes, int& i_pade, int& k_pade, Real& err) {
    const Real zero = Real(0);
    const Real one = Real(1);

    if (n < 2) return;

    rlimes = s[n];
    err = std::abs(s[n] - s[n-1]);
    i_pade = n;
    k_pade = 0;

    // Temporary array for epsilon table A
    Real* a_arr = new Real[n + 1];
    for (int i = 0; i <= n; i++) a_arr[i] = zero;
    Real a_max = zero;
    int k = 1;

    while (true) {
        if (n - 2*k + 1 < 0) break;

        for (int i = 0; i <= n - 2*k + 1; i++) {
            if (s[i+1] != s[i]) {
                a_arr[i] = a_arr[i+1] + one / (s[i+1] - s[i]);
            } else {
                a_arr[i] = a_arr[i+1];
            }
        }
        if (n - 2*k < 0) break;

        for (int i = 0; i <= n - 2*k; i++) {
            if (a_arr[i+1] != a_arr[i]) {
                s[i] = s[i+1] + one / (a_arr[i+1] - a_arr[i]);
            } else {
                s[i] = s[i+1];
            }
            if (std::abs(a_arr[i]) > a_max) {
                a_max = std::abs(a_arr[i]);
                rlimes = s[i];
                k_pade = k;
                i_pade = i + k_pade;
                err = one / a_max;
                if (s[i+1] == s[i]) {
                    delete[] a_arr;
                    return;
                }
            }
        }
        k++;
    }
    delete[] a_arr;
}

// =====================================================================
// Bessel and modified Bessel functions
// =====================================================================

template<typename Real>
static void ik01a_func(Real x, Real& bk0, Real& bk1) {
    const Real PI = Real(3.141592653589793);
    const Real EL = Real(0.5772156649015329);
    Real x2 = x * x;
    Real bi0, bi1;

    if (x == Real(0)) {
        bi0 = Real(1); bi1 = Real(0);
        bk0 = Real(1.0e300); bk1 = Real(1.0e300);
        return;
    } else if (x <= Real(18)) {
        bi0 = Real(1);
        Real r = Real(1);
        for (int k = 1; k <= 50; k++) {
            r = Real(0.25) * r * x2 / (Real(k) * Real(k));
            bi0 = bi0 + r;
            if (std::abs(r / bi0) < Real(1.0e-15)) break;
        }
        bi1 = Real(1);
        r = Real(1);
        for (int k = 1; k <= 50; k++) {
            r = Real(0.25) * r * x2 / (Real(k) * Real(k + 1));
            bi1 = bi1 + r;
            if (std::abs(r / bi1) < Real(1.0e-15)) break;
        }
        bi1 = Real(0.5) * x * bi1;
    } else {
        const Real aa[12] = {
            Real(0.125), Real(7.03125e-2),
            Real(7.32421875e-2), Real(1.1215209960938e-1),
            Real(2.2710800170898e-1), Real(5.7250142097473e-1),
            Real(1.7277275025845), Real(6.0740420012735),
            Real(2.4380529699556e1), Real(1.1001714026925e2),
            Real(5.5133589612202e2), Real(3.0380905109224e3)
        };
        const Real bb[12] = {
            Real(-0.375), Real(-1.171875e-1),
            Real(-1.025390625e-1), Real(-1.4419555664063e-1),
            Real(-2.7757644653320e-1), Real(-6.7659258842468e-1),
            Real(-1.9935317337513), Real(-6.8839142681099),
            Real(-2.7248827311269e1), Real(-1.2159789187654e2),
            Real(-6.0384407670507e2), Real(-3.3022722944809e3)
        };
        int k0 = 12;
        if (x >= Real(35)) k0 = 9;
        if (x >= Real(50)) k0 = 7;
        Real ca = std::exp(x) / std::sqrt(Real(2) * PI * x);
        bi0 = Real(1);
        Real xr = Real(1) / x;
        for (int k = 1; k <= k0; k++) {
            bi0 = bi0 + aa[k-1] * std::pow(xr, k);
        }
        bi0 = ca * bi0;
        bi1 = Real(1);
        for (int k = 1; k <= k0; k++) {
            bi1 = bi1 + bb[k-1] * std::pow(xr, k);
        }
        bi1 = ca * bi1;
    }

    if (x <= Real(9)) {
        Real ct = -(std::log(x / Real(2)) + EL);
        bk0 = Real(0);
        Real w0 = Real(0);
        Real r = Real(1);
        Real ww = Real(0);
        for (int k = 1; k <= 50; k++) {
            w0 = w0 + Real(1) / k;
            r = Real(0.25) * r / (Real(k) * Real(k)) * x2;
            bk0 = bk0 + r * (w0 + ct);
            if (std::abs((bk0 - ww) / bk0) < Real(1.0e-15)) break;
            ww = bk0;
        }
        bk0 = bk0 + ct;
    } else {
        const Real a1[8] = {
            Real(0.125), Real(0.2109375),
            Real(1.0986328125), Real(1.1775970458984e1),
            Real(2.1461706161499e2), Real(5.9511522710323e3),
            Real(2.3347645606175e5), Real(1.2312234987631e7)
        };
        Real cb = Real(0.5) / x;
        Real xr2 = Real(1) / x2;
        bk0 = Real(1);
        for (int k = 1; k <= 8; k++) {
            bk0 = bk0 + a1[k-1] * std::pow(xr2, k);
        }
        bk0 = cb * bk0 / bi0;
    }
    bk1 = (Real(1) / x - bi1 * bk0) / bi0;
}

template<typename Real>
static void jy01b_func(Real x, Real& bj0, Real& bj1, Real& by0, Real& by1) {
    const Real PI = Real(3.141592653589793);
    if (x == Real(0)) {
        bj0 = Real(1); bj1 = Real(0);
        by0 = Real(-1.0e300); by1 = Real(-1.0e300);
        return;
    } else if (x <= Real(4)) {
        Real t = x / Real(4);
        Real t2 = t * t;
        bj0 = ((((((Real(-.5014415e-3)*t2 + Real(.76771853e-2))*t2 - Real(.0709253492))*t2 + Real(.4443584263))
              *t2 - Real(1.7777560599))*t2 + Real(3.9999973021))*t2 - Real(3.9999998721))*t2 + Real(1);
        bj1 = t*(((((((Real(-.1289769e-3)*t2 + Real(.22069155e-2))*t2 - Real(.0236616773))*t2 + Real(.1777582922))
              *t2 - Real(.8888839649))*t2 + Real(2.6666660544))*t2 - Real(3.9999999710))*t2 + Real(1.9999999998));
        by0 = (((((((Real(-.567433e-4)*t2 + Real(.859977e-3))*t2 - Real(.94855882e-2))*t2 + Real(.0772975809))*t2
              - Real(.4261737419))*t2 + Real(1.4216421221))*t2 - Real(2.3498519931))*t2 + Real(1.0766115157))*t2 + Real(.3674669052);
        by0 = Real(2) / PI * std::log(x / Real(2)) * bj0 + by0;
        by1 = (((((((Real(.6535773e-3)*t2 - Real(.0108175626))*t2 + Real(.107657606))*t2 - Real(.7268945577))*t2
              + Real(3.1261399273))*t2 - Real(7.3980241381))*t2 + Real(6.8529236342))*t2 + Real(.3932562018))*t2 - Real(.6366197726);
        by1 = by1 / x;
        by1 = Real(2) / PI * std::log(x / Real(2)) * bj1 + by1;
    } else {
        Real t = Real(4) / x;
        Real t2 = t * t;
        Real a0 = std::sqrt(Real(2) / (PI * x));
        Real p0 = ((((Real(-.9285e-5)*t2 + Real(.43506e-4))*t2 - Real(.122226e-3))*t2 + Real(.434725e-3))*t2 - Real(.4394275e-2))*t2 + Real(.999999997);
        Real q0 = t*((((Real(.8099e-5)*t2 - Real(.35614e-4))*t2 + Real(.85844e-4))*t2 - Real(.218024e-3))*t2 + Real(.1144106e-2))*t2 + t*(Real(-.031249995));
        // Actually q0 is computed differently - let me rewrite faithfully:
        q0 = t * (((((Real(.8099e-5)*t2 - Real(.35614e-4))*t2 + Real(.85844e-4))*t2 - Real(.218024e-3))*t2 + Real(.1144106e-2))*t2 - Real(.031249995));
        Real ta0 = x - Real(0.25) * PI;
        bj0 = a0 * (p0 * std::cos(ta0) - q0 * std::sin(ta0));
        by0 = a0 * (p0 * std::sin(ta0) + q0 * std::cos(ta0));
        Real p1 = ((((Real(.10632e-4)*t2 - Real(.50363e-4))*t2 + Real(.145575e-3))*t2 - Real(.559487e-3))*t2 + Real(.7323931e-2))*t2 + Real(1.000000004);
        Real q1 = t * (((((Real(-.9173e-5)*t2 + Real(.40658e-4))*t2 - Real(.99941e-4))*t2 + Real(.266891e-3))*t2 - Real(.1601836e-2))*t2 + Real(.093749994));
        Real ta1 = x - Real(0.75) * PI;
        bj1 = a0 * (p1 * std::cos(ta1) - q1 * std::sin(ta1));
        by1 = a0 * (p1 * std::sin(ta1) + q1 * std::cos(ta1));
    }
}

template<typename Real>
static void jy01bj_func(Real x, Real& bj0, Real& bj1) {
    const Real PI = Real(3.141592653589793);
    if (x == Real(0)) {
        bj0 = Real(1); bj1 = Real(0); return;
    } else if (x <= Real(4)) {
        Real t = x / Real(4), t2 = t * t;
        bj0 = ((((((Real(-.5014415e-3)*t2 + Real(.76771853e-2))*t2 - Real(.0709253492))*t2 + Real(.4443584263))
              *t2 - Real(1.7777560599))*t2 + Real(3.9999973021))*t2 - Real(3.9999998721))*t2 + Real(1);
        bj1 = t*(((((((Real(-.1289769e-3)*t2 + Real(.22069155e-2))*t2 - Real(.0236616773))*t2 + Real(.1777582922))
              *t2 - Real(.8888839649))*t2 + Real(2.6666660544))*t2 - Real(3.9999999710))*t2 + Real(1.9999999998));
    } else {
        Real t = Real(4) / x, t2 = t * t;
        Real a0 = std::sqrt(Real(2) / (PI * x));
        Real p0 = ((((Real(-.9285e-5)*t2 + Real(.43506e-4))*t2 - Real(.122226e-3))*t2 + Real(.434725e-3))*t2 - Real(.4394275e-2))*t2 + Real(.999999997);
        Real q0 = t * (((((Real(.8099e-5)*t2 - Real(.35614e-4))*t2 + Real(.85844e-4))*t2 - Real(.218024e-3))*t2 + Real(.1144106e-2))*t2 - Real(.031249995));
        Real ta0 = x - Real(0.25) * PI;
        bj0 = a0 * (p0 * std::cos(ta0) - q0 * std::sin(ta0));
        Real p1 = ((((Real(.10632e-4)*t2 - Real(.50363e-4))*t2 + Real(.145575e-3))*t2 - Real(.559487e-3))*t2 + Real(.7323931e-2))*t2 + Real(1.000000004);
        Real q1 = t * (((((Real(-.9173e-5)*t2 + Real(.40658e-4))*t2 - Real(.99941e-4))*t2 + Real(.266891e-3))*t2 - Real(.1601836e-2))*t2 + Real(.093749994));
        Real ta1 = x - Real(0.75) * PI;
        bj1 = a0 * (p1 * std::cos(ta1) - q1 * std::sin(ta1));
    }
}

template<typename Real>
static void jy01by0_func(Real x, Real& by0) {
    const Real PI = Real(3.141592653589793);
    if (x == Real(0)) {
        by0 = Real(-1.0e300); return;
    } else if (x <= Real(4)) {
        Real t = x / Real(4), t2 = t * t;
        Real bj0 = ((((((Real(-.5014415e-3)*t2 + Real(.76771853e-2))*t2 - Real(.0709253492))*t2 + Real(.4443584263))
                   *t2 - Real(1.7777560599))*t2 + Real(3.9999973021))*t2 - Real(3.9999998721))*t2 + Real(1);
        by0 = (((((((Real(-.567433e-4)*t2 + Real(.859977e-3))*t2 - Real(.94855882e-2))*t2 + Real(.0772975809))*t2
              - Real(.4261737419))*t2 + Real(1.4216421221))*t2 - Real(2.3498519931))*t2 + Real(1.0766115157))*t2 + Real(.3674669052);
        by0 = Real(2) / PI * std::log(x / Real(2)) * bj0 + by0;
    } else {
        Real t = Real(4) / x, t2 = t * t;
        Real a0 = std::sqrt(Real(2) / (PI * x));
        Real p0 = ((((Real(-.9285e-5)*t2 + Real(.43506e-4))*t2 - Real(.122226e-3))*t2 + Real(.434725e-3))*t2 - Real(.4394275e-2))*t2 + Real(.999999997);
        Real q0 = t * (((((Real(.8099e-5)*t2 - Real(.35614e-4))*t2 + Real(.85844e-4))*t2 - Real(.218024e-3))*t2 + Real(.1144106e-2))*t2 - Real(.031249995));
        Real ta0 = x - Real(0.25) * PI;
        by0 = a0 * (p0 * std::sin(ta0) + q0 * std::cos(ta0));
    }
}

template<typename Real>
static void jy01by1_func(Real x, Real& by1) {
    const Real PI = Real(3.141592653589793);
    if (x == Real(0)) {
        by1 = Real(-1.0e300); return;
    } else if (x <= Real(4)) {
        Real t = x / Real(4), t2 = t * t;
        Real bj1 = t*(((((((Real(-.1289769e-3)*t2 + Real(.22069155e-2))*t2 - Real(.0236616773))*t2 + Real(.1777582922))
                   *t2 - Real(.8888839649))*t2 + Real(2.6666660544))*t2 - Real(3.9999999710))*t2 + Real(1.9999999998));
        by1 = (((((((Real(.6535773e-3)*t2 - Real(.0108175626))*t2 + Real(.107657606))*t2 - Real(.7268945577))*t2
              + Real(3.1261399273))*t2 - Real(7.3980241381))*t2 + Real(6.8529236342))*t2 + Real(.3932562018))*t2 - Real(.6366197726);
        by1 = by1 / x;
        by1 = Real(2) / PI * std::log(x / Real(2)) * bj1 + by1;
    } else {
        Real t = Real(4) / x, t2 = t * t;
        Real a0 = std::sqrt(Real(2) / (PI * x));
        Real p1 = ((((Real(.10632e-4)*t2 - Real(.50363e-4))*t2 + Real(.145575e-3))*t2 - Real(.559487e-3))*t2 + Real(.7323931e-2))*t2 + Real(1.000000004);
        Real q1 = t * (((((Real(-.9173e-5)*t2 + Real(.40658e-4))*t2 - Real(.99941e-4))*t2 + Real(.266891e-3))*t2 - Real(.1601836e-2))*t2 + Real(.093749994));
        Real ta1 = x - Real(0.75) * PI;
        by1 = a0 * (p1 * std::sin(ta1) + q1 * std::cos(ta1));
    }
}

// =====================================================================
// Simple helper functions
// =====================================================================

template<typename Real>
static Real rs_func(Real r, Real z) {
    return std::sqrt(r*r + z*z);
}

template<typename Real>
static Real erfcc_func(Real x) {
    Real err;
    error_func<Real>(x, err);
    return Real(1) - err;
}

template<typename Real>
static Real derfcc_func(Real x) {
    const Real PI = Real(3.141592653589793);
    return Real(-2) / std::sqrt(PI) * std::exp(-x * x);
}

template<typename Real>
static std::complex<Real> nm_func(Real h, std::complex<Real> wvn) {
    return h / Real(2) * (Real(1) + std::sin(Real(2) * wvn * h) / (Real(2) * wvn * h));
}

template<typename Real>
static void chi_func(Real zf, Real zp, Real h, Real* val) {
    val[0] = -zp - zf;
    val[1] = Real(2)*h - zp + zf;
    val[2] = Real(2)*h + zp - zf;
    val[3] = Real(4)*h + zp + zf;
}

template<typename Real>
static void dchi_func(Real* dval) {
    dval[0] = Real(-1); dval[1] = Real(1); dval[2] = Real(-1); dval[3] = Real(1);
}

template<typename Real>
static void rchi_func(Real r, Real zf, Real zp, Real h, Real* ro, Real* dror, Real* droz) {
    Real val[4];
    chi_func<Real>(zf, zp, h, val);
    for (int i = 0; i < 4; i++) {
        ro[i] = std::sqrt(r*r + val[i]*val[i]);
        dror[i] = r / std::sqrt(r*r + val[i]*val[i]);
        Real sign = (i % 2 == 0) ? Real(1) : Real(-1);
        droz[i] = val[i] * sign / std::sqrt(r*r + val[i]*val[i]);
    }
}

// =====================================================================
// Rankine image sources (IMGS, DGSR, DGSZ) for Pidcock method
// =====================================================================

template<typename Real>
static Real imgs_func(Real r, Real zf, Real zp, Real h) {
    // AMN(0:4,0:4) stored row-major
    const Real AMN[5][5] = {
        {Real(0), Real(-0.02525711), Real(0.00086546), Real(-0.00004063), Real(0.00000193)},
        {Real(0.05051418), Real(-0.00692380), Real(0.00073292), Real(-0.00006636), Real(0.00000398)},
        {Real(0.00230838), Real(-0.00097875), Real(0.00020597), Real(-0.00003333), Real(0.00000524)},
        {Real(0.00012934), Real(-0.00010879), Real(0.00003965), Real(-0.00000891), Real(0)},
        {Real(0.00000913), Real(-0.00001270), Real(0.00000466), Real(0), Real(0)}
    };
    Real t1 = r / h;
    Real t2 = (zf - zp) / h;
    Real t3 = (zf + zp + Real(2)*h) / h;

    Real sum1 = Real(0);
    for (int l = -1; l <= 1; l++) {
        sum1 += Real(1) / rs_func<Real>(t1, t2 + Real(2)*l)
              + Real(1) / rs_func<Real>(t1, t3 + Real(2)*l);
    }

    Real sum2 = Real(0);
    for (int m = 0; m <= 4; m++) {
        for (int n = 0; n <= 4; n++) {
            sum2 += AMN[m][n] * std::pow(t1, Real(2)*m) * (std::pow(t2, Real(2)*n) + std::pow(t3, Real(2)*n));
        }
    }
    return (sum1 - Real(2) + sum2) / h;
}

template<typename Real>
static Real dgsr_func(Real r, Real zf, Real zp, Real h) {
    const Real AMN[5][5] = {
        {Real(0), Real(-0.02525711), Real(0.00086546), Real(-0.00004063), Real(0.00000193)},
        {Real(0.05051418), Real(-0.00692380), Real(0.00073292), Real(-0.00006636), Real(0.00000398)},
        {Real(0.00230838), Real(-0.00097875), Real(0.00020597), Real(-0.00003333), Real(0.00000524)},
        {Real(0.00012934), Real(-0.00010879), Real(0.00003965), Real(-0.00000891), Real(0)},
        {Real(0.00000913), Real(-0.00001270), Real(0.00000466), Real(0), Real(0)}
    };
    Real t1 = r / h;
    Real t2 = (zf - zp) / h;
    Real t3 = (zf + zp + Real(2)*h) / h;

    Real sum1 = Real(0);
    for (int l = -1; l <= 1; l++) {
        Real r1 = rs_func<Real>(t1, t2 + Real(2)*l);
        Real r2 = rs_func<Real>(t1, t3 + Real(2)*l);
        sum1 += t1 / (r1*r1*r1) + t1 / (r2*r2*r2);
    }

    Real sum2 = Real(0);
    for (int m = 1; m <= 4; m++) {
        for (int n = 0; n <= 4; n++) {
            sum2 += Real(2)*m * AMN[m][n] * std::pow(t1, Real(2)*m - Real(1))
                  * (std::pow(t2, Real(2)*n) + std::pow(t3, Real(2)*n));
        }
    }
    return (-sum1 + sum2) / (h * h);
}

template<typename Real>
static Real dgsz_func(Real r, Real zf, Real zp, Real h) {
    const Real AMN[5][5] = {
        {Real(0), Real(-0.02525711), Real(0.00086546), Real(-0.00004063), Real(0.00000193)},
        {Real(0.05051418), Real(-0.00692380), Real(0.00073292), Real(-0.00006636), Real(0.00000398)},
        {Real(0.00230838), Real(-0.00097875), Real(0.00020597), Real(-0.00003333), Real(0.00000524)},
        {Real(0.00012934), Real(-0.00010879), Real(0.00003965), Real(-0.00000891), Real(0)},
        {Real(0.00000913), Real(-0.00001270), Real(0.00000466), Real(0), Real(0)}
    };
    Real t1 = r / h;
    Real t2 = (zf - zp) / h;
    Real t3 = (zf + zp + Real(2)*h) / h;

    Real sum1 = Real(0);
    for (int l = -1; l <= 1; l++) {
        Real v2 = t2 + Real(2)*l;
        Real v3 = t3 + Real(2)*l;
        Real r1 = rs_func<Real>(t1, v2);
        Real r2 = rs_func<Real>(t1, v3);
        sum1 += v2 / (r1*r1*r1) + v3 / (r2*r2*r2);
    }

    Real sum2 = Real(0);
    for (int m = 0; m <= 4; m++) {
        for (int n = 1; n <= 4; n++) {
            sum2 += Real(2)*n * AMN[m][n] * std::pow(t1, Real(2)*m)
                  * (std::pow(t2, Real(2)*n - Real(1)) + std::pow(t3, Real(2)*n - Real(1)));
        }
    }
    return (-sum1 + sum2) / (h * h);
}

// =====================================================================
// Functions F1, F2, FUN for Linton coefficient integrals
// =====================================================================

template<typename Real>
static Real f1_func(Real r, Real wvn, int no, Real t) {
    const Real PI = Real(3.141592653589793);
    if (std::abs(t) < Real(1.0e-8)) return Real(0);
    if (no == 1) {
        return std::exp(-r*r / (Real(4)*t) + wvn*wvn*t) / (Real(4)*PI*t);
    } else {
        return std::exp(-r*r / (Real(4)*t) - wvn*wvn*t) / (Real(4)*PI*t);
    }
}

template<typename Real>
static Real f2_func(Real r, Real wvn, int no, Real t) {
    const Real PI = Real(3.141592653589793);
    if (std::abs(t) < Real(1.0e-8)) return Real(0);
    if (no == 1) {
        return -r * std::exp(-r*r / (Real(4)*t) + wvn*wvn*t) / (Real(8)*PI*t*t);
    } else {
        return -r * std::exp(-r*r / (Real(4)*t) - wvn*wvn*t) / (Real(8)*PI*t*t);
    }
}

template<typename Real>
static Real fun_func(Real r, Real wvn, int no, Real t, int funtag) {
    if (funtag == 1) return f1_func<Real>(r, wvn, no, t);
    else return f2_func<Real>(r, wvn, no, t);
}

// =====================================================================
// Functions G1, G2, G3 for Linton survival integral
// =====================================================================

template<typename Real>
static Real g1_func(Real v, Real r, Real zf, Real zp, Real h, Real t) {
    if (std::abs(t) < Real(1.0e-8)) return Real(0);
    Real val[4];
    chi_func<Real>(zf, zp, h, val);
    Real sum = Real(0);
    for (int i = 0; i < 4; i++) {
        sum += std::exp(-v * val[i]) * erfcc_func<Real>(val[i] / (Real(2)*t) - v*t);
    }
    return std::exp(v*v*t*t - r*r / (Real(4)*t*t)) * sum / t;
}

template<typename Real>
static Real g2_func(Real v, Real r, Real zf, Real zp, Real h, Real t) {
    if (std::abs(t) < Real(1.0e-8)) return Real(0);
    Real val[4];
    chi_func<Real>(zf, zp, h, val);
    Real sum = Real(0);
    for (int i = 0; i < 4; i++) {
        sum += std::exp(-v * val[i]) * erfcc_func<Real>(val[i] / (Real(2)*t) - v*t);
    }
    return r / (Real(2)*t*t*t) * std::exp(v*v*t*t - r*r / (Real(4)*t*t)) * sum;
}

template<typename Real>
static Real g3_func(Real v, Real r, Real zf, Real zp, Real h, Real t) {
    if (std::abs(t) < Real(1.0e-8)) return Real(0);
    Real val[4], dval[4];
    chi_func<Real>(zf, zp, h, val);
    dchi_func<Real>(dval);
    Real sum = Real(0);
    for (int i = 0; i < 4; i++) {
        sum += -v * dval[i] * std::exp(-v * val[i]) * erfcc_func<Real>(val[i] / (Real(2)*t) - v*t)
             + std::exp(-v * val[i]) * derfcc_func<Real>(val[i] / (Real(2)*t) - v*t) * dval[i] / (Real(2)*t);
    }
    return std::exp(v*v*t*t - r*r / (Real(4)*t*t)) * sum / t;
}

template<typename Real>
static Real funf_func(Real v, Real r, Real zf, Real zp, Real h, Real t, int funtag) {
    if (funtag == 1) return g1_func<Real>(v, r, zf, zp, h, t);
    else if (funtag == 2) return g2_func<Real>(v, r, zf, zp, h, t);
    else return g3_func<Real>(v, r, zf, zp, h, t);
}

// =====================================================================
// Gauss-Kronrod quadrature
// =====================================================================

static const double XGQ[7] = {
    -0.949107912342759, -0.741531185599394, -0.405845151377397, 0.000000000000000,
     0.405845151377397,  0.741531185599394,  0.949107912342759
};
static const double WGQ[7] = {
    0.129484966168870, 0.279705391489277, 0.381830050505119, 0.417959183673469,
    0.381830050505119, 0.279705391489277, 0.129484966168870
};
static const double XKQ[15] = {
    -0.991455371120813, -0.949107912342759, -0.864864423359769, -0.741531185599394,
    -0.586087235467691, -0.405845151377397, -0.207784955007898,  0.000000000000000,
     0.207784955007898,  0.405845151377397,  0.586087235467691,  0.741531185599394,
     0.864864423359769,  0.949107912342759,  0.991455371120813
};
static const double WKQ[15] = {
    0.022935322010529, 0.063092092629979, 0.104790010322250, 0.140653259715525,
    0.169004726639267, 0.190350578064785, 0.204432940075298, 0.209482141084728,
    0.204432940075298, 0.190350578064785, 0.169004726639267, 0.140653259715525,
    0.104790010322250, 0.063092092629979, 0.022935322010529
};

template<typename Real>
static void gk_integ_func(Real r, Real wvn, int no, Real a, Real b, Real& gk_int, Real& err, int funtag) {
    Real g_int = Real(0);
    Real stf[7];
    for (int i = 0; i < 7; i++) {
        Real xi = Real(0.5) * (b + a + (b - a) * Real(XGQ[i]));
        stf[i] = fun_func<Real>(r, wvn, no, xi, funtag);
        g_int += Real(WGQ[i]) * (b - a) / Real(2) * stf[i];
    }
    gk_int = Real(0);
    for (int i = 0; i < 15; i++) {
        if ((i + 1) % 2 == 0) {
            gk_int += Real(WKQ[i]) * (b - a) / Real(2) * stf[(i+1)/2 - 1];
        } else {
            Real xi = Real(0.5) * (b + a + (b - a) * Real(XKQ[i]));
            gk_int += Real(WKQ[i]) * (b - a) / Real(2) * fun_func<Real>(r, wvn, no, xi, funtag);
        }
    }
    err = std::pow(Real(200) * std::abs(gk_int - g_int), Real(1.5));
}

template<typename Real>
static Real aquad_func(Real r, Real wvn, int no, Real a, Real b, Real eps, int funtag) {
    Real gk_int, err;
    gk_integ_func<Real>(r, wvn, no, a, b, gk_int, err, funtag);
    if (err > eps && std::abs(a - b) > eps) {
        Real mid = (a + b) / Real(2);
        return aquad_func<Real>(r, wvn, no, a, mid, eps, funtag) +
               aquad_func<Real>(r, wvn, no, mid, b, eps, funtag);
    }
    return gk_int;
}

template<typename Real>
static void gk_integf_func(Real v, Real r, Real zf, Real zp, Real h, Real a, Real b, Real& gk_int, Real& err, int funtag) {
    Real g_int = Real(0);
    Real stf[7];
    for (int i = 0; i < 7; i++) {
        Real xi = Real(0.5) * (b + a + (b - a) * Real(XGQ[i]));
        stf[i] = funf_func<Real>(v, r, zf, zp, h, xi, funtag);
        g_int += Real(WGQ[i]) * (b - a) / Real(2) * stf[i];
    }
    gk_int = Real(0);
    for (int i = 0; i < 15; i++) {
        if ((i + 1) % 2 == 0) {
            gk_int += Real(WKQ[i]) * (b - a) / Real(2) * stf[(i+1)/2 - 1];
        } else {
            Real xi = Real(0.5) * (b + a + (b - a) * Real(XKQ[i]));
            gk_int += Real(WKQ[i]) * (b - a) / Real(2) * funf_func<Real>(v, r, zf, zp, h, xi, funtag);
        }
    }
    err = std::pow(Real(200) * std::abs(gk_int - g_int), Real(1.5));
}

template<typename Real>
static Real aquadf_func(Real v, Real r, Real zf, Real zp, Real h, Real a, Real b, Real eps, int funtag) {
    Real gk_int, err;
    gk_integf_func<Real>(v, r, zf, zp, h, a, b, gk_int, err, funtag);
    if (err > eps && std::abs(a - b) > eps) {
        Real mid = (a + b) / Real(2);
        return aquadf_func<Real>(v, r, zf, zp, h, a, mid, eps, funtag) +
               aquadf_func<Real>(v, r, zf, zp, h, mid, b, eps, funtag);
    }
    return gk_int;
}

// =====================================================================
// Series expansion coefficients for Linton method (SA0, DSA0, SAM, DSAM)
// =====================================================================

template<typename Real>
static Real sa0_func(Real r, Real pa, Real wk) {
    const Real GA = Real(0.5772156649015328);
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);

    int n = 1;
    Real rm = Real(100);
    Real result = -GA - Real(2) * std::log(wk * pa / Real(2));
    Real sgn = Real(-1);
    Real facn = Real(1);

    while (std::abs(rm) > EPS) {
        Real en;
        enxa_func<Real>(n + 1, (r / pa) * (r / pa), en);
        Real psi = Real(0);
        for (int p = 1; p <= n; p++) psi += Real(1) / p;
        rm = sgn * std::pow(r / pa, Real(2)*n) / facn / n
           - std::pow(wk*pa / Real(2), Real(2)*n) / facn * en
           - Real(2) * sgn / (facn * facn) * std::pow(wk*r / Real(2), Real(2)*n)
             * (std::log(wk*r / Real(2)) + GA - psi);
        result += rm;
        n++;
        sgn = -sgn;
        facn *= n;
    }
    return result / (Real(4) * PI);
}

template<typename Real>
static Real dsa0_func(Real r, Real pa, Real wk) {
    const Real GA = Real(0.5772156649015328);
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);

    int n = 1;
    Real rm = Real(100);
    Real result = Real(0);
    Real sgn = Real(-1);
    Real facn = Real(1);

    while (std::abs(rm) > EPS) {
        Real en;
        enxa_func<Real>(n, (r / pa) * (r / pa), en);
        Real psi = Real(0);
        for (int p = 1; p <= n; p++) psi += Real(1) / p;
        rm = Real(2)*sgn * std::pow(r/pa, Real(2)*n - Real(1)) / facn / pa
           + std::pow(wk*pa / Real(2), Real(2)*n) / facn * en * Real(2)*r / (pa*pa)
           - Real(2)*sgn*n*wk / (facn*facn) * std::pow(wk*r / Real(2), Real(2)*n - Real(1))
             * (std::log(wk*r / Real(2)) + GA - psi)
           - Real(2)*sgn / (facn*facn) * std::pow(wk*r / Real(2), Real(2)*n) / r;
        result += rm;
        n++;
        sgn = -sgn;
        facn *= n;
    }
    return result / (Real(4) * PI);
}

template<typename Real>
static Real sam_func(Real r, Real pa, Real wvn) {
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);

    int n = 0;
    Real rm = Real(100);
    Real result = Real(0);
    Real sgn = Real(1);
    Real facn = Real(1);

    while (std::abs(rm) > EPS) {
        Real en;
        enxa_func<Real>(n + 1, (wvn*pa / Real(2)) * (wvn*pa / Real(2)), en);
        rm = sgn * std::pow(r / pa, Real(2)*n) / facn * en;
        result += rm;
        n++;
        sgn = -sgn;
        facn *= n;
    }
    return result / (Real(4) * PI);
}

template<typename Real>
static Real dsam_func(Real r, Real pa, Real wvn) {
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);

    int n = 1;
    Real rm = Real(100);
    Real result = Real(0);
    Real sgn = Real(-1);
    Real facn = Real(1);

    while (std::abs(rm) > EPS) {
        Real en;
        enxa_func<Real>(n + 1, (wvn*pa / Real(2)) * (wvn*pa / Real(2)), en);
        rm = Real(2)*n * sgn * std::pow(r / pa, Real(2)*n - Real(1)) / facn / pa * en;
        result += rm;
        n++;
        sgn = -sgn;
        facn *= n;
    }
    return result / (Real(4) * PI);
}

// =====================================================================
// COEF and DCOEF for Linton method
// =====================================================================

template<typename Real>
static void coef_func(Real r, Real pa, Real a, int m, const Real* wvno, Real wk, Real* cof) {
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);
    const Real STEP = Real(100);
    Real dnt = pa * pa / Real(4);

    // First coefficient
    if (std::abs(r) < Real(1.0e-6)) {
        Real ei;
        eix_func<Real>(wk*wk*dnt, ei);
        cof[0] = -ei / (Real(4)*PI);
    } else if (r / a <= Real(0.5)) {
        cof[0] = sa0_func<Real>(r, pa, wk);
    } else {
        Real by0;
        jy01by0_func<Real>(wk*r, by0);
        cof[0] = -by0 / Real(4) - aquad_func<Real>(r, wk, 1, Real(0), dnt, EPS, 1);
    }

    // Remaining coefficients
    for (int i = 1; i < m; i++) {
        if (std::abs(r) < Real(1.0e-6)) {
            Real e1;
            e1xa_func<Real>(wvno[i]*wvno[i]*dnt, e1);
            cof[i] = e1 / (Real(4)*PI);
        } else if (r / a <= Real(1)) {
            cof[i] = sam_func<Real>(r, pa, wvno[i]);
        } else {
            Real p1 = dnt + STEP;
            while (std::abs(f1_func<Real>(r, wvno[i], i+1, p1)) > EPS) {
                p1 += STEP;
            }
            cof[i] = aquad_func<Real>(r, wvno[i], i+1, dnt, p1, EPS, 1);
        }
    }
}

template<typename Real>
static void dcoef_func(Real r, Real pa, Real a, int m, const Real* wvno, Real wk, Real* dcof) {
    const Real EPS = Real(1.0e-6);
    const Real STEP = Real(100);
    Real dnt = pa * pa / Real(4);

    // First coefficient derivative
    if (std::abs(r) < Real(1.0e-6)) {
        dcof[0] = Real(0);
    } else if (r / a <= Real(0.5)) {
        dcof[0] = dsa0_func<Real>(r, pa, wk);
    } else {
        Real by1;
        jy01by1_func<Real>(wk*r, by1);
        dcof[0] = wk * by1 / Real(4) - aquad_func<Real>(r, wk, 1, Real(0), dnt, EPS, 2);
    }

    // Remaining coefficient derivatives
    for (int i = 1; i < m; i++) {
        if (std::abs(r) < Real(1.0e-6)) {
            dcof[i] = Real(0);
        } else if (r / a <= Real(1)) {
            dcof[i] = dsam_func<Real>(r, pa, wvno[i]);
        } else {
            Real p1 = dnt + STEP;
            while (std::abs(f2_func<Real>(r, wvno[i], i+1, p1)) > EPS) {
                p1 += STEP;
            }
            dcof[i] = aquad_func<Real>(r, wvno[i], i+1, dnt, p1, EPS, 2);
        }
    }
}

// =====================================================================
// Level-2 methods: EIGEN, EIGENE, PIDCOCK, LINTON
// =====================================================================

template<typename Real>
static void eigen_func(Real r, Real zf, Real zp, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn) {
    const Real PI = Real(3.141592653589793);
    const std::complex<Real> CI(Real(0), Real(1));
    int nt = 10;

    Real nm0_r = h / Real(2) * (Real(1) + std::sinh(Real(2)*wk*h) / (Real(2)*wk*h));
    Real p0 = PI / nm0_r * std::cosh(wk*(zf+h)) * std::cosh(wk*(zp+h));
    Real dp0 = PI / nm0_r * std::sinh(wk*(zf+h)) * std::cosh(wk*(zp+h));

    Real j0, j1, y0, y1;
    jy01b_func<Real>(wk*r, j0, j1, y0, y1);

    grn[0] = p0 * (CI*j0 - y0);
    grn[1] = -wk * p0 * (CI*j1 - y1);
    grn[2] = wk * dp0 * (CI*j0 - y0);

    for (int i = 1; i < nt && i < nk; i++) {
        Real km = wvn[i];
        Real pm = Real(4) / (Real(1) + std::sin(Real(2)*km*h) / (Real(2)*km*h)) / h;
        Real k0, k1;
        ik01a_func<Real>(km*r, k0, k1);
        Real rm0 = pm * k0 * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        Real rm1 = -pm * km * k1 * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        Real rm2 = -pm * km * k0 * std::sin(km*(zf+h)) * std::cos(km*(zp+h));
        grn[0] += rm0;
        grn[1] += rm1;
        grn[2] += rm2;
        if (std::abs(rm0) < Real(1.0e-6) && std::abs(rm1) < Real(1.0e-6) && std::abs(rm2) < Real(1.0e-6))
            break;
    }

    Real sr = std::sqrt(r*r + (zf-zp)*(zf-zp));
    Real sr1 = std::sqrt(r*r + (zf+zp)*(zf+zp));
    grn[0] -= (Real(1)/sr + Real(1)/sr1);
    grn[1] += (r/(sr*sr*sr) + r/(sr1*sr1*sr1));
    grn[2] += ((zf-zp)/(sr*sr*sr) + (zf+zp)/(sr1*sr1*sr1));
}

template<typename Real>
static void eigene_func(Real r, Real zf, Real zp, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn) {
    const Real PI = Real(3.141592653589793);
    const std::complex<Real> CI(Real(0), Real(1));

    Real rhp = std::abs(r / h);
    int nt = int(Real(-88.89)*rhp + Real(54.45));
    if (nt < 2) nt = 2;
    if (nt > nk) nt = nk;

    Real nm0_r = h / Real(2) * (Real(1) + std::sinh(Real(2)*wk*h) / (Real(2)*wk*h));
    Real p0 = PI / nm0_r * std::cosh(wk*(zf+h)) * std::cosh(wk*(zp+h));
    Real dp0 = PI / nm0_r * std::sinh(wk*(zf+h)) * std::cosh(wk*(zp+h));

    Real j0, j1, y0, y1;
    jy01b_func<Real>(wk*r, j0, j1, y0, y1);

    grn[0] = p0 * (CI*j0 - y0);
    grn[1] = -wk * p0 * (CI*j1 - y1);
    grn[2] = wk * dp0 * (CI*j0 - y0);

    // Allocate partial sum arrays
    Real* g_arr = new Real[nt];
    Real* gr_arr = new Real[nt];
    Real* gz_arr = new Real[nt];
    g_arr[0] = Real(0); gr_arr[0] = Real(0); gz_arr[0] = Real(0);

    for (int i = 1; i < nt; i++) {
        Real km = wvn[i];
        Real pm = Real(4) / (Real(1) + std::sin(Real(2)*km*h) / (Real(2)*km*h)) / h;
        Real k0, k1;
        ik01a_func<Real>(km*r, k0, k1);
        Real rm0 = pm * k0 * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        Real rm1 = -pm * km * k1 * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        Real rm2 = -pm * km * k0 * std::sin(km*(zf+h)) * std::cos(km*(zp+h));
        g_arr[i] = g_arr[i-1] + rm0;
        gr_arr[i] = gr_arr[i-1] + rm1;
        gz_arr[i] = gz_arr[i-1] + rm2;
    }

    Real rl0, rl1, rl2, err;
    int ip, kp;
    limes_func<Real>(nt-1, g_arr, rl0, ip, kp, err);
    limes_func<Real>(nt-1, gr_arr, rl1, ip, kp, err);
    limes_func<Real>(nt-1, gz_arr, rl2, ip, kp, err);

    grn[0] += rl0;
    grn[1] += rl1;
    grn[2] += rl2;

    delete[] g_arr;
    delete[] gr_arr;
    delete[] gz_arr;

    Real sr = std::sqrt(r*r + (zf-zp)*(zf-zp));
    Real sr1 = std::sqrt(r*r + (zf+zp)*(zf+zp));
    grn[0] -= (Real(1)/sr + Real(1)/sr1);
    grn[1] += (r/(sr*sr*sr) + r/(sr1*sr1*sr1));
    grn[2] += ((zf-zp)/(sr*sr*sr) + (zf+zp)/(sr1*sr1*sr1));
}

template<typename Real>
static void pidcock_func(Real r, Real zf, Real zp, Real v, Real wk, const Real* wvn, int nk, Real h, std::complex<Real>* grn) {
    const Real PI = Real(3.141592653589793);
    const Real GA = Real(0.5772156649015328);
    const std::complex<Real> CI(Real(0), Real(1));

    Real nm0 = h / Real(2) * (Real(1) + std::sinh(Real(2)*wk*h) / (Real(2)*wk*h));
    Real p0 = PI / nm0 * std::cosh(wk*(zf+h)) * std::cosh(wk*(zp+h));
    Real dp0 = wk * PI / nm0 * std::sinh(wk*(zf+h)) * std::cosh(wk*(zp+h));

    Real j0, j1, y0, y1;
    jy01b_func<Real>(wk*r, j0, j1, y0, y1);

    grn[0] = p0 * (CI*j0 - y0) + Real(2)/h * (GA + std::log(r / (Real(4)*h)));
    grn[1] = -wk*p0*(CI*j1 - y1) + Real(2)/(r*h);
    grn[2] = dp0 * (CI*j0 - y0);

    Real rhp = std::abs(r / h);
    int nt = int(Real(-1010.10)*rhp + Real(100.50));
    if (nt < 2) nt = 2;
    if (nt > nk) nt = nk;

    Real* g_arr = new Real[nt];
    Real* gr_arr = new Real[nt];
    Real* gz_arr = new Real[nt];
    g_arr[0] = Real(0); gr_arr[0] = Real(0); gz_arr[0] = Real(0);

    for (int i = 1; i < nt; i++) {
        Real mp = Real(i) * PI;
        Real umt = mp / h;
        Real um = wvn[i];

        Real k0, k1, k0t, k1t;
        ik01a_func<Real>(um*r, k0, k1);
        ik01a_func<Real>(umt*r, k0t, k1t);

        Real ac = (um*um + v*v) / ((um*um + v*v)*h - v);
        Real am = ac * std::cos(um*(zf+h)) * std::cos(um*(zp+h));
        Real amt = std::cos(umt*(zf+h)) * std::cos(umt*(zp+h)) / h;
        Real dam = -um*ac * std::sin(um*(zf+h)) * std::cos(um*(zp+h));
        Real damt = -umt * std::sin(umt*(zf+h)) * std::cos(umt*(zp+h)) / h;

        Real rm0 = am*k0 - amt*k0t;
        Real rm1 = -um*am*k1 + umt*amt*k1t;
        Real rm2 = dam*k0 - damt*k0t;

        g_arr[i] = g_arr[i-1] + rm0;
        gr_arr[i] = gr_arr[i-1] + rm1;
        gz_arr[i] = gz_arr[i-1] + rm2;
    }

    Real rl0, rl1, rl2, err;
    int ip, kp;
    limes_func<Real>(nt-1, g_arr, rl0, ip, kp, err);
    limes_func<Real>(nt-1, gr_arr, rl1, ip, kp, err);
    limes_func<Real>(nt-1, gz_arr, rl2, ip, kp, err);

    grn[0] += Real(4)*rl0 + imgs_func<Real>(r, zf, zp, h);
    grn[1] += Real(4)*rl1 + dgsr_func<Real>(r, zf, zp, h);
    grn[2] += Real(4)*rl2 + dgsz_func<Real>(r, zf, zp, h);

    delete[] g_arr;
    delete[] gr_arr;
    delete[] gz_arr;

    Real sr = std::sqrt(r*r + (zf-zp)*(zf-zp));
    Real sr1 = std::sqrt(r*r + (zf+zp)*(zf+zp));
    grn[0] -= (Real(1)/sr + Real(1)/sr1);
    grn[1] += (r/(sr*sr*sr) + r/(sr1*sr1*sr1));
    grn[2] += ((zf-zp)/(sr*sr*sr) + (zf+zp)/(sr1*sr1*sr1));
}

template<typename Real>
static void linton_func(Real r, Real zf, Real zp, Real v, Real wk, const Real* wvno, int nk, Real h, std::complex<Real>* grn) {
    const Real PI = Real(3.141592653589793);
    const Real EPS = Real(1.0e-6);
    const std::complex<Real> CI(Real(0), Real(1));
    Real sqpi = std::sqrt(PI);

    // I. Optimal selection of parameter A
    Real a;
    if (v < Real(0.02)) {
        a = Real(3324.2)*v*v*v - Real(258.89)*v*v + Real(8.3958)*v + Real(1.3208);
    } else if (v < Real(0.1)) {
        a = Real(-30.303)*v*v*v - Real(2.8138)*v*v + Real(2.7740)*v + Real(0.05052);
    } else if (v < Real(1.0)) {
        a = Real(1.5699)*v*v*v - Real(2.5075)*v*v + Real(1.8316)*v + Real(0.1077);
    } else {
        a = Real(-0.000069641)*v*v*v - Real(0.0017082)*v*v + Real(0.45566)*v + Real(0.80551);
    }
    a = std::abs(a) / (wk * h);

    // II. Initialization
    Real pa = a * h;
    Real sr = std::sqrt(r*r + (zf-zp)*(zf-zp));
    Real sr1 = std::sqrt(r*r + (Real(2)*h + zf + zp)*(Real(2)*h + zf + zp));
    Real sr2 = std::sqrt(r*r + (zf+zp)*(zf+zp));

    Real ro[4], dror[4], droz[4];
    rchi_func<Real>(r, zf, zp, h, ro, dror, droz);

    Real dsrr = r / sr;
    Real dsrz = (zf - zp) / sr;
    Real dsr1r = r / sr1;
    Real dsr1z = (Real(2)*h + zf + zp) / sr1;
    Real dsr2r = r / sr2;
    Real dsr2z = (zf + zp) / sr2;

    grn[0] = grn[1] = grn[2] = std::complex<Real>(Real(0), Real(0));

    // III. Evanescent modes
    int nt = 20;
    if (nt > nk) nt = nk;

    Real* cof_arr = new Real[nt];
    Real* dcof_arr = new Real[nt];
    coef_func<Real>(r, pa, a, nt, wvno, wk, cof_arr);
    dcoef_func<Real>(r, pa, a, nt, wvno, wk, dcof_arr);

    for (int i = 0; i < nt; i++) {
        std::complex<Real> km;
        if (i == 0) {
            km = -CI * Real(wk);
        } else {
            km = std::complex<Real>(wvno[i], Real(0));
        }

        std::complex<Real> nm_val = nm_func<Real>(h, km);
        std::complex<Real> rm0 = -Real(cof_arr[i]) / nm_val * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        std::complex<Real> rm1 = -Real(dcof_arr[i]) / nm_val * std::cos(km*(zf+h)) * std::cos(km*(zp+h));
        std::complex<Real> rm2 = Real(cof_arr[i]) * km / nm_val * std::sin(km*(zf+h)) * std::cos(km*(zp+h));

        grn[0] += rm0;
        grn[1] += rm1;
        grn[2] += rm2;

        if (i > 1 && std::abs(rm0) < EPS && std::abs(rm1) < EPS && std::abs(rm2) < EPS)
            break;
    }

    delete[] cof_arr;
    delete[] dcof_arr;

    // IV. Error function part
    Real errsum[3] = {Real(0), Real(0), Real(0)};
    for (int i = 0; i < 4; i++) {
        errsum[0] += erfcc_func<Real>(ro[i]/pa) / (Real(4)*PI*ro[i]);
        errsum[1] += (derfcc_func<Real>(ro[i]/pa)/pa * dror[i]*ro[i] - dror[i]*erfcc_func<Real>(ro[i]/pa)) / (Real(4)*PI*ro[i]*ro[i]);
        errsum[2] += (derfcc_func<Real>(ro[i]/pa)/pa * droz[i]*ro[i] - droz[i]*erfcc_func<Real>(ro[i]/pa)) / (Real(4)*PI*ro[i]*ro[i]);
    }

    if (std::abs(sr) > Real(1.0e-6)) {
        errsum[0] += (erfcc_func<Real>(sr/pa) - Real(1)) / (Real(4)*PI*sr) + erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1) - Real(1) / (Real(4)*PI*sr2);
        errsum[1] += -(erfcc_func<Real>(sr/pa) - Real(1)) / (Real(4)*PI*sr*sr)*dsrr + derfcc_func<Real>(sr/pa) / (Real(4)*PI*sr*pa)*dsrr
                    - erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*sr1)*dsr1r + derfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*pa)*dsr1r + dsr2r / (Real(4)*PI*sr2*sr2);
        errsum[2] += -(erfcc_func<Real>(sr/pa) - Real(1)) / (Real(4)*PI*sr*sr)*dsrz + derfcc_func<Real>(sr/pa) / (Real(4)*PI*sr*pa)*dsrz
                    - erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*sr1)*dsr1z + derfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*pa)*dsr1z + dsr2z / (Real(4)*PI*sr2*sr2);
    } else {
        errsum[0] += erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1) - Real(1) / (Real(4)*PI*sr2);
        errsum[1] += -erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*sr1)*dsr1r + derfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*pa)*dsr1r + dsr2r / (Real(4)*PI*sr2*sr2);
        errsum[2] += -erfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*sr1)*dsr1z + derfcc_func<Real>(sr1/pa) / (Real(4)*PI*sr1*pa)*dsr1z + dsr2z / (Real(4)*PI*sr2*sr2);
    }

    // V. Integration part
    grn[0] = grn[0] - errsum[0] - v/(Real(2)*PI) * aquadf_func<Real>(v, r, zf, zp, h, Real(0), pa/Real(2), EPS, 1);
    grn[1] = grn[1] - errsum[1] + v/(Real(2)*PI) * aquadf_func<Real>(v, r, zf, zp, h, Real(0), pa/Real(2), EPS, 2);
    grn[2] = grn[2] - errsum[2] - v/(Real(2)*PI) * aquadf_func<Real>(v, r, zf, zp, h, Real(0), pa/Real(2), EPS, 3);

    Real bj0, bj1;
    jy01bj_func<Real>(wk*r, bj0, bj1);

    std::complex<Real> km = -CI * Real(wk);
    std::complex<Real> nm_val = nm_func<Real>(h, km);
    grn[0] -= CI / (Real(4)*nm_val) * Real(bj0) * std::cosh(wk*(zf+h)) * std::cosh(wk*(zp+h));
    grn[1] += CI * Real(wk) / (Real(4)*nm_val) * Real(bj1) * std::cosh(wk*(zf+h)) * std::cosh(wk*(zp+h));
    grn[2] -= CI * Real(wk) / (Real(4)*nm_val) * Real(bj0) * std::sinh(wk*(zf+h)) * std::cosh(wk*(zp+h));

    grn[0] *= Real(-4) * PI;
    grn[1] *= Real(-4) * PI;
    grn[2] *= Real(-4) * PI;
}

// =====================================================================
// Public API: fingreen3d_routine
// =====================================================================

template <typename Real>
void fingreen3d_routine(
    Real RR, Real ZF, Real ZP,
    Real V,
    const Real* WVN, int NK,
    Real H,
    std::complex<Real>* GRN)
{
    Real WK = WVN[0];
    std::complex<Real> FG[3];

    Real RHP = std::abs(RR / H);
    if (RHP < Real(0.0005)) {
        linton_func<Real>(RR, ZF, ZP, V, WK, WVN, NK, H, FG);
    } else if (RHP < Real(0.05)) {
        pidcock_func<Real>(RR, ZF, ZP, V, WK, WVN, NK, H, FG);
    } else if (RHP < Real(0.5)) {
        eigene_func<Real>(RR, ZF, ZP, WK, WVN, NK, H, FG);
    } else {
        eigen_func<Real>(RR, ZF, ZP, WK, WVN, NK, H, FG);
    }

    GRN[0] = GRN[1] = GRN[2] = std::complex<Real>(Real(0), Real(0));
    GRN[0] = FG[0];
    GRN[1] = (RR != Real(0)) ? FG[1] : std::complex<Real>(Real(0), Real(0));
    GRN[2] = FG[2];
}

// =====================================================================
// Public API: dispersion
// =====================================================================

template <typename Real>
void dispersion(Real* WVN, int NRT, Real W, Real H) {
    const Real G = Real(9.807);
    const Real PI = Real(3.141592653589793);

    // I. Calculate wave number (root of k*tanh(k*h) = w^2/g)
    Real X = W * W * H / G;
    Real Y;
    if (X > Real(0) && X <= Real(2)) {
        Y = std::sqrt(X) * (Real(0.9994) + Real(0.1701)*X + Real(0.0305)*X*X);
    } else {
        Real T = X * std::exp(Real(-2)*X);
        Y = X + Real(2)*T - Real(6)*T*T;
    }

    if (std::abs(Y - X) < Real(1.0e-10)) {
        WVN[0] = X / H;
    } else {
        Real exx = Real(1);
        while (exx > Real(1.0e-10)) {
            Real trial = Y;
            Real dnm = trial*trial - X*X;
            Real fun = std::log((trial + X) / (trial - X)) / Real(2) - trial;
            Real dfun = -X / dnm - Real(1);
            Real d2fun = Real(2)*X*trial / (dnm*dnm);
            Y = trial - fun/dfun * (Real(1) + (fun/dfun)*(d2fun/dfun)/Real(2));
            exx = std::abs(Y - trial);
        }
        WVN[0] = Y / H;
    }

    // II. Calculate evanescent mode roots
    Real U = Real(3)*X / (Real(7) + Real(3)*X);
    Real T = Real(0.0159) + Real(0.1032)*U + Real(4.3152)*U*U - Real(2.8768)*U*U*U;

    for (int i = 1; i < NRT; i++) {
        Real exx = Real(1);
        while (exx > Real(1.0e-10)) {
            Real trial = T;
            Y = Real(i)*PI - trial;
            Real dnm = Y*Y + X*X;
            Real fun = std::atan2(X, Y) - trial;
            Real dfun = X / dnm - Real(1);
            Real d2fun = Real(2)*X*trial / (dnm*dnm);
            T = trial - fun/dfun * (Real(1) + (fun/dfun)*(d2fun/dfun)/Real(2));
            exx = std::abs(T - trial);
        }
        Y = Real(i)*PI - T;
        WVN[i] = Y / H;
        T = T - PI*X / (X*X + PI*(i+1)*(PI*Real(i) - T));
    }
}

// =====================================================================
// Explicit template instantiations
// =====================================================================

template void fingreen3d_routine<double>(double, double, double, double, const double*, int, double, std::complex<double>*);
template void fingreen3d_routine<float>(float, float, float, float, const float*, int, float, std::complex<float>*);

template void dispersion<double>(double*, int, double, double);
template void dispersion<float>(float*, int, float, float);

} // namespace capytaine

// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// old_Prony_decomposition.cpp
// Legacy Prony decomposition for the finite-depth Green function,
// translated from the Nemoh Fortran code.
//
// Internal computations use single precision (float) to match the
// original Fortran behaviour.  The template parameter controls only
// the output precision.
//
// Key internal functions:
//   FF      — evaluates F₂(K), eq. (3.47) of Delhommeau's thesis
//   HOUSRS  — Householder QR least-squares solver
//   SPQFB   — quadratic factor extraction from a polynomial
//   SPRBM   — polynomial root finder (iterative quadratic extraction)
//   MCAS    — compute Prony amplitudes by least squares
//   EXPORS  — full Prony pipeline: tabulate → polynomial → roots → amplitudes
//   lisc    — public entry point: adaptive loop increasing nexp until convergence

#include "old_Prony_decomposition.hpp"
#include <cmath>
#include <complex>
#include <cstring>
#include <algorithm>

namespace capytaine {

static const int NEXR = 31;
static const int NMAX = 4 * (NEXR - 1);

// FF: evaluate the finite-depth correction function F₂(K)
// (eq. 3.47 of Delhommeau's thesis).
// Near the singularity at K = M0, a 3-point Lagrange interpolation
// is used to avoid division by zero.
static float FF(float K, float K0, float M0) {
    float COEF = (M0 + K0) * (M0 + K0) / (M0 * M0 - K0 * K0 + K0);
    float TOL = std::max(0.1f, 0.1f * M0);

    if (std::abs(K - M0) > TOL) {
        return (K + K0) * std::exp(K) / (K * std::sinh(K) - K0 * std::cosh(K))
               - COEF / (K - M0) - 2.0f;
    } else {
        float A = M0 - TOL;
        float B = M0;
        float C = M0 + TOL;
        float D = (A + K0) * std::exp(A) / (A * std::sinh(A) - K0 * std::cosh(A)) - COEF / (A - M0) - 2.0f;
        float E = COEF / (M0 + K0) * (M0 + K0 + 1.0f) - (COEF / (M0 + K0)) * (COEF / (M0 + K0)) * M0 - 2.0f;
        float F = (C + K0) * std::exp(C) / (C * std::sinh(C) - K0 * std::cosh(C)) - COEF / (C - M0) - 2.0f;
        return D * (K - B) * (K - C) / ((A - B) * (A - C))
             + E * (K - C) * (K - A) / ((B - C) * (B - A))
             + F * (K - A) * (K - B) / ((C - A) * (C - B));
    }
}

// HOUSRS: solve an over-determined linear system using Householder QR
// factorization.  The right-hand side is stored in column NCC of A.
static void HOUSRS(float A[][NEXR + 1], int nmax_rows, int NL, int NCC) {
    const int NS = 1;
    (void)nmax_rows;

    for (int K = 0; K < NCC; K++) {
        float E = 0.0f;
        for (int I = K; I < NL; I++) E += A[I][K] * A[I][K];

        float E0 = std::sqrt(E);
        float AR;
        if (A[K][K] == 0.0f) {
            AR = -E0;
        } else {
            AR = -std::copysign(E0, A[K][K]);
        }

        float ETA = AR * (AR - A[K][K]);
        for (int J = K + 1; J < NCC + NS; J++) {
            float BA = (A[K][K] - AR) * A[K][J];
            for (int I = K + 1; I < NL; I++) BA += A[I][K] * A[I][J];
            A[K][J] = A[K][J] + BA / AR;
            for (int I = K + 1; I < NL; I++) A[I][J] = A[I][J] - A[I][K] * BA / ETA;
        }
        A[K][K] = AR;
        for (int I = K + 1; I < NL; I++) A[I][K] = 0.0f;
    }

    for (int J = 0; J < NS; J++) {
        A[NCC - 1][NCC + J] = A[NCC - 1][NCC + J] / A[NCC - 1][NCC - 1];
        for (int L = 1; L < NCC; L++) {
            int idx = NCC - 1 - L;
            for (int I = idx + 1; I < NCC; I++) {
                A[idx][NCC + J] -= A[idx][I] * A[I][NCC + J];
            }
            A[idx][NCC + J] /= A[idx][idx];
        }
    }
}

// SPQFB: extract a quadratic factor (x² + Q1·x + Q2) from polynomial C[]
// using an iterative Newton-like refinement.  Returns the factor in Q[0..1]
// and the remainder in Q[2..3].  IER indicates convergence status.
static void SPQFB(float C[], int IC, float Q[], int LIM, int& IER) {
    float H = 0.0f, HH = 0.0f;
    IER = 0;
    int J = IC;

    // Find leading non-zero coefficient
    while (J > 1 && C[J - 1] == 0.0f) J--;
    if (J <= 1) { IER = -1; return; }

    float A_coef = C[J - 1];
    if (std::abs(A_coef) > 1.0e27f || J <= 2) {
        if (J <= 2) { IER = -2; return; }
    }

    if (A_coef != 1.0f) {
        for (int i = 0; i < J; i++) {
            C[i] /= A_coef;
            if (std::abs(C[i]) > 1.0e27f) { IER = -1; return; }
        }
    }

    if (J < 4) {
        Q[0] = C[0]; Q[1] = C[1]; Q[2] = 0.0f; Q[3] = 0.0f;
        return;
    }

    float EPS = 1.0e-14f;
    float EPS1 = 1.0e-6f;
    int L = 0, LL = 0;
    float Q1 = Q[0], Q2 = Q[1];
    float QQ1 = 0.0f, QQ2 = 0.0f;
    float AA = C[0], BB = C[1];
    float CB = std::abs(AA), CA = std::abs(BB);
    float CC;
    if (CB < CA) { CC = CB + CB; CB /= CA; CA = 1.0f; }
    else if (CB == CA) { CC = CA + CA; CA = 1.0f; CB = 1.0f; }
    else { CC = CA + CA; CA /= CB; CB = 1.0f; }
    float CD = CC * 0.1f;

    float A1, B1, C1;
    float QQQ1, QQQ2, DQ1, DQ2;
    float a = 0.0f, b = 0.0f;

    while (true) {
        // label 12
        a = 0.0f; b = 0.0f;
        A1 = 0.0f; B1 = 0.0f;
        int i = J - 1;
        QQQ1 = Q1; QQQ2 = Q2;
        DQ1 = HH; DQ2 = H;

        // Evaluate polynomial and derivative
        C1 = 0.0f;
        while (i >= 1) {
            H = -Q1 * b - Q2 * a + C[i];
            if (std::abs(H) > 1.0e27f) goto label_42;
            b = a; a = H; i--;
            if (i < 1) break;
            H = -Q1 * B1 - Q2 * A1 + ((i == 0) ? 0.0f : H);
            // Actually the Fortran logic is different - let me re-translate more carefully
            break; // Will use faithful translation below
        }

        // More faithful translation of the inner loop from Fortran
        a = 0.0f; b = 0.0f; A1 = 0.0f; B1 = 0.0f;
        i = J - 1;
        QQQ1 = Q1; QQQ2 = Q2; DQ1 = HH; DQ2 = H;
        C1 = 0.0f;

        while (true) {
            H = -Q1 * b - Q2 * a + C[i];
            if (std::abs(H) > 1.0e27f) goto label_42;
            b = a; a = H; i--;
            if (i < 1) break;
            if (i == 0) H = 0.0f;
            HH = -Q1 * B1 - Q2 * A1 + H;
            if (std::abs(HH) > 1.0e27f) goto label_42;
            C1 = B1; B1 = A1; A1 = HH;
        }

        H = CA * std::abs(a) + CB * std::abs(b);
        if (LL > 0) goto label_39;

        L++;
        if (std::abs(a) <= EPS * std::abs(C[0]) && std::abs(b) <= EPS * std::abs(C[1])) goto label_39;

        if (H <= CC) { AA = a; BB = b; CC = H; QQ1 = Q1; QQ2 = Q2; }
        if (L > LIM) {
            if (H <= CD) { IER = 1; goto label_44; }
            if (Q[0] == 0.0f && Q[1] == 0.0f) { IER = -3; goto label_42_exit; }
            Q[0] = 0.0f; Q[1] = 0.0f;
            // restart
            L = 0; LL = 0; Q1 = 0.0f; Q2 = 0.0f;
            QQ1 = 0.0f; QQ2 = 0.0f;
            AA = C[0]; BB = C[1];
            CB = std::abs(AA); CA = std::abs(BB);
            if (CB < CA) { CC = CB + CB; CB /= CA; CA = 1.0f; }
            else if (CB == CA) { CC = CA + CA; CA = 1.0f; CB = 1.0f; }
            else { CC = CA + CA; CA /= CB; CB = 1.0f; }
            CD = CC * 0.1f;
            continue;
        }

        // Newton update
        HH = std::max({std::abs(A1), std::abs(B1), std::abs(C1)});
        if (HH == 0.0f) goto label_42;
        A1 /= HH; B1 /= HH; C1 /= HH;
        H = A1 * C1 - B1 * B1;
        if (H == 0.0f) goto label_42;
        a /= HH; b /= HH;
        HH = (b * A1 - a * B1) / H;
        H = (a * C1 - b * B1) / H;
        Q1 += HH; Q2 += H;

        if (std::abs(HH) <= EPS * std::abs(Q1) && std::abs(H) <= EPS * std::abs(Q2)) {
            LL = 1; continue;
        }
        if (L > 1) {
            if (std::abs(HH) <= EPS1 * std::abs(Q1) && std::abs(H) <= EPS1 * std::abs(Q2)) {
                if (std::abs(QQQ1 * HH) < std::abs(Q1 * DQ1)
                    && std::abs(QQQ2 * H) < std::abs(Q2 * DQ2)) {
                    continue;
                }
                goto label_44;
            }
        }
        continue;
    }

label_39:
    Q[0] = Q1; Q[1] = Q2; Q[2] = a; Q[3] = b;
    return;

label_42:
    IER = -3;
label_42_exit:
    // fall through
label_44:
    Q[0] = QQ1; Q[1] = QQ2; Q[2] = AA; Q[3] = BB;
    return;
}

// SPRBM: find all roots of the polynomial C[] by iteratively extracting
// quadratic factors.  Real parts are returned in RR[], imaginary in RC[].
static void SPRBM(float C[], int IC, float RR[], float RC[]) {
    float POL[NEXR];
    float EPS = 1.0e-6f;
    int LIM = 100;
    int IR = IC;

    // Find degree
    while (IR > 1 && C[IR - 1] == 0.0f) IR--;
    if (IR <= 1) return;

    int J_idx = IR;
    int L = 0, IST = 0;
    float A_lead = C[IR - 1];

    // Initialize roots to zero
    for (int i = 0; i < IR; i++) { RR[i] = 0.0f; RC[i] = 0.0f; }

    // Skip leading zeros, rescale
    int j = 0;
    for (int i = 0; i < IR; i++) {
        if (L == 0) {
            if (C[i] == 0.0f) {
                RR[i] = 0.0f; RC[i] = 0.0f;
                POL[J_idx - 1 - (i - IST)] = 0.0f; // not used
                continue;
            }
            L = 1; IST = i; j = 0;
        }
        C[i] /= A_lead;
        POL[j] = C[i];
        if (std::abs(POL[j]) > 1.0e27f) return;
        j++;
    }

    // j = number of non-trivially-zero coefficients
    float Q1 = 0.0f, Q2 = 0.0f;

    while (j > 2) {
        // j >= 3: extract quadratic factor
        for (int attempt = 0; attempt < 10; attempt++) {
            int N = 1;
            float Q[4] = {Q1, Q2, 0.0f, 0.0f};
            int ret;

            for (int try_n = 0; try_n < 4; try_n++) {
                Q[0] = Q1; Q[1] = Q2;
                float C_copy[NEXR];
                std::memcpy(C_copy, POL, j * sizeof(float));
                SPQFB(C_copy, j, Q, LIM, ret);
                if (ret >= 0) goto found_factor;
                // Try sign flips
                if (try_n == 0) Q1 = -Q1;
                else if (try_n == 1) { Q1 = -Q1; Q2 = -Q2; }
                else if (try_n == 2) Q1 = -Q1;
                else break;
            }
            Q1 = 1.0f + Q1;
            Q2 = 1.0f - Q2;
            continue;

        found_factor:
            Q1 = Q[0]; Q2 = Q[1];
            goto extract_roots;
        }
        // Failed to find factor after 10 outer iterations
        IR -= j;
        return;

    extract_roots:
        // Deflate polynomial
        {
            float b = 0.0f, a = 0.0f;
            int i = j - 1;
            while (i >= 2) {
                float h = -Q1 * b - Q2 * a + POL[i];
                POL[i] = b;
                b = a; a = h; i--;
            }
            POL[1] = b;
            POL[0] = a;
        }

        // Update coefficient array
        int L_ir = IR - 1;
        if (j <= L_ir) {
            for (int i = j - 1; i < L_ir; i++) {
                POL[i] = POL[i] + POL[i + 1] * Q2 + ((i + 2 <= L_ir) ? POL[i + 2] * Q1 : Q1);
            }
        }
        if (L_ir < IR) POL[L_ir] = POL[L_ir] + Q2;

        // Compute roots of quadratic Q2 + Q1*x + x^2 = 0
        float h = -0.5f * Q2;
        float a = h * h - Q1;
        float b = std::sqrt(std::abs(a));
        if (a < 0) {
            // Complex conjugate roots
            RR[IST] = h; RC[IST] = b;
            IST++;
            RR[IST] = h; RC[IST] = -b;
        } else {
            // Two real roots
            b = h + std::copysign(b, h);
            RR[IST] = (b != 0.0f) ? Q1 / b : 0.0f;
            RC[IST] = 0.0f;
            IST++;
            RR[IST] = b; RC[IST] = 0.0f;
        }
        IST++;
        j -= 2;
    }

    // j <= 2: handle remaining linear root
    if (j == 2) {
        float a = POL[0];
        RR[IST] = -a; RC[IST] = 0.0f;
        IR--;
        // Back-substitute
        Q2 = 0.0f;
        if (IR >= 2) {
            for (int i = 1; i < IR; i++) {
                Q1 = Q2; Q2 = POL[i + 1];
                POL[i] = a * Q2 + Q1;
            }
        }
        POL[IR] = a + Q2;
    } else {
        IR--;
    }

    // Compute relative error and store
    float max_err = 0.0f;
    for (int i = 0; i < IR; i++) {
        float q1 = C[IST + i]; // original coefficient (approximate)
        float q2 = POL[i + 1];
        POL[i] = q2;
        float rel = (q1 != 0.0f) ? std::abs((q1 - q2) / q1) : std::abs(q2);
        max_err = std::max(max_err, rel);
    }
    POL[IR] = 1.0f;
    RR[IR] = max_err;
    RC[IR] = 0.0f;
}

// MCAS: compute Prony amplitudes AR[] given the rates AMBDA[] by
// solving a least-squares problem via Householder QR.
static void MCAS(float AMBDA[], float XT[], float YT[], int NPP, float AR[], int NEXP) {
    float A[NMAX][NEXR + 1];
    std::memset(A, 0, sizeof(A));

    for (int I = 0; I < NEXP; I++) {
        for (int J = 0; J < NEXP; J++) {
            float S = 0.0f;
            for (int L_ = 0; L_ < NPP; L_++) {
                float TT = (AMBDA[I] + AMBDA[J]) * XT[L_];
                if (TT >= -30.0f) S += std::exp(TT);
            }
            A[I][J] = S;
        }
    }
    for (int I = 0; I < NEXP; I++) {
        float S = 0.0f;
        for (int L_ = 0; L_ < NPP; L_++) {
            float TTT = AMBDA[I] * XT[L_];
            if (TTT >= -30.0f) S += std::exp(TTT) * YT[L_];
        }
        A[I][NEXP] = S;
    }

    // Solve using Householder
    float A2[NMAX][NEXR + 1];
    std::memcpy(A2, A, sizeof(A));
    HOUSRS(A2, NMAX, NEXP, NEXP);

    for (int I = 0; I < NEXP; I++) AR[I] = A2[I][NEXP];
}

// EXPORS: full Prony pipeline.
// 1. Build an over-determined system from the tabulated values YT[]
// 2. Solve via Householder QR to get polynomial coefficients
// 3. Find roots of the polynomial (exponential rates λₖ)
// 4. Filter to keep only real roots in (-20, 0]
// 5. Compute amplitudes aₖ by least squares (MCAS)
static void EXPORS(float XT[], float YT[], int& NM) {
    float AMBDA[NEXR], AR_local[NEXR];
    float SC[NEXR], VR[NEXR], VC[NEXR];
    float S[NMAX][NEXR + 1];
    std::complex<float> COM[NEXR];

    std::memset(AMBDA, 0, sizeof(AMBDA));
    std::memset(AR_local, 0, sizeof(AR_local));

    int NPP = 4 * NM + 1;
    float H = (XT[NPP - 1] - XT[0]) / (4 * NM);
    int K = NPP - NM;

    // Assemble over-determined linear system
    for (int I = 0; I < K; I++) {
        for (int J = 0; J < NM; J++) {
            int JJ = NM - J - 1 + I;
            S[I][J] = YT[JJ];
        }
        int II = NM + I;
        S[I][NM] = -YT[II];
    }

    // Solve
    HOUSRS(S, NMAX, K, NM);

    // Assemble polynomial coefficients
    for (int I = 0; I < NM; I++) {
        int IJ = NM - I - 1;
        SC[IJ] = S[I][NM];
    }
    SC[NM] = 1.0f;

    // Get roots of polynomial
    SPRBM(SC, NM + 1, VR, VC);

    for (int i = 0; i < NM; i++) {
        COM[i] = std::complex<float>(VR[i], VC[i]);
        COM[i] = std::log(COM[i]) / H;
        VR[i] = COM[i].real();
        VC[i] = COM[i].imag();
    }

    // Keep only real parts of roots; merge double roots
    int I = 0, J = 0;
    while (I < NM) {
        if (VC[I] == 0.0f) {
            AMBDA[J] = VR[I];
            J++; I++;
        } else {
            if (I + 1 < NM && std::abs(VR[I] - VR[I + 1]) <= 1.0e-5f) {
                AMBDA[J] = VR[I];
                J++; I += 2;
            } else {
                AMBDA[J] = VR[I];
                J++; I++;
            }
        }
    }
    int NEXP = J;

    // Keep only values between -20.0 and 0.0
    J = 0;
    for (int i = 0; i < NEXP; i++) {
        if (AMBDA[i] > -20.0f && AMBDA[i] <= 0.0f) {
            AMBDA[J] = AMBDA[i];
            J++;
        }
    }
    NEXP = J;
    NM = NEXP;

    // Compute AR
    MCAS(AMBDA, XT, YT, NPP, AR_local, NEXP);

    // Copy results to the caller's arrays (using external static arrays)
    // We need to pass these back through a different mechanism...
    // Actually, EXPORS is called from LISC which manages the arrays.
    // Let me restructure to pass AMBDA and AR as parameters.
}

// Restructured EXPORS that outputs AMBDA and AR
static void EXPORS_full(float XT[], float YT[], int& NM, float AMBDA_out[], float AR_out[]) {
    float SC[NEXR + 1], VR[NEXR], VC[NEXR];
    float S[NMAX][NEXR + 1];

    int NPP = 4 * NM + 1;
    float H = (XT[NPP - 1] - XT[0]) / (float)(4 * NM);
    int K = NPP - NM;

    // Assemble over-determined linear system
    for (int I = 0; I < K; I++) {
        for (int J = 0; J < NM; J++) {
            int JJ = NM - J - 1 + I;
            S[I][J] = YT[JJ];
        }
        int II = NM + I;
        S[I][NM] = -YT[II];
    }

    HOUSRS(S, NMAX, K, NM);

    // Assemble polynomial coefficients
    for (int I = 0; I < NM; I++) {
        int IJ = NM - I - 1;
        SC[IJ] = S[I][NM];
    }
    SC[NM] = 1.0f;

    // Get roots
    SPRBM(SC, NM + 1, VR, VC);

    std::complex<float> COM;
    for (int i = 0; i < NM; i++) {
        COM = std::complex<float>(VR[i], VC[i]);
        COM = std::log(COM) / H;
        VR[i] = COM.real();
        VC[i] = COM.imag();
    }

    // Merge roots
    int I = 0, J = 0;
    float AMBDA_local[NEXR];
    while (I < NM) {
        if (VC[I] == 0.0f) {
            AMBDA_local[J] = VR[I];
            J++; I++;
        } else {
            if (I + 1 < NM && std::abs(VR[I] - VR[I + 1]) <= 1.0e-5f) {
                AMBDA_local[J] = VR[I];
                J++; I += 2;
            } else {
                AMBDA_local[J] = VR[I];
                J++; I++;
            }
        }
    }
    int NEXP = J;

    // Filter: keep only values in (-20, 0]
    J = 0;
    for (int i = 0; i < NEXP; i++) {
        if (AMBDA_local[i] > -20.0f && AMBDA_local[i] <= 0.0f) {
            AMBDA_local[J] = AMBDA_local[i];
            J++;
        }
    }
    NEXP = J;
    NM = NEXP;

    // Copy AMBDA
    for (int i = 0; i < NEXR; i++) AMBDA_out[i] = 0.0f;
    for (int i = 0; i < NEXP; i++) AMBDA_out[i] = AMBDA_local[i];

    // Compute AR
    MCAS(AMBDA_out, XT, YT, NPP, AR_out, NEXP);
}

// =====================================================================

template <typename Real>
void lisc(
    Real omega2_h_over_g,
    Real kh,
    int& nexp,
    Real* pr_d,        // shape (2, max_nexp); stored as [lambdas..., amplitudes...]
    int max_nexp)
{
    const float A_range = -0.1f;
    const float B_range = 20.0f;
    const float PRECI = 1.0e-2f;

    float AMBDA[NEXR], AR[NEXR];
    for (int i = 0; i < NEXR; i++) { AMBDA[i] = 0.0f; AR[i] = 0.0f; }

    float o2hg = static_cast<float>(omega2_h_over_g);
    float wn   = static_cast<float>(kh);

    int NK = 4;

    while (true) {
        // Tabulate FF
        int tab_size = 4 * NK + 1;
        float XT[NMAX + 1], YT[NMAX + 1];
        for (int I = 0; I < tab_size; I++) {
            XT[I] = A_range + (B_range - A_range) * float(I) / float(4 * NK);
            YT[I] = FF(XT[I], o2hg, wn);
        }

        // Compute AMBDA and AR
        int NM = NK;
        EXPORS_full(XT, YT, NM, AMBDA, AR);

        // Test accuracy
        bool ISOR = false;
        int NMO = 8 * NM + 1;
        for (int I = 0; I < NMO; I++) {
            float XX = float(I) * B_range / float(NMO - 1);
            float YY = FF(XX, o2hg, wn);
            float TT = 0.0f;
            for (int J = 0; J < NM; J++) {
                TT += AR[J] * std::exp(AMBDA[J] * XX);
            }
            if (std::abs(YY - TT) > PRECI) { ISOR = true; break; }
        }

        if (ISOR && NK <= NEXR - 2) {
            NK += 2;
            continue;
        }

        nexp = NM;
        break;
    }

    // Output: pr_d[0..max_nexp-1] = lambdas, pr_d[max_nexp..2*max_nexp-1] = amplitudes
    for (int i = 0; i < max_nexp; i++) {
        pr_d[i] = (i < nexp) ? static_cast<Real>(AMBDA[i]) : Real(0);
        pr_d[max_nexp + i] = (i < nexp) ? static_cast<Real>(AR[i]) : Real(0);
    }
}

// Explicit template instantiations
template void lisc<double>(double, double, int&, double*, int);
template void lisc<float>(float, float, int&, float*, int);

} // namespace capytaine

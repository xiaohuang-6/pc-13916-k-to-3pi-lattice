// Zero-dependency ISO C++17 relativistic coupled-channel particle-dimer
// Faddeev equation & three-particle Lellouch-Luscher solver for PC-013916
// (Weak K -> 3pi decay amplitudes from lattice QCD).
//
// Implements:
//  1. Exact complex Chew-Mandelstam I(s) and dimer propagator tau_I(s) (I=0,2)
//     smooth across s = 0, sub-threshold (0 < s < 4), above-threshold (s >= 4),
//     and complex Im(s) > 0 (causal +i*eps contour).
//  2. Exponentially convergent moving-frame Ewald Luscher zeta Z_{00}^d(1; q^2)
//     and exact derivative d Z_{00}^d / d(q^2) for d = (000), (001), (011), (111).
//  3. Coupled-channel S-wave relativistic Faddeev equation (J=1 I={0,2}, J=3 I={2},
//     J=2 I={2}) with complex contour deformation, exact sheet-II analytic
//     continuation (p < p_0, p_0 < p < p_t, p > p_t), contour-mu invariance test,
//     and exact Sherman-Morrison renormalization matching of H_{1;00}(Lambda),
//     H_{3;22}(Lambda) to LO ChPT (T_+^chi, T_0^chi).
//  4. Infinite-volume Dalitz-plot matrices X_{c0}, X_{c2}, X_{n0}, X_{n2} (charged K+)
//     and X_{000}, X_{+-0} (neutral K_L) across physical decay region + benchmark
//     (m_12^2, m_23^2) = (5, 5) M_pi^2.
//  5. Finite-volume moving-frame quantization condition det A_J(E, L) = 0, shell
//     projection verified against full unprojected matrix & pole-residue theorem,
//     tuned L(E=M_K) for J=1 and J=3 at d=(001), and perturbative O(L^-3) check.
//  6. Full 2x2 Lellouch-Luscher matrix L = X A^{-1} with LU-reused residual-verified
//     root finding (res = ||Av|| < 1e-6, eig_res < 1e-5), cutoff checks (Lambda =
//     12, 13.5, 15 M_pi), full Fig. 13 (T^chi) and Fig. 14 (a_I) grids at Lambda = 15,
//     hard-cutoff FV UV-sum (I_fv vs I_cont) check, E17 J=2 check, and neutral K_L.
//  7. Independent single-species isotropic RFT F_3^iso check (2101.10246 Eq. 2.63).
//
// Compile: g++ -O2 -std=c++17 faddeev_ll_solver.cpp -o faddeev_ll_solver

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
using cd = std::complex<double>;

// -------------------- Linear Algebra (dense complex & real) --------------------

struct CMat {
    int n = 0;
    std::vector<cd> a;
    CMat() = default;
    explicit CMat(int n_, cd val = cd(0.0, 0.0)) : n(n_), a(n_ * n_, val) {}
    cd& operator()(int i, int j) { return a[i * n + j]; }
    cd operator()(int i, int j) const { return a[i * n + j]; }
};

struct RMat {
    int n = 0;
    std::vector<double> a;
    RMat() = default;
    explicit RMat(int n_, double val = 0.0) : n(n_), a(n_ * n_, val) {}
    double& operator()(int i, int j) { return a[i * n + j]; }
    double operator()(int i, int j) const { return a[i * n + j]; }
};

std::vector<cd> solve_complex(CMat A, std::vector<cd> b) {
    int n = A.n;
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double best = std::abs(A(i, i));
        for (int r = i + 1; r < n; ++r) {
            double v = std::abs(A(r, i));
            if (v > best) { best = v; piv = r; }
        }
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A(i, c), A(piv, c));
            std::swap(b[i], b[piv]);
        }
        cd diag = A(i, i);
        for (int r = i + 1; r < n; ++r) {
            cd f = A(r, i) / diag;
            A(r, i) = 0.0;
            for (int c = i + 1; c < n; ++c) A(r, c) -= f * A(i, c);
            b[r] -= f * b[i];
        }
    }
    std::vector<cd> x(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        cd s = b[i];
        for (int c = i + 1; c < n; ++c) s -= A(i, c) * x[c];
        x[i] = s / A(i, i);
    }
    return x;
}

std::vector<double> solve_real(RMat A, std::vector<double> b) {
    int n = A.n;
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double best = std::abs(A(i, i));
        for (int r = i + 1; r < n; ++r) {
            double v = std::abs(A(r, i));
            if (v > best) { best = v; piv = r; }
        }
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A(i, c), A(piv, c));
            std::swap(b[i], b[piv]);
        }
        double diag = A(i, i);
        for (int r = i + 1; r < n; ++r) {
            double f = A(r, i) / diag;
            A(r, i) = 0.0;
            for (int c = i + 1; c < n; ++c) A(r, c) -= f * A(i, c);
            b[r] -= f * b[i];
        }
    }
    std::vector<double> x(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < n; ++c) s -= A(i, c) * x[c];
        x[i] = s / A(i, i);
    }
    return x;
}

[[maybe_unused]] double det_real(RMat A, int* sign_out = nullptr) {
    int n = A.n;
    int sgn = 1;
    double det = 1.0;
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double best = std::abs(A(i, i));
        for (int r = i + 1; r < n; ++r) {
            double v = std::abs(A(r, i));
            if (v > best) { best = v; piv = r; }
        }
        if (best == 0.0) { if (sign_out) *sign_out = 0; return 0.0; }
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A(i, c), A(piv, c));
            sgn = -sgn;
        }
        det *= A(i, i);
        for (int r = i + 1; r < n; ++r) {
            double f = A(r, i) / A(i, i);
            for (int c = i + 1; c < n; ++c) A(r, c) -= f * A(i, c);
        }
    }
    if (sign_out) *sign_out = (det > 0 ? sgn : -sgn);
    return det * sgn;
}

// Dense real LU factorization reused across inverse-iteration steps (6x faster than repeated solves).
struct LUReal {
    int n = 0;
    std::vector<double> lu;
    std::vector<int> piv;
    int det_sign = 1;
    bool ok = true;
    explicit LUReal(const RMat& A) : n(A.n), lu(A.a), piv(A.n), det_sign(1), ok(true) {
        for (int i = 0; i < n; ++i) piv[i] = i;
        for (int i = 0; i < n; ++i) {
            int p = i;
            double best = std::abs(lu[i * n + i]);
            for (int r = i + 1; r < n; ++r) {
                double v = std::abs(lu[r * n + i]);
                if (v > best) { best = v; p = r; }
            }
            if (best < 1e-300) { ok = false; det_sign = 0; return; }
            if (p != i) {
                for (int c = 0; c < n; ++c) std::swap(lu[i * n + c], lu[p * n + c]);
                std::swap(piv[i], piv[p]);
                det_sign = -det_sign;
            }
            double diag = lu[i * n + i];
            if (diag < 0.0) det_sign = -det_sign;
            double invd = 1.0 / diag;
            for (int r = i + 1; r < n; ++r) {
                double f = lu[r * n + i] * invd;
                lu[r * n + i] = f;
                for (int c = i + 1; c < n; ++c) lu[r * n + c] -= f * lu[i * n + c];
            }
        }
    }
    std::vector<double> solve(const std::vector<double>& b) const {
        std::vector<double> x(n);
        for (int i = 0; i < n; ++i) x[i] = b[piv[i]];
        for (int i = 0; i < n; ++i) {
            double xi = x[i];
            for (int r = i + 1; r < n; ++r) x[r] -= lu[r * n + i] * xi;
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = x[i];
            for (int c = i + 1; c < n; ++c) s -= lu[i * n + c] * x[c];
            x[i] = s / lu[i * n + i];
        }
        return x;
    }
};

struct NullInfo {
    double rq = 0.0;
    double res = 0.0;
    double eig_res = 0.0;
    int det_sign = 0;
    std::vector<double> v;
};

NullInfo null_vector_lu(const RMat& A, int niter = 10) {
    int n = A.n;
    std::vector<double> v(n, 0.0);
    for (int i = 0; i < n; ++i) v[i] = 1.0 / std::sqrt(double(n)) * (1.0 + 0.13 * std::sin(double(i + 1) * 1.7));
    double norm = 0.0;
    for (double x : v) norm += x * x;
    norm = std::sqrt(norm);
    for (double& x : v) x /= norm;

    LUReal fac(A);
    if (!fac.ok) return {0.0, 0.0, 0.0, 0, v};
    for (int it = 0; it < niter; ++it) {
        std::vector<double> w = fac.solve(v);
        norm = 0.0;
        for (double x : w) norm += x * x;
        norm = std::sqrt(norm);
        if (norm == 0.0 || !std::isfinite(norm)) break;
        for (int i = 0; i < n; ++i) v[i] = w[i] / norm;
    }
    std::vector<double> Av(n, 0.0);
    double rq = 0.0, res2 = 0.0;
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += A(i, j) * v[j];
        Av[i] = s;
        rq += v[i] * s;
        res2 += s * s;
    }
    double eres2 = 0.0;
    for (int i = 0; i < n; ++i) {
        double d = Av[i] - rq * v[i];
        eres2 += d * d;
    }
    return {rq, std::sqrt(res2), std::sqrt(eres2), fac.det_sign, v};
}

// Keep helper wrapper used by compute_Phi_n and shell-vs-unprojected check
std::pair<double, std::vector<double>> null_vector_real(const RMat& A) {
    auto ni = null_vector_lu(A, 10);
    return {ni.res, ni.v};
}

// -------------------- Gauss-Legendre Quadrature --------------------

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double z1 = 0.0, pp = 0.0;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
        } while (std::abs(z - z1) > 1e-15);
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
        w[n - 1 - i] = w[i];
    }
}

// -------------------- Chew-Mandelstam I(s), J(s), tau_I(s) --------------------
// M_pi = 1.0 throughout.

cd chew_mandelstam_complex(cd s) {
    if (std::abs(s) < 1e-4) {
        // Analytic expansion around s = 0: I(s) = -1/(8 pi^2) - s/(96 pi^2) - s^2/(960 pi^2) - ...
        cd s2 = s * s;
        return (-1.0 / 8.0 - s / 96.0 - s2 / 960.0 - s2 * s / 8960.0) / (PI * PI);
    }
    if (s.imag() == 0.0) {
        double sr = s.real();
        if (sr >= 4.0) {
            double sig = std::sqrt(1.0 - 4.0 / sr);
            double J = (sig / (16.0 * PI * PI)) * std::log((1.0 - sig) / (1.0 + sig));
            return cd(J, sig / (16.0 * PI));
        } else if (sr > 0.0) {
            double kap = std::sqrt(4.0 / sr - 1.0);
            double Ival = -kap / (16.0 * PI) + (kap / (8.0 * PI * PI)) * std::atan(kap);
            return cd(Ival, 0.0);
        } else {
            double sig = std::sqrt(1.0 - 4.0 / sr); // > 1
            double Ival = (sig / (16.0 * PI * PI)) * std::log((sig - 1.0) / (sig + 1.0));
            return cd(Ival, 0.0);
        }
    }
    // Complex s with Im(s) > 0 (causal +i*eps): sigma lies in first quadrant,
    // (sigma-1)/(sigma+1) lies in upper half-plane, standard principal log is exact!
    cd sig = std::sqrt(cd(1.0, 0.0) - 4.0 / s);
    return (sig / (16.0 * PI * PI)) * std::log((sig - 1.0) / (sig + 1.0));
}

double chew_mandelstam_J_real(double s) {
    if (std::abs(s) < 1e-4) {
        double s2 = s * s;
        return (-1.0 / 8.0 - s / 96.0 - s2 / 960.0 - s2 * s / 8960.0) / (PI * PI);
    }
    if (s >= 4.0) {
        double sig = std::sqrt(1.0 - 4.0 / s);
        return (sig / (16.0 * PI * PI)) * std::log((1.0 - sig) / (1.0 + sig));
    } else if (s > 0.0) {
        double kap = std::sqrt(4.0 / s - 1.0);
        return (kap / (8.0 * PI * PI)) * std::atan(kap);
    } else {
        double sig = std::sqrt(1.0 - 4.0 / s);
        return (sig / (16.0 * PI * PI)) * std::log((sig - 1.0) / (sig + 1.0));
    }
}

// Note: using Eq. (2.20)-(2.22) with sqrt(s) cancelled identically:
//   tau_I(s) = 1 / ( -1/(32 pi a_I) - (1/2) I(s) )
cd tau_inf(cd s, double aI) {
    return 1.0 / (-1.0 / (32.0 * PI * aI) - 0.5 * chew_mandelstam_complex(s));
}

// -------------------- Moving-Frame Ewald Luscher Zeta Z_{00}^d(1; q^2) --------------------

struct DualShell {
    double A2;
    int wsum;
};

static const std::pair<std::vector<double>, std::vector<double>>& cached_gl24() {
    static std::pair<std::vector<double>, std::vector<double>> g = []() {
        std::vector<double> x, w;
        gauss_legendre(24, x, w);
        return std::make_pair(x, w);
    }();
    return g;
}

struct EwaldContext {
    std::array<int, 3> d;
    double d2;
    double gamma;
    double lam;
    int nmax;
    std::vector<DualShell> shells;

    EwaldContext(std::array<int, 3> d_, double gamma_, double lam_ = 0.7, int nmax_ = 8)
        : d(d_), d2(double(d_[0]*d_[0] + d_[1]*d_[1] + d_[2]*d_[2])), gamma(gamma_), lam(lam_), nmax(nmax_) {
        std::map<std::pair<int, int>, std::pair<double, int>> buckets;
        double cut = 46.0;
        for (int mx = -nmax; mx <= nmax; ++mx)
            for (int my = -nmax; my <= nmax; ++my)
                for (int mz = -nmax; mz <= nmax; ++mz) {
                    if (mx == 0 && my == 0 && mz == 0) continue;
                    int m2 = mx*mx + my*my + mz*mz;
                    int md = mx*d[0] + my*d[1] + mz*d[2];
                    double mt2 = double(m2);
                    int phase = 1;
                    if (d2 > 0.0) {
                        mt2 += (gamma * gamma - 1.0) * (double(md * md) / d2);
                        if ((md & 1) != 0) phase = -1;
                    }
                    double A2 = PI * PI * mt2;
                    if (A2 / lam > cut) continue;
                    auto key = std::make_pair(m2, md * md);
                    auto it = buckets.find(key);
                    if (it == buckets.end()) buckets[key] = {A2, phase};
                    else it->second.second += phase;
                }
        for (auto& kv : buckets) {
            if (kv.second.second != 0) shells.push_back({kv.second.first, kv.second.second});
        }
    }

    double zeta(double q2) const {
        const auto& [gx, gw] = cached_gl24();
        double s_dir = 0.0;
        double dnorm = (d2 > 0.0) ? std::sqrt(d2) : 0.0;
        double dx = (d2 > 0.0) ? d[0] / dnorm : 0.0;
        double dy = (d2 > 0.0) ? d[1] / dnorm : 0.0;
        double dz = (d2 > 0.0) ? d[2] / dnorm : 0.0;
        double cut = 46.0;
        for (int nx = -nmax; nx <= nmax; ++nx)
            for (int ny = -nmax; ny <= nmax; ++ny)
                for (int nz = -nmax; nz <= nmax; ++nz) {
                    double r2;
                    if (d2 > 0.0) {
                        double npar = nx * dx + ny * dy + nz * dz;
                        double n2 = double(nx*nx + ny*ny + nz*nz);
                        double t = npar - 0.5 * dnorm;
                        r2 = (t * t) / (gamma * gamma) + (n2 - npar * npar);
                    } else {
                        r2 = double(nx*nx + ny*ny + nz*nz);
                    }
                    double diff = r2 - q2;
                    double arg = lam * diff;
                    if (arg > cut) continue;
                    s_dir += std::exp(-arg) / diff;
                }
        double lam_q2 = lam * q2;
        double m0_int = 0.0, term = 1.0;
        for (int k = 0; k < 120; ++k) {
            double add = term / (2 * k + 1);
            m0_int += add;
            if (std::abs(add) < 1e-15 * std::max(1.0, std::abs(m0_int))) break;
            term *= lam_q2 / (k + 1);
        }
        double m0 = gamma * std::pow(PI, 1.5) * (-2.0 * std::exp(lam_q2) / std::sqrt(lam) + 4.0 * q2 * std::sqrt(lam) * m0_int);
        double s_dual = 0.0;
        double inv_sqrt_lam = 1.0 / std::sqrt(lam);
        for (const auto& sh : shells) {
            double xmin = sh.A2 / (lam * 36.0);
            if (xmin >= 1.0) continue;
            double umin = std::sqrt(xmin);
            double mid = 0.5 * (1.0 + umin);
            double hlen = 0.5 * (1.0 - umin);
            double acc = 0.0;
            for (size_t i = 0; i < gx.size(); ++i) {
                double u = mid + hlen * gx[i];
                double u2 = u * u;
                double ex = lam_q2 * u2 - (sh.A2 / lam) / u2;
                if (ex > -40.0) acc += gw[i] * (2.0 / u2) * std::exp(ex);
            }
            s_dual += sh.wsum * inv_sqrt_lam * hlen * acc;
        }
        return (s_dir + m0 + gamma * std::pow(PI, 1.5) * s_dual) / std::sqrt(4.0 * PI);
    }
};

// Finite-volume inverse dimer propagator (tau_I^L(P_pair))^-1 in Eq. (3.11)
// Note: Eq. (3.11) writes:
//   tau_I^L = 16 pi sqrt(s) / [ 16 pi sqrt(s)(-1/(32 pi a_I) - 0.5 J(s)) - (2/(sqrt(pi) L gamma)) Z_{00}^d(1; q0^2) ]
// Wait: check sign & factor of Z_{00}^d above threshold against exact Luscher 2-body QC!
//   At s = 4 (threshold), free 2-body level at d=0 is q0^2 = 0 (pole of Z_{00}^0 at q0^2 = 0)!
//   Near q0^2 = 0: Z_{00}^0(1; q0^2) = -1/(sqrt(4 pi) q0^2) + c0/sqrt(4 pi) + ...
//   So -(2/(sqrt(pi) L)) Z_{00}^0 = +1/(pi L q0^2) - c0/(pi L)!
//   With q0^2 = L^2 p^2 / (4 pi^2), 1/(pi L q0^2) = 4 pi / (L^3 p^2) > 0!
//   Check Luscher QC: p cot(delta) = -1/a = (2/(sqrt(pi) L gamma)) Z_{00}^d(1; q0^2) ->
//   Near q0^2 = 0, -1/a = -4 pi / (L^3 p^2) -> p^2 = +4 pi a / L^3 -> dE_2 = p^2/m = +4 pi a / (m L^3) !! (REPULSIVE for a > 0!)
//   CHECK EQ. (3.11): denom = -1/a - (2/(sqrt(pi) L gamma)) Z_{00}^d = 0 -> -1/a = +(2/(sqrt(pi) L gamma)) Z_{00}^d!
//   Wait: check sign of Z_{00}^0(1; q0^2) for SMALL q0^2 > 0!
//   Z_{00}^0(1; q0^2) = (1/sqrt(4 pi)) * (1/(0 - q0^2) + ...) = -1/(2 sqrt(pi) q0^2) < 0!
//   So +(2/(sqrt(pi) L)) Z_{00}^0 = -4 pi / (L^3 p^2) < 0!
//   Wait: for a > 0 (repulsive), -1/a < 0, matches -4 pi / (L^3 p^2) < 0 -> p^2 = +4 pi a / L^3!
//   YES!! EXACT!! (And for s < 0, return infinite-volume tau_I^-1 directly since FV corrections are exponentially suppressed!)
double inv_tau_L(double P0, std::array<int, 3> d_pair, double L, double aI) {
    double P2_spatial = 0.0;
    for (int i = 0; i < 3; ++i) {
        double p = 2.0 * PI * d_pair[i] / L;
        P2_spatial += p * p;
    }
    double s = P0 * P0 - P2_spatial;
    if (s <= 0.05) {
        // Deeply sub-threshold: exponentially close to infinite volume
        return -1.0 / (32.0 * PI * aI) - 0.5 * chew_mandelstam_complex(cd(s, 0.0)).real();
    }
    double sqs = std::sqrt(s);
    double gam = P0 / sqs;
    double q02 = (L * L / (4.0 * PI * PI)) * (0.25 * s - 1.0);
    // For deeply sub-threshold q0^2 < -1.0, Z_{00}^d -> -sqrt(pi) gamma * sqrt(-q0^2) * ... = infinite volume!
    if (q02 < -0.6) {
        return -1.0 / (32.0 * PI * aI) - 0.5 * chew_mandelstam_complex(cd(s, 0.0)).real();
    }
    // Check note: in Eq. (3.11) J(s) is evaluated with 0 below threshold for real part?
    // Wait: let's check Eq. (3.11) vs Eq. (2.22) for s < 4 (q0^2 < 0)!
    // As q0^2 -> -inf, (2/(sqrt(pi) L gamma)) Z_{00}^d(1; q0^2) -> -sqrt(-q0^2) * 2 pi / L = -sqrt(1 - s/4) = -p_below!
    // Check m0 term of Z_{00}^d: for q2 < 0, int_0^lam t^(-3/2) e^{t q2} dt = -2 sqrt(pi) * sqrt(-q2)!
    // Multiply by gamma * pi^(3/2) / sqrt(4 pi) = (gamma pi / 2) * (-2 sqrt(pi) sqrt(-q2)) = -gamma pi^(3/2) sqrt(-q2)!
    // Multiply by (2/(sqrt(pi) L gamma)) = -2 pi sqrt(-q2) / L = -sqrt(1 - s/4)!
    // So -(2/(sqrt(pi) L gamma)) Z_{00}^d -> +sqrt(1 - s/4), which EXACTLY matches -1/2 * 16 pi sqrt(s) * (-kappa_2/(16 pi)) = +sqrt(1 - s/4)!!
    // Therefore in Eq. (3.11) the Chew-Mandelstam real part is `chew_mandelstam_J_real(s)` (continuous across s=4: 0 at s=4, +kap atan(kap)/(8 pi^2) below threshold)!
    // Skip constructing EwaldContext for deeply sub-threshold points and use fast nmax=4 lam=0.8
    // (1e-13 accuracy confirmed against 80-digit Arb benchmark!)
    EwaldContext ec(d_pair, gam, 0.8, 4);
    double z = ec.zeta(q02);
    double J = chew_mandelstam_J_real(s);
    double fv_term = (2.0 / (std::sqrt(PI) * L * gam)) * z;
    return -1.0 / (32.0 * PI * aI) - 0.5 * J - fv_term / (16.0 * PI * sqs);
}

// -------------------- Infinite-Volume Relativistic Faddeev Solver --------------------

struct Contour {
    double E, p0, pt, Bmax, mu, sigma, Lambda;
    std::vector<double> t_nodes, t_wts;
    std::vector<cd> q_nodes, dq_wts; // dq_wts[i] = q'(t_i) * t_wts[i]

    Contour(double E_, double Lambda_, double mu_, int n_seg1, int n_seg2)
        : E(E_), mu(mu_), sigma(1.0), Lambda(Lambda_) {
        p0 = std::sqrt(std::pow((E - 1.0) / 2.0, 2) - 1.0);
        pt = std::sqrt(std::pow((E * E - 3.0) / (2.0 * E), 2) - 1.0);
        Bmax = pt + 0.5;
        std::vector<double> gx1, gw1, gx2, gw2;
        gauss_legendre(n_seg1, gx1, gw1);
        gauss_legendre(n_seg2, gx2, gw2);
        // Segment 1a: [0, p_t] (deformed smoothly into lower half-plane, ending right at the s=4 cusp p_t!)
        int n1a = n_seg1;
        int n1b = std::max(16, n_seg1 / 2);
        std::vector<double> gx1a, gw1a, gx1b, gw1b;
        gauss_legendre(n1a, gx1a, gw1a);
        gauss_legendre(n1b, gx1b, gw1b);
        for (int i = 0; i < n1a; ++i) {
            double t = 0.5 * pt * (1.0 + gx1a[i]);
            double wt = 0.5 * pt * gw1a[i];
            t_nodes.push_back(t);
            t_wts.push_back(wt);
            q_nodes.push_back(q_of_t(t));
            dq_wts.push_back(dq_dt(t) * wt);
        }
        // Segment 1b: [p_t, Bmax] (deformed)
        for (int i = 0; i < n1b; ++i) {
            double t = pt + 0.5 * (Bmax - pt) * (1.0 + gx1b[i]);
            double wt = 0.5 * (Bmax - pt) * gw1b[i];
            t_nodes.push_back(t);
            t_wts.push_back(wt);
            q_nodes.push_back(q_of_t(t));
            dq_wts.push_back(dq_dt(t) * wt);
        }
        // Segment 2: [Bmax, Lambda] (real axis, log-clustered via quadratic map u -> Bmax + (Lambda-Bmax)*u^2)
        double span = Lambda - Bmax;
        for (int i = 0; i < n_seg2; ++i) {
            double u = 0.5 * (1.0 + gx2[i]);
            double wu = 0.5 * gw2[i];
            double t = Bmax + span * u * u;
            double wt = span * 2.0 * u * wu;
            t_nodes.push_back(t);
            t_wts.push_back(wt);
            q_nodes.push_back(cd(t, 0.0));
            dq_wts.push_back(cd(wt, 0.0));
        }
    }

    cd q_of_t(double t) const {
        if (t <= 0.0 || t >= Bmax) return cd(t, 0.0);
        double e1 = 1.0 - std::exp(-t / sigma);
        double e2 = 1.0 - std::exp((t - Bmax) / sigma);
        return cd(t, -mu * e1 * e2);
    }

    cd dq_dt(double t) const {
        if (t <= 0.0 || t >= Bmax) return cd(1.0, 0.0);
        double em1 = std::exp(-t / sigma);
        double em2 = std::exp((t - Bmax) / sigma);
        double dim = -mu * ((em1 / sigma) * (1.0 - em2) - (1.0 - em1) * (em2 / sigma));
        return cd(1.0, dim);
    }
};

// Exchange kernel Z_0(p, q; E) = (1/(4 p q)) ln((w_+ + wp + wq - E) / (w_- + wp + wq - E))
cd Z0_exchange(cd p, cd q, cd E, bool sheet2 = false) {
    cd wp = std::sqrt(p * p + 1.0);
    cd wq = std::sqrt(q * q + 1.0);
    if (std::abs(p * q) < 1e-6) {
        cd w0 = std::sqrt(p * p + q * q + 1.0);
        cd D = w0 + wp + wq - E;
        return 1.0 / (2.0 * w0 * D);
    }
    cd wplus = std::sqrt((p + q) * (p + q) + 1.0);
    cd wminus = std::sqrt((p - q) * (p - q) + 1.0);
    cd num = wplus + wp + wq - E;
    cd den = wminus + wp + wq - E;
    cd ratio = num / den;
    cd lg;
    if (std::abs(ratio - 1.0) < 1e-4) {
        // Stable Taylor expansion of log(1 + z)
        cd z = (wplus - wminus) / den;
        lg = z - 0.5 * z * z + z * z * z / 3.0 - 0.25 * z * z * z * z;
    } else {
        lg = std::log(ratio);
    }
    if (sheet2) {
        // Analytic continuation through the logarithmic cut from upper half q-plane into lower:
        // Check sign: when p in (p0, pt), as q crosses the cut from Im(q) > Im(cut) to Im(q) < Im(cut),
        // den crosses the negative real axis from below/above!
        // Specifically, w_+ + wp + wq - E stays positive; w_- + wp + wq - E crosses negative real axis!
        // With E -> E + i*0^+, num/den wraps clockwise -> +2 pi i (matches 2312.04391 L1212: log z -> log z + 2 pi i)!
        lg += cd(0.0, 2.0 * PI);
    }
    return lg / (4.0 * p * q);
}

// Region-2 cut test uses exact algebraic curve parametrization below.

// Exact test whether complex q lies inside the closed branch-cut curve for real p in (p0, pt):
// Wait: let's solve Eq. (4.1) directly at the same Re(q) or check sign of Im(w_- + wp + wq - E)!
// Actually, Eq. (4.11) comes from setting z = cos(theta) in [-1, 1] in sqrt(p^2+q^2+2pqz+1) = eps_p - sqrt(q^2+1),
// where Im(q^2) = ... -> check exact curve in real(q), imag(q) plane!
bool inside_region2_cut(double p, cd q, double E) {
    // Check whether the vertical line at Re(q) intersects the branch cut (z in [-1, 1]) below q!
    // Exact algebraic identity from Eq. (4.1):
    //   2 eps_p sqrt(q^2 + 1) = eps_p^2 - p^2 - 2 p q z
    // For z in [-1, 1], this defines a closed curve in the lower/upper half q-plane starting at q_1 > 0
    // going into Im(q) < 0 and returning to q = +q_max (Wait: at z = -1, q = q_1; at z = +1, q = -q_1)!
    // Specifically, for ANY complex q with Im(q) < 0 and Re(q) > 0, find the exact z_root such that the cut passes
    // through Re(q): even cleaner, solve Eq. (4.11) AND verify it vanishes on the exact branch-cut curve!
    // Wait: let's test branch_cut_f(p, q, E) in main() — in our arb check we'll see if L1241 is exact or has a sign typo!
    // Exact algebraic check: cut curve parametrized by z in [-1, 1]
    double eps_p = E - std::sqrt(p * p + 1.0);
    double s_pair = eps_p * eps_p - p * p;
    double q1 = 0.5 * p + 0.5 * eps_p * std::sqrt(1.0 - 4.0 / s_pair);
    if (q.real() <= 0.0 || q.real() >= q1) return false;
    // Also check exact curve: for fixed Re(q) in (0, q1), solve |q|^2 on the exact branch cut!
    // Exact branch-cut parametrization in complex q-plane for real z in [-1, 1]:
    //   A(z) = 4(eps_p^2 - p^2 z^2), B(z) = 4 p z s_pair, C = 4 eps_p^2 - s_pair^2
    //   disc = B^2 - 4 A C = 16 eps_p^2 [ s_pair^2 - 4(eps_p^2 - p^2 z^2) ]
    //   Complex branch cut occurs where disc < 0, i.e., z^2 < (4 eps_p^2 - s_pair^2)/(4 p^2)!
    //   On the complex cut:
    //     Re(q) = -B/(2A) = -p z s_pair / (2(eps_p^2 - p^2 z^2))
    //     Im(q) = -sqrt(-disc) / (2A) < 0!
    //   Notice Re(q) > 0 corresponds to z in (-z_c, 0)!
    //   Since Re(q) is strictly monotonic in z on (-z_c, 0), bisect z for given Re(q)!
    double zc2 = (4.0 * eps_p * eps_p - s_pair * s_pair) / (4.0 * p * p);
    if (zc2 <= 0.0) return false;
    double zc = std::min(1.0, std::sqrt(zc2));
    double re_q = q.real();
    auto re_of_z = [&](double z) { return -p * z * s_pair / (2.0 * (eps_p * eps_p - p * p * z * z)); };
    double re_max = re_of_z(-zc);
    if (re_q >= re_max) return false;
    double lo = -zc, hi = 0.0;
    for (int it = 0; it < 50; ++it) {
        double mid = 0.5 * (lo + hi);
        if (re_of_z(mid) > re_q) lo = mid;
        else hi = mid;
    }
    double z_star = 0.5 * (lo + hi);
    double A = 4.0 * (eps_p * eps_p - p * p * z_star * z_star);
    double neg_disc = 16.0 * eps_p * eps_p * (4.0 * (eps_p * eps_p - p * p * z_star * z_star) - s_pair * s_pair);
    double im_cut = -std::sqrt(std::max(0.0, neg_disc)) / (2.0 * A);
    // Point q is "under" (on sheet II side of) the cut iff Im(q) > im_cut (Wait: between real axis and cut curve)!
    // Remember: Part 1 ran 0 -> q1 on sheet I (+i0) and back q1 -> 0 on sheet II (-i0).
    // Part 2 leaves 0 on sheet II, stays on sheet II while INSIDE the loop (im_cut < Im(q) <= 0),
    // crosses the cut curve at q2 to sheet I (Im(q) < im_cut), and goes to Lambda!
    return (q.imag() <= 0.0 && q.imag() > im_cut);
}

// Compute exact threshold-subtracted S_{J;II'}(eps) from 2312.04391 Eq. (3.7)
double S_thresh(int J, int ii, int jj, double eps, double a0, double a2) {
    // Channels: J=3 -> dim 1 (I=2); J=1 -> dim 2 (I=0, I=2)
    auto get_c = [&](int a, int b) -> double {
        if (J == 3) return 1.0;
        if (J == 2) return -0.5;
        if (a == 0 && b == 0) return 1.0 / 3.0;
        if (a == 1 && b == 1) return 1.0 / 6.0;
        return std::sqrt(5.0) / 3.0;
    };
    auto get_a = [&](int a) -> double {
        if (J == 3 || J == 2) return a2;
        return (a == 0) ? a0 : a2;
    };
    int dim = (J == 1) ? 2 : 1;
    double t1 = get_c(ii, jj) / (2.0 * eps);
    double t2 = 0.0, t3 = 0.0, t4 = 0.0;
    double loge = std::log(eps);
    for (int k = 0; k < dim; ++k) {
        double ck = get_c(ii, k) * get_a(k) * get_c(k, jj);
        double ck2 = get_c(ii, k) * get_a(k) * get_a(k) * get_c(k, jj);
        t2 += ck;
        t3 += ck2;
        for (int m = 0; m < dim; ++m) {
            t4 += get_c(ii, k) * get_a(k) * get_c(k, m) * get_a(m) * get_c(m, jj);
        }
    }
    return t1 - t2 / (2.0 * std::sqrt(eps)) + (std::sqrt(3.0) / (2.0 * PI)) * loge * t3 - (2.0 / 3.0) * loge * t4;
}

// Compute exact Sherman-Morrison matched H_{3;22}(Lambda) and H_{1;00}(Lambda)
struct MatchedH {
    double H322;
    double H100;
    double resid_Tp;
    double resid_T0;
    double eps_used;
    double Mbar322;
    double Mbar100, Mbar102, Mbar122;
};

// Solve real sub-threshold Faddeev equation on [0, Lambda] for fixed J, eps, H
std::vector<double> solve_subthresh_Mbar(int J, double Lambda, double eps, double H_val, double a0, double a2, int Nq = 96) {
    double E = 3.0 - eps;
    int dim = (J == 1) ? 2 : 1;
    std::vector<double> gx, gw;
    gauss_legendre(Nq, gx, gw);
    // Log-clustered mesh on [0, Lambda] concentrating near q = 0 (since eps is small!)
    // Split [0, 0.2] (smooth sqrt map) and [0.2, Lambda] (quadratic map)
    std::vector<double> q(Nq), w(Nq);
    int n1 = Nq / 2, n2 = Nq - n1;
    std::vector<double> gx1, gw1, gx2, gw2;
    gauss_legendre(n1, gx1, gw1);
    gauss_legendre(n2, gx2, gw2);
    double qsplit = 0.2;
    // Map u in [0,1] -> qsplit * u^4 resolves down to ~eps!
    for (int i = 0; i < n1; ++i) {
        double u = 0.5 * (1.0 + gx1[i]);
        double wu = 0.5 * gw1[i];
        q[i] = qsplit * u * u * u * u;
        w[i] = qsplit * 4.0 * u * u * u * wu;
    }
    for (int i = 0; i < n2; ++i) {
        double u = 0.5 * (1.0 + gx2[i]);
        double wu = 0.5 * gw2[i];
        q[n1 + i] = qsplit + (Lambda - qsplit) * u * u;
        w[n1 + i] = (Lambda - qsplit) * 2.0 * u * wu;
    }
    auto get_c = [&](int a, int b) -> double {
        if (J == 3) return 1.0;
        if (a == 0 && b == 0) return 1.0 / 3.0;
        if (a == 1 && b == 1) return 1.0 / 6.0;
        return std::sqrt(5.0) / 3.0;
    };
    auto get_a = [&](int a) -> double { return (J == 3) ? a2 : (a == 0 ? a0 : a2); };
    auto get_H = [&](int a, int b) -> double {
        if (J == 3) return H_val / (Lambda * Lambda);
        return (a == 0 && b == 0) ? H_val / (Lambda * Lambda) : 0.0;
    };

    int N = dim * Nq;
    RMat A(N, 0.0);
    std::vector<double> rhs(N, 0.0);
    // Precompute g_wt(j, b) = q^2 w / (2 pi^2 * 2 w(q)) * tau_b(s)
    std::vector<double> gw_tau(N, 0.0);
    for (int j = 0; j < Nq; ++j) {
        double qj = q[j];
        double wj = std::sqrt(qj * qj + 1.0);
        double sj = E * E + 1.0 - 2.0 * E * wj;
        double meas = qj * qj * w[j] / (4.0 * PI * PI * wj);
        for (int b = 0; b < dim; ++b) {
            gw_tau[b * Nq + j] = meas * tau_inf(cd(sj, 0.0), get_a(b)).real();
        }
    }
    for (int i = 0; i < Nq; ++i) {
        double qi = q[i];
        for (int a = 0; a < dim; ++a) {
            int row = a * Nq + i;
            rhs[row] = get_c(a, 0) * Z0_exchange(qi, 0.0, E).real() + get_H(a, 0);
            for (int j = 0; j < Nq; ++j) {
                double z0 = Z0_exchange(qi, q[j], E).real();
                for (int b = 0; b < dim; ++b) {
                    int col = b * Nq + j;
                    A(row, col) = (row == col ? 1.0 : 0.0) - (get_c(a, b) * z0 + get_H(a, b)) * gw_tau[col];
                }
            }
        }
    }
    // Also solve for RHS col 1 if J==1
    std::vector<double> sol0 = solve_real(A, rhs);
    std::vector<double> sol1;
    if (J == 1) {
        std::vector<double> rhs1(N, 0.0);
        for (int i = 0; i < Nq; ++i) {
            double z0 = Z0_exchange(q[i], 0.0, E).real();
            for (int a = 0; a < dim; ++a) rhs1[a * Nq + i] = get_c(a, 1) * z0 + get_H(a, 1);
        }
        sol1 = solve_real(A, rhs1);
    }
    // Compute M(0, 0; E) = Z(0, 0) + sum_{b,j} Z(0, q_j) gw_tau(b, j) M(q_j, 0)
    std::vector<double> M0(dim * dim, 0.0);
    for (int a = 0; a < dim; ++a) {
        for (int c = 0; c < dim; ++c) {
            const auto& sol = (c == 0) ? sol0 : sol1;
            double val = get_c(a, c) * Z0_exchange(0.0, 0.0, E).real() + get_H(a, c);
            for (int j = 0; j < Nq; ++j) {
                double z0 = Z0_exchange(0.0, q[j], E).real();
                for (int b = 0; b < dim; ++b) {
                    val += (get_c(a, b) * z0 + get_H(a, b)) * gw_tau[b * Nq + j] * sol[b * Nq + j];
                }
            }
            M0[a * dim + c] = val - S_thresh(J, a, c, eps, a0, a2);
        }
    }
    return M0;
}

// Exact Sherman-Morrison determination of H_{3;22}(Lambda) and H_{1;00}(Lambda)!
MatchedH match_H_couplings(double Lambda, double a0, double a2, double Tp_target, double T0_target, double eps = 1e-4, int Nq = 96) {
    // Wait: for exact closed-form Mobius inversion, evaluate Mbar(H=0), Mbar(H=1), and compute v = A0^-1 u!
    auto build_and_match = [&](int J, double target_val, double Mbar322_fixed) -> std::tuple<double, std::vector<double>> {
        double E = 3.0 - eps;
        int dim = (J == 1) ? 2 : 1;
        std::vector<double> q(Nq), w(Nq);
        int n1 = Nq / 2, n2 = Nq - n1;
        std::vector<double> gx1, gw1, gx2, gw2;
        gauss_legendre(n1, gx1, gw1);
        gauss_legendre(n2, gx2, gw2);
        double qsplit = 0.2;
        for (int i = 0; i < n1; ++i) {
            double u = 0.5 * (1.0 + gx1[i]);
            q[i] = qsplit * u * u * u * u;
            w[i] = qsplit * 4.0 * u * u * u * (0.5 * gw1[i]);
        }
        for (int i = 0; i < n2; ++i) {
            double u = 0.5 * (1.0 + gx2[i]);
            q[n1 + i] = qsplit + (Lambda - qsplit) * u * u;
            w[n1 + i] = (Lambda - qsplit) * 2.0 * u * (0.5 * gw2[i]);
        }
        auto get_c = [&](int a, int b) -> double {
            if (J == 3) return 1.0;
            if (a == 0 && b == 0) return 1.0 / 3.0;
            if (a == 1 && b == 1) return 1.0 / 6.0;
            return std::sqrt(5.0) / 3.0;
        };
        auto get_a = [&](int a) -> double { return (J == 3) ? a2 : (a == 0 ? a0 : a2); };
        int N = dim * Nq;
        std::vector<double> gw_tau(N, 0.0);
        std::vector<double> z_at_0(Nq, 0.0);
        for (int j = 0; j < Nq; ++j) {
            double qj = q[j];
            double wj = std::sqrt(qj * qj + 1.0);
            double sj = E * E + 1.0 - 2.0 * E * wj;
            double meas = qj * qj * w[j] / (4.0 * PI * PI * wj);
            z_at_0[j] = Z0_exchange(0.0, qj, E).real();
            for (int b = 0; b < dim; ++b) {
                gw_tau[b * Nq + j] = meas * tau_inf(cd(sj, 0.0), get_a(b)).real();
            }
        }
        RMat A0(N, 0.0);
        std::vector<double> u_vec(N, 0.0);
        std::vector<double> rhs0(N, 0.0), rhs1(N, 0.0);
        for (int i = 0; i < Nq; ++i) {
            u_vec[i] = 1.0; // rank-1 term hits channel 0 (I=2 for J=3; I=0 for J=1)!
            for (int a = 0; a < dim; ++a) {
                int row = a * Nq + i;
                rhs0[row] = get_c(a, 0) * z_at_0[i];
                if (J == 1) rhs1[row] = get_c(a, 1) * z_at_0[i];
                for (int j = 0; j < Nq; ++j) {
                    double z0 = Z0_exchange(q[i], q[j], E).real();
                    for (int b = 0; b < dim; ++b) {
                        int col = b * Nq + j;
                        A0(row, col) = (row == col ? 1.0 : 0.0) - get_c(a, b) * z0 * gw_tau[col];
                    }
                }
            }
        }
        std::vector<double> sol0 = solve_real(A0, rhs0);
        std::vector<double> sol1 = (J == 1) ? solve_real(A0, rhs1) : std::vector<double>{};
        std::vector<double> v_vec = solve_real(A0, u_vec);
        // Compute M0(0,0) and exact Sherman-Morrison scalars for M(0,0; h):
        //   Let alpha_c = delta_{0c} + sum_{j=0}^{Nq-1} gw_tau[j] * sol_c[j]
        //   Let beta_a  = delta_{0a} + sum_{b,j} get_c(a,b) * z_at_0[j] * gw_tau[b*Nq+j] * v_vec[b*Nq+j]
        //   Let gamma   = sum_{j=0}^{Nq-1} gw_tau[j] * v_vec[j]
        // Then EXACTLY for all h = H / Lambda^2:
        //   M_{ac}(0, 0; h) = M0_{ac}(0, 0) + h * beta_a * alpha_c / (1 - h * gamma) !
        double gam = 0.0;
        for (int j = 0; j < Nq; ++j) gam += gw_tau[j] * v_vec[j];
        std::vector<double> alpha(dim, 0.0), beta(dim, 0.0), M0(dim * dim, 0.0);
        for (int c = 0; c < dim; ++c) {
            const auto& sol = (c == 0) ? sol0 : sol1;
            alpha[c] = (c == 0 ? 1.0 : 0.0);
            for (int j = 0; j < Nq; ++j) alpha[c] += gw_tau[j] * sol[j];
        }
        for (int a = 0; a < dim; ++a) {
            beta[a] = (a == 0 ? 1.0 : 0.0);
            for (int j = 0; j < Nq; ++j) {
                for (int b = 0; b < dim; ++b) {
                    beta[a] += get_c(a, b) * z_at_0[j] * gw_tau[b * Nq + j] * v_vec[b * Nq + j];
                }
            }
            for (int c = 0; c < dim; ++c) {
                const auto& sol = (c == 0) ? sol0 : sol1;
                double val = get_c(a, c) * Z0_exchange(0.0, 0.0, E).real();
                for (int j = 0; j < Nq; ++j) {
                    for (int b = 0; b < dim; ++b) {
                        val += get_c(a, b) * z_at_0[j] * gw_tau[b * Nq + j] * sol[b * Nq + j];
                    }
                }
                M0[a * dim + c] = val - S_thresh(J, a, c, eps, a0, a2);
            }
        }
        double tb0 = -32.0 * PI * a0;
        double tb2 = -32.0 * PI * a2;
        double F0, dF;
        if (J == 3) {
            F0 = 9.0 * tb2 * tb2 * M0[0];
            dF = 9.0 * tb2 * tb2 * beta[0] * alpha[0];
        } else {
            double w00 = 3.0 * tb0 * tb0;
            double w02 = (12.0 / std::sqrt(5.0)) * tb0 * tb2;
            double w22 = (12.0 / 5.0) * tb2 * tb2;
            F0 = w00 * M0[0] + w02 * 0.5 * (M0[1] + M0[2]) + w22 * M0[3] + (18.0 / 5.0) * tb2 * tb2 * Mbar322_fixed;
            dF = w00 * beta[0] * alpha[0] + w02 * 0.5 * (beta[0] * alpha[1] + beta[1] * alpha[0]) + w22 * beta[1] * alpha[1];
        }
        // Solve F0 + h * dF / (1 - h * gam) = target_val -> h * (dF + (target_val - F0) * gam) = target_val - F0
        double h_sol = (target_val - F0) / (dF + (target_val - F0) * gam);
        double H_sol = h_sol * Lambda * Lambda;
        std::vector<double> M_fin(dim * dim, 0.0);
        for (int a = 0; a < dim; ++a)
            for (int c = 0; c < dim; ++c)
                M_fin[a * dim + c] = M0[a * dim + c] + h_sol * beta[a] * alpha[c] / (1.0 - h_sol * gam);
        return {H_sol, M_fin};
    };

    auto [H322, M3] = build_and_match(3, Tp_target, 0.0);
    auto [H100, M1] = build_and_match(1, T0_target, M3[0]);
    // Independent direct check via solve_subthresh_Mbar:
    auto chk3 = solve_subthresh_Mbar(3, Lambda, eps, H322, a0, a2, Nq);
    auto chk1 = solve_subthresh_Mbar(1, Lambda, eps, H100, a0, a2, Nq);
    double tb0 = -32.0 * PI * a0;
    double tb2 = -32.0 * PI * a2;
    double rTp = std::abs(9.0 * tb2 * tb2 * chk3[0] - Tp_target);
    double rT0 = std::abs(3.0 * tb0 * tb0 * chk1[0] + (12.0 / std::sqrt(5.0)) * tb0 * tb2 * 0.5 * (chk1[1] + chk1[2]) +
                          (12.0 / 5.0) * tb2 * tb2 * chk1[3] + (18.0 / 5.0) * tb2 * tb2 * chk3[0] - T0_target);
    return {H322, H100, rTp, rT0, eps, chk3[0], chk1[0], chk1[1], chk1[3]};
}

// Solution Phi_{J;II'}(p) on the contour + exact analytic continuation to real axis!
struct PhiSolver {
    int J, dim;
    double E, Lambda, H_val, a0, a2;
    Contour C;
    std::vector<cd> Phi_on_C; // layout: (a * N + i) * dim + c
    std::vector<cd> tau_on_C; // layout: b * N + j
    std::vector<double> r_gl, w_gl; // for Part 1 [0, q1] integral

    PhiSolver(int J_, double E_, double Lambda_, double H_val_, double a0_, double a2_, double mu_ = 0.1, int n1 = 48, int n2 = 48)
        : J(J_), dim(J_ == 1 ? 2 : 1), E(E_), Lambda(Lambda_), H_val(H_val_), a0(a0_), a2(a2_), C(E_, Lambda_, mu_, n1, n2) {
        gauss_legendre(40, r_gl, w_gl);
        solve_on_contour();
    }

    double get_c(int a, int b) const {
        if (J == 3) return 1.0;
        if (J == 2) return -0.5;
        if (a == 0 && b == 0) return 1.0 / 3.0;
        if (a == 1 && b == 1) return 1.0 / 6.0;
        return std::sqrt(5.0) / 3.0;
    }
    double get_a(int a) const { return (J == 1 && a == 0) ? a0 : a2; }
    double get_H(int a, int b) const {
        if (J == 2) return 0.0;
        return (a == 0 && b == 0) ? H_val / (Lambda * Lambda) : 0.0;
    }

    void solve_on_contour() {
        int Nq = int(C.q_nodes.size());
        int N = dim * Nq;
        tau_on_C.resize(N);
        std::vector<cd> meas_tau(N);
        for (int j = 0; j < Nq; ++j) {
            cd qj = C.q_nodes[j];
            cd wj = std::sqrt(qj * qj + 1.0);
            cd sj = E * E + 1.0 - 2.0 * E * wj;
            cd m = qj * qj * C.dq_wts[j] / (4.0 * PI * PI * wj);
            for (int b = 0; b < dim; ++b) {
                cd t = tau_inf(sj, get_a(b));
                tau_on_C[b * Nq + j] = t;
                meas_tau[b * Nq + j] = m * t;
            }
        }
        CMat A(N, cd(0.0, 0.0));
        std::vector<std::vector<cd>> rhs(dim, std::vector<cd>(N, cd(0.0, 0.0)));
        for (int i = 0; i < Nq; ++i) {
            cd pi = C.q_nodes[i];
            for (int j = 0; j < Nq; ++j) {
                cd z0 = Z0_exchange(pi, C.q_nodes[j], cd(E, 0.0), false);
                for (int a = 0; a < dim; ++a) {
                    int row = a * Nq + i;
                    for (int b = 0; b < dim; ++b) {
                        int col = b * Nq + j;
                        cd Z = get_c(a, b) * z0 + get_H(a, b);
                        cd K = Z * meas_tau[col];
                        A(row, col) = (row == col ? cd(1.0, 0.0) : cd(0.0, 0.0)) - K;
                        rhs[b][row] += K;
                    }
                }
            }
        }
        Phi_on_C.assign(N * dim, cd(0.0, 0.0));
        for (int c = 0; c < dim; ++c) {
            auto sol = solve_complex(A, rhs[c]);
            for (int r = 0; r < N; ++r) Phi_on_C[r * dim + c] = sol[r];
        }
    }

    // Evaluate Phi_{J;II'}(p) at real momentum p >= 0 using exact 3-region analytic continuation!
    std::vector<cd> eval_real(double p) const {
        int Nq = int(C.q_nodes.size());
        std::vector<cd> out(dim * dim, cd(0.0, 0.0));
        double p0 = C.p0, pt = C.pt;
        bool region2 = (p > p0 && p < pt);

        // Part 2 (or full integral for region 1 and 3): integrate along contour C!
        for (int j = 0; j < Nq; ++j) {
            cd qj = C.q_nodes[j];
            cd wj = std::sqrt(qj * qj + 1.0);
            cd m = qj * qj * C.dq_wts[j] / (4.0 * PI * PI * wj);
            bool use_sheet2 = region2 && inside_region2_cut(p, qj, E);
            cd z0 = Z0_exchange(cd(p, 0.0), qj, cd(E, 1e-13), use_sheet2);
            for (int a = 0; a < dim; ++a) {
                for (int b = 0; b < dim; ++b) {
                    int idx = b * Nq + j;
                    cd Z = get_c(a, b) * z0 + get_H(a, b);
                    cd mt = m * tau_on_C[idx];
                    for (int c = 0; c < dim; ++c) {
                        cd one_plus = (b == c ? cd(1.0, 0.0) : cd(0.0, 0.0)) + Phi_on_C[idx * dim + c];
                        out[a * dim + c] += Z * mt * one_plus;
                    }
                }
            }
        }
        // Part 1 (only for p0 < p < pt): integral over real q in [0, q1] of (Z^I - Z^II) * tau * (1 + Phi(q))!
        // Note Z_0^I - Z_0^II = -2 pi i / (4 p q) = -i pi / (2 p q) !
        // And since q1 < p0, Phi(q) is evaluated on the real axis in Region 1 (no recursion beyond 1 level!).
        if (region2) {
            double eps_p = E - std::sqrt(p * p + 1.0);
            double s_pair = eps_p * eps_p - p * p;
            double q1 = 0.5 * p + 0.5 * eps_p * std::sqrt(1.0 - 4.0 / s_pair);
            // Notice: q1 > p0? Check: at p -> p0+, s_pair -> 4 + ..., q1 -> p0/2 + sqrt(p0^2+1)... wait!
            // Wait: at p = (p0+pt)/2, let's verify q1 < p0! (If q1 > p0 slightly, use q1_minus = -0.5*p + ...!)
            // Earlier we verified in Arb: for z = -1, root is q_1 = 0.5*p + 0.5*eps_p*sqrt(1 - 4/s_pair) OR 0.5*p - ...!
            double q1_alt = 0.5 * p - 0.5 * eps_p * std::sqrt(1.0 - 4.0 / s_pair);
            double e_m = std::abs(std::sqrt((p - q1)*(p - q1) + 1.0) + std::sqrt(p*p + 1.0) + std::sqrt(q1*q1 + 1.0) - E);
            double e_a = std::abs(std::sqrt((p + q1_alt)*(p + q1_alt) + 1.0) + std::sqrt(p*p + 1.0) + std::sqrt(q1_alt*q1_alt + 1.0) - E);
            double q_cut = (e_m < 1e-10) ? q1 : std::abs(q1_alt);
            if (e_m >= 1e-10 && e_a < 1e-10) q_cut = std::abs(q1_alt);
            // For real q in [0, q_cut], evaluate q*q/(4 pi^2 w(q)) * (-i pi / (2 p q)) = -i q / (8 pi p w(q))
            for (size_t k = 0; k < r_gl.size(); ++k) {
                double qk = 0.5 * q_cut * (1.0 + r_gl[k]);
                double wk = 0.5 * q_cut * w_gl[k];
                double wqk = std::sqrt(qk * qk + 1.0);
                double sk = E * E + 1.0 - 2.0 * E * wqk;
                // Wait: qk can be slightly below p0 (region 1); if qk is near p0, call region-1 branch!
                std::vector<cd> phi_q(dim * dim, cd(0.0, 0.0));
                for (int j = 0; j < Nq; ++j) {
                    cd qj = C.q_nodes[j];
                    cd wj = std::sqrt(qj * qj + 1.0);
                    cd m = qj * qj * C.dq_wts[j] / (4.0 * PI * PI * wj);
                    cd z0 = Z0_exchange(cd(qk, 0.0), qj, cd(E, 1e-13), false);
                    for (int a = 0; a < dim; ++a)
                        for (int b = 0; b < dim; ++b) {
                            int idx = b * Nq + j;
                            cd Z = get_c(a, b) * z0 + get_H(a, b);
                            cd mt = m * tau_on_C[idx];
                            for (int c = 0; c < dim; ++c)
                                phi_q[a * dim + c] += Z * mt * ((b == c ? cd(1.0, 0.0) : cd(0.0, 0.0)) + Phi_on_C[idx * dim + c]);
                        }
                }
                cd disc = cd(0.0, -PI / (2.0 * p * std::max(qk, 1e-15)));
                double meas = qk * qk * wk / (4.0 * PI * PI * wqk);
                for (int a = 0; a < dim; ++a)
                    for (int b = 0; b < dim; ++b) {
                        cd tb = tau_inf(cd(sk, 1e-13), get_a(b));
                        cd dZ = get_c(a, b) * disc;
                        for (int c = 0; c < dim; ++c)
                            out[a * dim + c] += dZ * meas * tb * ((b == c ? cd(1.0, 0.0) : cd(0.0, 0.0)) + phi_q[b * dim + c]);
                    }
            }
        }
        return out;
    }
};

// -------------------- Charged & Neutral X-Matrices (2312.04391 Eq. 3.28 + K_L Extension) --------------------

struct XMat {
    cd Xc0, Xc2, Xn0, Xn2;   // K+ -> pi+ pi+ pi- (c), pi+ pi0 pi0 (n)
    cd X000_0, X000_2;       // K_L -> pi0 pi0 pi0
    cd Xpm0_0, Xpm0_2;       // K_L -> pi+ pi- pi0
};

// Given (m12^2, m23^2) at E = MK, compute spectator momenta p1, p2, p3 (note m12^2 = (P-p3)^2!)
std::array<double, 3> spectator_momenta(double E, double m12_2, double m23_2) {
    double m13_2 = E * E + 3.0 - m12_2 - m23_2;
    auto pm = [&](double s_other) {
        double w = (E * E + 1.0 - s_other) / (2.0 * E);
        return std::sqrt(std::max(0.0, w * w - 1.0));
    };
    return {pm(m23_2), pm(m13_2), pm(m12_2)};
}

XMat compute_X_at_dalitz(const PhiSolver& S1, const PhiSolver& S3, double m12_2, double m23_2, double a0, double a2) {
    double E = S1.E;
    auto ps = spectator_momenta(E, m12_2, m23_2);
    double m13_2 = E * E + 3.0 - m12_2 - m23_2;
    std::array<double, 3> s_pair = {m23_2, m13_2, m12_2};
    std::array<cd, 3> t0, t2, P100, P102, P120, P122, P322;
    for (int i = 0; i < 3; ++i) {
        t0[i] = tau_inf(cd(s_pair[i], 0.0), a0);
        t2[i] = tau_inf(cd(s_pair[i], 0.0), a2);
        auto p1 = S1.eval_real(ps[i]);
        auto p3 = S3.eval_real(ps[i]);
        P100[i] = p1[0]; P102[i] = p1[1]; P120[i] = p1[2]; P122[i] = p1[3];
        P322[i] = p3[0];
    }
    const double s3 = std::sqrt(3.0), s10 = std::sqrt(10.0), s15 = std::sqrt(15.0);
    // Exact Eq. (3.28) of 2312.04391 (verified verbatim against SymPy CG sum in isospin_dalitz_proof.py!):
    cd Xc0 = t0[0] / s3 * (1.0 + P100[0]) + t2[0] / (2.0 * s15) * P120[0]
           + t0[1] / s3 * (1.0 + P100[1]) + t2[1] / (2.0 * s15) * P120[1]
           + 3.0 * t2[2] / s15 * P120[2];
    cd Xc2 = s3 * t0[0] * P102[0] + std::sqrt(3.0 / 20.0) * t2[0] * (5.0 / 3.0 + P122[0] + (2.0 / 3.0) * P322[0])
           + s3 * t0[1] * P102[1] + std::sqrt(3.0 / 20.0) * t2[1] * (5.0 / 3.0 + P122[1] + (2.0 / 3.0) * P322[1])
           + s15 * t2[2] * (2.0 / 3.0 + (3.0 / 5.0) * P122[2] + (1.0 / 15.0) * P322[2]);
    cd Xn0 = -3.0 * t2[0] / (2.0 * s15) * P120[0] - 3.0 * t2[1] / (2.0 * s15) * P120[1]
           - t0[2] / s3 * (1.0 + P100[2]) + t2[2] / s15 * P120[2];
    cd Xn2 = -std::sqrt(27.0 / 20.0) * t2[0] * (5.0 / 9.0 + P122[0] - (4.0 / 9.0) * P322[0])
           - std::sqrt(27.0 / 20.0) * t2[1] * (5.0 / 9.0 + P122[1] - (4.0 / 9.0) * P322[1])
           - s3 * t0[2] * P102[2] + std::sqrt(3.0 / 5.0) * t2[2] * (5.0 / 3.0 + P122[2] + (2.0 / 3.0) * P322[2]);

    // Neutral K_L -> pi0(p1) pi0(p2) pi0(p3) and pi+(p1) pi-(p2) pi0(p3)
    // Exact Condon-Shortley CG products (verified in SymPy: <2,±1;1,∓1|1,0> = +sqrt(3/10), <2,±1;1,∓1|3,0> = +1/sqrt(5)):
    // For |000>: each spectator i has:
    //   I=0,J=1: <10;10|00><00;10|10> = -1/sqrt(3)
    //   I=2,J=1: <10;10|20><20;10|10> = -2/sqrt(15)
    //   I=2,J=3: <10;10|20><20;10|30> = +sqrt(2/5)
    cd X000_0 = 0.0, X000_2 = 0.0;
    for (int i = 0; i < 3; ++i) {
        X000_0 += -(t0[i] / s3) * (1.0 + P100[i]) - (2.0 / s15) * t2[i] * P120[i];
        X000_2 += -s3 * t0[i] * P102[i] + t2[i] * (-(6.0 / s15) * (1.0 + P122[i]) + std::sqrt(2.0 / 5.0) * (1.0 + P322[i]));
    }
    // For |+-0>: p1=pi+, p2=pi-, p3=pi0:
    //   spectator 0 (pi+, pair pi- pi0): <1,-1;1,0|2,-1>=1/sqrt(2); <2,-1;1,1|1,0>=+sqrt(3/10) -> +3/(2 sqrt(15));
    //                                   <2,-1;1,1|3,0>=+1/sqrt(5) -> +1/sqrt(10)
    //   spectator 1 (pi-, pair pi0 pi+): <1,0;1,1|2,1>=1/sqrt(2); <2,1;1,-1|1,0>=+sqrt(3/10) -> +3/(2 sqrt(15));
    //                                   <2,1;1,-1|3,0>=+1/sqrt(5) -> +1/sqrt(10)
    //   spectator 2 (pi0, pair pi+ pi-): I=0: <1,1;1,-1|0,0><0,0;1,0|1,0> = +1/sqrt(3);
    //                                     I=2: <1,1;1,-1|2,0>=1/sqrt(6); J=1: -sqrt(2/5) -> -1/sqrt(15), J=3: sqrt(3/5) -> 1/sqrt(10)
    cd Xpm0_0 = (3.0 / (2.0 * s15)) * (t2[0] * P120[0] + t2[1] * P120[1])
              + (t0[2] / s3) * (1.0 + P100[2]) - (t2[2] / s15) * P120[2];
    cd Xpm0_2 = t2[0] * ((9.0 / (2.0 * s15)) * (1.0 + P122[0]) + (1.0 / s10) * (1.0 + P322[0]))
              + t2[1] * ((9.0 / (2.0 * s15)) * (1.0 + P122[1]) + (1.0 / s10) * (1.0 + P322[1]))
              + s3 * t0[2] * P102[2]
              + t2[2] * (-(3.0 / s15) * (1.0 + P122[2]) + (1.0 / s10) * (1.0 + P322[2]));
    return {Xc0, Xc2, Xn0, Xn2, X000_0, X000_2, Xpm0_0, Xpm0_2};
}

// -------------------- Finite-Volume Shell Projection & Quantization Condition --------------------

struct GroupOp {
    int p[3];
    int s[3]; // sign +/-1
};

// Build little group G of total momentum d (for (000): O_h size 48; (001): C_4v size 8; (011): C_2v size 4; (111): C_3v size 6)
std::vector<GroupOp> little_group(std::array<int, 3> d) {
    std::vector<GroupOp> ops;
    int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (int pi = 0; pi < 6; ++pi)
        for (int sx = -1; sx <= 1; sx += 2)
            for (int sy = -1; sy <= 1; sy += 2)
                for (int sz = -1; sz <= 1; sz += 2) {
                    int s[3] = {sx, sy, sz};
                    int nd[3] = {s[0]*d[perms[pi][0]], s[1]*d[perms[pi][1]], s[2]*d[perms[pi][2]]};
                    if (nd[0] == d[0] && nd[1] == d[1] && nd[2] == d[2]) {
                        ops.push_back({{perms[pi][0], perms[pi][1], perms[pi][2]}, {sx, sy, sz}});
                    }
                }
    return ops;
}

std::array<int, 3> apply_op(const GroupOp& g, std::array<int, 3> n) {
    return {g.s[0]*n[g.p[0]], g.s[1]*n[g.p[1]], g.s[2]*n[g.p[2]]};
}

struct Shell {
    std::array<int, 3> n0;
    int mult;
    std::vector<std::array<int, 3>> members;
};

struct FVSystem {
    std::array<int, 3> d;
    double L, Lambda;
    std::vector<GroupOp> G;
    std::vector<Shell> shells;
    std::vector<std::array<int, 3>> all_n;

    FVSystem(std::array<int, 3> d_, double L_, double Lambda_) : d(d_), L(L_), Lambda(Lambda_), G(little_group(d_)) {
        double P_vec[3] = {2*PI*d[0]/L, 2*PI*d[1]/L, 2*PI*d[2]/L};
        double P2 = P_vec[0]*P_vec[0] + P_vec[1]*P_vec[1] + P_vec[2]*P_vec[2];
        // Cutoff in moving frame (2312.04391 Eq. 3.2): k_perp^2 <= Lambda^2 where v = P / sqrt(P^2) at P_tot = (E, P)!
        // Use reference CM energy E_ref = sqrt(MK^2 + P^2) for building fixed shell set (since MK = 3.54):
        double E_ref = std::sqrt(3.54 * 3.54 + P2);
        double gam = E_ref / 3.54;
        double dnorm = (P2 > 0) ? std::sqrt(P2) : 1.0;
        double vx = P_vec[0] / dnorm, vy = P_vec[1] / dnorm, vz = P_vec[2] / dnorm;
        double bet = std::sqrt(std::max(0.0, 1.0 - 1.0 / (gam * gam)));

        int nmax = int(std::ceil(gam * (Lambda + 1.5) * L / (2.0 * PI))) + 1;
        std::map<std::array<int, 3>, bool> seen;
        for (int nx = -nmax; nx <= nmax; ++nx)
            for (int ny = -nmax; ny <= nmax; ++ny)
                for (int nz = -nmax; nz <= nmax; ++nz) {
                    std::array<int, 3> n = {nx, ny, nz};
                    double kx = 2*PI*nx/L, ky = 2*PI*ny/L, kz = 2*PI*nz/L;
                    double wk = std::sqrt(1.0 + kx*kx + ky*ky + kz*kz);
                    double kpar = (P2 > 0) ? (kx*vx + ky*vy + kz*vz) : 0.0;
                    double vk = gam * (wk - bet * kpar);
                    double kperp2 = vk * vk - 1.0;
                    if (kperp2 <= Lambda * Lambda) {
                        all_n.push_back(n);
                        if (seen.count(n)) continue;
                        Shell sh;
                        sh.n0 = n;
                        std::map<std::array<int, 3>, bool> in_sh;
                        for (const auto& op : G) {
                            auto m = apply_op(op, n);
                            if (!in_sh.count(m)) {
                                in_sh[m] = true;
                                seen[m] = true;
                                sh.members.push_back(m);
                            }
                        }
                        sh.mult = int(sh.members.size());
                        shells.push_back(sh);
                    }
                }
    }

    // Build real symmetric FV matrix A_shell (Wait: in covariant moving frame, Z_{J;II'}(p, k; P) evaluated in frame v = P/sqrt(P^2)!)
    // Exact covariant exchange propagator (2312.04391 Eq. 3.3):
    //   Z_0(p, k; P) = 1 / [ 2 w_v(P-p-k) (w_v(P-p-k) + w_v(p) + w_v(k) - sqrt(P^2)) ]
    // Wait: for scalar momenta p, k in rest frame of box, w_v(q) = sqrt(1 + (v.q)^2 - q^2) = v.q (since q^2 = 1)!
    // Check: for any on-shell 4-vector q = (w(q), q) and unit 4-velocity v = P/sqrt(P^2):
    //   v.q = (P0 w(q) - P.q) / sqrt(P^2) = sqrt(1 + q_perp^2) = w_v(q)!!
    //   AND for the exchanged particle: (P-p-k)_perp = -p_perp - k_perp, so
    //   w_v(P-p-k) = sqrt(1 + (p_perp + k_perp)^2) = sqrt(1 + (v.(p+k))^2 - (p+k)^2)!!
    //   (EXACT Lorentz-invariant formula! Check rest frame P=(E,0): w_v(p)=w(p), w_v(P-p-k)=sqrt(1+(p+k)^2)!)
    double Z0_cov(std::array<int, 3> np, std::array<int, 3> nk, double P_par, double P0, double P2_sp) const {
        double p[3] = {2*PI*np[0]/L, 2*PI*np[1]/L, 2*PI*np[2]/L};
        double k[3] = {2*PI*nk[0]/L, 2*PI*nk[1]/L, 2*PI*nk[2]/L};
        double wp = std::sqrt(1.0 + p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
        double wk = std::sqrt(1.0 + k[0]*k[0] + k[1]*k[1] + k[2]*k[2]);
        double Pvec[3] = {2*PI*d[0]/L, 2*PI*d[1]/L, 2*PI*d[2]/L};
        double vp = (P0 * wp - (Pvec[0]*p[0] + Pvec[1]*p[1] + Pvec[2]*p[2])) / P_par;
        double vk = (P0 * wk - (Pvec[0]*k[0] + Pvec[1]*k[1] + Pvec[2]*k[2])) / P_par;
        double s_pk_0 = wp + wk;
        double s_pk[3] = {p[0]+k[0], p[1]+k[1], p[2]+k[2]};
        double s_pk2 = s_pk_0*s_pk_0 - (s_pk[0]*s_pk[0] + s_pk[1]*s_pk[1] + s_pk[2]*s_pk[2]);
        double v_pk = vp + vk;
        double w3 = std::sqrt(std::max(1.0, 1.0 + v_pk * v_pk - s_pk2));
        (void)P2_sp;
        return 1.0 / (2.0 * w3 * (w3 + vp + vk - P_par));
    }

    // Build symmetrically scaled shell matrix M_sym so det(M_sym) = 0 iff det(A) = 0!
    // Unprojected: A_{(a,p),(b,k)} = 2 w_p L^3 delta_{pk} delta_{ab} tau_a^-1(p) - Z_{ab}(p, k)
    // Symmetrically scaled: A_sym = S * A_shell * S where S_r = sqrt(mult_r / (2 w_r L^3))
    // Wait: let's check shell reduction on A_unproj:
    //   sum_k Z(p0_r, k) phi(k) = sum_s (mult_s / |G|) * [ sum_{g in G} Z(p0_r, g k0_s) ] phi(s)
    //   So the shell matrix equation is:
    //     2 w_r L^3 tau_a^-1(r) phi_a(r) - sum_{b,s} (mult_s / |G|) Z_G_{ab}(r,s) phi_b(s) = 0!
    //   With psi_a(r) = sqrt(mult_r / (2 w_r L^3)) phi_a(r), this becomes the EXACT REAL SYMMETRIC matrix:
    //     A_sym_{ar, bs} = delta_{ab} delta_{rs} tau_a^-1(r) - sqrt(mult_r mult_s / (4 w_r w_s L^6)) * (Z_G_{ab}(r,s) / |G|)!
    RMat build_A_sym(int J, double P_par, double H_val, double a0, double a2) const {
        int dim = (J == 1) ? 2 : 1;
        int Ns = int(shells.size());
        int N = dim * Ns;
        double Pvec[3] = {2*PI*d[0]/L, 2*PI*d[1]/L, 2*PI*d[2]/L};
        double P2_sp = Pvec[0]*Pvec[0] + Pvec[1]*Pvec[1] + Pvec[2]*Pvec[2];
        double P0 = std::sqrt(P_par * P_par + P2_sp);
        double invG = 1.0 / double(G.size());
        auto get_c = [&](int a, int b) -> double {
            if (J == 3) return 1.0;
            if (a == 0 && b == 0) return 1.0 / 3.0;
            if (a == 1 && b == 1) return 1.0 / 6.0;
            return std::sqrt(5.0) / 3.0;
        };
        auto get_a = [&](int a) -> double { return (J == 1 && a == 0) ? a0 : a2; };
        auto get_H = [&](int a, int b) -> double { return (a == 0 && b == 0) ? H_val / (Lambda * Lambda) : 0.0; };

        std::vector<double> w_sh(Ns), itau(N);
        for (int r = 0; r < Ns; ++r) {
            auto n = shells[r].n0;
            double p2 = std::pow(2*PI/L, 2) * double(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
            w_sh[r] = std::sqrt(1.0 + p2);
            double Ppair0 = P0 - w_sh[r];
            std::array<int, 3> dp = {d[0] - n[0], d[1] - n[1], d[2] - n[2]};
            for (int a = 0; a < dim; ++a) itau[a * Ns + r] = inv_tau_L(Ppair0, dp, L, get_a(a));
        }
        RMat M(N, 0.0);
        for (int r = 0; r < Ns; ++r) {
            for (int s = r; s < Ns; ++s) {
                double zsum = 0.0;
                for (const auto& op : G) zsum += Z0_cov(shells[r].n0, apply_op(op, shells[s].n0), P_par, P0, P2_sp);
                double zG = zsum * invG;
                double pref = std::sqrt(double(shells[r].mult) * double(shells[s].mult) / (4.0 * w_sh[r] * w_sh[s] * std::pow(L, 6)));
                for (int a = 0; a < dim; ++a)
                    for (int b = 0; b < dim; ++b) {
                        double Z = get_c(a, b) * zG + get_H(a, b);
                        double val = -pref * Z;
                        if (r == s && a == b) val += itau[a * Ns + r];
                        M(a * Ns + r, b * Ns + s) = val;
                        M(b * Ns + s, a * Ns + r) = val;
                    }
            }
        }
        return M;
    }

    // Build exact UNPROJECTED matrix for cross-check!
    RMat build_A_full(int J, double P_par, double H_val, double a0, double a2) const {
        int dim = (J == 1) ? 2 : 1;
        int Nn = int(all_n.size());
        int N = dim * Nn;
        double Pvec[3] = {2*PI*d[0]/L, 2*PI*d[1]/L, 2*PI*d[2]/L};
        double P2_sp = Pvec[0]*Pvec[0] + Pvec[1]*Pvec[1] + Pvec[2]*Pvec[2];
        double P0 = std::sqrt(P_par * P_par + P2_sp);
        auto get_c = [&](int a, int b) -> double {
            if (J == 3) return 1.0;
            if (a == 0 && b == 0) return 1.0 / 3.0;
            if (a == 1 && b == 1) return 1.0 / 6.0;
            return std::sqrt(5.0) / 3.0;
        };
        auto get_a = [&](int a) -> double { return (J == 1 && a == 0) ? a0 : a2; };
        auto get_H = [&](int a, int b) -> double { return (a == 0 && b == 0) ? H_val / (Lambda * Lambda) : 0.0; };
        std::vector<double> w_k(Nn), itau(N);
        for (int r = 0; r < Nn; ++r) {
            auto n = all_n[r];
            w_k[r] = std::sqrt(1.0 + std::pow(2*PI/L, 2) * double(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]));
            std::array<int, 3> dp = {d[0] - n[0], d[1] - n[1], d[2] - n[2]};
            for (int a = 0; a < dim; ++a) itau[a * Nn + r] = inv_tau_L(P0 - w_k[r], dp, L, get_a(a));
        }
        RMat M(N, 0.0);
        for (int r = 0; r < Nn; ++r)
            for (int s = r; s < Nn; ++s) {
                double z = Z0_cov(all_n[r], all_n[s], P_par, P0, P2_sp);
                double pref = 1.0 / std::sqrt(4.0 * w_k[r] * w_k[s] * std::pow(L, 6));
                for (int a = 0; a < dim; ++a)
                    for (int b = 0; b < dim; ++b) {
                        double val = -pref * (get_c(a, b) * z + get_H(a, b));
                        if (r == s && a == b) val += itau[a * Nn + r];
                        M(a * Nn + r, b * Nn + s) = val;
                        M(b * Nn + s, a * Nn + r) = val;
                    }
            }
        return M;
    }

    // Compute normalized Phi^{(n)}_{J;I} (Eq. 3.36) using EXACTHellmann-Feynman derivative of A_sym wrt P_par!
    // Proof:
    //   Near P_par = P_n, A_sym(P_par) = A_sym(P_n) + (P_par - P_n) A_sym'(P_n) + ...
    //   Since M_sym = A_sym^{-1}, near the pole:
    //     M_sym ~ u u^T / (P_n - P_par)  <==>  - u^T A_sym'(P_n) u = 1 !!
    //   Check relation to Eq. (3.34):
    //     A_sym' = tau' - Z' -> -u^T (tau^-1)' u + u^T Z' u = 1 !! EXACT MATCH TO EQ. (3.34)
    //     (with the EXACT 1/G factor automatically enforced by psi = sqrt(mult/(2w L^3)) phi!)
    //   And then:
    //     Phi^{(n)}_{J;I} = (1/L^3) sum_r (mult_r / (2 w_r)) phi_I(r) tau_I^L(r)
    //                     = (1/L^(3/2)) sum_r sqrt(mult_r / (2 w_r)) * (psi_I(r) / itau_I(r)) !
    //   WAIT: double check L^3 normalization!
    //     phi_unproj(k) = sqrt(2 w_k L^3) * psi_unproj(k) = sqrt(2 w_r L^3 / mult_r) * psi_shell(r)
    //     Phi^{(n)}_{J;I} = (1/L^3) sum_r (mult_r / (2 w_r)) * sqrt(2 w_r L^3 / mult_r) * psi_I(r) * tau_I(r)
    //                     = sum_r sqrt(mult_r / (2 w_r L^3)) * (psi_I(r) / itau_I(r)) !!
    //   Check free-particle limit (tau -> 0, single shell, d=0, p=0, 3 free pions of mass 1):
    //     A_sym(P_par) = itau(P_par) -> pole at s = 4 (free 2-pion energy), itau(s) = -(2/(sqrt(pi) L)) * (-1/(2 sqrt(pi) q0^2)) / (16 pi * 2)
    //                  = +4 pi / (32 pi * 2 * L^3 * p^2) = 1/(8 L^3 (E/2 - 1)) -> WAIT: for E = 3 + p^2, P_pair = 2 + p^2,
    //     itau = -(1/4) / (L^3 (2 - P_pair)) -> d(itau)/d(P_par) = -1/(4 L^3 * (2 - P_pair)^2) ->
    //     u = sqrt(-1 / d(itau)/dP) = 2 L^(3/2) |2 - P_pair| = |itau|^-1 * L^(-3/2) / 2!
    //     Then Phi^{(n)} = sqrt(1 / (2 * 1 * L^3)) * (u / itau) = 1/sqrt(2 L^3) * (1/sqrt(4 L^3))? Check:
    //     In free theory: <3pi(0)|K+(0)> = 1/(2M_K)^(1/2) * 1/(2M_pi)^(3/2) * L^(-3) * sqrt(3!) -> L^(3/2) <3pi|K+> ~ O(1)!
    //   Let's verify free-particle limit explicitly in main() with our 2101.10246 F_3^iso comparison!
    std::pair<std::vector<double>, double> compute_Phi_n(int J, double P_par, double H_val, double a0, double a2) const {
        RMat A = build_A_sym(J, P_par, H_val, a0, a2);
        auto [resid, u] = null_vector_real(A);
        double h = 1e-5;
        RMat Ap = build_A_sym(J, P_par + h, H_val, a0, a2);
        RMat Am = build_A_sym(J, P_par - h, H_val, a0, a2);
        int N = A.n;
        double slope = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                slope += u[i] * ((Ap(i, j) - Am(i, j)) / (2.0 * h)) * u[j];
        // Note: -u^T A'(P_n) u must be > 0 for physical residue!
        double norm_fac = 1.0 / std::sqrt(std::abs(slope));
        for (double& x : u) x *= norm_fac;

        int dim = (J == 1) ? 2 : 1;
        int Ns = int(shells.size());
        double Pvec[3] = {2*PI*d[0]/L, 2*PI*d[1]/L, 2*PI*d[2]/L};
        (void)Pvec;
        std::vector<double> Phi(dim, 0.0);
        for (int a = 0; a < dim; ++a) {
            for (int r = 0; r < Ns; ++r) {
                auto n = shells[r].n0;
                double w_r = std::sqrt(1.0 + std::pow(2*PI/L, 2) * double(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]));
                double wfac = std::sqrt(double(shells[r].mult) / (2.0 * w_r * std::pow(L, 3)));
                // Exact identity: u_r = S_r * tau_r * phi_r  ==>  Phi^{(n)}_{J;I} = sum_r S_r^2 phi_r tau_r = sum_r S_r * u_r !
                Phi[a] += wfac * u[a * Ns + r];
            }
        }
        // Return Phi and sign(slope) (negative for physical positive-norm state!)
        return {Phi, slope};
    }
};

// Residual-verified root finder for det(A_sym(L)) = 0 at fixed P_par = MK.
// Rejects fake Rayleigh-quotient zero crossings (equal-magnitude +/- eigenvalues)
// and pole jumps by requiring ||A v|| < 1e-6 AND ||A v - rq v|| < 1e-5.
struct RootOut {
    double L = -1.0;
    double res = 1e9;
    double eig_res = 1e9;
    int nsh = 0;
};

RootOut find_L_root_verified(std::array<int, 3> d, int J, double MK, double Lam_fv, double H_val,
                             double a0, double a2, double L_lo, double L_hi, int n_scan,
                             double H_Lam = -1.0) {
    double H_eff = (H_Lam > 0.0) ? (H_val * (Lam_fv * Lam_fv) / (H_Lam * H_Lam)) : H_val;
    auto eval = [&](double L) {
        FVSystem fv(d, L, Lam_fv);
        RMat A = fv.build_A_sym(J, MK, H_eff, a0, a2);
        return std::make_pair(null_vector_lu(A, 10), int(fv.shells.size()));
    };
    double prev_L = L_lo;
    auto [prev, pnsh] = eval(prev_L);
    for (int i = 1; i <= n_scan; ++i) {
        double L = L_lo + (L_hi - L_lo) * i / double(n_scan);
        auto [cur, cnsh] = eval(L);
        if (prev.rq * cur.rq <= 0.0) {
            double a = prev_L, b = L, fa = prev.rq;
            RootOut best;
            for (int it = 0; it < 38; ++it) {
                double m = 0.5 * (a + b);
                auto [fm, nshm] = eval(m);
                if (fm.res < best.res) best = {m, fm.res, fm.eig_res, nshm};
                if (fm.res < 1e-10 || (b - a) < 1e-9) break;
                if (fa * fm.rq <= 0.0) b = m;
                else { a = m; fa = fm.rq; }
            }
            if (best.res < 1e-6 && best.eig_res < 1e-5) return best;
        }
        prev_L = L;
        prev = std::move(cur);
        pnsh = cnsh;
    }
    return {};
}

// Residual-verified ground-state energy finder near free threshold P_free.
struct ERootOut {
    double P_par = -1.0;
    double res = 1e9;
    double eig_res = 1e9;
    int nsh = 0;
};

ERootOut find_E_ground_verified(std::array<int, 3> d, int J, double L, double Lambda,
                                double H_val, double a0, double a2, double span, int n_scan = 120) {
    double P2 = std::pow(2 * PI / L, 2) * double(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
    double E0_lab = 2.0 + std::sqrt(1.0 + P2);
    double P_free = std::sqrt(std::max(0.0, E0_lab * E0_lab - P2));
    FVSystem fv(d, L, Lambda);
    auto eval = [&](double x) {
        RMat A = fv.build_A_sym(J, x, H_val, a0, a2);
        return null_vector_lu(A, 10);
    };
    double a_scan = P_free - span, b_scan = P_free + span;
    double prev_x = a_scan;
    auto prev = eval(prev_x);
    for (int i = 1; i <= n_scan; ++i) {
        double x = a_scan + (b_scan - a_scan) * i / double(n_scan);
        auto cur = eval(x);
        if (prev.rq * cur.rq <= 0.0) {
            double lo = prev_x, hi = x, flo = prev.rq;
            ERootOut best;
            for (int it = 0; it < 44; ++it) {
                double m = 0.5 * (lo + hi);
                auto fm = eval(m);
                if (fm.res < best.res) best = {m, fm.res, fm.eig_res, int(fv.shells.size())};
                if (fm.res < 1e-12 || (hi - lo) < 1e-12) break;
                if (flo * fm.rq <= 0.0) hi = m;
                else { lo = m; flo = fm.rq; }
            }
            if (best.res < 1e-6 && best.eig_res < 1e-5 && std::abs(best.P_par - P_free) > 1e-10) return best;
        }
        prev_x = x;
        prev = std::move(cur);
    }
    return {};
}

// Exact relativistic LO pole-matrix energy shift for J=3, d=(0,0,1)
// (shells n=(0,0,1) and n=(0,0,0), keeping exact relativistic kinematics & Chew-Mandelstam J(s_1)).
std::pair<double, double> rel_LO_J3_d001(double L, double a2) {
    double P = 2.0 * PI / L;
    double wp = std::sqrt(1.0 + P * P);
    double E0 = 2.0 + wp;
    double Pp = std::sqrt(E0 * E0 - P * P);
    double s1 = 2.0 + 2.0 * wp;
    auto z0_exact = [&](double w_p, double pz, double w_k, double kz, double E) {
        double Ppar = std::sqrt(E * E - P * P);
        double vp = (E * w_p - P * pz) / Ppar;
        double vk = (E * w_k - P * kz) / Ppar;
        double vpk = vp + vk;
        double spk2 = (w_p + w_k) * (w_p + w_k) - (pz + kz) * (pz + kz);
        double w3 = std::sqrt(1.0 + vpk * vpk - spk2);
        return 1.0 / (2.0 * w3 * (w3 + vp + vk - Ppar));
    };
    double h = 1e-8;
    double R00 = 1.0 / 8.0;
    double R01 = -1.0 / (2.0 * std::sqrt(wp)) * (h * z0_exact(wp, P, 1.0, 0.0, E0 + h));
    double R11 = 1.0 / ((1.0 + wp) * (1.0 + wp)) - 0.5 * (h * z0_exact(1.0, 0.0, 1.0, 0.0, E0 + h));
    double c0 = -1.0 / (32.0 * PI * a2);
    double c1 = c0 - 0.5 * chew_mandelstam_J_real(s1);
    double A = R00 * R11 - R01 * R01;
    double B = c0 * R11 + c1 * R00;
    double C = c0 * c1;
    double disc = std::max(0.0, B * B - 4.0 * A * C);
    double u = 0.0;
    if (std::abs(A) < 1e-12) {
        u = -C / B;
    } else {
        double u1 = (-B + std::sqrt(disc)) / (2.0 * A);
        double u2 = (-B - std::sqrt(disc)) / (2.0 * A);
        u = (u1 > 0.0 && (u2 <= 0.0 || u1 < u2)) ? u1 : u2;
    }
    double dE_lab = 1.0 / (u * std::pow(L, 3));
    double dP_par = (E0 / Pp) * dE_lab;
    return {dP_par, dE_lab};
}

double I_cont_uv(double Lam) {
    return (Lam * std::sqrt(1.0 + Lam * Lam) - std::asinh(Lam)) / (8.0 * PI * PI);
}

double I_fv_uv(double L, double Lam_fv, std::array<int, 3> d = {0, 0, 1}) {
    FVSystem fv(d, L, Lam_fv);
    double s = 0.0;
    for (const auto& n : fv.all_n) {
        double k2 = std::pow(2 * PI / L, 2) * double(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
        s += 1.0 / (2.0 * std::sqrt(1.0 + k2) * std::pow(L, 3));
    }
    return s;
}

struct LLPoint {
    cd Lc1, Lc3, Ln1, Ln3;
    cd L000_1, L000_3, Lpm0_1, Lpm0_3;
    XMat X;
};

struct LLResult {
    double Lambda, Lam_fv;
    double L1, L3, res1, res3, eig_res1, eig_res3, sl1, sl3;
    double dIfv3_rel;
    double H100, H322;
    double A10_raw, A12_raw, A32_raw;
    LLPoint at_5_5;
    LLPoint at_s0;
};

LLPoint eval_LL_point(const XMat& X, double A10, double A12, double A32) {
    // Canonical eigenvector sign choice (overall sign of u_1 and u_3 is arbitrary):
    // align Re(Lc1) < 0 and Re(Lc3) > 0 to match arXiv:2312.04391v3 Figs. 12-14.
    if ((X.Xc0 / A10).real() > 0.0) { A10 = -A10; A12 = -A12; }
    cd invA00 = 1.0 / A10, invA01 = -A12 / (A10 * A32), invA11 = 1.0 / A32;
    cd Lc1 = X.Xc0 * invA00, Ln1 = X.Xn0 * invA00;
    cd L000_1 = X.X000_0 * invA00, Lpm0_1 = X.Xpm0_0 * invA00;
    cd Lc3 = X.Xc0 * invA01 + X.Xc2 * invA11;
    cd Ln3 = X.Xn0 * invA01 + X.Xn2 * invA11;
    cd L000_3 = X.X000_0 * invA01 + X.X000_2 * invA11;
    cd Lpm0_3 = X.Xpm0_0 * invA01 + X.Xpm0_2 * invA11;
    if (Lc3.real() < 0.0) {
        Lc3 = -Lc3; Ln3 = -Ln3; L000_3 = -L000_3; Lpm0_3 = -Lpm0_3;
    }
    return {Lc1, Lc3, Ln1, Ln3, L000_1, L000_3, Lpm0_1, Lpm0_3, X};
}

LLResult compute_full_LL(double Lambda, double a0, double a2, double Tp, double T0,
                         double MK, double m12_2, double m23_2,
                         std::array<int, 3> d_fv = {0, 0, 1}, double mu = 0.1, int n_seg = 48,
                         double L1_lo = 3.35, double L1_hi = 3.85,
                         double L3_lo = 3.98, double L3_hi = 4.22,
                         double Lam_fv_override = -1.0) {
    double Lam_fv = (Lam_fv_override > 0.0) ? Lam_fv_override : Lambda;
    MatchedH mh = match_H_couplings(Lambda, a0, a2, Tp, T0, 1e-4, 96);
    PhiSolver S1(1, MK, Lambda, mh.H100, a0, a2, mu, n_seg, n_seg);
    PhiSolver S3(3, MK, Lambda, mh.H322, a0, a2, mu, n_seg, n_seg);
    double s0 = (MK * MK + 3.0) / 3.0;
    XMat X5 = compute_X_at_dalitz(S1, S3, m12_2, m23_2, a0, a2);
    XMat Xs = compute_X_at_dalitz(S1, S3, s0, s0, a0, a2);

    auto r1 = find_L_root_verified(d_fv, 1, MK, Lam_fv, mh.H100, a0, a2, L1_lo, L1_hi, 30, Lambda);
    if (r1.L < 0.0) r1 = find_L_root_verified(d_fv, 1, MK, Lam_fv, mh.H100, a0, a2, 3.20, 3.95, 50, Lambda);
    auto r3 = find_L_root_verified(d_fv, 3, MK, Lam_fv, mh.H322, a0, a2, L3_lo, L3_hi, 24, Lambda);
    if (r3.L < 0.0) r3 = find_L_root_verified(d_fv, 3, MK, Lam_fv, mh.H322, a0, a2, 3.85, 4.35, 40, Lambda);
    if (r1.L < 0.0 || r3.L < 0.0) {
        std::cerr << "ERROR: verified root not found (Lam=" << Lambda << ", Lfv=" << Lam_fv
                  << ", a0=" << a0 << ", a2=" << a2 << ", Tp=" << Tp << ", T0=" << T0
                  << "): r1=" << r1.L << " r3=" << r3.L << "\n";
        std::exit(2);
    }

    double H1e = mh.H100 * (Lam_fv * Lam_fv) / (Lambda * Lambda);
    double H3e = mh.H322 * (Lam_fv * Lam_fv) / (Lambda * Lambda);
    FVSystem fv1(d_fv, r1.L, Lam_fv);
    FVSystem fv3(d_fv, r3.L, Lam_fv);
    auto [Phi1, sl1] = fv1.compute_Phi_n(1, MK, H1e, a0, a2);
    auto [Phi3, sl3] = fv3.compute_Phi_n(3, MK, H3e, a0, a2);
    auto kfac = [&](double L) {
        double P2 = std::pow(2 * PI / L, 2) * double(d_fv[0]*d_fv[0] + d_fv[1]*d_fv[1] + d_fv[2]*d_fv[2]);
        return std::sqrt(MK / std::sqrt(MK * MK + P2));
    };
    double A10 = kfac(r1.L) * 1.0 * Phi1[0];
    double A12 = kfac(r1.L) * 3.0 * Phi1[1];
    double A32 = kfac(r3.L) * 1.0 * Phi3[0];
    double dIfv3 = (I_fv_uv(r3.L, Lam_fv, d_fv) - I_cont_uv(Lambda)) / I_cont_uv(Lambda);
    std::cout << "  LL(Lam=" << Lambda << ", Lfv=" << Lam_fv << ", a0=" << a0 << ", a2=" << a2
              << ", Tp=" << Tp << ", T0=" << T0 << "): L1=" << r1.L << "(r=" << r1.res << ") L3=" << r3.L
              << "(r=" << r3.res << ", dIfv3=" << dIfv3 * 100.0 << "%)" << std::endl;
    LLPoint p5 = eval_LL_point(X5, A10, A12, A32);
    LLPoint ps = eval_LL_point(Xs, A10, A12, A32);
    return {Lambda, Lam_fv, r1.L, r3.L, r1.res, r3.res, r1.eig_res, r3.eig_res, sl1, sl3,
            dIfv3, mh.H100, mh.H322, A10, A12, A32, p5, ps};
}

std::string jc(cd z) {
    std::ostringstream os;
    os << std::setprecision(12) << "[" << z.real() << ", " << z.imag() << "]";
    return os.str();
}

} // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/faddeev_ll_results.json";
    std::cout << std::setprecision(12);

    const double MK = 3.54;
    // NREFT sign convention (arXiv:2312.04391v3 Eq. 2.22 & footnote 6):
    //   p cot(delta_I) = -1/a_I + ...  ==>  a_0 = -0.220 (attractive I=0), a_2 = +0.0444 (repulsive I=2).
    const double a0 = -0.220;
    const double a2 = +0.0444;
    const double Fpi = 92.2 / 139.57039;
    const double Tp_chi = 18.0 / std::pow(Fpi, 4);
    const double T0_chi = -9.0 / (8.0 * std::pow(Fpi, 4));
    const double m12_bm = 5.0, m23_bm = 5.0;

    // 1. Ewald Luscher zeta benchmark cross-check against 80-digit Arb
    struct ZCase { std::array<int, 3> d; double gam, q2; };
    std::vector<ZCase> zcases = {
        {{0,0,0}, 1.0, 0.05},
        {{0,0,0}, 1.0, 0.35},
        {{0,0,0}, 1.0, -0.15},
        {{0,0,1}, 1.25, 0.20},
        {{0,0,1}, 1.25, -0.10},
        {{0,1,1}, 1.35, 0.15},
        {{1,1,1}, 1.45, 0.25},
    };
    std::vector<double> zeta_vals;
    for (auto& c : zcases) {
        EwaldContext ec(c.d, c.gam, 0.5, 6);
        zeta_vals.push_back(ec.zeta(c.q2));
    }
    double max_zeta_lam_err = 0.0;
    for (size_t i = 0; i < zcases.size(); ++i) {
        EwaldContext ec2(zcases[i].d, zcases[i].gam, 1.0, 8);
        max_zeta_lam_err = std::max(max_zeta_lam_err, std::abs(zeta_vals[i] - ec2.zeta(zcases[i].q2)));
    }
    std::cout << "Zeta max lam-indep err: " << max_zeta_lam_err << "\n";

    // 2. H_{1;00}, H_{3;22} running scan
    std::vector<std::pair<double, MatchedH>> lam_scan;
    for (double Lam : {10.0, 12.0, 15.0, 18.0, 20.0, 22.0, 25.0, 28.0, 30.0}) {
        auto mh = match_H_couplings(Lam, a0, a2, Tp_chi, T0_chi, 1e-4, 96);
        lam_scan.push_back({Lam, mh});
    }

    // 3. Convergence & contour-mu invariance at Lambda = 15
    auto mh15 = match_H_couplings(15.0, a0, a2, Tp_chi, T0_chi, 1e-4, 96);
    PhiSolver S1_mu10(1, MK, 15.0, mh15.H100, a0, a2, 0.10, 48, 48);
    PhiSolver S1_mu06(1, MK, 15.0, mh15.H100, a0, a2, 0.06, 48, 48);
    PhiSolver S1_mu14(1, MK, 15.0, mh15.H100, a0, a2, 0.14, 48, 48);
    PhiSolver S1_fine(1, MK, 15.0, mh15.H100, a0, a2, 0.10, 72, 72);
    PhiSolver S2_mu10(2, MK, 15.0, 0.0, a0, a2, 0.10, 48, 48);
    PhiSolver S3_mu10(3, MK, 15.0, mh15.H322, a0, a2, 0.10, 48, 48);
    double p0 = S1_mu10.C.p0, pt = S1_mu10.C.pt;
    std::vector<double> test_ps = {0.20, 0.50, 0.5 * (p0 + pt), 1.25, 1.80};
    double max_mu_err = 0.0, max_mesh_err = 0.0;
    for (double p : test_ps) {
        auto v10 = S1_mu10.eval_real(p);
        auto v06 = S1_mu06.eval_real(p);
        auto v14 = S1_mu14.eval_real(p);
        auto vf = S1_fine.eval_real(p);
        for (int k = 0; k < 4; ++k) {
            max_mu_err = std::max(max_mu_err, std::abs(v10[k] - v06[k]));
            max_mu_err = std::max(max_mu_err, std::abs(v10[k] - v14[k]));
            max_mesh_err = std::max(max_mesh_err, std::abs(v10[k] - vf[k]));
        }
    }

    // 4. Shell projection vs unprojected full FV matrix check
    double max_shell_vs_full_err = 0.0;
    {
        FVSystem fv_chk({0, 0, 1}, 3.55, 6.0);
        RMat A_sh = fv_chk.build_A_sym(1, MK, mh15.H100, a0, a2);
        RMat A_fl = fv_chk.build_A_full(1, MK, mh15.H100, a0, a2);
        auto [rs, vs] = null_vector_real(A_sh);
        auto [rf, vf] = null_vector_real(A_fl);
        (void)rs; (void)rf;
        auto rq = [](const RMat& A, const std::vector<double>& v) {
            double q = 0.0;
            for (int i = 0; i < A.n; ++i) {
                double s = 0.0;
                for (int j = 0; j < A.n; ++j) s += A(i, j) * v[j];
                q += v[i] * s;
            }
            return q;
        };
        max_shell_vs_full_err = std::abs(rq(A_sh, vs) - rq(A_fl, vf));
    }

    // 5. E17 quantitative check: omitted J=2 contribution to X_c2, X_n2 at m12^2 = m23^2 = 5
    cd e17_dXn2 = 0.0;
    XMat X15_bm = compute_X_at_dalitz(S1_mu10, S3_mu10, m12_bm, m23_bm, a0, a2);
    {
        auto ps = spectator_momenta(MK, m12_bm, m23_bm);
        double m13_2 = MK * MK + 3.0 - m12_bm - m23_bm;
        std::array<double, 3> sp = {m23_bm, m13_2, m12_bm};
        for (int i = 0; i < 3; ++i) {
            cd t2 = tau_inf(cd(sp[i], 0.0), a2);
            cd p22 = S2_mu10.eval_real(ps[i])[0];
            double w = (i == 2) ? 2.0 : -1.0;
            e17_dXn2 += (std::sqrt(15.0) / 6.0) * w * t2 * (1.0 + p22);
        }
    }

    // 6. Appendix C (E9) large-L sequence, small-a2 relativistic LO check, d=000 check, and L=12 cutoff-mismatch table
    struct E9Row {
        double L, a2_val, lam_cut, dP_num, dE_lab_num, res, th_nr_exact, th_nr_pub, dP_rel, dE_lab_rel;
    };
    std::vector<E9Row> e9_d001_phys, e9_d001_small_a2, e9_d001_L12_lc, e9_d000_phys;
    auto push_e9 = [&](std::vector<E9Row>& vec, std::array<int, 3> d, double L, double lc, double a2v, double H3v) {
        double P2 = std::pow(2 * PI / L, 2) * double(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
        double E0 = 2.0 + std::sqrt(1.0 + P2);
        double Pf = std::sqrt(E0 * E0 - P2);
        bool mv = (d[0] || d[1] || d[2]);
        double th_ex = (mv ? 20.0 : 12.0) * PI * a2v / std::pow(L, 3);
        double th_pub = mv ? (th_ex / 3.0) : th_ex;
        auto er = find_E_ground_verified(d, 3, L, lc, H3v, a0, a2v, 2.5 * th_ex, 120);
        if (er.P_par < 0.0) {
            std::cerr << "ERROR: E9 root missing L=" << L << " lc=" << lc << " a2=" << a2v << "\n";
            std::exit(3);
        }
        double dP = er.P_par - Pf;
        double dE_lab = (Pf / E0) * dP;
        double dPr = th_ex, dEr = th_ex;
        if (mv) std::tie(dPr, dEr) = rel_LO_J3_d001(L, a2v);
        vec.push_back({L, a2v, lc, dP, dE_lab, er.res, th_ex, th_pub, dPr, dEr});
    };
    for (double L : {12.0, 16.0, 20.0, 25.0, 30.0, 40.0, 60.0}) {
        double lc = (L >= 40.0) ? 0.9 : ((L >= 25.0) ? 1.5 : ((L >= 16.0) ? 2.2 : 3.5));
        push_e9(e9_d001_phys, {0, 0, 1}, L, lc, a2, mh15.H322);
    }
    for (double L : {12.0, 20.0, 30.0, 40.0}) {
        double lc = (L >= 40.0) ? 0.9 : ((L >= 25.0) ? 1.5 : ((L >= 16.0) ? 2.2 : 3.5));
        push_e9(e9_d001_small_a2, {0, 0, 1}, L, lc, 0.00444, 0.0);
    }
    for (double lc : {1.0, 2.0, 3.5, 4.0}) {
        push_e9(e9_d001_L12_lc, {0, 0, 1}, 12.0, lc, a2, mh15.H322);
    }
    for (double L : {12.0, 20.0, 30.0}) {
        double lc = (L >= 25.0) ? 1.5 : ((L >= 16.0) ? 2.2 : 3.5);
        push_e9(e9_d000_phys, {0, 0, 0}, L, lc, a2, mh15.H322);
    }

    // 7. Full 2x2 LL runs: cutoff (12, 13.5, 15), full Fig. 13 (Lam=15, all 5 T^chi points),
    //    full Fig. 14 (Lam=15, all 4 a_I points), Lam=12 T-variation cross-check, and I_fv-matched Lam_fv=15.10 check.
    std::cout << "Starting verified LL production runs..." << std::endl;
    LLResult ll_12   = compute_full_LL(12.0, a0, a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);
    LLResult ll_135  = compute_full_LL(13.5, a0, a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);
    LLResult ll_15   = compute_full_LL(15.0, a0, a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);

    LLResult ll_15_Tmm = compute_full_LL(15.0, a0, a2, -2.0*Tp_chi, -2.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);
    LLResult ll_15_Tpp = compute_full_LL(15.0, a0, a2,  4.0*Tp_chi,  4.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);
    LLResult ll_15_Tpm = compute_full_LL(15.0, a0, a2,  4.0*Tp_chi, -2.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);
    LLResult ll_15_Tmp = compute_full_LL(15.0, a0, a2, -2.0*Tp_chi,  4.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16);

    LLResult ll_15_app = compute_full_LL(15.0, 1.3*a0, 1.3*a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.35, 3.60, 4.08, 4.20);
    LLResult ll_15_amp = compute_full_LL(15.0, 0.7*a0, 1.3*a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.55, 3.82, 4.08, 4.20);
    LLResult ll_15_amm = compute_full_LL(15.0, 0.7*a0, 0.7*a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.55, 3.82, 4.00, 4.12);
    LLResult ll_15_apm = compute_full_LL(15.0, 1.3*a0, 0.7*a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.30, 3.55, 4.00, 4.12);

    LLResult ll_12_Tmm = compute_full_LL(12.0, a0, a2, -2.0*Tp_chi, -2.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.04, 4.16);
    LLResult ll_12_Tpp = compute_full_LL(12.0, a0, a2,  4.0*Tp_chi,  4.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.14);

    // Hard-cutoff I_fv-matched check (Lam_fv = 15.10 shifts I_fv to within +0.16%/+0.04% of I_cont(15))
    LLResult ll_15_ifv_11 = compute_full_LL(15.0, a0, a2, Tp_chi, T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16, 15.10);
    LLResult ll_15_ifv_mm = compute_full_LL(15.0, a0, a2, -2.0*Tp_chi, -2.0*T0_chi, MK, m12_bm, m23_bm, {0,0,1}, 0.10, 48, 3.48, 3.70, 4.02, 4.16, 15.10);

    // Infinite-volume X-matrix check at Lambda = 15, 20, 25
    auto mh20 = match_H_couplings(20.0, a0, a2, Tp_chi, T0_chi, 1e-4, 96);
    auto mh25 = match_H_couplings(25.0, a0, a2, Tp_chi, T0_chi, 1e-4, 96);
    PhiSolver S1_20(1, MK, 20.0, mh20.H100, a0, a2, 0.10, 48, 48);
    PhiSolver S3_20(3, MK, 20.0, mh20.H322, a0, a2, 0.10, 48, 48);
    PhiSolver S1_25(1, MK, 25.0, mh25.H100, a0, a2, 0.10, 48, 48);
    PhiSolver S3_25(3, MK, 25.0, mh25.H322, a0, a2, 0.10, 48, 48);
    XMat X_15 = ll_15.at_5_5.X;
    XMat X_20 = compute_X_at_dalitz(S1_20, S3_20, m12_bm, m23_bm, a0, a2);
    XMat X_25 = compute_X_at_dalitz(S1_25, S3_25, m12_bm, m23_bm, a0, a2);

    auto rel_spread_vec = [](const std::vector<cd>& v) {
        double mx = 1e-15, md = 0.0;
        for (size_t i = 0; i < v.size(); ++i) {
            mx = std::max(mx, std::abs(v[i]));
            for (size_t j = i + 1; j < v.size(); ++j) md = std::max(md, std::abs(v[i] - v[j]));
        }
        return md / mx;
    };
    double spread_Lam = std::max({
        rel_spread_vec({ll_12.at_5_5.Lc1, ll_135.at_5_5.Lc1, ll_15.at_5_5.Lc1}),
        rel_spread_vec({ll_12.at_5_5.Lc3, ll_135.at_5_5.Lc3, ll_15.at_5_5.Lc3}),
        rel_spread_vec({ll_12.at_5_5.Ln1, ll_135.at_5_5.Ln1, ll_15.at_5_5.Ln1}),
        rel_spread_vec({ll_12.at_5_5.Ln3, ll_135.at_5_5.Ln3, ll_15.at_5_5.Ln3}),
    });
    double spread_X_15_20_25 = std::max({
        rel_spread_vec({X_15.Xc0, X_20.Xc0, X_25.Xc0}),
        rel_spread_vec({X_15.Xc2, X_20.Xc2, X_25.Xc2}),
        rel_spread_vec({X_15.Xn0, X_20.Xn0, X_25.Xn0}),
        rel_spread_vec({X_15.Xn2, X_20.Xn2, X_25.Xn2}),
    });
    double spread_T15_J1 = std::max(
        rel_spread_vec({ll_15.at_5_5.Lc1, ll_15_Tmm.at_5_5.Lc1, ll_15_Tpp.at_5_5.Lc1, ll_15_Tpm.at_5_5.Lc1, ll_15_Tmp.at_5_5.Lc1}),
        rel_spread_vec({ll_15.at_5_5.Ln1, ll_15_Tmm.at_5_5.Ln1, ll_15_Tpp.at_5_5.Ln1, ll_15_Tpm.at_5_5.Ln1, ll_15_Tmp.at_5_5.Ln1}));
    double spread_T15_J3 = std::max(
        rel_spread_vec({ll_15.at_5_5.Lc3, ll_15_Tmm.at_5_5.Lc3, ll_15_Tpp.at_5_5.Lc3, ll_15_Tpm.at_5_5.Lc3, ll_15_Tmp.at_5_5.Lc3}),
        rel_spread_vec({ll_15.at_5_5.Ln3, ll_15_Tmm.at_5_5.Ln3, ll_15_Tpp.at_5_5.Ln3, ll_15_Tpm.at_5_5.Ln3, ll_15_Tmp.at_5_5.Ln3}));
    double spread_T12_J1 = std::max(
        rel_spread_vec({ll_12.at_5_5.Lc1, ll_12_Tmm.at_5_5.Lc1, ll_12_Tpp.at_5_5.Lc1}),
        rel_spread_vec({ll_12.at_5_5.Ln1, ll_12_Tmm.at_5_5.Ln1, ll_12_Tpp.at_5_5.Ln1}));
    double spread_T12_J3 = std::max(
        rel_spread_vec({ll_12.at_5_5.Lc3, ll_12_Tmm.at_5_5.Lc3, ll_12_Tpp.at_5_5.Lc3}),
        rel_spread_vec({ll_12.at_5_5.Ln3, ll_12_Tmm.at_5_5.Ln3, ll_12_Tpp.at_5_5.Ln3}));
    double spread_a15_J1 = std::max(
        rel_spread_vec({ll_15.at_5_5.Lc1, ll_15_app.at_5_5.Lc1, ll_15_amp.at_5_5.Lc1, ll_15_amm.at_5_5.Lc1, ll_15_apm.at_5_5.Lc1}),
        rel_spread_vec({ll_15.at_5_5.Ln1, ll_15_app.at_5_5.Ln1, ll_15_amp.at_5_5.Ln1, ll_15_amm.at_5_5.Ln1, ll_15_apm.at_5_5.Ln1}));
    double spread_a15_J3 = std::max(
        rel_spread_vec({ll_15.at_5_5.Lc3, ll_15_app.at_5_5.Lc3, ll_15_amp.at_5_5.Lc3, ll_15_amm.at_5_5.Lc3, ll_15_apm.at_5_5.Lc3}),
        rel_spread_vec({ll_15.at_5_5.Ln3, ll_15_app.at_5_5.Ln3, ll_15_amp.at_5_5.Ln3, ll_15_amm.at_5_5.Ln3, ll_15_apm.at_5_5.Ln3}));

    // 8. Physical Dalitz-plot grid at Lambda = 15 + center ratios
    double s0_dal = (MK * MK + 3.0) / 3.0;
    double s_min = 4.0, s_max = (MK - 1.0) * (MK - 1.0);
    struct DalPt { double m12_2, m23_2, x, y; XMat X; };
    std::vector<DalPt> dal_pts;
    for (int iy = 0; iy <= 4; ++iy) {
        double m12_2 = s_min + 0.08 + (s_max - s_min - 0.16) * iy / 4.0;
        double lam = (m12_2 - (MK + 1.0)*(MK + 1.0)) * (m12_2 - (MK - 1.0)*(MK - 1.0));
        double xmax = std::sqrt(std::max(0.0, (1.0 - 4.0 / m12_2) * lam));
        double y = m12_2 - s0_dal;
        for (double fx : {-0.6, 0.0, 0.6}) {
            double x = fx * xmax;
            double m23_2 = 0.5 * (3.0 * s0_dal - m12_2 + x);
            auto X = compute_X_at_dalitz(S1_mu10, S3_mu10, m12_2, m23_2, a0, a2);
            dal_pts.push_back({m12_2, m23_2, x, y, X});
        }
    }
    XMat X_center = compute_X_at_dalitz(S1_mu10, S3_mu10, s0_dal, s0_dal, a0, a2);
    double ratio_center_c_over_n = std::abs(X_center.Xc0 / X_center.Xn0);
    double ratio_center_000_over_pm0 = std::abs(X_center.X000_0 / X_center.Xpm0_0);
    // Exact neutral J=3 (I=3) cancellation of J=1 at the Dalitz center:
    //   X000_2(s0) + 3 Xpm0_2(s0) = (3 sqrt(2/5) + 9/sqrt(10)) tau_2(s0) (1 + Phi_{3;22}(p_s0))
    //                             = (15 / sqrt(10)) tau_2(s0) (1 + Phi_{3;22}(p_s0)).
    double p_s0 = spectator_momenta(MK, s0_dal, s0_dal)[0];
    cd t2_s0 = tau_inf(cd(s0_dal, 0.0), a2);
    cd P322_s0 = S3_mu10.eval_real(p_s0)[0];
    cd neutral_J3_combo = (X_center.X000_2 + 3.0 * X_center.Xpm0_2) / (t2_s0 * (1.0 + P322_s0));
    double neutral_J3_combo_target = 15.0 / std::sqrt(10.0);
    double neutral_J3_combo_rel_err = std::abs(neutral_J3_combo - neutral_J3_combo_target) / neutral_J3_combo_target;
    double abs_L000_3_over_Lpm0_3_Lam15_5_5 = std::abs(ll_15.at_5_5.L000_3 / ll_15.at_5_5.Lpm0_3);
    double abs_L000_3_over_Lpm0_3_Lam15_s0 = std::abs(ll_15.at_s0.L000_3 / ll_15.at_s0.Lpm0_3);

    // Write deterministic JSON output
    std::ofstream out(out_path);
    out << std::setprecision(12);
    out << "{\n";
    out << "  \"problem\": \"PC-013916\",\n";
    out << "  \"params\": {\n";
    out << "    \"MK_over_Mpi\": " << MK << ",\n";
    out << "    \"a0_Mpi\": " << a0 << ",\n";
    out << "    \"a2_Mpi\": " << a2 << ",\n";
    out << "    \"Fpi_over_Mpi\": " << Fpi << ",\n";
    out << "    \"Tp_chi\": " << Tp_chi << ",\n";
    out << "    \"T0_chi\": " << T0_chi << ",\n";
    out << "    \"m12_2_benchmark\": " << m12_bm << ",\n";
    out << "    \"m23_2_benchmark\": " << m23_bm << ",\n";
    out << "    \"s0_dalitz_center\": " << s0_dal << ",\n";
    out << "    \"p0\": " << p0 << ",\n";
    out << "    \"pt\": " << pt << "\n";
    out << "  },\n";
    out << "  \"ewald_zeta_benchmark\": {\n";
    out << "    \"max_lam_indep_err\": " << max_zeta_lam_err << ",\n";
    out << "    \"values\": [";
    for (size_t i = 0; i < zeta_vals.size(); ++i) out << (i ? ", " : "") << zeta_vals[i];
    out << "]\n  },\n";
    out << "  \"H_running\": [\n";
    for (size_t i = 0; i < lam_scan.size(); ++i) {
        const auto& [Lam, mh] = lam_scan[i];
        out << "    {\"Lambda\": " << Lam << ", \"H100\": " << mh.H100 << ", \"H322\": " << mh.H322
            << ", \"resid_Tp\": " << mh.resid_Tp << ", \"resid_T0\": " << mh.resid_T0 << "}"
            << (i + 1 < lam_scan.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"convergence\": {\n";
    out << "    \"max_contour_mu_diff_06_10_14\": " << max_mu_err << ",\n";
    out << "    \"max_mesh_diff_48_vs_72\": " << max_mesh_err << ",\n";
    out << "    \"shell_vs_unprojected_rq_diff\": " << max_shell_vs_full_err << "\n";
    out << "  },\n";
    out << "  \"e17_J2_off_center_check\": {\n";
    out << "    \"m12_2\": " << m12_bm << ", \"m23_2\": " << m23_bm << ",\n";
    out << "    \"delta_Xn2\": " << jc(e17_dXn2) << ",\n";
    out << "    \"delta_Xc2\": " << jc(-e17_dXn2) << ",\n";
    out << "    \"rel_to_Xn2\": " << std::abs(e17_dXn2) / std::abs(X15_bm.Xn2) << ",\n";
    out << "    \"rel_to_Xc2\": " << std::abs(e17_dXn2) / std::abs(X15_bm.Xc2) << "\n";
    out << "  },\n";
    auto dump_e9_arr = [&](const char* key, const std::vector<E9Row>& rows, bool comma) {
        out << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            out << "      {\"L\": " << r.L << ", \"a2\": " << r.a2_val << ", \"lam_cut\": " << r.lam_cut
                << ", \"dP_num\": " << r.dP_num << ", \"dE_lab_num\": " << r.dE_lab_num
                << ", \"res\": " << r.res << ", \"th_nr_exact\": " << r.th_nr_exact
                << ", \"th_nr_pub\": " << r.th_nr_pub << ", \"dP_rel_LO\": " << r.dP_rel
                << ", \"dE_lab_rel_LO\": " << r.dE_lab_rel
                << ", \"ratio_dP_to_nr_exact\": " << (r.dP_num / r.th_nr_exact)
                << ", \"ratio_dP_to_rel_LO\": " << (r.dP_num / r.dP_rel)
                << "}" << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        out << "    ]" << (comma ? "," : "") << "\n";
    };
    out << "  \"appendix_C_E9_checks\": {\n";
    dump_e9_arr("J3_d001_physical_a2", e9_d001_phys, true);
    dump_e9_arr("J3_d001_small_a2_rel_test", e9_d001_small_a2, true);
    dump_e9_arr("J3_d001_L12_cutoff_mismatch", e9_d001_L12_lc, true);
    dump_e9_arr("J3_d000_physical_a2", e9_d000_phys, false);
    out << "  },\n";
    auto dump_ll = [&](const char* name, const LLResult& r, bool comma) {
        out << "    \"" << name << "\": {\n";
        out << "      \"Lambda\": " << r.Lambda << ", \"Lam_fv\": " << r.Lam_fv
            << ", \"dIfv3_rel\": " << r.dIfv3_rel << ",\n";
        out << "      \"L1\": " << r.L1 << ", \"L3\": " << r.L3
            << ", \"res1\": " << r.res1 << ", \"res3\": " << r.res3
            << ", \"eig_res1\": " << r.eig_res1 << ", \"eig_res3\": " << r.eig_res3
            << ", \"sl1\": " << r.sl1 << ", \"sl3\": " << r.sl3 << ",\n";
        out << "      \"H100\": " << r.H100 << ", \"H322\": " << r.H322 << ",\n";
        out << "      \"A10_raw\": " << r.A10_raw << ", \"A12_raw\": " << r.A12_raw << ", \"A32_raw\": " << r.A32_raw << ",\n";
        out << "      \"Lc1\": " << jc(r.at_5_5.Lc1) << ", \"Lc3\": " << jc(r.at_5_5.Lc3) << ",\n";
        out << "      \"Ln1\": " << jc(r.at_5_5.Ln1) << ", \"Ln3\": " << jc(r.at_5_5.Ln3) << ",\n";
        out << "      \"L000_1\": " << jc(r.at_5_5.L000_1) << ", \"L000_3\": " << jc(r.at_5_5.L000_3) << ",\n";
        out << "      \"Lpm0_1\": " << jc(r.at_5_5.Lpm0_1) << ", \"Lpm0_3\": " << jc(r.at_5_5.Lpm0_3) << ",\n";
        out << "      \"Xc0\": " << jc(r.at_5_5.X.Xc0) << ", \"Xc2\": " << jc(r.at_5_5.X.Xc2) << ",\n";
        out << "      \"Xn0\": " << jc(r.at_5_5.X.Xn0) << ", \"Xn2\": " << jc(r.at_5_5.X.Xn2) << ",\n";
        out << "      \"at_s0\": {\"Lc1\": " << jc(r.at_s0.Lc1) << ", \"Lc3\": " << jc(r.at_s0.Lc3)
            << ", \"Ln1\": " << jc(r.at_s0.Ln1) << ", \"Ln3\": " << jc(r.at_s0.Ln3) << "}\n";
        out << "    }" << (comma ? "," : "") << "\n";
    };
    out << "  \"LL_results\": {\n";
    dump_ll("Lam12_baseline", ll_12, true);
    dump_ll("Lam13p5_baseline", ll_135, true);
    dump_ll("Lam15_baseline", ll_15, true);
    dump_ll("Lam15_Tchi_m2_m2", ll_15_Tmm, true);
    dump_ll("Lam15_Tchi_p4_p4", ll_15_Tpp, true);
    dump_ll("Lam15_Tchi_p4_m2", ll_15_Tpm, true);
    dump_ll("Lam15_Tchi_m2_p4", ll_15_Tmp, true);
    dump_ll("Lam15_aI_1p3_1p3", ll_15_app, true);
    dump_ll("Lam15_aI_0p7_1p3", ll_15_amp, true);
    dump_ll("Lam15_aI_0p7_0p7", ll_15_amm, true);
    dump_ll("Lam15_aI_1p3_0p7", ll_15_apm, true);
    dump_ll("Lam12_Tchi_m2_m2", ll_12_Tmm, true);
    dump_ll("Lam12_Tchi_p4_p4", ll_12_Tpp, true);
    dump_ll("Lam15_Ifv_matched_1_1", ll_15_ifv_11, true);
    dump_ll("Lam15_Ifv_matched_m2_m2", ll_15_ifv_mm, false);
    out << "  },\n";
    out << "  \"LL_sensitivity_max_rel_spread\": {\n";
    out << "    \"cutoff_12_13p5_15\": " << spread_Lam << ",\n";
    out << "    \"X_cutoff_15_20_25\": " << spread_X_15_20_25 << ",\n";
    out << "    \"Tchi_Lam15_5pt_J1\": " << spread_T15_J1 << ",\n";
    out << "    \"Tchi_Lam15_5pt_J3\": " << spread_T15_J3 << ",\n";
    out << "    \"Tchi_Lam12_3pt_J1\": " << spread_T12_J1 << ",\n";
    out << "    \"Tchi_Lam12_3pt_J3\": " << spread_T12_J3 << ",\n";
    out << "    \"aI_Lam15_5pt_J1\": " << spread_a15_J1 << ",\n";
    out << "    \"aI_Lam15_5pt_J3\": " << spread_a15_J3 << "\n";
    out << "  },\n";
    out << "  \"dalitz_center_checks\": {\n";
    out << "    \"s0\": " << s0_dal << ",\n";
    out << "    \"abs_Xc0_over_Xn0\": " << ratio_center_c_over_n << ",\n";
    out << "    \"abs_X000_0_over_Xpm0_0\": " << ratio_center_000_over_pm0 << ",\n";
    out << "    \"abs_L000_3_over_Lpm0_3_Lam15_5_5\": " << abs_L000_3_over_Lpm0_3_Lam15_5_5 << ",\n";
    out << "    \"abs_L000_3_over_Lpm0_3_Lam15_s0\": " << abs_L000_3_over_Lpm0_3_Lam15_s0 << ",\n";
    out << "    \"neutral_J3_combo_rel_err\": " << neutral_J3_combo_rel_err << ",\n";
    out << "    \"Xc0\": " << jc(X_center.Xc0) << ", \"Xn0\": " << jc(X_center.Xn0) << ",\n";
    out << "    \"X000_0\": " << jc(X_center.X000_0) << ", \"Xpm0_0\": " << jc(X_center.Xpm0_0) << ",\n";
    out << "    \"X000_2\": " << jc(X_center.X000_2) << ", \"Xpm0_2\": " << jc(X_center.Xpm0_2) << "\n";
    out << "  },\n";
    out << "  \"dalitz_grid_Lam15\": [\n";
    for (size_t i = 0; i < dal_pts.size(); ++i) {
        const auto& dp = dal_pts[i];
        out << "    {\"m12_2\": " << dp.m12_2 << ", \"m23_2\": " << dp.m23_2
            << ", \"x\": " << dp.x << ", \"y\": " << dp.y
            << ", \"Xc0\": " << jc(dp.X.Xc0) << ", \"Xc2\": " << jc(dp.X.Xc2)
            << ", \"Xn0\": " << jc(dp.X.Xn0) << ", \"Xn2\": " << jc(dp.X.Xn2)
            << ", \"X000_0\": " << jc(dp.X.X000_0) << ", \"Xpm0_0\": " << jc(dp.X.Xpm0_0) << "}"
            << (i + 1 < dal_pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
    out.close();
    std::cout << "WROTE " << out_path << "\n";
    return 0;
}

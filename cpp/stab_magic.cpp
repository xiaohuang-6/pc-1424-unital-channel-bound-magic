// Zero-dependency ISO C++17 exact STAB_3 (1,080) & STAB_5 (2,423,520) optimizer
// for PC-1424: Finite-query bound magic from unital qubit channels.
//
// Uses the exact canonical affine-quadratic parameterization of pure n-qubit stabilizer
// states and a Fast Walsh-Hadamard Transform (FWHT) over phase characters, achieving
// ~0.03 s per full 2,423,520-state STAB_5 sweep on 1 CPU core.
//
// Usage:
//   stab_magic --out data/cpp_results.json
//   stab_magic --fast --out /tmp/fast.json
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using cd = std::complex<double>;
using Mat3 = std::array<std::array<double, 3>, 3>;

static constexpr int MAXN = 5;
static constexpr double PI = 3.141592653589793238462643383279502884;

struct Pauli {
    cd m[2][2];
};

static const Pauli P_I = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
static const Pauli P_X = {{{cd(0, 0), cd(1, 0)}, {cd(1, 0), cd(0, 0)}}};
static const Pauli P_Y = {{{cd(0, 0), cd(0, -1)}, {cd(0, 1), cd(0, 0)}}};
static const Pauli P_Z = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(-1, 0)}}};
static const Pauli P1[4] = {P_I, P_X, P_Y, P_Z};
static const Pauli ST[4] = {P_I, P_X, {{{cd(0, 0), cd(0, 1)}, {cd(0, -1), cd(0, 0)}}}, P_Z};

std::array<std::array<cd, 4>, 4> build_JT(const Mat3 &R) {
    std::array<std::array<cd, 4>, 4> J{};
    for (int a = 0; a < 4; ++a) J[a][a] = cd(0.25, 0.0);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double c = 0.25 * R[i][j];
            if (c == 0.0) continue;
            for (int r0 = 0; r0 < 2; ++r0)
                for (int o0 = 0; o0 < 2; ++o0)
                    for (int r1 = 0; r1 < 2; ++r1)
                        for (int o1 = 0; o1 < 2; ++o1)
                            J[2 * r0 + o0][2 * r1 + o1] +=
                                c * ST[j + 1].m[r0][r1] * P1[i + 1].m[o0][o1];
        }
    }
    std::array<std::array<cd, 4>, 4> JT{};
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            JT[a][b] = J[b][a];
    return JT;
}

double min_eig_4x4(const std::array<std::array<cd, 4>, 4> &A) {
    double S[8][8]{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            S[i][j] = A[i][j].real();
            S[i + 4][j + 4] = A[i][j].real();
            S[i][j + 4] = -A[i][j].imag();
            S[i + 4][j] = A[i][j].imag();
        }
    for (int it = 0; it < 400; ++it) {
        int p = 0, q = 1;
        double mx = 0.0;
        for (int i = 0; i < 8; ++i)
            for (int j = i + 1; j < 8; ++j)
                if (std::abs(S[i][j]) > mx) { mx = std::abs(S[i][j]); p = i; q = j; }
        if (mx < 1e-15) break;
        double theta = 0.5 * std::atan2(2.0 * S[p][q], S[q][q] - S[p][p]);
        double c = std::cos(theta), s = std::sin(theta);
        double app = S[p][p], aqq = S[q][q], apq = S[p][q];
        S[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        S[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        S[p][q] = S[q][p] = 0.0;
        for (int r = 0; r < 8; ++r) {
            if (r == p || r == q) continue;
            double srp = S[r][p], srq = S[r][q];
            S[r][p] = S[p][r] = c * srp - s * srq;
            S[r][q] = S[q][r] = s * srp + c * srq;
        }
    }
    double mn = S[0][0];
    for (int i = 1; i < 8; ++i) mn = std::min(mn, S[i][i]);
    return mn;
}

template <typename T>
inline void fwht(T *a, int len) {
    for (int h = 1; h < len; h <<= 1) {
        for (int i = 0; i < len; i += (h << 1)) {
            for (int j = i; j < i + h; ++j) {
                T x = a[j], y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
        }
    }
}

struct Subspace {
    int k = 0;
    int piv_mask = 0;
    std::array<int, MAXN> basis{};
    int v0 = 0;
};

std::vector<Subspace> build_all_subspaces(int n) {
    std::vector<Subspace> out;
    for (int k = 0; k <= n; ++k) {
        for (int pmask = 0; pmask < (1 << n); ++pmask) {
            if (__builtin_popcount(pmask) != k) continue;
            std::vector<int> pivs, frees;
            for (int b = n - 1; b >= 0; --b) {
                if ((pmask >> b) & 1) pivs.push_back(b);
                else frees.push_back(b);
            }
            std::vector<std::pair<int, int>> slots;
            for (int r = 0; r < k; ++r)
                for (int f : frees)
                    if (f < pivs[r]) slots.push_back({r, f});
            int ns = static_cast<int>(slots.size());
            int nf = static_cast<int>(frees.size());
            for (int sm = 0; sm < (1 << ns); ++sm) {
                std::array<int, MAXN> basis{};
                for (int r = 0; r < k; ++r) basis[r] = (1 << pivs[r]);
                for (int i = 0; i < ns; ++i)
                    if ((sm >> i) & 1) basis[slots[i].first] |= (1 << slots[i].second);
                for (int vm = 0; vm < (1 << nf); ++vm) {
                    int v0 = 0;
                    for (int i = 0; i < nf; ++i)
                        if ((vm >> i) & 1) v0 |= (1 << frees[i]);
                    out.push_back(Subspace{k, pmask, basis, v0});
                }
            }
        }
    }
    return out;
}

struct StabStateSpec {
    Subspace sp;
    int Q = 0;
    int alpha = 0;
    int beta = 0;
};

std::vector<cd> state_vec(int n, const StabStateSpec &st) {
    int dim = 1 << n;
    std::vector<cd> v(dim, cd(0.0, 0.0));
    int k = st.sp.k;
    double norm = 1.0 / std::sqrt(static_cast<double>(1 << k));
    static const cd ipow[4] = {cd(1, 0), cd(0, 1), cd(-1, 0), cd(0, -1)};
    for (int u = 0; u < (1 << k); ++u) {
        int x = st.sp.v0;
        int ph = 0;
        int idx = 0;
        for (int a = 0; a < k; ++a) {
            if ((u >> a) & 1) {
                x ^= st.sp.basis[a];
                ph += ((st.alpha >> a) & 1) + 2 * ((st.beta >> a) & 1);
            }
            for (int b = a + 1; b < k; ++b) {
                if (((st.Q >> idx) & 1) && (((u >> a) & 1) && ((u >> b) & 1))) ph += 2;
                ++idx;
            }
        }
        v[x] = norm * ipow[ph & 3];
    }
    return v;
}

template <int L>
std::vector<cd> build_op(const std::array<std::array<cd, 4>, 4> &JT,
                         const std::array<std::array<cd, 2>, 2> &Op) {
    constexpr int dim = 1 << (2 * L + 1);
    std::vector<cd> M(dim * dim, cd(0.0, 0.0));
    for (int r = 0; r < dim; ++r) {
        int ro = r & 1;
        int r1 = (r >> 1) & 3;
        int r2 = (L == 2) ? ((r >> 3) & 3) : 0;
        for (int c = 0; c < dim; ++c) {
            int co = c & 1;
            int c1 = (c >> 1) & 3;
            int c2 = (L == 2) ? ((c >> 3) & 3) : 0;
            cd val = Op[ro][co] * JT[r1][c1];
            if constexpr (L == 2) val *= JT[r2][c2];
            M[r * dim + c] = val;
        }
    }
    return M;
}

cd expect_direct(int l, const std::array<std::array<cd, 4>, 4> &JT,
                 const std::array<std::array<cd, 2>, 2> &Op, const StabStateSpec &st) {
    int n = 2 * l + 1;
    auto v = state_vec(n, st);
    int dim = 1 << n;
    cd sum(0.0, 0.0);
    for (int r = 0; r < dim; ++r) {
        if (std::norm(v[r]) == 0.0) continue;
        int ro = r & 1;
        int r1 = (r >> 1) & 3;
        int r2 = (l == 2) ? ((r >> 3) & 3) : 0;
        cd row_acc(0.0, 0.0);
        for (int c = 0; c < dim; ++c) {
            if (std::norm(v[c]) == 0.0) continue;
            int co = c & 1;
            int c1 = (c >> 1) & 3;
            int c2 = (l == 2) ? ((c >> 3) & 3) : 0;
            cd val = Op[ro][co] * JT[r1][c1];
            if (l == 2) val *= JT[r2][c2];
            row_acc += val * v[c];
        }
        sum += std::conj(v[r]) * row_acc;
    }
    return sum;
}

std::array<double, 3> bloch_of_spec(int l, const std::array<std::array<cd, 4>, 4> &JT,
                                    const StabStateSpec &st) {
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    double p = expect_direct(l, JT, OpI, st).real();
    std::array<double, 3> b{};
    for (int k = 0; k < 3; ++k) {
        std::array<std::array<cd, 2>, 2> Op = {{{P1[k + 1].m[0][0], P1[k + 1].m[0][1]},
                                                {P1[k + 1].m[1][0], P1[k + 1].m[1][1]}}};
        b[k] = expect_direct(l, JT, Op, st).real() / p;
    }
    return b;
}

// Classify pure stabilizer state on (F=q0, O1=q1, R1=q2, O2=q3, R2=q4):
//   1 = fixed stabilizer (q0 pure)
//   2 = 1-use prepare-and-measure (exists j with R_j pure and (O_j, F) pure)
//   0 = non-trivial (entanglement-assisted or genuinely 2-use)
int classify_spec(int l, const StabStateSpec &st) {
    int n = 2 * l + 1;
    auto v = state_vec(n, st);
    auto is_pure_subset = [&](int mask) -> bool {
        std::vector<int> s_bits, b_bits;
        for (int q = 0; q < n; ++q) {
            if ((mask >> q) & 1) s_bits.push_back(q);
            else b_bits.push_back(q);
        }
        int ds = 1 << s_bits.size();
        int db = 1 << b_bits.size();
        std::vector<cd> base(ds, cd(0.0, 0.0));
        double base_nrm = 0.0;
        bool has_base = false;
        for (int bb = 0; bb < db; ++bb) {
            std::vector<cd> cur(ds, cd(0.0, 0.0));
            double nrm = 0.0;
            for (int ss = 0; ss < ds; ++ss) {
                int x = 0;
                for (size_t i = 0; i < s_bits.size(); ++i) if ((ss >> i) & 1) x |= (1 << s_bits[i]);
                for (size_t i = 0; i < b_bits.size(); ++i) if ((bb >> i) & 1) x |= (1 << b_bits[i]);
                cur[ss] = v[x];
                nrm += std::norm(v[x]);
            }
            if (nrm < 1e-12) continue;
            if (!has_base) {
                has_base = true; base = cur; base_nrm = nrm;
            } else {
                cd ip(0.0, 0.0);
                for (int ss = 0; ss < ds; ++ss) ip += std::conj(base[ss]) * cur[ss];
                if (std::abs(std::norm(ip) - base_nrm * nrm) > 1e-9) return false;
            }
        }
        return true;
    };
    if (is_pure_subset(1)) return 1;
    for (int j = 0; j < l; ++j) {
        int out_q = 2 * j + 1;
        int ref_q = 2 * j + 2;
        if (is_pure_subset(1 << ref_q) && is_pure_subset((1 << out_q) | 1)) return 2;
    }
    return 0;
}

struct EvalResult {
    uint64_t total_states = 0;
    uint64_t nonzero_p = 0;
    uint64_t neg = 0;
    uint64_t tie_zero = 0;
    uint64_t tie_fix = 0;
    uint64_t tie_pm = 0;
    uint64_t tie_nt = 0;
    double min_ratio = 1e9;
    double min_ratio_p = 0.0;
    double min_ratio_w = 0.0;
    double min_pos_w = 1e9;
    double min_pos_w_p = 0.0;
    std::array<double, 3> best_bloch{};
    StabStateSpec best_spec{};
    bool has_nt_sample = false;
    StabStateSpec nt_sample{};
};

template <int L>
EvalResult eval_all(const std::vector<Subspace> &subs,
                    const std::array<std::array<cd, 4>, 4> &JT,
                    bool check_ties = false) {
    constexpr int n = 2 * L + 1;
    constexpr int dim = 1 << n;
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    std::array<std::array<cd, 2>, 2> OpW = {{{cd(0, 0), cd(-1, 1)}, {cd(-1, -1), cd(2, 0)}}};
    auto MW = build_op<L>(JT, OpW);
    auto MP = build_op<L>(JT, OpI);

    EvalResult res;
    constexpr int MAXD = 1 << n;
    cd GW[MAXD][MAXD];
    cd GP[MAXD][MAXD];
    double fW[MAXD], fP[MAXD];
    int x_arr[MAXD];
    int q_sym_row[MAXN];
    int q_d_par[MAXD];
    int qsym_d[MAXD];

    for (const auto &sp : subs) {
        int k = sp.k;
        int D = 1 << k;
        double invD = 1.0 / static_cast<double>(D);
        for (int u = 0; u < D; ++u) {
            int x = sp.v0;
            for (int a = 0; a < k; ++a) if ((u >> a) & 1) x ^= sp.basis[a];
            x_arr[u] = x;
        }
        for (int d = 0; d < D; ++d) {
            for (int u = 0; u < D; ++u) {
                int r = x_arr[u], c = x_arr[u ^ d];
                GW[d][u] = MW[r * dim + c] * invD;
                GP[d][u] = MP[r * dim + c] * invD;
            }
            fwht(GW[d], D);
            fwht(GP[d], D);
        }
        int npairs = k * (k - 1) / 2;
        int nQ = 1 << npairs;
        int nA = 1 << k;
        int pa[16], pb[16];
        int idx = 0;
        for (int a = 0; a < k; ++a)
            for (int b = a + 1; b < k; ++b) { pa[idx] = a; pb[idx] = b; ++idx; }

        for (int Q = 0; Q < nQ; ++Q) {
            for (int a = 0; a < k; ++a) q_sym_row[a] = 0;
            for (int p = 0; p < npairs; ++p) {
                if ((Q >> p) & 1) {
                    q_sym_row[pa[p]] |= (1 << pb[p]);
                    q_sym_row[pb[p]] |= (1 << pa[p]);
                }
            }
            for (int d = 0; d < D; ++d) {
                int qp = 0;
                for (int p = 0; p < npairs; ++p)
                    if (((Q >> p) & 1) && ((d >> pa[p]) & 1) && ((d >> pb[p]) & 1)) qp ^= 1;
                q_d_par[d] = qp;
                int mm = 0;
                for (int a = 0; a < k; ++a) if ((d >> a) & 1) mm ^= q_sym_row[a];
                qsym_d[d] = mm;
            }

            for (int alpha = 0; alpha < nA; ++alpha) {
                for (int d = 0; d < D; ++d) {
                    int m = qsym_d[d] ^ (alpha & d);
                    int ph = (__builtin_popcount(alpha & d) + 2 * q_d_par[d]) & 3;
                    cd gw = GW[d][m], gp = GP[d][m];
                    switch (ph) {
                        case 0: fW[d] =  gw.real(); fP[d] =  gp.real(); break;
                        case 1: fW[d] = -gw.imag(); fP[d] = -gp.imag(); break;
                        case 2: fW[d] = -gw.real(); fP[d] = -gp.real(); break;
                        case 3: fW[d] =  gw.imag(); fP[d] =  gp.imag(); break;
                    }
                }
                fwht(fW, D);
                fwht(fP, D);
                for (int beta = 0; beta < D; ++beta) {
                    ++res.total_states;
                    double p = fP[beta];
                    if (p <= 1e-12) continue;
                    ++res.nonzero_p;
                    double w = fW[beta];
                    double r = w / p;
                    if (w < -1e-12) {
                        ++res.neg;
                    } else if (std::abs(w) <= 1e-12) {
                        ++res.tie_zero;
                        if (check_ties) {
                            StabStateSpec st{sp, Q, alpha, beta};
                            int cls = classify_spec(L, st);
                            if (cls == 1) ++res.tie_fix;
                            else if (cls == 2) ++res.tie_pm;
                            else {
                                ++res.tie_nt;
                                if (!res.has_nt_sample) {
                                    res.has_nt_sample = true;
                                    res.nt_sample = st;
                                }
                            }
                        }
                    } else {
                        if (w < res.min_pos_w) {
                            res.min_pos_w = w;
                            res.min_pos_w_p = p;
                        }
                    }
                    if (r < res.min_ratio) {
                        res.min_ratio = r;
                        res.min_ratio_p = p;
                        res.min_ratio_w = w;
                        res.best_spec = StabStateSpec{sp, Q, alpha, beta};
                    }
                }
            }
        }
    }
    res.best_bloch = bloch_of_spec(L, JT, res.best_spec);
    return res;
}

struct PathCertResult {
    double min_f = 1e9;
    double min_f_t = 0.0;
    uint64_t n_viol = 0;
    uint64_t total_states = 0;
    StabStateSpec min_spec{};
};

// Certify f(t) = <phi | (W - L1(t*eps_max)*I) x (J(t*eps_max)^T)^{xL} | phi> >= 0
// for EVERY continuous t in [0, 1] and EVERY pure stabilizer state in STAB_{2L+1},
// using exact degree-<=3 interpolation at t = 0, 1/3, 2/3, 1 and analytical minimization.
template <int L>
PathCertResult eval_path_cert(const std::vector<Subspace> &subs,
                              const std::array<std::array<std::array<cd, 4>, 4>, 4> &JT_arr,
                              const std::array<double, 4> &L1_arr,
                              double tol = 1e-11) {
    constexpr int n = 2 * L + 1;
    constexpr int dim = 1 << n;
    constexpr int MAXD = 1 << n;
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    std::array<std::array<cd, 2>, 2> OpW = {{{cd(0, 0), cd(-1, 1)}, {cd(-1, -1), cd(2, 0)}}};
    std::array<std::vector<cd>, 4> MD;
    for (int s = 0; s < 4; ++s) {
        std::array<std::array<cd, 2>, 2> OpD = {{{OpW[0][0] - L1_arr[s] * OpI[0][0], OpW[0][1]},
                                                 {OpW[1][0], OpW[1][1] - L1_arr[s] * OpI[1][1]}}};
        MD[s] = build_op<L>(JT_arr[s], OpD);
    }

    PathCertResult res;
    static cd GD[4][MAXD][MAXD];
    double fD[4][MAXD];
    int x_arr[MAXD];
    int q_sym_row[MAXN];
    int q_d_par[MAXD];
    int qsym_d[MAXD];

    auto eval_cubic_min = [](double y0, double y1, double y2, double y3, double &tmin_out) -> double {
        double c0 = y0;
        double c1 = -5.5 * y0 + 9.0 * y1 - 4.5 * y2 + y3;
        double c2 = 9.0 * y0 - 22.5 * y1 + 18.0 * y2 - 4.5 * y3;
        double c3 = -4.5 * y0 + 13.5 * y1 - 13.5 * y2 + 4.5 * y3;
        auto val = [&](double t) { return c0 + t * (c1 + t * (c2 + t * c3)); };
        double mn = y0, tm = 0.0;
        if (y3 < mn) { mn = y3; tm = 1.0; }
        double a = 3.0 * c3, b = 2.0 * c2, c = c1;
        if (std::abs(a) < 1e-18) {
            if (std::abs(b) > 1e-18) {
                double t = -c / b;
                if (t > 0.0 && t < 1.0) {
                    double v = val(t);
                    if (v < mn) { mn = v; tm = t; }
                }
            }
        } else {
            double disc = b * b - 4.0 * a * c;
            if (disc >= 0.0) {
                double sd = std::sqrt(disc);
                for (double t : {(-b - sd) / (2.0 * a), (-b + sd) / (2.0 * a)}) {
                    if (t > 0.0 && t < 1.0) {
                        double v = val(t);
                        if (v < mn) { mn = v; tm = t; }
                    }
                }
            }
        }
        tmin_out = tm;
        return mn;
    };

    for (const auto &sp : subs) {
        int k = sp.k;
        int D = 1 << k;
        double invD = 1.0 / static_cast<double>(D);
        for (int u = 0; u < D; ++u) {
            int x = sp.v0;
            for (int a = 0; a < k; ++a) if ((u >> a) & 1) x ^= sp.basis[a];
            x_arr[u] = x;
        }
        for (int d = 0; d < D; ++d) {
            for (int s = 0; s < 4; ++s) {
                for (int u = 0; u < D; ++u) {
                    int r = x_arr[u], c = x_arr[u ^ d];
                    GD[s][d][u] = MD[s][r * dim + c] * invD;
                }
                fwht(GD[s][d], D);
            }
        }
        int npairs = k * (k - 1) / 2;
        int nQ = 1 << npairs;
        int nA = 1 << k;
        int pa[16], pb[16];
        int idx = 0;
        for (int a = 0; a < k; ++a)
            for (int b = a + 1; b < k; ++b) { pa[idx] = a; pb[idx] = b; ++idx; }

        for (int Q = 0; Q < nQ; ++Q) {
            for (int a = 0; a < k; ++a) q_sym_row[a] = 0;
            for (int p = 0; p < npairs; ++p) {
                if ((Q >> p) & 1) {
                    q_sym_row[pa[p]] |= (1 << pb[p]);
                    q_sym_row[pb[p]] |= (1 << pa[p]);
                }
            }
            for (int d = 0; d < D; ++d) {
                int qp = 0;
                for (int p = 0; p < npairs; ++p)
                    if (((Q >> p) & 1) && ((d >> pa[p]) & 1) && ((d >> pb[p]) & 1)) qp ^= 1;
                q_d_par[d] = qp;
                int mm = 0;
                for (int a = 0; a < k; ++a) if ((d >> a) & 1) mm ^= q_sym_row[a];
                qsym_d[d] = mm;
            }
            for (int alpha = 0; alpha < nA; ++alpha) {
                for (int d = 0; d < D; ++d) {
                    int m = qsym_d[d] ^ (alpha & d);
                    int ph = (__builtin_popcount(alpha & d) + 2 * q_d_par[d]) & 3;
                    for (int s = 0; s < 4; ++s) {
                        cd g = GD[s][d][m];
                        switch (ph) {
                            case 0: fD[s][d] =  g.real(); break;
                            case 1: fD[s][d] = -g.imag(); break;
                            case 2: fD[s][d] = -g.real(); break;
                            case 3: fD[s][d] =  g.imag(); break;
                        }
                    }
                }
                for (int s = 0; s < 4; ++s) fwht(fD[s], D);
                for (int beta = 0; beta < D; ++beta) {
                    ++res.total_states;
                    double tmin = 0.0;
                    double mn = eval_cubic_min(fD[0][beta], fD[1][beta], fD[2][beta], fD[3][beta], tmin);
                    if (mn < -tol) ++res.n_viol;
                    if (mn < res.min_f) {
                        res.min_f = mn;
                        res.min_f_t = tmin;
                        res.min_spec = StabStateSpec{sp, Q, alpha, beta};
                    }
                }
            }
        }
    }
    return res;
}

template <int L>
uint64_t count_improve_vs_L1(const std::vector<Subspace> &subs,
                             const std::array<std::array<cd, 4>, 4> &JT,
                             double L1_ref,
                             double &min_adv_out,
                             double tol = 1e-12) {
    constexpr int n = 2 * L + 1;
    constexpr int dim = 1 << n;
    constexpr int MAXD = 1 << n;
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    std::array<std::array<cd, 2>, 2> OpD = {{{cd(-L1_ref, 0), cd(-1, 1)}, {cd(-1, -1), cd(2 - L1_ref, 0)}}};
    auto MD = build_op<L>(JT, OpD);
    auto MP = build_op<L>(JT, OpI);
    cd GD[MAXD][MAXD], GP[MAXD][MAXD];
    double fD[MAXD], fP[MAXD];
    int x_arr[MAXD], q_sym_row[MAXN], q_d_par[MAXD], qsym_d[MAXD];
    uint64_t n_imp = 0;
    double mn = 1e9;
    for (const auto &sp : subs) {
        int k = sp.k, D = 1 << k;
        double invD = 1.0 / static_cast<double>(D);
        for (int u = 0; u < D; ++u) {
            int x = sp.v0;
            for (int a = 0; a < k; ++a) if ((u >> a) & 1) x ^= sp.basis[a];
            x_arr[u] = x;
        }
        for (int d = 0; d < D; ++d) {
            for (int u = 0; u < D; ++u) {
                int r = x_arr[u], c = x_arr[u ^ d];
                GD[d][u] = MD[r * dim + c] * invD;
                GP[d][u] = MP[r * dim + c] * invD;
            }
            fwht(GD[d], D);
            fwht(GP[d], D);
        }
        int npairs = k * (k - 1) / 2, nQ = 1 << npairs, nA = 1 << k;
        int pa[16], pb[16], idx = 0;
        for (int a = 0; a < k; ++a)
            for (int b = a + 1; b < k; ++b) { pa[idx] = a; pb[idx] = b; ++idx; }
        for (int Q = 0; Q < nQ; ++Q) {
            for (int a = 0; a < k; ++a) q_sym_row[a] = 0;
            for (int p = 0; p < npairs; ++p)
                if ((Q >> p) & 1) { q_sym_row[pa[p]] |= (1 << pb[p]); q_sym_row[pb[p]] |= (1 << pa[p]); }
            for (int d = 0; d < D; ++d) {
                int qp = 0;
                for (int p = 0; p < npairs; ++p)
                    if (((Q >> p) & 1) && ((d >> pa[p]) & 1) && ((d >> pb[p]) & 1)) qp ^= 1;
                q_d_par[d] = qp;
                int mm = 0;
                for (int a = 0; a < k; ++a) if ((d >> a) & 1) mm ^= q_sym_row[a];
                qsym_d[d] = mm;
            }
            for (int alpha = 0; alpha < nA; ++alpha) {
                for (int d = 0; d < D; ++d) {
                    int m = qsym_d[d] ^ (alpha & d);
                    int ph = (__builtin_popcount(alpha & d) + 2 * q_d_par[d]) & 3;
                    cd gd = GD[d][m], gp = GP[d][m];
                    switch (ph) {
                        case 0: fD[d] =  gd.real(); fP[d] =  gp.real(); break;
                        case 1: fD[d] = -gd.imag(); fP[d] = -gp.imag(); break;
                        case 2: fD[d] = -gd.real(); fP[d] = -gp.real(); break;
                        case 3: fD[d] =  gd.imag(); fP[d] =  gp.imag(); break;
                    }
                }
                fwht(fD, D);
                fwht(fP, D);
                for (int beta = 0; beta < D; ++beta) {
                    if (fP[beta] <= 1e-12) continue;
                    double adv = fD[beta];
                    if (adv < mn) mn = adv;
                    if (adv < -tol) ++n_imp;
                }
            }
        }
    }
    min_adv_out = mn;
    return n_imp;
}

bool selftest_stab3(const std::vector<Subspace> &subs3) {
    Mat3 R = {{{0.4, -0.3, 0.2}, {0.1, 0.5, -0.25}, {-0.2, 0.15, 0.35}}};
    auto JT = build_JT(R);
    auto fast = eval_all<1>(subs3, JT, false);
    if (fast.total_states != 1080) return false;
    std::array<std::array<cd, 2>, 2> OpW = {{{cd(0, 0), cd(-1, 1)}, {cd(-1, -1), cd(2, 0)}}};
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    double bf_min = 1e9;
    uint64_t cnt = 0;
    for (const auto &sp : subs3) {
        int nQ = 1 << (sp.k * (sp.k - 1) / 2);
        int nA = 1 << sp.k;
        for (int Q = 0; Q < nQ; ++Q)
            for (int a = 0; a < nA; ++a)
                for (int b = 0; b < nA; ++b) {
                    StabStateSpec st{sp, Q, a, b};
                    double w = expect_direct(1, JT, OpW, st).real();
                    double p = expect_direct(1, JT, OpI, st).real();
                    if (p > 1e-12) bf_min = std::min(bf_min, w / p);
                    ++cnt;
                }
    }
    return cnt == 1080 && std::abs(fast.min_ratio - bf_min) < 1e-12;
}

bool selftest_stab5(const std::vector<Subspace> &subs5) {
    // Check total count == 2,423,520 and direct cross-check on optimal state of depol_RT_pi3(p=0.39).
    Mat3 RT3 = {{{2.0/3, -1.0/3, 2.0/3}, {2.0/3, 2.0/3, -1.0/3}, {-1.0/3, 2.0/3, 2.0/3}}};
    Mat3 R{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) R[i][j] = 0.61 * RT3[i][j];
    auto JT = build_JT(R);
    auto fast = eval_all<2>(subs5, JT, false);
    if (fast.total_states != 2423520) return false;
    std::array<std::array<cd, 2>, 2> OpW = {{{cd(0, 0), cd(-1, 1)}, {cd(-1, -1), cd(2, 0)}}};
    std::array<std::array<cd, 2>, 2> OpI = {{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
    double w_dir = expect_direct(2, JT, OpW, fast.best_spec).real();
    double p_dir = expect_direct(2, JT, OpI, fast.best_spec).real();
    return p_dir > 1e-12 && std::abs(w_dir / p_dir - fast.min_ratio) < 1e-12 &&
           std::abs(p_dir - fast.min_ratio_p) < 1e-12;
}

Mat3 rot_matrix(std::array<double, 3> axis, double theta) {
    double nrm = std::sqrt(axis[0]*axis[0] + axis[1]*axis[1] + axis[2]*axis[2]);
    double x = axis[0]/nrm, y = axis[1]/nrm, z = axis[2]/nrm;
    double c = std::cos(theta), s = std::sin(theta), t = 1.0 - c;
    return {{
        {t*x*x + c,   t*x*y - s*z, t*x*z + s*y},
        {t*x*y + s*z, t*y*y + c,   t*y*z - s*x},
        {t*x*z - s*y, t*y*z + s*x, t*z*z + c}
    }};
}

Mat3 scale_mat(const Mat3 &A, double s) {
    Mat3 B{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) B[i][j] = s * A[i][j];
    return B;
}

std::string json_spec(const StabStateSpec &st) {
    std::ostringstream oss;
    oss << "{\"k\":" << st.sp.k << ",\"piv_mask\":" << st.sp.piv_mask
        << ",\"v0\":" << st.sp.v0 << ",\"basis\":[";
    for (int r = 0; r < st.sp.k; ++r) {
        if (r) oss << ",";
        oss << st.sp.basis[r];
    }
    oss << "],\"Q\":" << st.Q << ",\"alpha\":" << st.alpha << ",\"beta\":" << st.beta << "}";
    return oss.str();
}

std::string json_mat3(const Mat3 &R) {
    std::ostringstream oss;
    oss << std::setprecision(15) << "[";
    for (int i = 0; i < 3; ++i) {
        if (i) oss << ",";
        oss << "[" << R[i][0] << "," << R[i][1] << "," << R[i][2] << "]";
    }
    oss << "]";
    return oss.str();
}

// Compute exact trace-norm distance ||J(R) - J(R0)||_1 via 8x8 Jacobi eigenvalues of Hermitian diff.
double trace_dist_J(const Mat3 &A, const Mat3 &B) {
    Mat3 D{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) D[i][j] = A[i][j] - B[i][j];
    // J(D) without I/4!
    std::array<std::array<cd, 4>, 4> M{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double c = 0.25 * D[i][j];
            if (c == 0.0) continue;
            for (int r0 = 0; r0 < 2; ++r0)
                for (int o0 = 0; o0 < 2; ++o0)
                    for (int r1 = 0; r1 < 2; ++r1)
                        for (int o1 = 0; o1 < 2; ++o1)
                            M[2 * r0 + o0][2 * r1 + o1] +=
                                c * ST[j + 1].m[r0][r1] * P1[i + 1].m[o0][o1];
        }
    double S[8][8]{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            S[i][j] = M[i][j].real();
            S[i + 4][j + 4] = M[i][j].real();
            S[i][j + 4] = -M[i][j].imag();
            S[i + 4][j] = M[i][j].imag();
        }
    for (int it = 0; it < 400; ++it) {
        int p = 0, q = 1;
        double mx = 0.0;
        for (int i = 0; i < 8; ++i)
            for (int j = i + 1; j < 8; ++j)
                if (std::abs(S[i][j]) > mx) { mx = std::abs(S[i][j]); p = i; q = j; }
        if (mx < 1e-15) break;
        double theta = 0.5 * std::atan2(2.0 * S[p][q], S[q][q] - S[p][p]);
        double c = std::cos(theta), s = std::sin(theta);
        double app = S[p][p], aqq = S[q][q], apq = S[p][q];
        S[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        S[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        S[p][q] = S[q][p] = 0.0;
        for (int r = 0; r < 8; ++r) {
            if (r == p || r == q) continue;
            double srp = S[r][p], srq = S[r][q];
            S[r][p] = S[p][r] = c * srp - s * srq;
            S[r][q] = S[q][r] = s * srp + c * srq;
        }
    }
    // Each eigenvalue of the 4x4 Hermitian matrix appears twice in S!
    double sum_abs = 0.0;
    for (int i = 0; i < 8; ++i) sum_abs += std::abs(S[i][i]);
    return 0.5 * sum_abs;
}

struct CaseSpec {
    std::string name;
    Mat3 R;
    bool check_ties;
    bool export_best_spec;
};

int main(int argc, char **argv) {
    bool fast_mode = false;
    std::string out_path = "data/cpp_results.json";
    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if (arg == "--fast") fast_mode = true;
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    auto t0 = std::chrono::steady_clock::now();
    auto subs3 = build_all_subspaces(3);
    auto subs5 = build_all_subspaces(5);
    bool ok3 = selftest_stab3(subs3);
    bool ok5 = selftest_stab5(subs5);
    if (!ok3 || !ok5) {
        std::cerr << "SELFTEST FAILED ok3=" << ok3 << " ok5=" << ok5 << "\n";
        return 1;
    }

    Mat3 R0 = {{{0, 0, 1.0/3}, {0, 0, 1.0/3}, {0, 0, 1.0/3}}};
    Mat3 Rsep = {{{0.5, -0.5, 0.0}, {0.5, 0.5, 0.0}, {0.0, 0.0, 0.5}}};
    Mat3 RT3 = {{{2.0/3, -1.0/3, 2.0/3}, {2.0/3, 2.0/3, -1.0/3}, {-1.0/3, 2.0/3, 2.0/3}}};
    Mat3 RT4 = rot_matrix({1, 1, 1}, PI / 4.0);
    double pS4 = 1.0 - 1.0 / (std::abs(RT4[0][0]) + std::abs(RT4[1][0]) + std::abs(RT4[2][0]));
    Mat3 RT6 = rot_matrix({1, 1, 1}, PI / 6.0);
    double pS6 = 1.0 - 1.0 / (std::abs(RT6[0][0]) + std::abs(RT6[1][0]) + std::abs(RT6[2][0]));
    Mat3 RTz = rot_matrix({0, 0, 1}, PI / 4.0);
    Mat3 RsqT = rot_matrix({0, 0, 1}, PI / 8.0);
    double pSsq = 1.0 - 1.0 / (std::cos(PI / 8.0) + std::sin(PI / 8.0));
    Mat3 Rgen = rot_matrix({1, 2, 3}, 0.8);
    double mcol = 0.0;
    for (int j = 0; j < 3; ++j)
        mcol = std::max(mcol, std::abs(Rgen[0][j]) + std::abs(Rgen[1][j]) + std::abs(Rgen[2][j]));
    double pSg = 1.0 - 1.0 / mcol;

    // Full-rank point strictly inside the s(R)=1 facet (NOT measure-and-prepare!)
    Mat3 R0_fr = {{{0.1, 0.0, 1.0/3}, {0.0, 0.1, 1.0/3}, {-0.05, 0.05, 1.0/3}}};
    Mat3 R0_fr_ext = {{{0.1, 0.0, 1.02/3}, {0.0, 0.1, 1.02/3}, {-0.05, 0.05, 1.02/3}}};

    std::vector<CaseSpec> cases;
    if (fast_mode) {
        cases = {
            {"R0_exact", R0, true, false},
            {"depol_T_p0.30", scale_mat(RTz, 0.70), false, true},
            {"depol_RT_pi3_p0.40", scale_mat(RT3, 0.60), true, false},
            {"depol_RT_pi3_p0.39", scale_mat(RT3, 0.61), false, true},
            {"R_sep", Rsep, false, true},
        };
    } else {
        cases = {
            {"R0_exact", R0, true, false},
            {"R0_eta_0.05", scale_mat(R0, 1.05), false, false},
            {"R0_eta_0.20", scale_mat(R0, 1.20), false, false},
            {"R0_eta_0.50", scale_mat(R0, 1.50), false, false},
            {"R0_trans_e0.10", {{{0.10, 0, 1.005/3}, {0, 0.10, 1.005/3}, {0, 0, 1.005/3 + 0.10}}}, false, false},
            {"R0_trans_e0.20", {{{0.20, 0, 1.005/3}, {0, 0.20, 1.005/3}, {0, 0, 1.005/3 + 0.20}}}, false, false},
            {"R0_fullrank_facet", R0_fr, true, false},
            {"R0_fullrank_ext", R0_fr_ext, false, false},
            {"R_sep", Rsep, false, true},
            {"depol_T_p0.46", scale_mat(RTz, 0.54), false, false},
            {"depol_T_p0.453", scale_mat(RTz, 0.547), false, false},
            {"depol_T_p0.40", scale_mat(RTz, 0.60), false, false},
            {"depol_T_p0.30", scale_mat(RTz, 0.70), false, true},
            {"depol_T_p0.25", scale_mat(RTz, 0.75), false, false},
            {"depol_sqT_at_pS", scale_mat(RsqT, 1.0 - pSsq), true, true},
            {"depol_sqT_p0.35", scale_mat(RsqT, 0.65), false, false},
            {"depol_sqT_p0.20", scale_mat(RsqT, 0.80), false, false},
            {"depol_sqT_p0.08", scale_mat(RsqT, 0.92), false, false},
            {"depol_RT_pi3_p0.40", scale_mat(RT3, 0.60), true, false},
            {"depol_RT_pi3_p0.399", scale_mat(RT3, 0.601), false, true},
            {"depol_RT_pi3_p0.39", scale_mat(RT3, 0.61), false, true},
            {"depol_RT_pi3_p0.35", scale_mat(RT3, 0.65), false, false},
            {"depol_RT_pi3_p0.25", scale_mat(RT3, 0.75), false, false},
            {"depol_RT_pi3_p0.00", RT3, false, true},
            {"depol_RT_pi4_at_pS", scale_mat(RT4, 1.0 - pS4), true, false},
            {"depol_RT_pi4_pS-0.02", scale_mat(RT4, 1.0 - (pS4 - 0.02)), false, false},
            {"depol_RT_pi6_at_pS", scale_mat(RT6, 1.0 - pS6), true, false},
            {"depol_RT_pi6_pS-0.02", scale_mat(RT6, 1.0 - (pS6 - 0.02)), false, false},
            {"depol_Rgen_at_pS", scale_mat(Rgen, 1.0 - pSg), true, false},
            {"depol_Rgen_pS-0.02", scale_mat(Rgen, 1.0 - (pSg - 0.02)), false, false},
        };
    }

    std::ofstream ofs(out_path);
    ofs << std::setprecision(15);
    ofs << "{\n";
    ofs << "  \"schema\": \"pc-1424-cpp/1\",\n";
    ofs << "  \"fast_mode\": " << (fast_mode ? "true" : "false") << ",\n";
    ofs << "  \"stab3_count\": 1080,\n";
    ofs << "  \"stab5_count\": 2423520,\n";
    ofs << "  \"subs3_count\": " << subs3.size() << ",\n";
    ofs << "  \"subs5_count\": " << subs5.size() << ",\n";
    ofs << "  \"selftest_stab3_ok\": " << (ok3 ? "true" : "false") << ",\n";
    ofs << "  \"selftest_stab5_ok\": " << (ok5 ? "true" : "false") << ",\n";
    ofs << "  \"cases\": [\n";
    for (size_t i = 0; i < cases.size(); ++i) {
        const auto &cs = cases[i];
        auto JT = build_JT(cs.R);
        double me = min_eig_4x4(JT);
        double pm_max = 0.0;
        for (int j = 0; j < 3; ++j)
            pm_max = std::max(pm_max, std::abs(cs.R[0][j]) + std::abs(cs.R[1][j]) + std::abs(cs.R[2][j]));
        double pm_minW = 1.0 - pm_max;
        auto r1 = eval_all<1>(subs3, JT, cs.check_ties);
        auto r2 = eval_all<2>(subs5, JT, cs.check_ties);
        if (i) ofs << ",\n";
        ofs << "    {\n";
        ofs << "      \"name\": \"" << cs.name << "\",\n";
        ofs << "      \"R\": " << json_mat3(cs.R) << ",\n";
        ofs << "      \"min_eig_J\": " << me << ",\n";
        ofs << "      \"dist_J0_1\": " << trace_dist_J(cs.R, R0) << ",\n";
        ofs << "      \"PM_minW\": " << pm_minW << ",\n";
        ofs << "      \"L1_minW\": " << r1.min_ratio << ",\n";
        ofs << "      \"L1_p\": " << r1.min_ratio_p << ",\n";
        ofs << "      \"L1_min_pos_w\": " << r1.min_pos_w << ",\n";
        ofs << "      \"L2_minW\": " << r2.min_ratio << ",\n";
        ofs << "      \"L2_p\": " << r2.min_ratio_p << ",\n";
        ofs << "      \"L2_min_pos_w\": " << r2.min_pos_w << ",\n";
        ofs << "      \"L2_min_pos_w_p\": " << r2.min_pos_w_p << ",\n";
        ofs << "      \"L2_bloch\": [" << r2.best_bloch[0] << "," << r2.best_bloch[1] << "," << r2.best_bloch[2] << "],\n";
        ofs << "      \"neg1\": " << r1.neg << ",\n";
        ofs << "      \"neg2\": " << r2.neg << ",\n";
        ofs << "      \"tie2\": " << r2.tie_zero << ",\n";
        ofs << "      \"tie_fix2\": " << r2.tie_fix << ",\n";
        ofs << "      \"tie_pm2\": " << r2.tie_pm << ",\n";
        ofs << "      \"tie_nt2\": " << r2.tie_nt;
        if (cs.export_best_spec) {
            ofs << ",\n      \"best_spec2\": " << json_spec(r2.best_spec);
        }
        if (cs.check_ties && r2.has_nt_sample) {
            ofs << ",\n      \"sample_nt2\": " << json_spec(r2.nt_sample);
        }
        ofs << "\n    }";
    }
    ofs << "\n  ]";

    // Certify exact 1D-path 2-query cutoffs at fixed eta=0.005 (NOT trace-norm balls!)
    // via continuous cubic-interpolation W(eps) - L1(eps)*P(eps) >= 0 over ALL STAB_3 and ALL STAB_5!
    if (!fast_mode) {
        constexpr double u0 = 1.005 / 3.0;
        auto emit_path = [&](const char *key, auto make_R, auto make_L1,
                             double eps_star, const char *eps_exact_str,
                             double eps_sample_below, double eps_beyond,
                             bool comma) {
            std::array<std::array<std::array<cd, 4>, 4>, 4> JT_arr;
            std::array<double, 4> L1_arr;
            for (int s = 0; s < 4; ++s) {
                double e = eps_star * (static_cast<double>(s) / 3.0);
                JT_arr[s] = build_JT(make_R(e));
                L1_arr[s] = make_L1(e);
            }
            auto c3 = eval_path_cert<1>(subs3, JT_arr, L1_arr, 1e-11);
            auto c5 = eval_path_cert<2>(subs5, JT_arr, L1_arr, 1e-11);
            Mat3 R_star = make_R(eps_star);
            double me_star = min_eig_4x4(build_JT(R_star));
            double delta_star = trace_dist_J(R_star, R0);

            Mat3 R_sub = make_R(eps_sample_below);
            auto JT_sub = build_JT(R_sub);
            auto r1_sub = eval_all<1>(subs3, JT_sub, false);
            auto r2_sub = eval_all<2>(subs5, JT_sub, false);
            double min_adv_sub = 0.0;
            uint64_t n_imp_sub = count_improve_vs_L1<2>(subs5, JT_sub, make_L1(eps_sample_below), min_adv_sub, 1e-12);

            Mat3 R_bey = make_R(eps_beyond);
            auto JT_bey = build_JT(R_bey);
            auto r1_bey = eval_all<1>(subs3, JT_bey, false);
            auto r2_bey = eval_all<2>(subs5, JT_bey, false);
            double L1_bey = make_L1(eps_beyond);
            double min_adv_bey = 0.0;
            uint64_t n_imp_bey = count_improve_vs_L1<2>(subs5, JT_bey, L1_bey, min_adv_bey, 1e-12);

            ofs << "    \"" << key << "\": {\n"
                << "      \"is_1d_path_only_not_ball\": true,\n"
                << "      \"eta\": 0.005,\n"
                << "      \"eps_star_exact\": \"" << eps_exact_str << "\",\n"
                << "      \"eps_star\": " << eps_star << ",\n"
                << "      \"delta_star\": " << delta_star << ",\n"
                << "      \"min_eig_at_eps_star\": " << me_star << ",\n"
                << "      \"cert_stab3_total\": " << c3.total_states << ",\n"
                << "      \"cert_stab3_min_f\": " << c3.min_f << ",\n"
                << "      \"cert_stab3_n_viol\": " << c3.n_viol << ",\n"
                << "      \"cert_stab5_total\": " << c5.total_states << ",\n"
                << "      \"cert_stab5_min_f\": " << c5.min_f << ",\n"
                << "      \"cert_stab5_min_f_t\": " << c5.min_f_t << ",\n"
                << "      \"cert_stab5_n_viol\": " << c5.n_viol << ",\n"
                << "      \"sample_below\": {\n"
                << "        \"eps\": " << eps_sample_below << ",\n"
                << "        \"L1_minW\": " << r1_sub.min_ratio << ",\n"
                << "        \"L2_minW\": " << r2_sub.min_ratio << ",\n"
                << "        \"neg2\": " << r2_sub.neg << ",\n"
                << "        \"min_adv_vs_L1\": " << min_adv_sub << ",\n"
                << "        \"n_improve_L1\": " << n_imp_sub << "\n"
                << "      },\n"
                << "      \"just_beyond\": {\n"
                << "        \"eps\": " << eps_beyond << ",\n"
                << "        \"L1_ref\": " << L1_bey << ",\n"
                << "        \"L1_minW\": " << r1_bey.min_ratio << ",\n"
                << "        \"L2_minW\": " << r2_bey.min_ratio << ",\n"
                << "        \"best_w\": " << r2_bey.min_ratio_w << ",\n"
                << "        \"best_p\": " << r2_bey.min_ratio_p << ",\n"
                << "        \"best_w_minus_L1_p\": " << (r2_bey.min_ratio_w - L1_bey * r2_bey.min_ratio_p) << ",\n"
                << "        \"min_adv_vs_L1\": " << min_adv_bey << ",\n"
                << "        \"n_improve_L1\": " << n_imp_bey << ",\n"
                << "        \"best_spec2\": " << json_spec(r2_bey.best_spec) << "\n"
                << "      }\n"
                << "    }" << (comma ? "," : "") << "\n";
        };

        ofs << ",\n  \"r0_paths_eta_0005\": {\n";
        emit_path(
            "xy",
            [&](double e) -> Mat3 { return {{{e, 0.0, u0}, {0.0, e, u0}, {0.0, 0.0, u0}}}; },
            [&](double) -> double { return -0.005; },
            133.0 / 400.0, "133/400", 0.33, 0.33251, true);
        emit_path(
            "iso",
            [&](double e) -> Mat3 { return {{{e, 0.0, u0}, {0.0, e, u0}, {0.0, 0.0, u0 + e}}}; },
            [&](double e) -> double { return -(0.005 + e); },
            (-34.0 + std::sqrt(10067.0)) / 200.0, "(-34 + sqrt(10067))/200", 0.20, 0.33168, false);
        ofs << "  }";
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    ofs << ",\n  \"elapsed_sec\": " << sec << "\n}\n";
    ofs.close();
    std::cout << "STAB_MAGIC_DONE fast=" << fast_mode << " cases=" << cases.size()
              << " sec=" << std::fixed << std::setprecision(2) << sec << "\n";
    return 0;
}

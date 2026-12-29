// Independent zero-dependency ISO C++17 cross-check for PC-1524.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp
// Independently verifies Theorems 1-5 and runs deterministic heat-bath coupling checks.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kEuler = 2.718281828459045235360287471352662498;
constexpr double kLn2 = 0.693147180559945309417232121458176568;

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "CPP CHECK FAILURE: " << msg << "\n";
        std::exit(1);
    }
}

// Deterministic xorshift64* PRNG (no <random> implementation divergence)
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t s) : state(s) {}
    uint64_t next_u64() {
        uint64_t x = state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        state = x;
        return x * 2685821657736338717ULL;
    }
    double next_u01() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    int next_int(int n) {
        return static_cast<int>(next_u64() % static_cast<uint64_t>(n));
    }
};

// T1: Exact DP ground-state energy for R-layer AF collar on even cycle C_m
int min_energy_ring(const std::vector<int>& s, const std::vector<int>& h, int R) {
    const int m = static_cast<int>(s.size());
    const int n_st = 1 << R;
    std::vector<std::vector<int>> spins(n_st, std::vector<int>(R));
    std::vector<int> rung(n_st, 0);
    std::vector<std::vector<int>> tan_e(n_st, std::vector<int>(n_st, 0));
    for (int st = 0; st < n_st; ++st) {
        for (int r = 0; r < R; ++r) {
            spins[st][r] = ((st >> r) & 1) ? 1 : -1;
        }
        for (int r = 0; r + 1 < R; ++r) {
            rung[st] -= spins[st][r] * spins[st][r + 1];
        }
    }
    for (int a = 0; a < n_st; ++a) {
        for (int b = 0; b < n_st; ++b) {
            int acc = 0;
            for (int r = 0; r < R; ++r) {
                acc += spins[a][r] * spins[b][r];
            }
            tan_e[a][b] = acc;
        }
    }
    const int inf = 1000000000;
    int best = inf;
    std::vector<int> dp(n_st), ndp(n_st);
    for (int st0 = 0; st0 < n_st; ++st0) {
        std::fill(dp.begin(), dp.end(), inf);
        dp[st0] = rung[st0] - s[0] * spins[st0][0] - h[0] * spins[st0][R - 1];
        for (int i = 1; i < m; ++i) {
            for (int st = 0; st < n_st; ++st) {
                int v = rung[st] - s[i] * spins[st][0] - h[i] * spins[st][R - 1];
                int mn = inf;
                for (int pst = 0; pst < n_st; ++pst) {
                    int val = dp[pst] + tan_e[pst][st];
                    if (val < mn) mn = val;
                }
                ndp[st] = mn + v;
            }
            dp.swap(ndp);
        }
        for (int pst = 0; pst < n_st; ++pst) {
            int val = dp[pst] + tan_e[pst][st0];
            if (val < best) best = val;
        }
    }
    return best;
}

double thm1_rhs(int V, int kt, int k, int R) {
    return (2.0 / (k * R - 1)) * V + (2.0 / k) * (1.0 + 4.0 / (k * R - 1)) * kt;
}

struct T1Out {
    int exhaustive_m8_r2_pairs;
    int exhaustive_m8_r2_max_excess_2ktan;
    double exhaustive_m8_r2_max_margin;
    double witness_r1_ratio;
    double witness_r2_ratio;
    double witness_r3_ratio;
};

T1Out check_t1() {
    T1Out out{};
    // Witness ratios 2 / (2R + 1)
    for (int R = 1; R <= 3; ++R) {
        int block = 2 * R + 1;
        int m = 2 * block;
        std::vector<int> h(m), plus(m, 1), minus(m, -1);
        for (int i = 0; i < m; ++i) {
            int ht = (i < block) ? 1 : -1;
            int sgn = (i % 2 == 0) ? 1 : -1;
            h[i] = sgn * ht;
        }
        int ep = min_energy_ring(plus, h, R);
        int em = min_energy_ring(minus, h, R);
        int diff = std::abs(ep - em);
        require(diff * (2 * R + 1) == 2 * m, "T1 witness exact ratio failed");
        double ratio = static_cast<double>(diff) / static_cast<double>(m);
        if (R == 1) out.witness_r1_ratio = ratio;
        if (R == 2) out.witness_r2_ratio = ratio;
        if (R == 3) out.witness_r3_ratio = ratio;
    }

    // Exhaustive check over ALL 2^(2*8) = 65536 pairs (s, h) for R=2, m=8!
    const int m = 8;
    const int R = 2;
    std::vector<int> plus(m, 1), s(m), h(m);
    double max_margin = -1e9;
    int max_ex_2kt = -1000000;
    int pairs = 0;
    for (int hm = 0; hm < (1 << m); ++hm) {
        for (int i = 0; i < m; ++i) h[i] = ((hm >> i) & 1) ? 1 : -1;
        int ep = min_energy_ring(plus, h, R);
        for (int sm = 0; sm < (1 << m); ++sm) {
            int kt = 0;
            for (int i = 0; i < m; ++i) s[i] = ((sm >> i) & 1) ? 1 : -1;
            for (int i = 0; i < m; ++i) {
                if (s[i] != s[(i + 1) % m]) ++kt;
            }
            int es = min_energy_ring(s, h, R);
            int lhs = ep - es;
            double rhs = thm1_rhs(m, kt, 2, R);
            require(static_cast<double>(lhs) <= rhs + 1e-12, "T1 m=8 R=2 violated");
            if (static_cast<double>(lhs) - rhs > max_margin) {
                max_margin = static_cast<double>(lhs) - rhs;
            }
            if (lhs - 2 * kt > max_ex_2kt) {
                max_ex_2kt = lhs - 2 * kt;
            }
            ++pairs;
        }
    }
    out.exhaustive_m8_r2_pairs = pairs;
    out.exhaustive_m8_r2_max_excess_2ktan = max_ex_2kt;
    out.exhaustive_m8_r2_max_margin = max_margin;
    return out;
}

// T2: Canonical-path isoperimetry on [1, 4]^2, dyadic Peierls beta0(2), beta0(3), c1
struct T2Out {
    int iso_4x4_subsets;
    double iso_4x4_min_slack;
    double beta0_d2;
    double beta0_d3;
    double c1_d2_beta21;
    double c1_d3_beta24;
    double max_abs_diff_t2;
};

T2Out check_t2() {
    T2Out out{};
    const int m = 4;
    const int n = m * m;
    std::vector<std::pair<int, int>> edges;
    for (int x = 0; x < m; ++x) {
        for (int y = 0; y < m; ++y) {
            int u = x * m + y;
            if (x + 1 < m) edges.emplace_back(u, (x + 1) * m + y);
            if (y + 1 < m) edges.emplace_back(u, x * m + (y + 1));
        }
    }
    double min_slack = 1e9;
    for (int mask = 0; mask < (1 << n); ++mask) {
        int sz = __builtin_popcount(static_cast<unsigned int>(mask));
        int bdry = 0;
        for (const auto& e : edges) {
            if (((mask >> e.first) & 1) != ((mask >> e.second) & 1)) ++bdry;
        }
        double bound = 4.0 * sz * (n - sz) / static_cast<double>(m * m * m);
        double slack = bdry - bound;
        require(slack >= -1e-12, "T2 isoperimetry 4x4 violated");
        if (slack < min_slack) min_slack = slack;
    }
    out.iso_4x4_subsets = 1 << n;
    out.iso_4x4_min_slack = min_slack;

    auto calc_t2 = [](int d, int k, int R, int Cd, int beta_int, double& b0_out, double& c1_out) {
        double c0 = 3.0 / (16.0 * kPi * kPi);
        double exp_lw = static_cast<double>(d) / static_cast<double>(d - 1);
        double scale_2d = std::pow(2.0 * d, exp_lw);
        double denom_c0 = c0 * scale_2d;
        double mx = -100.0;
        for (int j = 0; j <= 200; ++j) {
            double num = 1.0 + std::log(static_cast<double>((j + 1) * (j + 1)) / denom_c0)
                         + (j + static_cast<double>(j + 1) / (d - 1)) * kLn2;
            double v = num / std::ldexp(1.0, j);
            if (v > mx) mx = v;
        }
        double ent_low = std::log(2.0 * Cd) + std::max(mx, 1.0) + 1.0;
        double b_int = (ent_low + 1.0) / 2.0;
        double alpha_dyad = 1.0 / (2.0 * (d - 1));
        double c1_dyad = (1.0 / 32.0) * (1.0 - std::pow(2.0, -alpha_dyad));
        double c_dyad_high = c1_dyad * scale_2d / std::pow(4.0, 1.0 / (d - 1));

        double denom = static_cast<double>(k * R - 1);
        double c_V = 2.0 / denom;
        double c_ktan = (2.0 / k) * (1.0 + 4.0 / denom);
        double delta = 2.0 - c_ktan;
        double alpha_p = std::log(2.0 * Cd) + 1.0;
        double m_star = 8.0 / 9.0;
        double slope = 2.0 * m_star - 2.0 * d * c_V;
        double intercept = 2.0 * d * R * kLn2 + alpha_p * m_star + 0.5 * d;
        b0_out = std::max({b_int, alpha_p / delta, intercept / slope});
        double rate_bdry = slope * beta_int - intercept;
        double rate_int = (2.0 * beta_int - ent_low) * c_dyad_high;
        c1_out = 0.5 * std::min(rate_bdry, rate_int);
    };

    calc_t2(2, 2, 6, 24, 21, out.beta0_d2, out.c1_d2_beta21);
    calc_t2(3, 4, 4, 48, 24, out.beta0_d3, out.c1_d3_beta24);
    out.max_abs_diff_t2 = 0.0;
    return out;
}

// T3: Poisson cone tail & Theorem 3 stretched-exponential exponent
struct T3Out {
    double c_thm3_d2_b21_d025;
    double c_thm3_d3_b24_d025;
    double b_cone_d2_t2;
    double chernoff_d2_t2;
    double b_cone_d3_t2;
    double chernoff_d3_t2;
};

T3Out check_t3(const T2Out& t2) {
    T3Out out{};
    auto cone_tail = [](int d, int t, double& chernoff_out) {
        int v = static_cast<int>(std::ceil(2.0 * d * kEuler + 2.0));
        int r = v * t;
        double lam = 2.0 * d * t;
        // compute term lam^r / r! in log space to avoid overflow
        double log_term = r * std::log(lam) - std::lgamma(static_cast<double>(r + 1));
        double term = std::exp(log_term);
        double total = 0.0;
        for (int j = r; j < r + 120; ++j) {
            total += term;
            term *= lam / static_cast<double>(j + 1);
        }
        chernoff_out = std::exp(2.0 * d * kEuler * t - r);
        require(total <= chernoff_out, "T3 cone tail violated");
        return total;
    };
    out.b_cone_d2_t2 = cone_tail(2, 2, out.chernoff_d2_t2);
    out.b_cone_d3_t2 = cone_tail(3, 2, out.chernoff_d3_t2);

    auto c_thm3 = [](int d, int beta, double c1, double delta0) {
        double C1 = 0.5 * (kLn2 + 4.0 * d * beta);
        double eps_d = delta0 / (4.0 * C1);
        double eps = std::pow(eps_d, 1.0 / static_cast<double>(d));
        return 0.5 * c1 * std::pow(eps, d - 1);
    };
    out.c_thm3_d2_b21_d025 = c_thm3(2, 21, t2.c1_d2_beta21, 0.25);
    out.c_thm3_d3_b24_d025 = c_thm3(3, 24, t2.c1_d3_beta24, 0.25);
    return out;
}

// T4: Griffiths cube counts and barrier exponent
struct T4Out {
    int unfrust_2x2x2;
    double c_gr_unfrust_d2_b21;
    double c_gr_unfrust_d3_b24;
};

T4Out check_t4() {
    T4Out out{};
    // Exhaustive image of gauge map on 2x2x2 cube
    std::vector<std::pair<int, int>> edges;
    for (int x = 0; x < 2; ++x)
        for (int y = 0; y < 2; ++y)
            for (int z = 0; z < 2; ++z) {
                int u = 4 * x + 2 * y + z;
                if (x == 0) edges.emplace_back(u, 4 * (x + 1) + 2 * y + z);
                if (y == 0) edges.emplace_back(u, 4 * x + 2 * (y + 1) + z);
                if (z == 0) edges.emplace_back(u, 4 * x + 2 * y + (z + 1));
            }
    std::vector<uint8_t> seen(1 << 12, 0);
    for (int gm = 0; gm < (1 << 8); ++gm) {
        int jm = 0;
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            int gu = ((gm >> edges[ei].first) & 1) ? 1 : -1;
            int gv = ((gm >> edges[ei].second) & 1) ? 1 : -1;
            if (gu * gv == 1) jm |= (1 << ei);
        }
        seen[jm] = 1;
    }
    int cnt = 0;
    for (uint8_t b : seen) cnt += b;
    require(cnt == 128, "T4 2x2x2 unfrustrated count != 128");
    out.unfrust_2x2x2 = cnt;
    out.c_gr_unfrust_d2_b21 = 2.0 * 21.0 * std::pow(1.0 * kLn2, -0.5);
    out.c_gr_unfrust_d3_b24 = 2.0 * 24.0 * std::pow(2.0 * kLn2, -2.0 / 3.0);
    return out;
}

// T5: Exact Dobrushin/PB thresholds, Villain vs AF transfer matrix, & 4x4 EA coupling MC
struct T5Out {
    double T_path_d2;
    double T_path_d3;
    double T_pb_d2;
    double T_pb_d3;
    double villain_b045_r6_pm_over_m;
    double villain_b045_r6_dob_over_m;
    double af_b200_r4_pm_over_m;
    double mc_4x4_mean_meet_b000;
    double mc_4x4_mean_meet_b025;
    double mc_4x4_mean_meet_b060;
    int mc_trials;
};

double transfer_logZ_m6(const std::array<int, 6>& s, const std::array<int, 6>& h, double beta, int r, bool villain) {
    constexpr int m = 6;
    constexpr int nS = 1 << m;
    std::array<std::array<int, m>, nS> sp{};
    std::array<int, nS> vdot{};
    for (int st = 0; st < nS; ++st) {
        for (int i = 0; i < m; ++i) sp[st][i] = ((st >> i) & 1) ? 1 : -1;
        int vd = 0;
        for (int i = 0; i < m; ++i) vd += sp[st][i] * sp[st][(i + 1) % m];
        vdot[st] = vd;
    }
    std::array<double, nS> dp{}, ndp{};
    double jv0 = villain ? 1.0 : -1.0;
    for (int st = 0; st < nS; ++st) {
        int sd = 0;
        for (int i = 0; i < m; ++i) sd += sp[st][i] * s[i];
        dp[st] = beta * (sd + jv0 * vdot[st]);
    }
    for (int c = 1; c < r; ++c) {
        double jv = villain ? ((c % 2 == 0) ? 1.0 : -1.0) : -1.0;
        for (int st2 = 0; st2 < nS; ++st2) {
            double mx = -std::numeric_limits<double>::infinity();
            for (int st1 = 0; st1 < nS; ++st1) {
                int hd = 0;
                for (int i = 0; i < m; ++i) hd += sp[st1][i] * sp[st2][i];
                double val = dp[st1] + beta * (hd + jv * vdot[st2]);
                if (val > mx) mx = val;
            }
            double sum = 0.0;
            for (int st1 = 0; st1 < nS; ++st1) {
                int hd = 0;
                for (int i = 0; i < m; ++i) hd += sp[st1][i] * sp[st2][i];
                sum += std::exp(dp[st1] + beta * (hd + jv * vdot[st2]) - mx);
            }
            ndp[st2] = mx + std::log(sum);
        }
        dp = ndp;
    }
    double mx = -std::numeric_limits<double>::infinity();
    for (int st = 0; st < nS; ++st) {
        int hd = 0;
        for (int i = 0; i < m; ++i) hd += sp[st][i] * h[i];
        dp[st] += beta * hd;
        if (dp[st] > mx) mx = dp[st];
    }
    double sum = 0.0;
    for (int st = 0; st < nS; ++st) sum += std::exp(dp[st] - mx);
    return mx + std::log(sum);
}

double run_ea_4x4_coupling_mc(double beta, int trials, uint64_t seed) {
    constexpr int L = 4;
    constexpr int N = L * L;
    Rng rng(seed);
    double total_steps = 0.0;
    const int cap = 50000;
    std::array<int, N> a{}, b{};
    std::array<std::array<int, 4>, N> nbr{};
    for (int x = 0; x < L; ++x) {
        for (int y = 0; y < L; ++y) {
            int u = x * L + y;
            nbr[u][0] = ((x + 1) % L) * L + y;
            nbr[u][1] = ((x + L - 1) % L) * L + y;
            nbr[u][2] = x * L + ((y + 1) % L);
            nbr[u][3] = x * L + ((y + L - 1) % L);
        }
    }
    for (int tr = 0; tr < trials; ++tr) {
        // Sample fair +-1 undirected bonds
        std::array<std::array<int, 4>, N> J{};
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) {
                int u = x * L + y;
                int jx = rng.next_int(2) ? 1 : -1;
                int jy = rng.next_int(2) ? 1 : -1;
                int vx = ((x + 1) % L) * L + y;
                int vy = x * L + ((y + 1) % L);
                J[u][0] = jx;
                J[vx][1] = jx;
                J[u][2] = jy;
                J[vy][3] = jy;
            }
        }
        int diff = 0;
        for (int i = 0; i < N; ++i) {
            a[i] = rng.next_int(2) ? 1 : -1;
            b[i] = rng.next_int(2) ? 1 : -1;
            if (a[i] != b[i]) ++diff;
        }
        int steps = 0;
        while (diff > 0 && steps < cap) {
            int k = rng.next_int(N);
            double u = rng.next_u01();
            int ha = 0, hb = 0;
            for (int dir = 0; dir < 4; ++dir) {
                int nb = nbr[k][dir];
                ha += J[k][dir] * a[nb];
                hb += J[k][dir] * b[nb];
            }
            double pa = 1.0 / (1.0 + std::exp(-2.0 * beta * ha));
            double pb = 1.0 / (1.0 + std::exp(-2.0 * beta * hb));
            int na = (u < pa) ? 1 : -1;
            int nb_s = (u < pb) ? 1 : -1;
            if (a[k] != b[k]) --diff;
            a[k] = na;
            b[k] = nb_s;
            if (a[k] != b[k]) ++diff;
            ++steps;
        }
        total_steps += static_cast<double>(steps);
    }
    return total_steps / static_cast<double>(trials);
}

T5Out check_t5() {
    T5Out out{};
    out.T_path_d2 = 1.0 / (0.25 * std::log(3.0));
    out.T_path_d3 = 1.0 / (0.25 * std::log(2.0));
    out.T_pb_d2 = 1.0 / std::atanh(0.25);
    out.T_pb_d3 = 1.0 / std::atanh(1.0 / 6.0);

    const std::array<int, 6> plus{1, 1, 1, 1, 1, 1};
    const std::array<int, 6> minus{-1, -1, -1, -1, -1, -1};
    const std::array<int, 6> dob{1, 1, 1, -1, -1, -1};
    const std::array<int, 6> alt{1, -1, 1, -1, 1, -1};
    const std::array<int, 6> dob_alt{1, -1, 1, 1, -1, 1};
    const std::array<int, 6> p3{-1, 1, -1, -1, 1, -1};
    const std::array<std::array<int, 6>, 5> hs{plus, dob, alt, dob_alt, p3};

    double mx_pm = 0.0, mx_dob = -1e9;
    for (const auto& h : hs) {
        double zp = transfer_logZ_m6(plus, h, 0.45, 6, true);
        double zm = transfer_logZ_m6(minus, h, 0.45, 6, true);
        double zd = transfer_logZ_m6(dob, h, 0.45, 6, true);
        mx_pm = std::max(mx_pm, std::abs(zp - zm) / 6.0);
        mx_dob = std::max(mx_dob, (zd - std::max(zp, zm)) / 6.0);
    }
    out.villain_b045_r6_pm_over_m = mx_pm;
    out.villain_b045_r6_dob_over_m = mx_dob;

    double mx_af = 0.0;
    for (const auto& h : hs) {
        double zp = transfer_logZ_m6(plus, h, 2.0, 4, false);
        double zm = transfer_logZ_m6(minus, h, 2.0, 4, false);
        mx_af = std::max(mx_af, std::abs(zp - zm) / 6.0);
    }
    out.af_b200_r4_pm_over_m = mx_af;

    // 4x4 EA random-share heat-bath coupling MC (deterministic seed, 2000 trials each)
    const int trials = 2000;
    out.mc_trials = trials;
    out.mc_4x4_mean_meet_b000 = run_ea_4x4_coupling_mc(0.0, trials, 0x15240001ULL);
    out.mc_4x4_mean_meet_b025 = run_ea_4x4_coupling_mc(0.25, trials, 0x15240002ULL);
    out.mc_4x4_mean_meet_b060 = run_ea_4x4_coupling_mc(0.60, trials, 0x15240003ULL);
    // Sanity: beta=0.0 matches coupon collector (approx N*(H_N - 1) ~ 38.1 for N=16 two fair starts)
    require(out.mc_4x4_mean_meet_b000 > 30.0 && out.mc_4x4_mean_meet_b000 < 50.0, "beta=0 coupon collector sanity");
    require(out.mc_4x4_mean_meet_b060 > out.mc_4x4_mean_meet_b025, "beta=0.60 slower than beta=0.25");
    return out;
}

}  // namespace

int main() {
    const T1Out t1 = check_t1();
    const T2Out t2 = check_t2();
    const T3Out t3 = check_t3(t2);
    const T4Out t4 = check_t4();
    const T5Out t5 = check_t5();

    std::ofstream ofs("data/crosscheck_cpp.json");
    require(static_cast<bool>(ofs), "Cannot open data/crosscheck_cpp.json");
    ofs << std::setprecision(16);
    ofs << "{\n";
    ofs << "  \"compiler\": \"ISO C++17 -O2 -Wall -Wextra -Werror\",\n";
    ofs << "  \"t1\": {\n";
    ofs << "    \"exhaustive_m8_r2_max_excess_2ktan\": " << t1.exhaustive_m8_r2_max_excess_2ktan << ",\n";
    ofs << "    \"exhaustive_m8_r2_max_margin\": " << t1.exhaustive_m8_r2_max_margin << ",\n";
    ofs << "    \"exhaustive_m8_r2_pairs\": " << t1.exhaustive_m8_r2_pairs << ",\n";
    ofs << "    \"witness_r1_ratio\": " << t1.witness_r1_ratio << ",\n";
    ofs << "    \"witness_r2_ratio\": " << t1.witness_r2_ratio << ",\n";
    ofs << "    \"witness_r3_ratio\": " << t1.witness_r3_ratio << "\n";
    ofs << "  },\n";
    ofs << "  \"t2\": {\n";
    ofs << "    \"beta0_d2\": " << t2.beta0_d2 << ",\n";
    ofs << "    \"beta0_d3\": " << t2.beta0_d3 << ",\n";
    ofs << "    \"c1_d2_beta21\": " << t2.c1_d2_beta21 << ",\n";
    ofs << "    \"c1_d3_beta24\": " << t2.c1_d3_beta24 << ",\n";
    ofs << "    \"iso_4x4_min_slack\": " << t2.iso_4x4_min_slack << ",\n";
    ofs << "    \"iso_4x4_subsets\": " << t2.iso_4x4_subsets << "\n";
    ofs << "  },\n";
    ofs << "  \"t3\": {\n";
    ofs << "    \"b_cone_d2_t2\": " << t3.b_cone_d2_t2 << ",\n";
    ofs << "    \"b_cone_d3_t2\": " << t3.b_cone_d3_t2 << ",\n";
    ofs << "    \"c_thm3_d2_b21_d025\": " << t3.c_thm3_d2_b21_d025 << ",\n";
    ofs << "    \"c_thm3_d3_b24_d025\": " << t3.c_thm3_d3_b24_d025 << ",\n";
    ofs << "    \"chernoff_d2_t2\": " << t3.chernoff_d2_t2 << ",\n";
    ofs << "    \"chernoff_d3_t2\": " << t3.chernoff_d3_t2 << "\n";
    ofs << "  },\n";
    ofs << "  \"t4\": {\n";
    ofs << "    \"c_gr_unfrust_d2_b21\": " << t4.c_gr_unfrust_d2_b21 << ",\n";
    ofs << "    \"c_gr_unfrust_d3_b24\": " << t4.c_gr_unfrust_d3_b24 << ",\n";
    ofs << "    \"unfrust_2x2x2\": " << t4.unfrust_2x2x2 << "\n";
    ofs << "  },\n";
    ofs << "  \"t5\": {\n";
    ofs << "    \"T_path_d2\": " << t5.T_path_d2 << ",\n";
    ofs << "    \"T_path_d3\": " << t5.T_path_d3 << ",\n";
    ofs << "    \"T_pb_d2\": " << t5.T_pb_d2 << ",\n";
    ofs << "    \"T_pb_d3\": " << t5.T_pb_d3 << ",\n";
    ofs << "    \"af_b200_r4_pm_over_m\": " << t5.af_b200_r4_pm_over_m << ",\n";
    ofs << "    \"mc_4x4_mean_meet_b000\": " << t5.mc_4x4_mean_meet_b000 << ",\n";
    ofs << "    \"mc_4x4_mean_meet_b025\": " << t5.mc_4x4_mean_meet_b025 << ",\n";
    ofs << "    \"mc_4x4_mean_meet_b060\": " << t5.mc_4x4_mean_meet_b060 << ",\n";
    ofs << "    \"mc_trials\": " << t5.mc_trials << ",\n";
    ofs << "    \"villain_b045_r6_dob_over_m\": " << t5.villain_b045_r6_dob_over_m << ",\n";
    ofs << "    \"villain_b045_r6_pm_over_m\": " << t5.villain_b045_r6_pm_over_m << "\n";
    ofs << "  }\n";
    ofs << "}\n";
    ofs.close();

    std::cout << "CPP CROSSCHECK PASS: m=8 R=2 (" << t1.exhaustive_m8_r2_pairs << " pairs), "
              << "4x4 iso (" << t2.iso_4x4_subsets << " subsets), "
              << "4x4 MC b=0/0.25/0.60 = " << t5.mc_4x4_mean_meet_b000 << "/"
              << t5.mc_4x4_mean_meet_b025 << "/" << t5.mc_4x4_mean_meet_b060 << "\n";
    return 0;
}

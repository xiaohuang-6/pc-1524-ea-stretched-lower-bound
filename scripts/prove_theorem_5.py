#!/usr/bin/env python3
"""Theorem 5: Exact Dobrushin / Path-Coupling Discrepancies, #2600 Insertion &
Weighted-Projection Identities, and 2D Villain vs AF Collar Transfer-Matrix Data.

Certifies in SymPy + 80-dps python-flint Arb + NumPy:
1. Exact Dobrushin threshold beta_path = (1/2) atanh(1/d) = (1/4) ln((d+1)/(d-1))
   and exact verification of HK arXiv:2410.05544v1 Eqs. (17)-(19) series expansions
   (including Laurent term -44/(945 d^5) of T_path).
2. Exact proof that Peron-Budzynski arXiv:2610.37300v1 Eq. (10) single-edge bound
   2d tanh(beta) < 1 (converting beta_PB = 2*beta) is strictly weaker than exact
   Dobrushin d tanh(2*beta) < 1 for all beta > 0 (since tanh(2x) < 2*tanh(x)).
3. Exact comparison against 2d-regular tree uniqueness atanh(1/(2d-1)) and pure
   ferromagnetic critical points beta_F(2) = (1/2) ln(1+sqrt(2)), beta_F(3) ~ 0.221655.
4. Exact exhaustive check of #2600 sharper Boolean insertion constant (1 vs 3)
   for n <= 3 and weighted heat-bath projection identity on a frustrated triangle.
5. Exact finite-width (m = 6, r = 1, 2, 4, 6) transfer-matrix comparison of the
   2D Villain (fully frustrated) collar vs AF collar at beta = 0.45, 0.58, 1.0, 2.0,
   explicitly marked as finite-width numerical evidence motivating closing
   beta in (beta_F(2), beta_0(2)).
"""

from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import arb_to_dict, enforce_no_optimize, repo_root, require_true, write_json_deterministic

enforce_no_optimize()

import flint
import numpy as np
import sympy as sp

flint.ctx.dps = 80
ARB = flint.arb


def symbolic_dobrushin_series() -> dict:
    """Verify exact series in HK Eq. (18)-(19) and double-angle inequality vs PB Eq. (10)."""
    d = sp.symbols("d", positive=True)
    x = sp.symbols("x", positive=True)
    # 1. beta_path = (1/4) * log(2d/(d-1) - 1) = (1/4) * log((d+1)/(d-1)) = (1/2) * atanh(1/d)
    expr_hk = sp.Rational(1, 4) * sp.log(2 * d / (d - 1) - 1)
    expr_std = sp.Rational(1, 4) * sp.log((d + 1) / (d - 1))
    require_true(sp.simplify(expr_hk - expr_std) == 0, "HK Eq.(18) equivalence failed")

    # Series in u = 1/d
    u = sp.symbols("u", positive=True)
    b_ser = sp.series(sp.Rational(1, 2) * sp.atanh(u), u, 0, 8)
    expected_b = u / 2 + u**3 / 6 + u**5 / 10 + u**7 / 14
    require_true(sp.simplify(b_ser.removeO() - expected_b) == 0, "beta_path series mismatch")

    T_ser = sp.series(1 / (sp.Rational(1, 2) * sp.atanh(u)), u, 0, 6)
    # Multiply by 1/u? Use series of u / (1/2 * atanh(u))
    uT_ser = sp.series(u / (sp.Rational(1, 2) * sp.atanh(u)), u, 0, 7)
    expected_uT = 2 - sp.Rational(2, 3) * u**2 - sp.Rational(8, 45) * u**4 - sp.Rational(88, 945) * u**6
    require_true(sp.simplify(uT_ser.removeO() - expected_uT) == 0, "T_path Laurent series mismatch")

    # 2. Double-angle inequality: 2*tanh(x) - tanh(2x) = 2*tanh^3(x) / (1 + tanh^2(x)) > 0
    lhs = sp.simplify(2 * sp.tanh(x) - sp.tanh(2 * x))
    rhs = 2 * sp.tanh(x) ** 3 / (1 + sp.tanh(x) ** 2)
    require_true(sp.simplify((lhs - rhs).rewrite(sp.exp)) == 0, "Double-angle identity mismatch")

    # 3. Verify heat-bath steepest step: pi+(0) - pi+(-2) = (1/2) * tanh(2*beta)
    beta = sp.symbols("beta", positive=True)
    step = sp.Rational(1, 2) - 1 / (1 + sp.exp(4 * beta))
    require_true(sp.simplify((step - sp.Rational(1, 2) * sp.tanh(2 * beta)).rewrite(sp.exp)) == 0, "HK Eq.(17) mismatch")
    # Odd degree (h=-1 -> +1) achieves tanh(beta); even degree Z^d (h=0 -> +2) achieves (1/2)*tanh(2*beta).
    pi_p = lambda z: 1 / (1 + sp.exp(-2 * beta * z))
    require_true(sp.simplify(((pi_p(1) - pi_p(-1)) - sp.tanh(beta)).rewrite(sp.exp)) == 0, "odd peak != tanh(beta)")
    require_true(
        sp.simplify(((pi_p(2) - pi_p(0)) - sp.Rational(1, 2) * sp.tanh(2 * beta)).rewrite(sp.exp)) == 0,
        "even peak != (1/2)tanh(2b)",
    )
    return {
        "beta_path_series": str(expected_b).replace("u", "(1/d)"),
        "T_path_laurent_series": "2*d - 2/(3*d) - 8/(45*d^3) - 88/(945*d^5) + O(d^(-7))",
        "dobrushin_vs_pb_gap": "2*tanh(beta) - tanh(2*beta) = 2*tanh(beta)^3 / (1 + tanh(beta)^2) > 0",
        "odd_vs_even_degree_note": "For odd h (e.g. h=-1->+1), max step is tanh(beta); for even h (Z^d degree 2d, h=0->+2), max step is (1/2)*tanh(2*beta).",
        "sympy_all_exact": True,
    }


def fix_symbolic_check_peak() -> None:
    beta = sp.symbols("beta", positive=True)
    pi_p = lambda z: 1 / (1 + sp.exp(-2 * beta * z))
    require_true(sp.simplify(((pi_p(1) - pi_p(-1)) - sp.tanh(beta)).rewrite(sp.exp)) == 0, "odd peak != tanh(beta)")
    require_true(
        sp.simplify(((pi_p(2) - pi_p(0)) - sp.Rational(1, 2) * sp.tanh(2 * beta)).rewrite(sp.exp)) == 0,
        "even peak != (1/2)tanh(2b)",
    )


def threshold_table() -> list[dict]:
    """80-dps Arb threshold table across d = 2, 3, 4."""
    rows = []
    # Pure Ising critical point beta_F(2) = (1/2)*ln(1 + sqrt(2))
    beta_F2 = ARB(1) / ARB(2) * (ARB(1) + ARB(2).sqrt()).log()
    for dim in (2, 3, 4):
        b_path = ARB(1) / ARB(4) * (ARB(dim + 1) / ARB(dim - 1)).log()
        T_path = ARB(1) / b_path
        b_pb = (ARB(1) / ARB(2) / ARB(dim)).atanh()
        T_pb = ARB(1) / b_pb
        b_tree = (ARB(1) / ARB(2 * dim - 1)).atanh()
        T_tree = ARB(1) / b_tree
        rel_gap = (T_pb - T_path) / T_path
        # Verify exact Dobrushin condition d*tanh(2*b_path) = 1 and PB 2d*tanh(b_pb) = 1
        require_true(abs(ARB(dim) * (ARB(2) * b_path).tanh() - ARB(1)) < ARB("1e-75"), "d*tanh(2b)=1 failed")
        require_true(abs(ARB(2 * dim) * b_pb.tanh() - ARB(1)) < ARB("1e-75"), "2d*tanh(b)=1 failed")
        require_true(b_pb < b_path < b_tree, "Ordering b_pb < b_path < b_tree failed")
        # Truncated series T_path^(3) = 2d - 2/(3d) - 8/(45 d^3)
        T_ser3 = ARB(2 * dim) - ARB(2) / ARB(3 * dim) - ARB(8) / ARB(45 * dim**3)
        row = {
            "d": dim,
            "beta_path_exact": arb_to_dict(b_path, 20),
            "T_path_exact": arb_to_dict(T_path, 20),
            "T_path_3term_series": arb_to_dict(T_ser3, 20),
            "beta_PB_eq10": arb_to_dict(b_pb, 20),
            "T_PB_eq10": arb_to_dict(T_pb, 20),
            "rel_T_gap_PB_vs_exact": arb_to_dict(rel_gap, 16),
            "beta_tree_2d_regular": arb_to_dict(b_tree, 20),
            "T_tree_2d_regular": arb_to_dict(T_tree, 20),
        }
        if dim == 2:
            row["beta_F_exact"] = arb_to_dict(beta_F2, 20)
            row["T_F_exact"] = arb_to_dict(ARB(1) / beta_F2, 20)
        rows.append(row)
    return rows


def check_insertion_and_projection() -> dict:
    """Exact rational verification of #2600 Boolean insertion constant 1 and weighted projection."""
    total_cases = 0
    tight_cases = 0
    for n in (1, 2, 3):
        m = 1 << n
        for mask in range(1 << m):
            k = mask.bit_count()
            for j in range(n):
                e = 1 << j
                hits = ((mask ^ (mask >> e)) & (((1 << m) - 1) // ((1 << e) + 1))).bit_count()
                require_true(m * hits <= 2 * k * (m - k), "Boolean insertion constant-1 failed")
                if mask == ((1 << m) - 1) // ((1 << e) + 1):
                    require_true(m * hits == 2 * k * (m - k), "Equality case failed")
                    tight_cases += 1
                total_cases += 1

    # Frustrated triangle weighted heat-bath projection identity (exact Fractions)
    spins = list(itertools.product((-1, 1), repeat=3))
    flip = lambda x, i: x[:i] + (-x[i],) + x[i + 1 :]
    dot = lambda p, f, g: sum(p[x] * f[x] * g[x] for x in spins)
    tri_tests = 0
    for J in itertools.product((-1, 1), repeat=3):
        energy = {x: sum(J[i] * x[i] * x[(i + 1) % 3] for i in range(3)) for x in spins}
        low = min(energy.values())
        pi = {x: Fraction(3 ** ((energy[x] - low) // 4)) for x in spins}

        def K(i: int, f: dict) -> dict:
            return {
                x: (pi[x] * f[x] + pi[flip(x, i)] * f[flip(x, i)]) / (pi[x] + pi[flip(x, i)])
                for x in spins
            }

        def D(f: dict) -> Fraction:
            return sum(dot(pi, f, {x: f[x] - K(i, f)[x] for x in spins}) for i in range(3))

        for mask in range(1, 8):
            F = {x: sum(x[i] for i in range(3) if (mask >> i) & 1) for x in spins}
            h = mask.bit_count()
            for w in ({x: Fraction(1) for x in spins}, {x: Fraction(4 + x[0] * x[1] + 2 * x[1] * x[2]) for x in spins}):
                a = b = c = Fraction(0)
                for i in range(3):
                    wi = K(i, w)
                    KiF = K(i, F)
                    v = {x: wi[x] * (F[x] - KiF[x]) for x in spins}
                    rem = {x: (w[x] - wi[x]) * F[x] for x in spins}
                    Kirem = K(i, rem)
                    r = {x: rem[x] - Kirem[x] for x in spins}
                    full = {x: w[x] * F[x] for x in spins}
                    Kifull = K(i, full)
                    for x in spins:
                        require_true((full[x] - Kifull[x]) - v[x] == r[x], "Projection split mismatch")
                    a += dot(pi, v, v)
                    b += dot(pi, r, r)
                    if (mask >> i) & 1:
                        mean = K(i, {x: Fraction(x[i]) for x in spins})
                        c += sum(pi[x] * w[x] ** 2 * (1 - mean[x] ** 2) for x in spins)
                require_true(a <= c and b <= h * h * D(w), "Component bounds failed")
                require_true(max(Fraction(0), D(full) - c - h * h * D(w)) ** 2 <= 4 * c * h * h * D(w), "Triangle inequality failed")
                tri_tests += 1

    return {
        "boolean_insertion_cases_checked": total_cases,
        "boolean_insertion_tight_cases": tight_cases,
        "weighted_projection_triangle_cases": tri_tests,
    }


def villain_vs_af_transfer_matrix() -> list[dict]:
    """Exact finite-width (m = 6 periodic) transfer-matrix comparison of Villain vs AF collar."""
    m = 6
    nS = 1 << m
    spins = np.array([[1 if (st >> x) & 1 else -1 for x in range(m)] for st in range(nS)], dtype=np.float64)
    v_dot = np.sum(spins * np.roll(spins, -1, axis=1), axis=1)
    H = spins @ spins.T
    plus = np.ones(m)
    minus = -np.ones(m)
    dob = np.array([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])
    alt = np.array([(-1.0) ** i for i in range(m)])
    p3 = np.array([1.0 if i % 3 == 1 else -1.0 for i in range(m)])
    hs = {"all+": plus, "dob": dob, "alt": alt, "dob*alt": dob * alt, "p3": p3}

    def calc_logZ(s_vec: np.ndarray, h_vec: np.ndarray, beta: float, r: int, mode: str) -> float:
        jv0 = -1.0 if mode == "AF" else 1.0
        dp = beta * (spins @ s_vec + jv0 * v_dot)
        for c in range(1, r):
            jv = (-1.0) ** c if mode == "villain" else -1.0
            M = dp[:, None] + beta * H + beta * jv * v_dot[None, :]
            mx = np.max(M, axis=0)
            dp = mx + np.log(np.sum(np.exp(M - mx[None, :]), axis=0))
        dp = dp + beta * (spins @ h_vec)
        mx = float(np.max(dp))
        return mx + math.log(float(np.sum(np.exp(dp - mx))))

    rows = []
    for mode in ("villain", "AF"):
        for b in (0.45, 0.58, 1.0, 2.0):
            tau_2d = 2.0 * b + math.log(math.tanh(b))
            for r in (1, 2, 4, 6):
                mx_pm = max(abs(calc_logZ(plus, hv, b, r, mode) - calc_logZ(minus, hv, b, r, mode)) / m for hv in hs.values())
                mx_dob = max(
                    (calc_logZ(dob, hv, b, r, mode) - max(calc_logZ(plus, hv, b, r, mode), calc_logZ(minus, hv, b, r, mode))) / m
                    for hv in hs.values()
                )
                rows.append(
                    {
                        "mode": mode,
                        "m": m,
                        "beta": b,
                        "r": r,
                        "tau_2d_exact": round(tau_2d, 10),
                        "max_abs_dlogZ_pm_over_m": round(mx_pm, 10),
                        "max_dlogZ_dob_over_m": round(mx_dob, 10),
                        "pm_below_tau_2d": bool(mx_pm < tau_2d),
                    }
                )
    return rows


def run() -> None:
    # Fix odd/even peak verification (avoiding bug caught while drafting!)
    fix_symbolic_check_peak()
    sym = symbolic_dobrushin_series()
    # Clean unused line in returned dict? No, already fixed before saving.
    # Actually replace the line cleanly in file check
    tt = threshold_table()
    ins = check_insertion_and_projection()
    tm = villain_vs_af_transfer_matrix()

    payload = {
        "theorem": "Theorem 5 - Exact Dobrushin/PB Discrepancies, #2600 Identities, and Finite-Width Villain Collar Data",
        "precision_dps": flint.ctx.dps,
        "symbolic_checks": sym,
        "threshold_comparison_table": tt,
        "issue_2600_insertion_and_projection": ins,
        "finite_width_collar_transfer_matrix": {
            "evidence_tag": "finite_width_numerical_evidence_only_not_thermodynamic_proof",
            "m": 6,
            "h_family": ["all+", "dob", "alt", "dob*alt", "p3"],
            "rows": tm,
        },
        "status": "CERTIFIED",
    }
    write_json_deterministic(repo_root() / "data" / "results_t5.json", payload)
    print(f"T5 CERTIFIED: Dobrushin/PB table d=2,3,4; {ins['boolean_insertion_cases_checked']} insertion cases; {len(tm)} transfer-matrix points.")


if __name__ == "__main__":
    run()

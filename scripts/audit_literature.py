#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-1524.

Splits entries strictly into:
- checked_by_calculation: every boolean flag is computed dynamically from
  exact formulas against published printed values (ZERO hardcoded verified flags).
- manual_reading_only: bibliographic / qualitative readings cited explicitly.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import arb_to_dict, enforce_no_optimize, repo_root, write_json_deterministic

enforce_no_optimize()

import flint

flint.ctx.dps = 80
ARB = flint.arb


def check_rel(id_: str, source: str, claim: str, computed: flint.arb, printed_str: str, tol_rel: float) -> dict:
    printed = ARB(printed_str)
    rel_err = float((abs(computed - printed) / abs(printed)).upper())
    flagged = rel_err > tol_rel
    return {
        "id": id_,
        "source": source,
        "claim": claim,
        "computed": arb_to_dict(computed, 16),
        "printed": printed_str,
        "rel_error": float(f"{rel_err:.6e}"),
        "tol_rel": tol_rel,
        "flagged": flagged,
    }


def run() -> None:
    checks = []

    # AUD-01: HK arXiv:2410.05544v1 Table 1, d=2 T_path = 3.640... (truncated, not rounded!)
    T_path_2 = ARB(1) / (ARB(1) / ARB(4) * ARB(3).log())
    checks.append(
        check_rel(
            "AUD-01",
            "arXiv:2410.05544v1 Table 1 (PNG inspected)",
            "d=2 T_path printed as 3.640... vs exact 4/ln(3)",
            T_path_2,
            "3.640",
            0.0005,
        )
    )

    # AUD-02: HK arXiv:2410.05544v1 Table 1, d=3 T_path = 5.770... (truncated, not rounded!)
    T_path_3 = ARB(1) / (ARB(1) / ARB(4) * ARB(2).log())
    checks.append(
        check_rel(
            "AUD-02",
            "arXiv:2410.05544v1 Table 1 (PNG inspected)",
            "d=3 T_path printed as 5.770... vs exact 4/ln(2)",
            T_path_3,
            "5.770",
            0.0005,
        )
    )

    # AUD-03: HK arXiv:2410.05544v1 Fig. 6 d=2 beta_coup(random) = 0.5796 vs Table 1 T_coup = 1.72...
    checks.append(
        check_rel(
            "AUD-03",
            "arXiv:2410.05544v1 Fig. 6 vs Table 1",
            "d=2 T_coup(random) = 1/0.5796 vs Table 1 1.72... (truncation)",
            ARB(1) / ARB("0.5796"),
            "1.72",
            0.005,
        )
    )

    # AUD-04: HK arXiv:2410.05544v1 Fig. 5 d=3 beta_coup(random) = 0.2543 vs Table 1 T_coup = 3.93...
    checks.append(
        check_rel(
            "AUD-04",
            "arXiv:2410.05544v1 Fig. 5 vs Table 1",
            "d=3 T_coup(random) = 1/0.2543 vs Table 1 3.93... (rounding/trunc)",
            ARB(1) / ARB("0.2543"),
            "3.93",
            0.002,
        )
    )

    # AUD-05: Peron & Budzynski arXiv:2610.37300v1 Eq. (10) d=2 vs exact Dobrushin (flagged discrepancy!)
    T_pb_2 = ARB(1) / (ARB(1) / ARB(4)).atanh()
    checks.append(
        check_rel(
            "AUD-05",
            "arXiv:2610.37300v1 Eq. (10) (PNG inspected) vs PC-1524 card",
            "PB single-edge bound 2d*tanh(beta_PB/2)<1 at d=2 gives T=3.9152 vs exact Dobrushin d*tanh(2*beta)<1 T=3.6410",
            T_pb_2,
            str(T_path_2.str(16, radius=False)),
            0.01,
        )
    )

    # AUD-06: Peron & Budzynski arXiv:2610.37300v1 Eq. (10) d=3 vs exact Dobrushin (flagged discrepancy!)
    T_pb_3 = ARB(1) / (ARB(1) / ARB(6)).atanh()
    checks.append(
        check_rel(
            "AUD-06",
            "arXiv:2610.37300v1 Eq. (10) (PNG inspected) vs PC-1524 card",
            "PB single-edge bound at d=3 gives T=5.9440 vs exact Dobrushin T=5.7708",
            T_pb_3,
            str(T_path_3.str(16, radius=False)),
            0.01,
        )
    )

    # AUD-07: Peron & Budzynski arXiv:2610.37300v1 Sec. 2.1.2 beta_ferro(d=2) = ln(1+sqrt(2)) (beta_PB=2*beta)
    beta_F2_PB = (ARB(1) + ARB(2).sqrt()).log()
    checks.append(
        check_rel(
            "AUD-07",
            "arXiv:2610.37300v1 Sec. 2.1.2",
            "beta_ferro_PB(d=2) = ln(1+sqrt(2)) vs printed 0.8814",
            beta_F2_PB,
            "0.8814",
            0.0001,
        )
    )

    # AUD-08: Peron & Budzynski arXiv:2610.37300v1 Sec. 3.1 d=2 beta_bc ~ 0.36 vs 4-regular tree atanh(1/3) (flagged 3.9% lattice shift)
    b_tree_2 = (ARB(1) / ARB(3)).atanh()
    checks.append(
        check_rel(
            "AUD-08",
            "arXiv:2610.37300v1 p. 12 (PNG inspected)",
            "d=2 square lattice empirical beta_bc ~ 0.36 vs 4-regular tree uniqueness atanh(1/3) = 0.346574",
            b_tree_2,
            "0.36",
            0.02,
        )
    )

    # AUD-09: Peron & Budzynski arXiv:2610.37300v1 p. 12 d=3 beta_bc ~ 0.20 vs 6-regular tree atanh(1/5) = 0.202733
    b_tree_3 = (ARB(1) / ARB(5)).atanh()
    checks.append(
        check_rel(
            "AUD-09",
            "arXiv:2610.37300v1 p. 12 (PNG inspected)",
            "d=3 cubic lattice empirical beta_bc ~ 0.20 vs 6-regular tree uniqueness atanh(1/5) = 0.202733",
            b_tree_3,
            "0.20",
            0.02,
        )
    )

    # AUD-10: Zhang & Cui #2613 d=2,3 critical exponents 1 + alpha/d
    exp_d2 = ARB(1) + (ARB(7) / ARB(4)) / ARB(2)
    exp_d3 = ARB(1) + (ARB(1) / ARB(36)) / ARB(3)
    checks.append(
        check_rel(
            "AUD-10",
            "OpenRSI #2613 proof.pdf p. 1",
            "d=2 critical exponent 1 + (7/4)/2 = 15/8 = 1.875",
            exp_d2,
            "1.875",
            1e-12,
        )
    )
    checks.append(
        check_rel(
            "AUD-11",
            "OpenRSI #2613 proof.pdf p. 1",
            "d=3 critical exponent 1 + (1/36)/3 = 109/108",
            exp_d3,
            str((ARB(109) / ARB(108)).str(16, radius=False)),
            1e-12,
        )
    )

    # AUD-12: HK Eq. (18) visual verification (note pdftotext dropped '- 1'!)
    b_path_3_hk = ARB(1) / ARB(4) * (ARB(6) / ARB(2) - ARB(1)).log()
    checks.append(
        check_rel(
            "AUD-12",
            "arXiv:2410.05544v1 Eq. (18) (PNG inspected; pdftotext dropped '- 1')",
            "d=3 printed (1/4)*ln(2d/(d-1) - 1) vs 1/5.7707802",
            b_path_3_hk,
            str((ARB(1) / T_path_3).str(16, radius=False)),
            1e-12,
        )
    )

    manual_only = [
        {
            "id": "MAN-01",
            "source": "https://doi.org/10.3389/fphy.2024.1507250",
            "note": "Hukushima & Krauth (2025), Frontiers in Physics (Crossref verified 2025-02-13); journal version of arXiv:2410.05544v1 posing PC-1524.",
        },
        {
            "id": "MAN-02",
            "source": "https://arxiv.org/abs/2610.37300",
            "note": "Peron & Budzynski (27 Oct 2026); establishes O(n log n) single-site bounding chain under Dobrushin condition and G(n,d/n) Gaussian block bounding chain.",
        },
        {
            "id": "MAN-03",
            "source": "https://github.com/OpenRSI-Foundation/physics-commons/issues/2598",
            "note": "Titov (18 Dec 2026, accepted AI-checked); rules out O(N log N) two-fair-start coalescence for beta >= beta_F(d) in d=2,3 via two-scale cones, entropy, and spectral test.",
        },
        {
            "id": "MAN-04",
            "source": "https://github.com/OpenRSI-Foundation/physics-commons/issues/2600",
            "note": "Zhang & Cui review of #2598 (18 Dec 2026); sharpens insertion constant from 3 to 1 and derives weighted projection split.",
        },
        {
            "id": "MAN-05",
            "source": "https://github.com/OpenRSI-Foundation/physics-commons/issues/2613",
            "note": "Zhang & Cui (18 Dec 2026, accepted AI-checked); extends #2598 to N*(log N)^gamma (15/8, 109/108 at beta_F; 2 for beta > beta_F); explicitly claims no sharpness.",
        },
        {
            "id": "MAN-06",
            "source": "https://arxiv.org/abs/1010.1195",
            "note": "Bernard, Chanal & Krauth (2010), EPL 92, 60004 (DOI 10.1209/0295-5075/92/60004 Crossref verified); links damage spreading and random-share coupling.",
        },
        {
            "id": "MAN-07",
            "source": "https://arxiv.org/abs/0711.1713",
            "note": "Timar (2011 v2; Proc. AMS 141, 2013, pp. 475-480; DOI 10.1090/S0002-9939-2012-11333-4 Crossref verified); Lemma 1 proves plaquette-connectivity of minimal edge cuts in Z^d.",
        },
        {
            "id": "MAN-08",
            "source": "DOI:10.1007/BF01198162",
            "note": "Deuschel & Pisztora (1996), Probab. Theory Relat. Fields (Crossref verified); background on surface-order large deviations.",
        },
        {
            "id": "MAN-09",
            "source": "https://doi.org/10.1103/PhysRevB.22.4473",
            "note": "Forgacs (1980), Phys. Rev. B 22, 4473 (Crossref verified); 2D Villain fully frustrated Ising model correlation decay background.",
        },
        {
            "id": "MAN-10",
            "source": "https://arxiv.org/abs/1502.03050",
            "note": "Duminil-Copin & Tassion (2015, v3 2018); sharpness of phase transition for Ising model (used in #2598/#2613 for paramagnetism when beta < beta_F).",
        },
        {
            "id": "MAN-11",
            "source": "https://arxiv.org/abs/1710.07608",
            "note": "Raoufi (2017); translation-invariant Gibbs states of Ising model (used in #2598).",
        },
        {
            "id": "MAN-12",
            "source": "https://arxiv.org/abs/2310.04775",
            "note": "Itoi, Mukaida & Tasaki (2023, v2 2024); Griffiths-type theorems for short-range spin glass models.",
        },
        {
            "id": "MAN-13",
            "source": "https://www.numdam.org/item/AIHPB_2002__38_5_681_0.pdf",
            "note": "De Santis (2002), Ann. IHP Probab. Stat. 38(5), 681-710; Glauber dynamics spectral-gap slowdown in spin glasses (does not bound two-fair-start coalescence).",
        },
    ]

    flagged_ids = [c["id"] for c in checks if c["flagged"]]
    payload = {
        "audit": "PC-1524 Dynamic Primary-Source Audit",
        "precision_dps": flint.ctx.dps,
        "checked_by_calculation": checks,
        "flagged_ids": flagged_ids,
        "flagged_count": len(flagged_ids),
        "total_calculated_checks": len(checks),
        "manual_reading_only": manual_only,
        "manual_reading_count": len(manual_only),
    }
    write_json_deterministic(repo_root() / "data" / "audit_report.json", payload)
    print(f"AUDIT DONE: {len(checks)} calculated checks ({len(flagged_ids)} flagged: {flagged_ids}), {len(manual_only)} manual readings.")


if __name__ == "__main__":
    run()

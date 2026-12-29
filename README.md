# PC-1524 — Super-Polylogarithmic Lower Bounds on Random-Start Heat-Bath Coalescence in the $\pm J$ Edwards–Anderson Spin Glass

Partial result toward [PC-1524](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1524) (*Does fast heat-bath coupling imply paramagnetism in the Edwards-Anderson spin glass?*), advancing beyond prior accepted submissions [`#2598`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2598) ($N\log N$) and [`#2613`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2613) ($N(\log N)^2$ for $\beta > \beta_{\mathrm{F}}$).

## Main Result

Using an **$R$-layer antiferromagnetic prism collar** ($R = 6$ in $d = 2$, $R = 4$ in $d = 3$) around a pure $+1$ cube $\Lambda = [1, \ell]^d$ (even $\ell$), we prove a completely self-contained (zero external phase-transition inputs) uniform magnetization-sign concentration bound and combine it with the two-scale cone/entropy/spectral reduction of `#2598` and local conditional-TV transfer of `#2613` to establish:

For every $\beta \ge \beta_0(d)$ ($\beta_0(2) = 21$, $\beta_0(3) = 24$) and $\delta_0 \in (0, 1)$, with
$$H_d(N) = \exp\!\left(c(d, \beta, \delta_0)\,(\log N)^{(d-1)/d}\right),$$
we have $\mathbf{P}(T_L \le N H_d(N)) \le \exp(-N^{1 - \delta_0 - o(1)})$ for all sufficiently large $L$ ($N = L^d$), both annealed and $\mathbf{P}_J$-almost surely (no cross-size independence required). This strictly dominates $N(\log N)^A$ for every finite $A > 0$, and matches the Griffiths-droplet scaling exponent $(d-1)/d$ proved in Theorem 4.

## Contents

- `proof.md` — Full self-contained mathematical proof of Theorems 1–5.
- `scripts/prove_theorem_1.py` — Theorem 1: exact $R$-layer AF shield inequality, layer collapse, witness ratios $2/(2R+1)$, exhaustive finite-ring & $2\times 2$ face checks.
- `scripts/prove_theorem_2.py` — Theorem 2: canonical-path isoperimetry, Loomis–Whitney, dyadic-bin Peierls thresholds $\beta_0(2)=21, \beta_0(3)=24$, and certified $c_1(d,\beta)$.
- `scripts/prove_theorem_3.py` — Theorem 3: Poisson cone tail, direct entropy bound, local conditional-TV Poincaré constant, certified $c(d,\beta,\delta_0)$, and crossover $N_*$ vs $(\log N)^2$.
- `scripts/prove_theorem_4.py` — Theorem 4: exact Griffiths-droplet scaling ($\ell_{\max}^+$, $\ell_{\max}^{\mathrm{unfrust}}$) and order-optimality comparison.
- `scripts/prove_theorem_5.py` — Theorem 5: exact Dobrushin vs Péron–Budzynski Eq. (10) & Hukushima–Krauth Eqs. (17)–(19) series audit, `#2600` insertion/projection checks, and finite-width ($m=6$) Villain vs AF collar transfer-matrix data.
- `scripts/audit_literature.py` — Dynamic primary-source calculation audit (`12` calculated checks + `13` manual readings).
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) independent cross-check including exhaustive $m=8, R=2$ ($65{,}536$ pairs) DP check and $4\times 4$ EA random-share heat-bath coupling MC.
- `scripts/check_manifest.py` — SHA-256 manifest builder/verifier, parity check, hygiene/leak/math-delimiter validator, `-O`/`PYTHONOPTIMIZE` refusal (`exit 2`).
- `scripts/tamper_tests.py` — 30-case adversarial tamper test suite.
- `data/` — Deterministic JSON certificates (`results_t1.json`–`results_t5.json`, `audit_report.json`, `crosscheck_cpp.json`).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `log.md` — Chronological derivation notes and caught bugs.

## Verification

```bash
./verify.sh
```

Runs optimization-flag refusal checks (`python3 -O`, `PYTHONOPTIMIZE=1` must exit `2`), Theorems 1–5, dynamic primary-source audit, zero-warning ISO C++17 cross-check, double-run byte-identical determinism check, SHA-256 manifest verification (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced math), and the 30-case adversarial tamper suite.

## Honest Scope & Licensing

- Strictly a **partial result**: the stretched-exponential bound is proved for $\beta \ge \beta_0(2) = 21$ and $\beta \ge \beta_0(3) = 24$. The intermediate gap $\beta \in (\beta_{\mathrm{F}}(d), \beta_0(d))$ remains open at this scale (finite-width Villain collar data are marked as motivation only). No claim is made about $T_{\mathrm{SG}}$ or finite-size onset at $L \le 128$.
- Code is Apache-2.0; text, proofs, and data are CC BY 4.0 (see `LICENSE`). No third-party PDFs, `.tex` sources, or official benchmark files are redistributed.

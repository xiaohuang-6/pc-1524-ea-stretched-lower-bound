#!/usr/bin/env python3
"""Adversarial 30-case tamper suite for PC-1524.

Copies the repo to a temporary directory and verifies that EVERY mathematical
invariant, optimization refusal, hygiene rule, parity check, and manifest SHA-256
gate rejects tampered inputs cleanly.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import enforce_no_optimize, repo_root, write_json_deterministic

enforce_no_optimize()


def run_cmd(cmd: list[str], cwd: Path, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    full_env = os.environ.copy()
    full_env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        full_env.update(env)
    return subprocess.run(cmd, cwd=str(cwd), env=full_env, capture_output=True, text=True)


def make_copy(src: Path, dst: Path) -> None:
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "tamper_report.json", "crosscheck"))


def main() -> None:
    root = repo_root()
    py = sys.executable
    results: list[dict] = []

    def expect_fail(case_id: str, desc: str, fn, expected_rc: int | None = None) -> None:
        with tempfile.TemporaryDirectory() as td:
            work = Path(td) / "repo"
            make_copy(root, work)
            rc = fn(work)
            ok = (rc == expected_rc) if expected_rc is not None else (rc != 0)
            results.append({"id": case_id, "desc": desc, "rc": rc, "rejected": ok})
            if not ok:
                raise AssertionError(f"TAMPER ESCAPED [{case_id}]: {desc} (rc={rc})")

    # 1-2: Refuse python -O and PYTHONOPTIMIZE=1 with exit code 2
    for cid, desc, cmd, env in [
        ("T01", "python3 -O refused on check_manifest.py", [py, "-O", "-B", "scripts/check_manifest.py", "--verify"], None),
        ("T02", "PYTHONOPTIMIZE=1 refused on prove_theorem_1.py", [py, "-B", "scripts/prove_theorem_1.py"], {"PYTHONOPTIMIZE": "1"}),
        ("T03", "python3 -OO refused on prove_theorem_2.py", [py, "-OO", "-B", "scripts/prove_theorem_2.py"], None),
        ("T04", "PYTHONOPTIMIZE=2 refused on prove_theorem_3.py", [py, "-B", "scripts/prove_theorem_3.py"], {"PYTHONOPTIMIZE": "2"}),
        ("T05", "python3 -O refused on prove_theorem_4.py", [py, "-O", "-B", "scripts/prove_theorem_4.py"], None),
        ("T06", "python3 -O refused on prove_theorem_5.py", [py, "-O", "-B", "scripts/prove_theorem_5.py"], None),
        ("T07", "PYTHONOPTIMIZE=1 refused on audit_literature.py", [py, "-B", "scripts/audit_literature.py"], {"PYTHONOPTIMIZE": "1"}),
    ]:
        expect_fail(cid, desc, lambda w, c=cmd, e=env: run_cmd(c, w, e).returncode, expected_rc=2)

    # 8-13: Manifest integrity tampers
    def mutate_file(work: Path, rel: str, old: str, new: str) -> int:
        p = work / rel
        txt = p.read_text(encoding="utf-8")
        assert old in txt, f"{old} missing in {rel}"
        p.write_text(txt.replace(old, new, 1), encoding="utf-8")
        return run_cmd([py, "-B", "scripts/check_manifest.py", "--verify"], work).returncode

    expect_fail("T08", "Flip byte in results_t1.json", lambda w: mutate_file(w, "data/results_t1.json", '"CERTIFIED"', '"CERTIFIEZ"'))
    expect_fail("T09", "Flip byte in results_t2.json", lambda w: mutate_file(w, "data/results_t2.json", '"beta0_int": 21', '"beta0_int": 22'))
    expect_fail("T10", "Flip byte in results_t3.json", lambda w: mutate_file(w, "data/results_t3.json", '"CERTIFIED"', '"TAMPERED"'))
    expect_fail("T11", "Flip byte in results_t4.json", lambda w: mutate_file(w, "data/results_t4.json", '"1/32"', '"1/16"'))
    expect_fail("T12", "Flip byte in results_t5.json", lambda w: mutate_file(w, "data/results_t5.json", '"CERTIFIED"', '"BAD"'))
    expect_fail("T13", "Flip byte in proof.md", lambda w: mutate_file(w, "proof.md", "PC-1524", "PC-9999"))

    def delete_file(work: Path, rel: str) -> int:
        (work / rel).unlink()
        return run_cmd([py, "-B", "scripts/check_manifest.py", "--verify"], work).returncode

    expect_fail("T14", "Delete data/audit_report.json", lambda w: delete_file(w, "data/audit_report.json"))

    def add_unmanifested(work: Path, rel: str, content: bytes) -> int:
        p = work / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(content)
        return run_cmd([py, "-B", "scripts/check_manifest.py", "--verify"], work).returncode

    expect_fail("T15", "Add stray unmanifested file", lambda w: add_unmanifested(w, "data/rogue.json", b"{}\n"))

    # 16-20: Hygiene tampers (with manifest updated so ONLY hygiene catches it!)
    def hygiene_tamper(work: Path, fn_mod) -> int:
        fn_mod(work)
        assert run_cmd([py, "-B", "scripts/check_manifest.py", "--write"], work).returncode == 0
        return run_cmd([py, "-B", "scripts/check_manifest.py", "--verify"], work).returncode

    expect_fail("T16", "Inject .pyc file", lambda w: hygiene_tamper(w, lambda x: (x / "scripts" / "evil.pyc").write_bytes(b"\x00")))
    expect_fail("T17", "Inject forbidden .pdf file", lambda w: hygiene_tamper(w, lambda x: (x / "paper.pdf").write_bytes(b"%PDF-1.4")))
    expect_fail("T18", "Inject forbidden .tex file", lambda w: hygiene_tamper(w, lambda x: (x / "notes.tex").write_text("\\documentclass{article}\n")))
    leak_sample = "/" + "psc" + "ratch/leak"
    expect_fail("T19", "Inject forbidden path leak", lambda w: hygiene_tamper(w, lambda x: (x / "README.md").write_text((x / "README.md").read_text() + f"\n{leak_sample}\n")))
    expect_fail("T20", "Inject unbalanced $$ in proof.md", lambda w: hygiene_tamper(w, lambda x: (x / "proof.md").write_text((x / "proof.md").read_text() + "\n$$\nx=1\n")))
    expect_fail("T21", "Inject unbalanced $ in README.md", lambda w: hygiene_tamper(w, lambda x: (x / "README.md").write_text((x / "README.md").read_text() + "\n$x=1\n")))

    # 22-25: C++ / Python parity tampers (manifest rewritten so ONLY parity catches it!)
    def parity_tamper(work: Path, rel: str, old: str, new: str) -> int:
        p = work / rel
        txt = p.read_text(encoding="utf-8")
        assert old in txt
        p.write_text(txt.replace(old, new, 1), encoding="utf-8")
        assert run_cmd([py, "-B", "scripts/check_manifest.py", "--write"], work).returncode == 0
        return run_cmd([py, "-B", "scripts/check_manifest.py", "--verify"], work).returncode

    expect_fail("T22", "Perturb C++ T1 witness ratio", lambda w: parity_tamper(w, "data/crosscheck_cpp.json", '"witness_r1_ratio": 0.6666666666666666', '"witness_r1_ratio": 0.6666666666666999'))
    expect_fail("T23", "Perturb C++ T2 beta0_d2", lambda w: parity_tamper(w, "data/crosscheck_cpp.json", '"beta0_d2": 20.9', '"beta0_d2": 21.9'))
    expect_fail("T24", "Perturb C++ T4 unfrust coeff", lambda w: parity_tamper(w, "data/crosscheck_cpp.json", '"c_gr_unfrust_d2_b21": ', '"c_gr_unfrust_d2_b21": 1'))
    expect_fail("T25", "Perturb C++ T5 T_path_d2", lambda w: parity_tamper(w, "data/crosscheck_cpp.json", '"T_path_d2": 3.640', '"T_path_d2": 3.649'))

    # 26-30: Mathematical / theorem-script adversarial assertion tampers!
    def script_tamper(work: Path, rel: str, old: str, new: str) -> int:
        p = work / rel
        txt = p.read_text(encoding="utf-8")
        assert old in txt, f"{old} missing in {rel}"
        p.write_text(txt.replace(old, new, 1), encoding="utf-8")
        return run_cmd([py, "-B", rel], work).returncode

    expect_fail("T26", "Corrupt T1 c_EG formula (2kR instead of 2kR+2)", lambda w: script_tamper(w, "scripts/prove_theorem_1.py", "(2 * k * R + 2) / (k * R - 1)", "(2 * k * R) / (k * R - 1)"))
    expect_fail("T27", "Corrupt T2 isoperimetry constant 3/8 -> 1/2", lambda w: script_tamper(w, "scripts/prove_theorem_2.py", 'sp.Rational(15, 16)', 'sp.Rational(1, 2)'))
    expect_fail("T28", "Corrupt T3 Chernoff cone tail exponent", lambda w: script_tamper(w, "scripts/prove_theorem_3.py", "ARB(2 * dim) * e_arb * ARB(t_val) - ARB(r)", "ARB(dim) * e_arb * ARB(t_val) - ARB(r)"))
    expect_fail("T29", "Corrupt T4 2x2x2 unfrustrated count", lambda w: script_tamper(w, "scripts/prove_theorem_4.py", "len(unfrust_set) == 2 ** (8 - 1)", "len(unfrust_set) == 2 ** (8 - 2)"))
    expect_fail("T30", "Corrupt T5 double-angle gap formula", lambda w: script_tamper(w, "scripts/prove_theorem_5.py", "2 * sp.tanh(x) ** 3 / (1 + sp.tanh(x) ** 2)", "sp.tanh(x) ** 3 / (1 + sp.tanh(x) ** 2)"))

    report = {
        "suite": "PC-1524 Adversarial Tamper Suite",
        "total": len(results),
        "rejected": sum(1 for r in results if r["rejected"]),
        "cases": results,
    }
    write_json_deterministic(root / "data" / "tamper_report.json", report)
    print(f"TAMPER SUITE PASS: {report['rejected']}/{report['total']} rejected")


if __name__ == "__main__":
    main()

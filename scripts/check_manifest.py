#!/usr/bin/env python3
"""Manifest builder/verifier + cross-language parity + hygiene gate for PC-1524."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import enforce_no_optimize, repo_root, require_true, write_json_deterministic

enforce_no_optimize()

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"m5446",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"openphysics\.support@",
    r"xhuang6@",
    r"answer_keys/",
    r"wave13_14_selection",
    r"INC0268777",
]

FORBIDDEN_EXTS = {".pdf", ".tex", ".pyc", ".pyo", ".o"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def tracked_files(root: Path) -> list[Path]:
    files = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        parts = rel.parts
        if parts[0] == ".git" or parts[0] == "__pycache__":
            continue
        if rel.name == "manifest.json" or rel.name == "crosscheck" or rel.name == "tamper_report.json":
            continue
        if rel.name.startswith("tmp_") or rel.name.endswith(".out") or rel.name.endswith(".err"):
            continue
        if rel.name.endswith(".sbatch"):
            continue
        files.append(p)
    return files


def check_balanced_math(text: str, name: str) -> None:
    # Strip fenced code blocks and inline code spans before checking $ and $$
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    n_dd = len(re.findall(r"(?<!\\)\$\$", stripped))
    require_true(n_dd % 2 == 0, f"{name}: unbalanced $$ ({n_dd})")
    no_dd = re.sub(r"(?<!\\)\$\$", "", stripped)
    n_d = len(re.findall(r"(?<!\\)\$", no_dd))
    require_true(n_d % 2 == 0, f"{name}: unbalanced $ ({n_d})")


def check_hygiene(root: Path) -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    for p in root.rglob("*"):
        if ".git" in p.relative_to(root).parts:
            continue
        if p.is_file():
            if p.suffix.lower() in FORBIDDEN_EXTS:
                if p.suffix.lower() in {".pyc", ".pyo"}:
                    pyc_count += 1
                else:
                    raise AssertionError(f"Forbidden file type committed: {p.relative_to(root)}")
            if p.name == "crosscheck":
                continue
            if p.suffix in {".py", ".md", ".sh", ".cpp", ".json", ".jsonl", ""}:
                if p.name == "check_manifest.py":
                    continue  # contains LEAK_PATTERNS literals
                if p.name == "tamper_report.json":
                    continue
                txt = p.read_text(encoding="utf-8", errors="ignore")
                for pat in LEAK_PATTERNS:
                    if re.search(pat, txt):
                        sys.stderr.write(f"LEAK HIT [{pat}] in {p.relative_to(root)}\n")
                        leak_hits += 1
                if p.suffix == ".md":
                    check_balanced_math(txt, str(p.relative_to(root)))
    require_true(pyc_count == 0, f"PYC_COUNT={pyc_count} != 0")
    require_true(leak_hits == 0, f"LEAK_HITS={leak_hits} != 0")
    return pyc_count, leak_hits


def check_cpp_python_parity(root: Path) -> dict:
    t1 = json.loads((root / "data" / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((root / "data" / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((root / "data" / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((root / "data" / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((root / "data" / "results_t5.json").read_text(encoding="utf-8"))
    cpp = json.loads((root / "data" / "crosscheck_cpp.json").read_text(encoding="utf-8"))

    d_t1 = max(
        abs(t1["exact_periodic_witnesses"][0]["diff_over_m"] - cpp["t1"]["witness_r1_ratio"]),
        abs(t1["exact_periodic_witnesses"][1]["diff_over_m"] - cpp["t1"]["witness_r2_ratio"]),
        abs(t1["exact_periodic_witnesses"][2]["diff_over_m"] - cpp["t1"]["witness_r3_ratio"]),
    )
    require_true(d_t1 < 1e-15, f"T1 parity {d_t1}")

    b0_d2_py = float(t2["certified_concentration"]["d2"]["beta0_exact"]["mid"])
    b0_d3_py = float(t2["certified_concentration"]["d3"]["beta0_exact"]["mid"])
    c1_d2_py = float(t2["certified_concentration"]["d2"]["c1_table"][0]["c1_certified"]["mid"])
    c1_d3_py = float(t2["certified_concentration"]["d3"]["c1_table"][0]["c1_certified"]["mid"])
    d_t2 = max(
        abs(b0_d2_py - cpp["t2"]["beta0_d2"]) / b0_d2_py,
        abs(b0_d3_py - cpp["t2"]["beta0_d3"]) / b0_d3_py,
        abs(c1_d2_py - cpp["t2"]["c1_d2_beta21"]) / c1_d2_py,
        abs(c1_d3_py - cpp["t2"]["c1_d3_beta24"]) / c1_d3_py,
    )
    require_true(d_t2 < 1e-13, f"T2 parity {d_t2}")

    c_d2_py = float(t3["certified_stretched_bounds"]["d2"][0]["c_thm3_certified"]["mid"])
    c_d3_py = float(t3["certified_stretched_bounds"]["d3"][0]["c_thm3_certified"]["mid"])
    bc2_py = float(t3["poisson_cone_tail_certificates"][1]["B_exact"]["mid"])
    bc3_py = float(t3["poisson_cone_tail_certificates"][4]["B_exact"]["mid"])
    d_t3 = max(
        abs(c_d2_py - cpp["t3"]["c_thm3_d2_b21_d025"]) / c_d2_py,
        abs(c_d3_py - cpp["t3"]["c_thm3_d3_b24_d025"]) / c_d3_py,
        abs(bc2_py - cpp["t3"]["b_cone_d2_t2"]) / bc2_py,
        abs(bc3_py - cpp["t3"]["b_cone_d3_t2"]) / bc3_py,
    )
    require_true(d_t3 < 1e-12, f"T3 parity {d_t3}")

    cg2_py = float(t4["lower_vs_griffiths_exponent_comparison"][0]["c_griffiths_unfrust"]["mid"])
    cg3_py = float(
        [x for x in t4["lower_vs_griffiths_exponent_comparison"] if x["d"] == 3 and x["beta"] == 24][0][
            "c_griffiths_unfrust"
        ]["mid"]
    )
    d_t4 = max(
        abs(cg2_py - cpp["t4"]["c_gr_unfrust_d2_b21"]) / cg2_py,
        abs(cg3_py - cpp["t4"]["c_gr_unfrust_d3_b24"]) / cg3_py,
    )
    require_true(d_t4 < 1e-14, f"T4 parity {d_t4}")

    tp2_py = float(t5["threshold_comparison_table"][0]["T_path_exact"]["mid"])
    tp3_py = float(t5["threshold_comparison_table"][1]["T_path_exact"]["mid"])
    pb2_py = float(t5["threshold_comparison_table"][0]["T_PB_eq10"]["mid"])
    pb3_py = float(t5["threshold_comparison_table"][1]["T_PB_eq10"]["mid"])
    v_row = [r for r in t5["finite_width_collar_transfer_matrix"]["rows"] if r["mode"] == "villain" and r["beta"] == 0.45 and r["r"] == 6][0]
    a_row = [r for r in t5["finite_width_collar_transfer_matrix"]["rows"] if r["mode"] == "AF" and r["beta"] == 2.0 and r["r"] == 4][0]
    d_t5 = max(
        abs(tp2_py - cpp["t5"]["T_path_d2"]) / tp2_py,
        abs(tp3_py - cpp["t5"]["T_path_d3"]) / tp3_py,
        abs(pb2_py - cpp["t5"]["T_pb_d2"]) / pb2_py,
        abs(pb3_py - cpp["t5"]["T_pb_d3"]) / pb3_py,
        abs(v_row["max_abs_dlogZ_pm_over_m"] - cpp["t5"]["villain_b045_r6_pm_over_m"]),
        abs(v_row["max_dlogZ_dob_over_m"] - cpp["t5"]["villain_b045_r6_dob_over_m"]),
        abs(a_row["max_abs_dlogZ_pm_over_m"] - cpp["t5"]["af_b200_r4_pm_over_m"]),
    )
    require_true(d_t5 < 1e-9, f"T5 parity {d_t5}")
    return {"T1": d_t1, "T2": d_t2, "T3": d_t3, "T4": d_t4, "T5": d_t5}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    root = repo_root()

    if args.write:
        files = tracked_files(root)
        entries = [
            {"path": str(p.relative_to(root)).replace("\\", "/"), "sha256": sha256_file(p), "bytes": p.stat().st_size}
            for p in files
        ]
        manifest = {"schema": "pc-manifest/1", "file_count": len(entries), "files": entries}
        write_json_deterministic(root / "manifest.json", manifest)
        print(f"MANIFEST WRITTEN: {len(entries)} files")
        return

    if args.verify:
        manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        require_true(manifest["file_count"] == len(manifest["files"]), "file_count mismatch")
        for entry in manifest["files"]:
            fp = root / entry["path"]
            require_true(fp.is_file(), f"Missing manifest file: {entry['path']}")
            require_true(fp.stat().st_size == entry["bytes"], f"Size mismatch: {entry['path']}")
            actual = sha256_file(fp)
            require_true(actual == entry["sha256"], f"SHA-256 mismatch: {entry['path']}")
        # Ensure no unexpected unmanifested files exist
        expected_paths = {e["path"] for e in manifest["files"]}
        actual_paths = {str(p.relative_to(root)).replace("\\", "/") for p in tracked_files(root)}
        require_true(expected_paths == actual_paths, f"Unmanifested diff: {expected_paths ^ actual_paths}")
        pyc_count, leak_hits = check_hygiene(root)
        parity = check_cpp_python_parity(root)
        print(
            f"MANIFEST VERIFIED: {manifest['file_count']} files | "
            f"PYC_COUNT={pyc_count} | LEAK_HITS={leak_hits} | "
            f"PARITY T1={parity['T1']:.2e} T2={parity['T2']:.2e} T3={parity['T3']:.2e} T4={parity['T4']:.2e} T5={parity['T5']:.2e}"
        )
        return

    ap.error("Specify --write or --verify")


if __name__ == "__main__":
    main()

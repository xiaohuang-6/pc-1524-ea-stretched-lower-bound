#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# Refuse optimization environment variables explicitly
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "REFUSED: PYTHONOPTIMIZE must be unset or 0" >&2
  exit 2
fi

echo "=== [1/6] Verify -O and PYTHONOPTIMIZE=1 refusal (exit 2) ==="
set +e
python3 -O -B scripts/check_manifest.py --verify >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 -B scripts/check_manifest.py --verify >/dev/null 2>&1
RC_ENV=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_ENV" -ne 2 ]]; then
  echo "FAIL: expected exit 2 for -O ($RC_O) and PYTHONOPTIMIZE=1 ($RC_ENV)" >&2
  exit 1
fi
echo "OPT_REFUSAL=PASS (-O:$RC_O, PYTHONOPTIMIZE=1:$RC_ENV)"

echo "=== [2/6] Run Theorems 1-5 + Dynamic Literature Audit ==="
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py

echo "=== [3/6] Compile & run zero-warning ISO C++17 cross-check ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp
./cpp/crosscheck
rm -f cpp/crosscheck

echo "=== [4/6] Double-run determinism check on generated data JSONs ==="
TMP1="$(mktemp -d)"
cp data/results_t*.json data/audit_report.json data/crosscheck_cpp.json "$TMP1/"
python3 -B scripts/prove_theorem_1.py >/dev/null
python3 -B scripts/prove_theorem_2.py >/dev/null
python3 -B scripts/prove_theorem_3.py >/dev/null
python3 -B scripts/prove_theorem_4.py >/dev/null
python3 -B scripts/prove_theorem_5.py >/dev/null
python3 -B scripts/audit_literature.py >/dev/null
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp
./cpp/crosscheck >/dev/null
rm -f cpp/crosscheck
for f in results_t1.json results_t2.json results_t3.json results_t4.json results_t5.json audit_report.json crosscheck_cpp.json; do
  cmp -s "$TMP1/$f" "data/$f" || { echo "NON-DETERMINISTIC: $f" >&2; rm -rf "$TMP1"; exit 1; }
done
rm -rf "$TMP1"
echo "DOUBLE_RUN_DETERMINISM=PASS"

echo "=== [5/6] Verify SHA-256 manifest, parity, hygiene ==="
python3 -B scripts/check_manifest.py --verify

echo "=== [6/6] Run 30-case adversarial tamper suite ==="
if [[ "${SKIP_TAMPER:-0}" != "1" ]]; then
  python3 -B scripts/tamper_tests.py
  rm -f data/tamper_report.json
fi

echo "VERIFY_ALL=PASS"

"""Shared runtime guards and deterministic Arb/JSON helpers for PC-1524."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse python -O / -OO or non-zero PYTHONOPTIMIZE with exit code 2."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or (opt_env != "" and opt_env != "0"):
        sys.stderr.write(
            "REFUSED: optimization flags (-O / -OO / PYTHONOPTIMIZE) are forbidden "
            "because assertion-based certificates must remain active.\n"
        )
        raise SystemExit(2)


def repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def arb_to_dict(x: Any, digits: int = 24) -> dict[str, Any]:
    """Serialize a flint.arb enclosure deterministically."""
    rad = float(x.rad())
    return {
        "str": x.str(digits, radius=False),
        "mid": float(x.mid()),
        "rad": f"{rad:.3e}",
        "upper": float(x.upper()),
        "lower": float(x.lower()),
    }


def write_json_deterministic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"CERTIFICATE FAILURE: {msg}")

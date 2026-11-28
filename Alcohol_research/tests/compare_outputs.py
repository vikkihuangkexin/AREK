#!/usr/bin/env python3
"""Compare produced example outputs with examples/expected_outputs/.

TSV files: same columns and rows; text cells equal; numeric cells equal within rtol 1e-5 / atol 1e-8 (NaN == NaN).
JSON files: same structure, numbers within the same tolerance. Figures (PNG/PDF) only have to exist.
Files written by optional R steps are reported as SKIPPED when absent from the produced outputs.
Usage: python tests/compare_outputs.py <produced_dir> <expected_dir> [module ...]
Exit status 0 when everything present matches, 1 otherwise.
"""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd

RTOL, ATOL = 1e-5, 1e-8
IGNORE = {"r_versions.tsv"}                       # environment-dependent version strings
OPTIONAL_PREFIX = ("mmuphin_adjusted_", "aldex2_", "linda_", "fgsea_")   # optional R packages


def cmp_num(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return math.isclose(a, b, rel_tol=RTOL, abs_tol=ATOL)


def cmp_json(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return [f"{path}: keys differ {sorted(set(a) ^ set(b))}"]
        return [e for k in a for e in cmp_json(a[k], b[k], f"{path}.{k}")]
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: list length {len(a)} vs {len(b)}"]
        return [e for i, (x, y) in enumerate(zip(a, b)) for e in cmp_json(x, y, f"{path}[{i}]")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return [] if cmp_num(float(a), float(b)) else [f"{path}: {a} vs {b}"]
    return [] if a == b else [f"{path}: {a!r} vs {b!r}"]


def cmp_tsv(p, e):
    A = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False); B = pd.read_csv(e, sep="\t", dtype=str, keep_default_na=False)
    if list(A.columns) != list(B.columns):
        return [f"columns differ: {sorted(set(A.columns) ^ set(B.columns))}"]
    if A.shape != B.shape:
        return [f"shape {A.shape} vs {B.shape}"]
    errs = []
    for c in A.columns:
        a, b = A[c].values, B[c].values
        na, nb = pd.to_numeric(A[c], errors="coerce").values, pd.to_numeric(B[c], errors="coerce").values
        for i in range(len(a)):
            if a[i] == b[i]:
                continue
            if not (np.isnan(na[i]) or np.isnan(nb[i])) and cmp_num(float(na[i]), float(nb[i])):
                continue
            errs.append(f"row {i} column {c}: {a[i]!r} vs {b[i]!r}")
            if len(errs) > 5:
                return errs
    return errs


def compare(prod, exp, modules=None):
    prod, exp = Path(prod), Path(exp)
    mods = modules or sorted(d.name for d in exp.iterdir() if d.is_dir())
    n_ok = n_fail = n_skip = 0; lines = []
    for m in mods:
        for e in sorted((exp / m).rglob("*")):
            if not e.is_file() or e.name in IGNORE:
                continue
            rel = e.relative_to(exp); p = prod / rel
            if not p.exists():
                if e.name.startswith(OPTIONAL_PREFIX):
                    n_skip += 1; lines.append(f"SKIPPED  {rel} (optional R step not run)")
                else:
                    n_fail += 1; lines.append(f"MISSING  {rel}")
                continue
            if e.suffix in (".png", ".pdf"):
                n_ok += 1; continue
            errs = cmp_tsv(p, e) if e.suffix == ".tsv" else cmp_json(json.loads(p.read_text()), json.loads(e.read_text())) if e.suffix == ".json" else \
                ([] if p.read_bytes() == e.read_bytes() else ["content differs"])
            if errs:
                n_fail += 1; lines.append(f"DIFF     {rel}: " + "; ".join(errs[:3]))
            else:
                n_ok += 1
    return n_ok, n_fail, n_skip, lines


if __name__ == "__main__":
    ok, fail, skip, lines = compare(sys.argv[1], sys.argv[2], sys.argv[3:] or None)
    print("\n".join(lines))
    print(f"compared files: {ok} identical within tolerance, {fail} failed, {skip} skipped")
    sys.exit(1 if fail else 0)

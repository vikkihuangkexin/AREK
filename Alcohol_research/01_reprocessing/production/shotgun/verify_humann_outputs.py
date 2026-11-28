#!/usr/bin/env python3
"""Verify one specimen's HUMAnN 3.9 outputs (same acceptance rule as stages/humann.py, plus regroup).

Checks, for <dir>/<sid>_{genefamilies,pathabundance,pathcoverage}.tsv:
  1. file exists and is non-empty;
  2. the header names the specimen column (<sid>) and there is at least one data row;
  3. genefamilies can be regrouped with humann_regroup_table to uniref90_ko and
     uniref90_level4ec, each giving >= 1 unstratified feature other than UNMAPPED/UNGROUPED.
Writes the regrouped tables to --regroup-dir (if given) and prints one JSON line.
Exit 0 = all checks pass, 1 = a check failed.

Usage: verify_humann_outputs.py <dir> <sample_id> [--regroup-dir DIR] [--humann-bin DIR]
"""
import argparse, json, subprocess, sys, tempfile
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir"); ap.add_argument("sample_id")
    ap.add_argument("--regroup-dir"); ap.add_argument("--humann-bin", default="${CONDA_ROOT}/envs/humann39/bin")
    a = ap.parse_args()
    d, sid = Path(a.dir), a.sample_id
    res = {"sample_id": sid, "dir": str(d), "checks": {}, "pass": False}
    for k in ("genefamilies", "pathabundance", "pathcoverage"):
        f = d / f"{sid}_{k}.tsv"
        if not f.exists() or f.stat().st_size == 0:
            res["checks"][k] = "missing or empty"; print(json.dumps(res)); sys.exit(1)
        with open(f) as h:
            head = h.readline(); rows = sum(1 for _ in h)
        if sid not in head or rows < 1:
            res["checks"][k] = f"invalid header/rows (rows={rows})"; print(json.dumps(res)); sys.exit(1)
        res["checks"][k] = f"ok ({rows} rows)"
    out = Path(a.regroup_dir) if a.regroup_dir else Path(tempfile.mkdtemp())
    out.mkdir(parents=True, exist_ok=True)
    for grp, suf in (("uniref90_ko", "ko"), ("uniref90_level4ec", "level4ec")):
        o = out / f"{sid}_genefamilies_{suf}.tsv"
        r = subprocess.run([f"{a.humann_bin}/humann_regroup_table", "-i", str(d / f"{sid}_genefamilies.tsv"), "-g", grp, "-o", str(o)],
                           capture_output=True, text=True)
        if r.returncode != 0 or not o.exists():
            res["checks"][grp] = f"regroup failed: {r.stderr[-300:]}"; print(json.dumps(res)); sys.exit(1)
        with open(o) as h:
            h.readline()
            n = sum(1 for l in h if "|" not in l.split("\t")[0] and not l.startswith(("UNMAPPED", "UNGROUPED")))
        if n < 1:
            res["checks"][grp] = "no features after regroup"; print(json.dumps(res)); sys.exit(1)
        res["checks"][grp] = f"ok ({n} features)"
    res["pass"] = True
    print(json.dumps(res))


if __name__ == "__main__":
    main()

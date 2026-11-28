#!/usr/bin/env python3
"""Assemble one Vista HUMAnN batch on the server (no remote action).

Selects specimens whose humann_subsample task succeeded and whose humann task is still pending
and not yet assigned to any batch. Order: studies containing Alcohol specimens first (by
scheduler priority), then health-only studies by size, with AsnicarF_2021 and SchirmerM_2016 last.
Hardlinks the subsampled FASTQ into a staging directory, computes sha256 and writes the manifest
(one row per file): sample_id, study, group, body, reads before/after, subsampled, seed, file, sha256.

Usage: make_batch.py <batch_name> <max_specimens>
Outputs: tmp/reprocess_4603/vista_upload/<batch>/input/*.fastq.gz
         <run>/audit/vista/batches/<batch>_manifest.tsv (+ copy in the staging dir)
"""
import hashlib, json, os, sqlite3, sys
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
UP = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603/vista_upload")
REG = RUN / "audit/vista/batches"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main():
    batch, nmax = sys.argv[1], int(sys.argv[2])
    REG.mkdir(parents=True, exist_ok=True)
    assigned = set()
    for m in REG.glob("batch_*_manifest.tsv"):
        assigned |= set(pd.read_csv(m, sep="\t").sample_id)
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    plan = plan[(plan.planned_owner == "Server") & (plan.assay == "shotgun")].set_index("sample_id")
    g = plan.reset_index().groupby("Study").agg(alc=("group", lambda s: (s == "Alcohol").sum()), n=("sample_id", "size"))
    tier = {s: (0 if r.alc > 0 else (2 if s in ("AsnicarF_2021", "SchirmerM_2016") else 1)) for s, r in g.iterrows()}
    con = sqlite3.connect(RUN / "state/state.sqlite")
    rows = con.execute("""SELECT h.study, h.sample_id, h.priority FROM tasks h
                          JOIN tasks s ON s.task_id = 'humann_subsample:' || h.study || ':' || h.sample_id
                          WHERE h.stage='humann' AND h.status IN ('pending','waiting') AND s.status='success'""").fetchall()
    rows = [r for r in rows if r[1] not in assigned]
    rows.sort(key=lambda r: (tier.get(r[0], 9), r[2], r[0], r[1]))
    rows = rows[:nmax]
    d = UP / batch / "input"; d.mkdir(parents=True, exist_ok=True)
    out = []
    for st, sid, _ in rows:
        rec = json.loads((RES / st / "06_humann/input_subsampled" / f"{sid}.subsample.json").read_text())
        for o in rec["outputs"]:
            src = Path(o["path"]); dst = d / src.name
            if not dst.exists():
                os.link(src, dst)
            out.append({"sample_id": sid, "study": st, "group": plan.loc[sid, "group"], "body": plan.loc[sid, "body"],
                        "layout": rec["layout"], "reads_before": rec["input_reads_total"], "reads_after": rec["output_reads_total"],
                        "subsampled": rec["subsampled"], "seed": rec["seed"] if rec["subsampled"] else "NA",
                        "tool": rec["tool"], "mate": o["mate"], "file": dst.name, "bytes": dst.stat().st_size,
                        "md5_at_subsample": o["md5"], "sha256": sha256(dst)})
    m = pd.DataFrame(out)
    m.to_csv(REG / f"{batch}_manifest.tsv", sep="\t", index=False)
    m.to_csv(UP / batch / f"{batch}_manifest.tsv", sep="\t", index=False)
    with open(UP / batch / f"{batch}_input.sha256", "w") as f:
        for r in m.itertuples():
            f.write(f"{r.sha256}  {r.file}\n")
    sp = m.drop_duplicates("sample_id")
    print(json.dumps({"batch": batch, "specimens": len(sp), "files": len(m), "bytes": int(m.bytes.sum()),
                      "by_study": sp.study.value_counts().to_dict(), "by_group": sp.group.value_counts().to_dict(),
                      "subsampled": int(sp.subsampled.sum())}, indent=1))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare two HUMAnN outputs of the same specimen (e.g. server vs Vista, or full depth vs subsample).

For pathabundance and for genefamilies regrouped (on the server, same utility mapping) to KO and
level-4 EC: unstratified features only, UNMAPPED/UNINTEGRATED/UNGROUPED excluded, union of features
with absent = 0. Reports Spearman rho, Bray-Curtis dissimilarity (relative abundances), detected
feature counts (>0) and their relative difference, and the top-100 overlap.
Pass criterion for the Vista consistency test (user, 2026-11-08): rho >= 0.99 and detected-count
difference < 1% for pathabundance, KO and EC.

Usage: compare_humann_outputs.py <dirA> <dirB> <sample_id> <out.json> [--labels A,B]
       (each dir holds <sid>_genefamilies.tsv and <sid>_pathabundance.tsv)
"""
import json, subprocess, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

HUMANN = "${CONDA_ROOT}/envs/humann39/bin"
SKIP = ("UNMAPPED", "UNINTEGRATED", "UNGROUPED")


def load(f):
    d = pd.read_csv(f, sep="\t", index_col=0)
    s = d.iloc[:, 0]
    s = s[[("|" not in i) and not i.startswith(SKIP) for i in s.index]]
    return s


def regroup(gf, grp, tmp):
    o = Path(tmp) / f"{Path(gf).parent.name}_{grp}.tsv"
    subprocess.run(f"{HUMANN}/humann_regroup_table -i {gf} -g {grp} -o {o}", shell=True, check=True, capture_output=True)
    return o


def compare(a, b):
    idx = a.index.union(b.index)
    x, y = a.reindex(idx, fill_value=0).values, b.reindex(idx, fill_value=0).values
    rho = spearmanr(x, y).correlation
    px, py = x / x.sum() if x.sum() else x, y / y.sum() if y.sum() else y
    bc = float(np.abs(px - py).sum() / (px + py).sum()) if (px + py).sum() else float("nan")
    na, nb = int((x > 0).sum()), int((y > 0).sum())
    ta = set(a.sort_values(ascending=False).index[:100]); tb = set(b.sort_values(ascending=False).index[:100])
    return {"features_union": int(len(idx)), "spearman": round(float(rho), 5), "bray_curtis": round(bc, 5),
            "detected_A": na, "detected_B": nb, "detected_rel_diff": round(abs(na - nb) / max(na, 1), 5),
            "top100_overlap": len(ta & tb)}


def main():
    da, db, sid, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
    labels = sys.argv[sys.argv.index("--labels") + 1].split(",") if "--labels" in sys.argv else ["A", "B"]
    res = {"sample_id": sid, "A": str(da), "B": str(db), "labels": labels, "tables": {}}
    with tempfile.TemporaryDirectory() as tmp:
        res["tables"]["pathabundance"] = compare(load(da / f"{sid}_pathabundance.tsv"), load(db / f"{sid}_pathabundance.tsv"))
        for grp, name in (("uniref90_ko", "KO"), ("uniref90_level4ec", "EC")):
            ta = Path(tmp) / "A"; tb = Path(tmp) / "B"; ta.mkdir(exist_ok=True); tb.mkdir(exist_ok=True)
            fa = regroup(da / f"{sid}_genefamilies.tsv", grp, ta); fb = regroup(db / f"{sid}_genefamilies.tsv", grp, tb)
            res["tables"][name] = compare(load(fa), load(fb))
        res["tables"]["genefamilies"] = compare(load(da / f"{sid}_genefamilies.tsv"), load(db / f"{sid}_genefamilies.tsv"))
    crit = {k: res["tables"][k]["spearman"] >= 0.99 and res["tables"][k]["detected_rel_diff"] < 0.01 for k in ("pathabundance", "KO", "EC")}
    res["criterion"] = "spearman >= 0.99 and detected-count difference < 1% (pathabundance, KO, EC)"
    res["pass_by_table"] = crit
    res["pass"] = all(crit.values())
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

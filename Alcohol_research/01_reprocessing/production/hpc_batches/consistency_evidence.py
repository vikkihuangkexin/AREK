#!/usr/bin/env python3
"""Evidence tables for audit/vista/CONSISTENCY_zh.md (read-only with respect to all HUMAnN outputs).

For each comparison a, b, c (pilot specimen) and d (second control specimen): md5 of the final tables,
row-level differences on the unrounded values (all rows, stratified included), MetaPhlAn clade profile,
and the run statistics printed in the HUMAnN logs. Also exports the per-specimen record of the
9-parallel speed test (job 1130239) from the provenance files.

Output directory: <run>/audit/vista/consistency_evidence/
  raw_diff_{a,b,c,d}.json   log_stats.tsv   step_seconds.tsv   speed_test_1130239.tsv
Usage: consistency_evidence.py
"""
import csv, hashlib, json, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

RES = Path("${ALCOHOL_ROOT}/Results")
RUN = RES / "RUN_Alcohol_4603_Server_20261106"
CMP = RUN / "audit/humann_bowtie2_comparison"
OUT = RUN / "audit/vista/consistency_evidence"
P1 = "PRJNA1172418__SAMN44272032"
P2 = "PRJNA1104421__SAMN41077597"
DIRS = {"server_2.2.3": (RES / "PRJNA1172418/06_humann/full_depth/per_sample", P1),
        "server_2.5.4": (CMP / "server_bt254", P1), "vista_2.5.4": (CMP / "vista_bt254", P1),
        "d_server_2.5.4": (CMP / "second_control/server_bt254", P2), "d_vista_2.5.4": (RES / "PRJNA1104421/06_humann/per_sample", P2)}
PAIRS = {"a": ("server_2.2.3", "server_2.5.4"), "b": ("server_2.5.4", "vista_2.5.4"),
         "c": ("server_2.2.3", "vista_2.5.4"), "d": ("d_server_2.5.4", "d_vista_2.5.4")}
STATS = {"prescreen_species": r"Total species selected from prescreen: (\d+)", "bugs_nucleotide": r"Total bugs from nucleotide alignment: (\d+)",
         "gene_families_nucleotide": r"Total gene families from nucleotide alignment: (\d+)", "unaligned_nucleotide_pct": r"Unaligned reads after nucleotide alignment: ([\d.]+) %",
         "bugs_translated": r"Total bugs after translated alignment: (\d+)", "gene_families_translated": r"Total gene families after translated alignment: (\d+)",
         "unaligned_translated_pct": r"Unaligned reads after translated alignment: ([\d.]+) %", "resume": r"resume = (\w+)"}
STEP = re.compile(r"TIMESTAMP: Completed\s+(.*?)\s*:\s*(\d+)\s+seconds")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def table(p):
    return pd.read_csv(p, sep="\t", index_col=0).iloc[:, 0]


def diff(a, b):
    u = a.index.union(b.index)
    x, y = a.reindex(u, fill_value=0.0), b.reindex(u, fill_value=0.0)
    d = (x - y).abs(); nz = (x + y) > 0
    px, py = x / x.sum(), y / y.sum()
    rel = d[nz] / ((x[nz] + y[nz]) / 2)
    tops = d.sort_values(ascending=False).index[:5]
    un = [i for i in u if "|" not in i]
    return dict(rows_A=len(a), rows_B=len(b), only_A=len(a.index.difference(b.index)), only_B=len(b.index.difference(a.index)),
                rows_differ=int((d > 0).sum()), rows_differ_gt_1e_6=int((d > 1e-6).sum()), rows_differ_unstratified=int((d[un] > 0).sum()),
                max_abs_diff=float(d.max()), max_rel_diff=float(rel.max()) if len(rel) else 0.0,
                spearman_unrounded=float(spearmanr(x, y).correlation), bray_curtis_unrounded=float(np.abs(px - py).sum() / (px + py).sum()),
                largest=[dict(feature=i, A=float(x[i]), B=float(y[i])) for i in tops if d[i] > 0])


def bugs(p):
    t = pd.read_csv(p, sep="\t", comment="#", header=None)
    return t.set_index(0)[2]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (ka, kb) in PAIRS.items():
        (da, sa), (db, sb) = DIRS[ka], DIRS[kb]
        r = dict(comparison=name, A=str(da), B=str(db), sample_id=sa, labels=[ka, kb], tables={})
        for k in ("genefamilies", "pathabundance", "pathcoverage"):
            fa, fb = da / f"{sa}_{k}.tsv", db / f"{sb}_{k}.tsv"
            r["tables"][k] = dict(md5_A=md5(fa), md5_B=md5(fb), identical_file=md5(fa) == md5(fb), **diff(table(fa), table(fb)))
        ba, bb = bugs(da / f"{sa}_metaphlan_bugs_list.tsv"), bugs(db / f"{sb}_metaphlan_bugs_list.tsv")
        r["metaphlan"] = dict(clades_A=len(ba), clades_B=len(bb), same_clades=set(ba.index) == set(bb.index),
                              max_abs_diff=float((ba.reindex(bb.index) - bb).abs().max()))
        (OUT / f"raw_diff_{name}.json").write_text(json.dumps(r, indent=1))
    with open(OUT / "log_stats.tsv", "w", newline="") as f, open(OUT / "step_seconds.tsv", "w", newline="") as g:
        w = csv.writer(f, delimiter="\t"); w.writerow(["run", "log"] + list(STATS))
        v = csv.writer(g, delimiter="\t"); v.writerow(["run", "step", "seconds"])
        for k, (d, s) in DIRS.items():
            p = d / f"{s}.humann.log"; t = p.read_text(errors="replace")
            w.writerow([k, str(p)] + [(re.findall(x, t) or ["NA"])[0] for x in STATS.values()])
            for a, b in STEP.findall(t):
                v.writerow([k, a, b])
    rows = []
    for p in RES.glob("*/06_humann/per_sample/*.provenance.json"):
        j = json.loads(p.read_text())
        if str(j.get("job")) == "1130239":
            log = p.parent / f"{j['sample_id']}.humann.log"
            steps = dict(STEP.findall(log.read_text(errors="replace")))
            rows.append(dict(sample_id=j["sample_id"], host=j.get("host"), seconds=j.get("seconds"), translated_alignment_s=steps.get("translated alignment"),
                             peak_tree_rss_kb=j.get("peak_tree_rss_kb"), reads=j.get("reads"), source=str(p)))
    pd.DataFrame(sorted(rows, key=lambda r: r["sample_id"])).to_csv(OUT / "speed_test_1130239.tsv", sep="\t", index=False)
    print("wrote", OUT, "speed_rows", len(rows))


if __name__ == "__main__":
    main()

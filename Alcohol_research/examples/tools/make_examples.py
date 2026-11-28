#!/usr/bin/env python3
"""Build the small example dataset in examples/data/ from the full (non-public) processed cohort.

This script documents exactly how the example data were drawn; it needs the full processed data and therefore
cannot be run from the repository alone. Paths are given through environment variables:
  ALCOHOL_ROOT   project root holding Results/COHORT_MERGED_20261116 and Results/COHORT_ANALYSIS_20261116T1708Z
  KRAKEN_INSPECT Kraken2 Standard-8 inspect.txt (superkingdom of every Bracken taxid)

Sampling (fixed seed 20261128):
  gut 16S      PRJNA690835  all main-analysis samples (HEALTH 27, ALD 38)
  gut shotgun  PRJEB6337    20 HEALTH + 20 ALD drawn at random
  gut shotgun  PRJEB36820   20 HEALTH + 20 POP (population drinkers) drawn at random
Only these fields are kept per sample: sample_id, study, assay, technology, body_site, group, case.
No age, sex, BMI or other individual clinical variable is written.
"""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(os.environ["ALCOHOL_ROOT"]); INSPECT = Path(os.environ["KRAKEN_INSPECT"])
MER = ROOT / "Results/COHORT_MERGED_20261116"; CA = ROOT / "Results/COHORT_ANALYSIS_20261116T1708Z"; PH = CA / "posthoc"
OUT = Path(__file__).resolve().parents[1] / "data"; OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261128
DESIGN = [("PRJNA690835", "16S", {"HEALTH": None, "ALD": None}),
          ("PRJEB6337", "shotgun", {"HEALTH": 20, "ALD": 20}),
          ("PRJEB36820", "shotgun", {"HEALTH": 20, "POP": 20})]


def w(df, name, index=True):
    p = OUT / name
    df.to_csv(p, sep="\t", index=index, float_format="%.6g", compression="gzip" if name.endswith(".gz") else None)
    print(f"{name}: {df.shape}, {p.stat().st_size / 1e3:.0f} kB")


# ---------------------------------------------------------------- samples
m = pd.read_csv(CA / "inputs/sample_master.tsv", sep="\t", dtype=str).set_index("sample_id")
mem = pd.read_csv(PH / "merged_cohort/genus/matrix/sample_metadata.tsv", sep="\t", dtype=str, index_col=0)
TIER2GROUP = {"a_population_drinker": "POP", "b_AUD_no_liver_disease": "AUD", "c_ALD_or_cirrhosis": "ALD"}
rng = np.random.default_rng(SEED); rows = []
for study, assay, want in DESIGN:
    s = mem[mem.Study == study].copy()
    s["group"] = np.where(s.Case == "0", "HEALTH", s.severity_tier.map(TIER2GROUP))
    for g, n in want.items():
        ids = sorted(s.index[s.group == g])
        if n is not None:
            ids = sorted(rng.choice(ids, n, replace=False))
        rows += [dict(sample_id=i, study=study, assay=assay, technology=assay, body_site="gut", group=g, case=int(g != "HEALTH")) for i in ids]
meta = pd.DataFrame(rows).set_index("sample_id")
assert meta.index.is_unique
assert (m.loc[meta.index, "in_main_comparison"] == "yes").all()
w(meta, "metadata.tsv")
s16 = meta.index[meta.assay == "16S"]; ssg = meta.index[meta.assay == "shotgun"]

# ---------------------------------------------------------------- native genus / family counts
for level in ["genus", "family"]:
    t = pd.read_csv(MER / f"gut_16S/16S_v6/taxonomy/{level}_counts.tsv", sep="\t", index_col=0)[s16]
    w(t[t.sum(axis=1) > 0].round().astype(int).rename_axis("lineage"), f"16S_{level}_counts.tsv.gz")
    b = pd.read_csv(MER / f"gut_shotgun/bracken/{level}_counts.tsv", sep="\t", index_col=0)[ssg]
    b = b[b.sum(axis=1) > 0]
    tx = pd.read_csv(MER / f"gut_shotgun/bracken/{level}_taxonomy.tsv", sep="\t").set_index("feature_id").reindex(b.index)
    # superkingdom from the Kraken2 inspect tree (rank D)
    dom, cur = {}, None
    for line in open(INSPECT):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t"); rank, taxid, name = x[3], x[4], x[5].strip()
        if rank == "D":
            cur = name
        elif rank.startswith("R") or rank == "U":
            cur = None
        dom[taxid] = cur
    tx["superkingdom"] = [dom.get(f.replace("taxid_", "")) for f in b.index]
    b.insert(0, "name", tx[level].fillna(pd.Series(b.index, index=b.index)).values)
    b.insert(1, "superkingdom", tx.superkingdom.values)
    w(b.round({c: 0 for c in ssg}).rename_axis("feature_id"), f"shotgun_{level}_counts.tsv.gz")

# ---------------------------------------------------------------- merged 16S + shotgun common units (genus, family)
for level in ["genus", "family"]:
    c = pd.read_csv(PH / f"merged_cohort/{level}/matrix/counts_common_units.tsv.gz", sep="\t", index_col=0)
    c = c.loc[meta.index] if c.index.isin(meta.index).sum() == len(meta) else c[meta.index].T
    c = c.loc[:, c.sum() > 0]
    w(c.round(2), f"merged_{level}_common_units_counts.tsv.gz")
    ft = pd.read_csv(PH / f"merged_cohort/{level}/matrix/feature_table.tsv", sep="\t", index_col=0)
    keep = [k for k in ["silva_genera", "ncbi_genera", "ncbi_family", "silva_families", "crosswalk_status", "contaminant_flag"] if k in ft]
    w(ft.loc[ft.index.intersection(c.columns), keep], f"merged_{level}_units.tsv")

# ---------------------------------------------------------------- function: MetaCyc pathways (PICRUSt2 decontaminated, HUMAnN)
FD = PH / "function_deep/data"
for line, ids in [("PICRUSt2", s16), ("HUMAnN", ssg)]:
    rel = pd.read_csv(FD / f"{line}_pathway_relab.tsv.gz", sep="\t", index_col=0).loc[ids]
    cnt = pd.read_csv(FD / f"{line}_pathway_counts.tsv.gz", sep="\t", index_col=0).loc[ids, rel.columns]
    keep = rel.columns[(rel > 0).sum() >= 2]
    w(rel[keep], f"{line}_pathway_relab.tsv.gz"); w(cnt[keep].round().astype(int), f"{line}_pathway_counts.tsv.gz")
    con = pd.read_csv(FD / f"contrib_{line}_pathway_genus.tsv.gz", sep="\t")
    con = con[con.sample_id.isin(ids) & con.pathway.isin(keep)]
    # keep genera that reach 5% of a pathway in at least one sample; the rest pooled as 'other_genera'
    big = con.groupby(["pathway", "genus"]).share.transform("max") >= 0.05
    con.loc[~big, "genus"] = "other_genera"
    con = con.groupby(["pathway", "genus", "sample_id"], as_index=False)[["share", "contrib_relab"]].sum()
    w(con, f"{line}_pathway_genus_contrib.tsv.gz", index=False)
names = pd.read_csv(MER / "function_descriptions/MetaCyc_pathway_descriptions.tsv", sep="\t")
names.columns = ["pathway", "name"] + list(names.columns[2:])
allp = set(pd.read_csv(OUT / "PICRUSt2_pathway_relab.tsv.gz", sep="\t", index_col=0, nrows=1).columns) | \
       set(pd.read_csv(OUT / "HUMAnN_pathway_relab.tsv.gz", sep="\t", index_col=0, nrows=1).columns)
w(names[names.pathway.isin(allp)][["pathway", "name"]].drop_duplicates("pathway"), "MetaCyc_pathway_names.tsv", index=False)
print("total MB", round(sum(p.stat().st_size for p in OUT.iterdir()) / 1e6, 2))

#!/usr/bin/env python3
"""07 function, step 1: model inputs for the example data (MetaCyc pathways; PICRUSt2 for 16S, HUMAnN for shotgun).

Jobs (comparison, samples, formula):
  PICRUSt2_ALL            16S, alcohol-related vs HEALTH            ~ Case (+ Study when > 1 study)
  PICRUSt2_ALD_vs_HEALTH  16S, ALD vs HEALTH (identical samples to PICRUSt2_ALL in the example; kept for the parallel naming)
  HUMAnN_ALL              shotgun, alcohol-related vs HEALTH        ~ Case + Study
  HUMAnN_ALD_vs_HEALTH    shotgun, ALD vs HEALTH                    ~ Case + Study
  HUMAnN_POP_vs_HEALTH    shotgun, POP vs HEALTH                    ~ Case + Study
Feature filter per job (label-free, on the job's samples): prevalence >= 0.10 and mean relative abundance >= 1e-4.
The PICRUSt2 table already has the contributions of contaminant genera removed (Salter 2014 core list + Bacillus,
Acinetobacter, Taonella), as in production.
Gene sets for the enrichment step: MetaCyc functional categories (common/function_overlap.py rules). The production
analysis used KEGG pathway / module sets on KO tables; KEGG membership is not redistributed here.
Usage: python 07_function/prepare_example.py [--data-dir examples/data] [--out outputs/07_function]
"""
import argparse, sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import io, compositional as C, function_overlap as FO   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--out"); a = ap.parse_args()
OUT = io.out_dir("07_function", a.out); INP = OUT / "inputs"; INP.mkdir(exist_ok=True)
meta = io.metadata(a.data_dir)
JOBS = [("PICRUSt2", "ALL", None), ("PICRUSt2", "ALD_vs_HEALTH", ("ALD", "HEALTH")), ("HUMAnN", "ALL", None),
        ("HUMAnN", "ALD_vs_HEALTH", ("ALD", "HEALTH")), ("HUMAnN", "POP_vs_HEALTH", ("POP", "HEALTH"))]
rows, seen = [], {}
for line, comp, groups in JOBS:
    rel = io.read_tsv(f"{line}_pathway_relab.tsv.gz", a.data_dir, index_col=0)
    cnt = io.read_tsv(f"{line}_pathway_counts.tsv.gz", a.data_dir, index_col=0)
    m = meta.loc[rel.index]
    if groups:
        m = m[m.group.isin(groups)].assign(Case=lambda d: (d.group == groups[0]).astype(int))
    keep, ft = C.filter_features(rel.loc[m.index])
    job = f"{line}_{comp}"
    io.write_tsv(rel.loc[m.index, keep[keep].index].rename_axis("sample_id"), INP / f"{job}_relab.tsv")
    io.write_tsv(cnt.loc[m.index, keep[keep].index].rename_axis("sample_id"), INP / f"{job}_counts.tsv")
    io.write_tsv(m[["Study", "Case", "group"]].rename_axis("sample_id"), INP / f"{job}_meta.tsv")
    sig = (line, tuple(m.index), tuple(keep[keep].index))
    alias = seen.setdefault(sig, job)
    rows.append(dict(job=job, alias_of="" if alias == job else alias, line=line, comparison=comp, n=len(m), n_case=int(m.Case.sum()), n_ref=int((m.Case == 0).sum()),
                     studies=m.Study.nunique(), features=int(keep.sum()), crossval=comp == "ALL",
                     formula="~ Case + Study" if m.Study.nunique() > 1 else "~ Case"))
io.write_tsv(pd.DataFrame(rows), INP / "jobs.tsv", index=False)
names = io.read_tsv("MetaCyc_pathway_names.tsv", a.data_dir)
gs = pd.DataFrame([(p, FO.category(p, n)[0]) for p, n in zip(names.pathway, names.name)], columns=["pathway", "category"])
io.write_tsv(gs, INP / "pathway_category_sets.tsv", index=False)
print(pd.DataFrame(rows).to_string(index=False))

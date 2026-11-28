#!/usr/bin/env python3
"""Step 4a: inputs for beta diversity (vegan) and MMUPHin (R), main panel of every estimable primary/secondary/
supplementary comparison. Writes results/<stratum>/<comparison>/<panel>/beta/inputs/:
  meta_unit.tsv      one sample per independence unit (plan rule), Study, Case, double_arm flag
  tss.tsv.gz         TSS of the domain-restricted genus table (all genera) for those samples  -> Bray-Curtis
  clr.tsv.gz         CLR panel (from step 3, same filter/reference) for those samples          -> Aitchison
  meta_all.tsv / counts_kept.tsv.gz   all samples of the set, filtered genera (for MMUPHin lm_meta)
"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

RR = lib.RR
defs = pd.read_csv(RR / "inputs/comparison_definitions.tsv", sep="\t", dtype=str)
for r in defs[(defs.M1_status == "estimable")].itertuples():
    st, comp, panel = r.stratum, r.comparison, lib.MAIN_PANEL[r.stratum]
    m1 = RR / "results" / st / comp / panel / "M1" / "tables"
    if not (m1 / "clr_panel.tsv.gz").exists():
        print("missing step 3 output", m1); continue
    S = pd.read_csv(m1 / "sample_set.tsv", sep="\t", index_col=0, dtype={"Case": int})
    clr = pd.read_csv(m1 / "clr_panel.tsv.gz", sep="\t", index_col=0)
    X, info, src = lib.load_panel(st, panel)
    out = RR / "results" / st / comp / panel / "beta" / "inputs"; out.mkdir(parents=True, exist_ok=True)
    da = S.groupby("Study").Case.nunique()
    S["double_arm"] = S.Study.map(da == 2)
    one = S.reset_index().sort_values("sample_id").drop_duplicates("unit_id").set_index("sample_id")
    one.to_csv(out / "meta_unit.tsv", sep="\t")
    lib.tss(X.loc[one.index]).to_csv(out / "tss.tsv.gz", sep="\t", compression="gzip", float_format="%.8g")
    clr.loc[one.index].to_csv(out / "clr.tsv.gz", sep="\t", compression="gzip")
    S.to_csv(out / "meta_all.tsv", sep="\t")
    X.loc[S.index, clr.columns].to_csv(out / "counts_kept.tsv.gz", sep="\t", compression="gzip", float_format="%.8g")
    print(st, comp, "units", len(one), "samples", len(S), "genera", X.shape[1], "clr", clr.shape[1])

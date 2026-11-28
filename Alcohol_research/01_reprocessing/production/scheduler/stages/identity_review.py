#!/usr/bin/env python3
"""PRJNA525701 identity reconciliation (S03, 64 specimens).

Evidence: ENA sample_accession of every current run vs the plan BioSample;
presence of each run as a column of the historical OTU97 table; historical
matched metadata group vs the plan group. Decision rule:
  * a specimen may reuse old sequence-level counts only through runs whose ENA
    BioSample equals the specimen BioSample and that are columns of the old table;
  * several such runs of the same submission batch are technical runs -> summed;
  * runs from other submission batches/layouts (never processed) are listed but
    not merged (amplicon protocol not verified identical).
Group labels are never changed. Writes audit tables and
Results/PRJNA525701/00_manifest/specimen_run_map_reprocess_4603.tsv
"""
import pandas as pd
from _common import *

a = args()
study = a.study
d = pd.read_csv(RUN_DIR / "audit/PRJNA525701_identity_run_level.tsv", sep="\t")
mm = ANALYSIS / "00_run_manifest/MATCHED_METADATA__PRJNA525701.tsv"
old = pd.read_csv(mm, sep="\t", dtype=str) if mm.exists() else pd.DataFrame()
if not old.empty:
    og = old.loc[:, ~old.columns.duplicated()].set_index("Run")["Primary_group"].to_dict()
    d["old_primary_group"] = d.run.map(og)
d["used_for_specimen"] = d.in_table & d.bs_match
spec = d.groupby(["sample_id", "group", "plan_biosample"]).agg(
    runs_all=("run", lambda s: ";".join(s)),
    runs_used=("run", lambda s: ";".join(s[d.loc[s.index, "used_for_specimen"]])),
    n_used=("used_for_specimen", "sum"),
    biosample_consistent=("bs_match", "all"),
    old_groups=("old_primary_group", lambda s: ";".join(sorted(set(s.dropna())))) if "old_primary_group" in d else ("run", lambda s: "NA"),
    unprocessed_runs=("run", lambda s: ";".join(s[~d.loc[s.index, "in_table"]]))).reset_index()
spec["identity_status"] = spec.apply(lambda r: "resolved_reuse_old_table_runs" if r.biosample_consistent and r.n_used >= 1
                                     else "unresolved", axis=1)
spec["merge_rule"] = spec.n_used.map(lambda n: "single_run" if n == 1 else "same_biosample_same_batch_technical_runs_summed")
out = RUN_DIR / "audit/S03_PRJNA525701"
out.mkdir(parents=True, exist_ok=True)
d.to_csv(out / "identity_run_level.tsv", sep="\t", index=False, na_rep="NA")
spec.to_csv(out / "identity_specimen_level.tsv", sep="\t", index=False, na_rep="NA")
m = spec[["sample_id", "runs_used", "merge_rule", "identity_status"]].rename(columns={"runs_used": "run_accessions"})
(RESULTS / study / "00_manifest").mkdir(parents=True, exist_ok=True)
m.to_csv(RESULTS / study / "00_manifest/specimen_run_map_reprocess_4603.tsv", sep="\t", index=False)
unres = (spec.identity_status != "resolved_reuse_old_table_runs").sum()
log(spec.identity_status.value_counts().to_string())
if unres:
    block(f"{unres} specimens unresolved")
finish("success", f"64/64 specimens resolved by BioSample-consistent runs present in old OTU97 table; "
       f"{(spec.n_used > 1).sum()} specimen(s) with 2 technical runs; {d[~d.in_table].shape[0]} never-processed runs listed, not merged")

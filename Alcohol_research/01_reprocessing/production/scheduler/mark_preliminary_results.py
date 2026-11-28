#!/usr/bin/env python3
"""Mark the existing within-study analysis directories as not for final use (user decision 2026-11-10). Nothing is moved or deleted.
Writes PRELIMINARY_NOT_FOR_FINAL_USE.md into Analysis_v3/01_results/<dataset>/ for every 4603 roster study and its subsets, and a list in audit/cohort_merge/."""
import json
from pathlib import Path
import pandas as pd
ROOT = Path("${ALCOHOL_ROOT}"); RUN = ROOT / "Results/RUN_Alcohol_4603_Server_20261106"; R = ROOT / "Analysis_v3/01_results"; OUT = RUN / "audit/cohort_merge"; OUT.mkdir(parents=True, exist_ok=True)
studies = set(pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str).Study)
TXT = "# preliminary_not_for_final_use\n\nThe within-study results in this directory (group tests, PERMANOVA, alpha-diversity tests, differential taxa/functions, correlations) were produced before the cohort-wide merge and are not used for the final analysis (decision 2026-11-10). The final analysis is run once all samples are processed and merged. Results are kept, not deleted.\n"
rows = []
for d in sorted(R.iterdir()):
    if d.is_dir() and any(d.name == s or d.name.startswith(s + "_") for s in studies):
        (d / "PRELIMINARY_NOT_FOR_FINAL_USE.md").write_text(TXT); rows.append(dict(dataset=d.name, path=str(d)))
pd.DataFrame(rows).to_csv(OUT / "preliminary_labeled_dirs.tsv", sep="\t", index=False)
f = R / "PRJEB18041/EXTERNAL_SOURCE.json"; j = json.loads(f.read_text()); j["analysis_status"] = "preliminary_not_for_final_use"; j["author_tables"] = "kept; use decided at the merge stage"; f.write_text(json.dumps(j, indent=1))
print(len(rows))

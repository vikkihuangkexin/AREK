#!/usr/bin/env python3
"""P15a (post-hoc, inspection only): evidence fields of main-comparison Alcohol samples by phenotype, to define the
severity tiers from recorded fields only. Prints a cross-tabulation; writes nothing."""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib

MS = plib.master(); mem = plib.membership()
c = mem[(mem.comparison == "alcohol_vs_health") & (mem.Case == "1")].set_index("sample_id")
d = MS.loc[c.index]
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120); pd.set_option("display.max_rows", 200)
print(d.groupby(["stratum", "Study", "alcohol_phenotype", "alcohol_phenotype_detail"], dropna=False).size().to_string())
print(d.groupby(["alcohol_phenotype"], dropna=False)[["disease_note", "health_evidence", "within_study_group"]].agg(lambda x: "; ".join(sorted(set(x.dropna().astype(str)))[:4])).to_string())

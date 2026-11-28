#!/usr/bin/env python3
"""P15c (post-hoc): tier-a (population drinkers) q<0.20 genera vs main results, written to
posthoc/severity_tiers/tier_a_vs_main.tsv; prints a compact summary."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib

O = plib.PH / "severity_tiers"
L = pd.read_csv(O / "m1_all_tiers_long.tsv", sep="\t")
SM = pd.read_csv(O / "summary_tiers.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(SM[["panel", "tier", "n_q020", "main_q020", "main_q020_also_q020", "main_q020_same_direction"]].to_string(index=False))
rows = []
for pnl in ["gut_shotgun", "gut_integrated", "oral_16S"]:
    a = L[(L.panel == pnl) & (L.tier == "a_population_drinker")]
    for _, r in a[(a.q < .2) | (a.main_q < .2)].iterrows():
        rows.append(dict(panel=pnl, genus=r.label, tier_a_beta=r.beta, tier_a_ci=f"[{r.ci_low:+.2f},{r.ci_high:+.2f}]", tier_a_q=r.q, main_beta=r.main_beta, main_q=r.main_q,
                         pattern=("both" if r.q < .2 and r.main_q < .2 else "tier_a_only" if r.q < .2 else "main_only") +
                                 ("" if np.sign(r.beta) == np.sign(r.main_beta) else "_opposite")))
T = pd.DataFrame(rows).sort_values(["panel", "pattern", "tier_a_q"]); T.to_csv(O / "tier_a_vs_main.tsv", sep="\t", index=False)
print(T.groupby(["panel", "pattern"]).size().to_string())
for pnl in ["gut_shotgun", "gut_integrated"]:
    x = T[(T.panel == pnl) & (T.tier_a_q < .2)]
    print(pnl, "tier-a q<0.20:", "; ".join(f"{g}({b:+.2f},q={q:.2g}{',new' if p.startswith('tier_a_only') else ''})" for g, b, q, p in zip(x.genus, x.tier_a_beta, x.tier_a_q, x.pattern)))

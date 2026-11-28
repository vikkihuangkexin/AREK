#!/usr/bin/env python3
"""Step 11: compact candidate evidence table requested by the user (reports/candidate_evidence_table.tsv):
per genus x comparison x stratum (q < 0.20, main panel): effect and CI, q (primary and wild bootstrap), actual n and
independence units, source support (double-arm within-study direction and CI, LOSO), disease context (same genus in the
other comparisons of the stratum), clinical association, function clue (theme KOs of the same stratum/comparison with
q < 0.20 and the same direction as the genus are NOT attributed to the genus; only availability is stated)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

R = lib.RR / "results"
A = pd.read_csv(R / "candidate_evidence_all.tsv", sep="\t")
TH = pd.read_csv(R / "function_themes/function_theme_evidence.tsv", sep="\t")


def ctx(x):
    out = []
    for oc in ["alcohol_vs_health", "AUD_vs_health", "ALD_vs_health", "cirrhosis_vs_fatty_liver_ALD"]:
        b, q = x.get(f"{oc}__beta"), x.get(f"{oc}__q")
        if oc != x.comparison and isinstance(b, float) and b == b:
            out.append(f"{oc}: β={b:+.2f}, q={q:.2g}")
    return "; ".join(out) or "NA"


def fclue(x):
    t = TH[(TH.stratum == x.stratum) & (TH.comparison == x.comparison) & (TH.feature_type == "KO") & (TH.q < .2)]
    if t.empty:
        return "no theme KO with q<0.20 in this comparison; contribution tables not in frozen input"
    return ("community-level theme KOs (q<0.20, not attributed to this genus): " + "; ".join(f"{r.feature_id} {'↑' if r.beta > 0 else '↓'}" for r in t.sort_values("q").head(6).itertuples())
            + "; contributing taxa not available")


rows = []
for _, x in A.iterrows():
    rows.append({
        "stratum": x.stratum, "comparison": x.comparison, "panel": x.panel, "genus": x.label, "feature_id": x.feature_id, "placeholder_name": x.placeholder,
        "direction": x.direction, "beta_CLR": round(x.beta, 4), "ci_low": round(x.ci_low, 4), "ci_high": round(x.ci_high, 4), "p": x.p, "q": x.q, "q_tier": x.q_tier,
        "p_wild_bootstrap": x.get("p_wild_boot"), "q_wild_bootstrap": x.get("q_wild_boot"),
        "n_case": int(x.n_case), "n_ref": int(x.n_ref), "units_case": int(x.units_case), "units_ref": int(x.units_ref),
        "n_studies": int(x.n_studies), "n_double_arm_studies": int(x.n_double_arm),
        "within_study_same_direction": f"{int(x.within_same_direction)}/{int(x.within_estimable)}",
        "within_study_CI_excludes0_same_direction": int(x.within_ci_excludes0_same_direction),
        "within_study_effects": x.within_study_betas,
        "LOSO_estimable": int(x.loso_estimable), "LOSO_direction_kept": x.loso_direction_kept_frac,
        "LOSO_most_influential_study": x.loso_most_influential_study, "LOSO_p_without_it": x.loso_p_without_it,
        "source_support_priority": bool(x.source_support_priority), "inconsistency_notes": x.inconsistency_notes,
        "LMM_same_direction": x.get("LMM_same_direction"), "MMUPHin_same_direction": x.get("MMUPHin_same_direction"),
        "sensitivities_same_direction": x.get("sensitivities_same_direction", "NA (secondary comparison)"),
        "cross_platform_same_direction": x.get("cross_platform_same_direction", "NA"),
        "disease_context": ctx(x), "clinical_association": x.clinical_association, "function_clue": fclue(x),
        "evidence_level": ("multi-source (>=2 double-arm studies CI excl. 0, LOSO kept)" if x.within_ci_excludes0_same_direction >= 2 and x.loso_direction_kept_frac >= .8
                           else "source-support priority (direction only)" if x.source_support_priority else
                           "single-source / exploratory" if x.n_double_arm < 2 else "heterogeneous / exploratory"),
    })
T = pd.DataFrame(rows).sort_values(["stratum", "comparison", "q"])
T.to_csv(lib.RR / "reports/candidate_evidence_table.tsv", sep="\t", index=False)
print(T.groupby(["stratum", "comparison", "evidence_level"]).size().to_string())

#!/usr/bin/env python3
"""Step 8b: function evidence by pre-specified theme (prompt H.7: SCFA, lactate, bile acids, nitrogen / sulfur, plus
ethanol-acetaldehyde and TMA). Theme membership is fixed by KO ids and MetaCyc name keywords listed here (label-free);
results are read from the function M1 tables (all comparisons / strata / methods), with within-study direction and
LOSO keep fraction. Contributing taxa are not available in the frozen input (noted in each row).
Writes results/function_themes/function_theme_evidence.tsv"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

R = lib.RR / "results"
THEME_KO = {
    "butyrate": ["K00929", "K00634", "K01034", "K01035", "K00248", "K00074", "K01825", "K01782", "K17865"],
    "propionate": ["K01026", "K01847", "K01848", "K01849", "K11264", "K05606"],
    "acetate": ["K00925", "K00625", "K13788", "K01895"],
    "lactate": ["K00016", "K03303", "K00101", "K00102", "K03777"],
    "ethanol_acetaldehyde": ["K00001", "K04072", "K13951", "K13980", "K00128", "K00138", "K14028", "K00114"],
    "bile_acid": ["K01442", "K00076", "K15868", "K15869", "K15870", "K15871", "K15872", "K15873", "K15874", "K22604", "K22605", "K22606", "K22607"],
    "nitrogen_urea": ["K01428", "K01429", "K01430", "K00370", "K00371", "K02567", "K00362", "K00363", "K03385"],
    "sulfur": ["K11180", "K11181", "K00394", "K00395", "K16950", "K16951", "K00958", "K00390", "K00380", "K00381"],
    "TMA": ["K20038", "K20037", "K22443", "K22444"],
}
THEME_PWY = {"butyrate": "butanoate|butyrate", "propionate": "propanoate|propionate", "acetate": "acetate", "lactate": "lactate",
             "ethanol_acetaldehyde": "ethanol|acetaldehyde", "bile_acid": "bile|cholate", "nitrogen_urea": "urea|nitrate|ammon",
             "sulfur": "sulf", "TMA": "trimethylamine|choline"}
rows = []
for f in sorted(R.glob("*/*/*/function_*/tables/m1_results.tsv")):
    st, comp, method, ftd = f.parts[-6], f.parts[-5], f.parts[-4], f.parts[-3]
    ft = ftd.replace("function_", "")
    M = pd.read_csv(f, sep="\t", index_col=0)
    W = pd.read_csv(f.parent / "within_study.tsv", sep="\t") if (f.parent / "within_study.tsv").exists() else pd.DataFrame(columns=["feature_id"])
    L = pd.read_csv(f.parent / "loso.tsv", sep="\t") if (f.parent / "loso.tsv").exists() else pd.DataFrame(columns=["feature_id"])
    for th in THEME_KO:
        ids = [i for i in THEME_KO[th] if i in M.index] if ft == "KO" else list(M.index[M.description.fillna("").str.contains(THEME_PWY[th], case=False)])
        for i in ids:
            x = M.loc[i]; s = np.sign(x.beta)
            w = W[(W.feature_id == i) & (W.method != "not_estimable")]; l = L[(L.feature_id == i) & (L.method != "not_estimable")]
            rows.append(dict(theme=th, stratum=st, comparison=comp, method=method, feature_type=ft, feature_id=i, description=x.description, beta=x.beta,
                             ci_low=x.ci_low, ci_high=x.ci_high, p=x.p, q=x.q, n_case=x.n_case, n_ref=x.n_ref, n_double_arm=x.n_double_arm,
                             within_same_direction=f"{int((np.sign(w.beta) == s).sum())}/{len(w)}",
                             loso_kept=float((np.sign(l.beta) == s).mean()) if len(l) else np.nan,
                             evidence_type="predicted (PICRUSt2, from 16S composition)" if method.startswith("picrust2") else "sequencing-supported gene/pathway potential (HUMAnN)",
                             contributing_taxa="not available: contribution tables not in the frozen input"))
T = pd.DataFrame(rows); out = R / "function_themes"; out.mkdir(exist_ok=True)
T.to_csv(out / "function_theme_evidence.tsv", sep="\t", index=False)
p = T[(T.comparison == "alcohol_vs_health") & (T.feature_type == "KO") & (T.q < .2)]
print(p.sort_values(["theme", "stratum", "q"])[["theme", "stratum", "feature_id", "description", "beta", "q", "within_same_direction", "loso_kept"]].round(3).to_string(index=False))

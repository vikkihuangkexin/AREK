#!/usr/bin/env python3
"""P07 (post-hoc): (1) the double-arm studies of every stratum (gut 16S highlighted): name, n per arm, disease context;
(2) oral 16S power: minimum detectable CLR effect from the realised oral M1 standard errors (80% power; alpha 0.05 and
BH first-rank alpha 0.20/m), and power at the median |beta| of gut_16S q<0.20 genera (also in residual-SD units).
Outputs: posthoc/double_arm_and_power/..."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib

OUT = plib.PH / "double_arm_and_power"; OUT.mkdir(exist_ok=True)
MS = plib.master(); mem = plib.membership(); base = mem[mem.comparison == "alcohol_vs_health"].copy(); base["Case"] = base.Case.astype(int)
CTX = {"PRJDB4064": ("AUD inpatients (Japan; 454 pyrosequencing, low depth)", "clinical AUD"),
       "PRJNA525701": ("AUD and alcoholic hepatitis cohort with non-alcoholic controls (Duan et al. 2019)", "clinical AUD / ALD"),
       "PRJNA690835": ("alcoholic cirrhosis and alcoholic fatty liver vs healthy controls", "clinical ALD"),
       "PRJNA867698": ("AUD patients vs healthy controls", "clinical AUD"),
       "PRJEB6337": ("liver cirrhosis cohort (Qin et al. 2014); alcohol-related cirrhosis vs healthy", "clinical alcoholic cirrhosis"),
       "PRJEB36820": ("population cohort, alcohol use reported (cMD)", "population drinking"),
       "PRJEB9576": ("TwinsUK (XieH_2016), alcohol use reported (cMD)", "population drinking"),
       "PRJNA531203": ("population sample, alcohol use reported (cMD)", "population drinking"),
       "PRJNA434300": ("oral rinse, ETHA_GRAMS_PER_DAY > 0 vs cohort non-drinkers (PC)", "population drinking (oral)"),
       "PRJNA434312": ("oral rinse, ETHA_GRAMS_PER_DAY > 0 vs cohort non-drinkers (HNC)", "population drinking (oral)")}
rows = []
for (st, s), d in base.groupby(["stratum", "Study"]):
    if d.Case.nunique() < 2:
        continue
    det = MS.loc[d[d.Case == 1].sample_id, "alcohol_phenotype"].value_counts().to_dict()
    rows.append(dict(stratum=st, Study=s, n_case=int((d.Case == 1).sum()), n_ref=int((d.Case == 0).sum()), units_case=d[d.Case == 1].unit_id.nunique(),
                     units_ref=d[d.Case == 0].unit_id.nunique(), case_phenotypes="; ".join(f"{k}:{v}" for k, v in det.items()),
                     description=CTX.get(s, ("", ""))[0], disease_context=CTX.get(s, ("", ""))[1]))
DA = pd.DataFrame(rows); DA.to_csv(OUT / "double_arm_studies_detail.tsv", sep="\t", index=False)
print(DA.to_string(index=False))

# ---------------- oral power
o = pd.read_csv(lib.RR / "results/oral_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
g = pd.read_csv(lib.RR / "results/gut_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
o = o[o.se.notna()]; m = len(o)
clr = pd.read_csv(lib.RR / "results/oral_16S/alcohol_vs_health/16S_v6/M1/tables/clr_panel.tsv.gz", sep="\t", index_col=0)
S = pd.read_csv(lib.RR / "results/oral_16S/alcohol_vs_health/16S_v6/M1/tables/sample_set.tsv", sep="\t", index_col=0)
X = lib.design(S); Yv = clr.loc[S.index, o.index].values
B = np.linalg.lstsq(X.values, Yv, rcond=None)[0]; resid_sd = (Yv - X.values @ B).std(axis=0, ddof=X.shape[1])
z80 = stats.norm.ppf(.8)
res = pd.DataFrame({"label": o.label if "label" in o else o.index, "se": o.se, "resid_sd": resid_sd, "observed_beta": o.beta, "q": o.q})
for nm, a in [("alpha0.05", .05), ("BH_first_rank_0.20_over_m", .20 / m)]:
    res[f"MDE_{nm}"] = (stats.norm.ppf(1 - a / 2) + z80) * res.se
    res[f"MDE_{nm}_SDunits"] = res[f"MDE_{nm}"] / res.resid_sd
gsig = g[g.q < .2]
ref_beta = float(gsig.beta.abs().median())
res["power_at_gut16S_median_abs_beta_alpha0.05"] = stats.norm.sf(stats.norm.ppf(.975) - ref_beta / res.se) + stats.norm.cdf(-stats.norm.ppf(.975) - ref_beta / res.se)
res["power_at_gut16S_median_abs_beta_BHfirst"] = stats.norm.sf(stats.norm.ppf(1 - .1 / m) - ref_beta / res.se)
res.to_csv(OUT / "oral_power_by_genus.tsv", sep="\t")
summ = dict(n_genera=m, n_case=int((S.Case == 1).sum()), n_ref=int((S.Case == 0).sum()), double_arm=sorted(S.groupby("Study").Case.nunique().loc[lambda x: x == 2].index),
            gut16S_q020_median_abs_beta=round(ref_beta, 3),
            MDE_alpha005_median=round(float(res["MDE_alpha0.05"].median()), 3), MDE_alpha005_IQR=[round(float(x), 3) for x in res["MDE_alpha0.05"].quantile([.25, .75])],
            MDE_alpha005_SDunits_median=round(float(res["MDE_alpha0.05_SDunits"].median()), 3),
            MDE_BHfirst_median=round(float(res["MDE_BH_first_rank_0.20_over_m"].median()), 3),
            power_at_gut_median_beta_alpha005_median=round(float(res["power_at_gut16S_median_abs_beta_alpha0.05"].median()), 3),
            power_at_gut_median_beta_BHfirst_median=round(float(res["power_at_gut16S_median_abs_beta_BHfirst"].median()), 3),
            observed_oral_median_abs_beta=round(float(o.beta.abs().median()), 3), observed_oral_max_abs_beta=round(float(o.beta.abs().max()), 3),
            n_oral_genera_abs_beta_ge_MDE005=int((o.beta.abs() >= res["MDE_alpha0.05"]).sum()),
            note="MDE from realised CR1 standard errors (normal approximation); the oral design has only 2 double-arm studies (both PRJNA434300/434312 cohorts) so Case is identified within these two studies")
plib.write_json(OUT / "oral_power_summary.json", summ); print(summ)

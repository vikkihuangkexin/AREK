#!/usr/bin/env python3
"""FD01 (post-hoc, function_deep): sample sets, filtered feature tables and descriptive statistics for the two
function lines, analysed separately:
  HUMAnN  (gut shotgun, HUMAnN 3.9): unstratified MetaCyc pathways and KO (UniRef90 regrouped to KO with
          humann_regroup_table uniref90_ko), relative abundance = COHORT_MERGED *_cpm_TSS.tsv (closure over all features;
          UNMAPPED / UNINTEGRATED / UNGROUPED are not feature rows and do not enter).
  PICRUSt2 (gut 16S v6, PICRUSt2 2.6): MetaCyc pathways and KO, relative abundance = COHORT_MERGED *_abundance_TSS.tsv.
Comparison: alcohol_vs_health (inputs/comparison_membership.tsv), as in the main analysis.
Filter (fixed per line and table on the full sample set of that line, then applied to every version so that all
versions test the same features): prevalence (> 0) >= 0.10 and mean relative abundance >= 1e-4.
Versions (sample sets):
  all            all samples of the line                                   ~ Case + (1|Study)   [main]
  all_FE         same samples                                              ~ Case + Study        [fixed-effect contrast]
  one_per_subject  first sample (sorted sample_id) per unit_id               ~ Case + (1|Study)   [repeated-measures sensitivity]
  cov / cc       complete age, sex, BMI (author-perturbed age/sex set missing, as P03); age per 10 y centred 50,
                 male vs female, BMI per 5 kg/m2 centred 25                 ~ Case + age + sex + BMI + (1|Study) / ~ Case + (1|Study)
  HUMAnN only:   noPRJEB6337 (drop the clinical cirrhosis study), pop3 (only the 3 population-drinking double-arm
                 studies PRJEB36820, PRJEB9576, PRJNA531203, definition of P05)  ~ Case + (1|Study); pop3 also ~ Case + Study
A version is run only if it has >= 10 samples per group and >= 1 study with >= 3 samples in each group
(otherwise recorded as not estimable in versions.tsv).
Outputs (posthoc/function_deep/data/): <line>_<table>_relab.tsv.gz (samples x filtered features, relab over ALL features),
<line>_<table>_counts.tsv.gz (rounded HUMAnN RPK / PICRUSt2 predicted abundance, filtered features; ALDEx2),
meta_<line>.tsv, versions.tsv, filter_<line>_<table>.tsv (every feature with prevalence, mean, kept flag),
descriptive_<line>_<table>.tsv (group mean relab, detection rates; pooled and within double-arm studies)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code")); import plib

FD = plib.PH / "function_deep"; DD = FD / "data"; DD.mkdir(parents=True, exist_ok=True)
MIN_PREV, MIN_MEAN = 0.10, 1e-4
POP3 = ["PRJEB36820", "PRJEB9576", "PRJNA531203"]
SRC = {("HUMAnN", "pathway"): ("gut_shotgun/humann/MetaCyc_pathway_cpm_TSS.tsv", "gut_shotgun/humann/MetaCyc_pathway_rpk.tsv"),
       ("HUMAnN", "KO"): ("gut_shotgun/humann/KO_cpm_TSS.tsv", "gut_shotgun/humann/KO_rpk.tsv"),
       ("PICRUSt2", "pathway"): ("gut_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance_TSS.tsv", "gut_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance.tsv"),
       ("PICRUSt2", "KO"): ("gut_16S/16S_v6/function_picrust2/KO_abundance_TSS.tsv", "gut_16S/16S_v6/function_picrust2/KO_abundance.tsv")}
STRATUM = {"HUMAnN": "gut_shotgun", "PICRUSt2": "gut_16S"}

mem = plib.membership(); mem = mem[mem.comparison == "alcohol_vs_health"].copy(); mem["Case"] = mem.Case.astype(int)
W = pd.read_csv(plib.PH / "metadata/metadata_enriched.tsv", sep="\t", index_col=0, low_memory=False,
                usecols=["sample_id", "age_years", "sex", "BMI", "age_sex_perturbed_by_authors"])
pert = W.age_sex_perturbed_by_authors.astype(str) == "True"; W.loc[pert, ["age_years", "sex"]] = np.nan
W["age10"] = (pd.to_numeric(W.age_years, errors="coerce") - 50) / 10; W["male"] = W.sex.map({"male": 1.0, "female": 0.0})
W["BMI5"] = (pd.to_numeric(W.BMI, errors="coerce") - 25) / 5


def estimable(S):
    n = S.Case.value_counts(); ct = pd.crosstab(S.Study, S.Case)
    ok = n.get(0, 0) >= 10 and n.get(1, 0) >= 10 and ((ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)).any()
    return bool(ok), f"n Alcohol {n.get(1, 0)}, Health {n.get(0, 0)}, double-arm studies (>=3/arm) {int(((ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)).sum())}"


versions = []
for line, st in STRATUM.items():
    R = pd.read_csv(plib.MERGED / SRC[(line, "pathway")][0], sep="\t", index_col=0, nrows=1)
    S = mem[(mem.stratum == st) & mem.sample_id.isin(R.columns)].set_index("sample_id")[["Study", "unit_id", "Case"]].sort_index()
    S = S.join(W[["age10", "male", "BMI5"]]); S["complete_cov"] = S[["age10", "male", "BMI5"]].notna().all(1)
    first = ~S.reset_index().sort_values("sample_id").duplicated("unit_id").values
    S["one_per_subject"] = pd.Series(first, index=S.sort_index().index).reindex(S.index)
    S["noPRJEB6337"] = S.Study != "PRJEB6337"; S["pop3"] = S.Study.isin(POP3)
    S.to_csv(DD / f"meta_{line}.tsv", sep="\t")
    spec = [("all", "all", "RE", []), ("all_FE", "all", "FE", []), ("one_per_subject", "one_per_subject", "RE", []),
            ("cov", "complete_cov", "RE", ["age10", "male", "BMI5"]), ("cc", "complete_cov", "RE", [])]
    if line == "HUMAnN":
        spec += [("noPRJEB6337", "noPRJEB6337", "RE", []), ("pop3", "pop3", "RE", []), ("pop3_FE", "pop3", "FE", [])]
    for name, subset, eff, cov in spec:
        Sx = S if subset == "all" else S[S[subset].astype(bool)]
        ok, why = estimable(Sx)
        versions.append(dict(line=line, version=name, subset=subset, effects=eff, covariates="+".join(cov), n=len(Sx),
                             n_alcohol=int(Sx.Case.sum()), n_health=int((Sx.Case == 0).sum()), n_studies=Sx.Study.nunique(),
                             estimable=ok, note=why,
                             formula=("~ Case" + "".join(f" + {c}" for c in cov) + (" + (1|Study)" if eff == "RE" else " + Study"))))
    for table in ["pathway", "KO"]:
        rel = pd.read_csv(plib.MERGED / SRC[(line, table)][0], sep="\t", index_col=0)[S.index].T
        cnt = pd.read_csv(plib.MERGED / SRC[(line, table)][1], sep="\t", index_col=0)[S.index].T
        assert np.allclose(rel.sum(1), 1, atol=1e-6), "relab columns must sum to 1"
        prev, mean = (rel > 0).mean(), rel.mean()
        F = pd.DataFrame(dict(prevalence=prev, mean_relab=mean)); F["kept"] = (F.prevalence >= MIN_PREV) & (F.mean_relab >= MIN_MEAN)
        F.to_csv(DD / f"filter_{line}_{table}.tsv", sep="\t")
        keep = F.index[F.kept]
        rel[keep].to_csv(DD / f"{line}_{table}_relab.tsv.gz", sep="\t", compression="gzip")
        cnt[keep].round().astype(int).to_csv(DD / f"{line}_{table}_counts.tsv.gz", sep="\t", compression="gzip")
        # descriptive: pooled group means / detection, and within double-arm studies (study-weighted)
        X = rel[keep]; c = S.Case
        D = pd.DataFrame({"mean_relab_Alcohol": X[c == 1].mean(), "mean_relab_Health": X[c == 0].mean(),
                          "detect_Alcohol": (X[c == 1] > 0).mean(), "detect_Health": (X[c == 0] > 0).mean()})
        ct = pd.crosstab(S.Study, S.Case); da = ct.index[(ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)]
        wa, wh, da_, dh_, wts = [], [], [], [], []
        for s in da:
            m = S.Study == s; a, h = X[m & (c == 1)], X[m & (c == 0)]
            wa.append(a.mean()); wh.append(h.mean()); da_.append((a > 0).mean()); dh_.append((h > 0).mean()); wts.append(1 / (1 / len(a) + 1 / len(h)))
        w = np.array(wts) / sum(wts)
        D["within_mean_relab_Alcohol"] = sum(x * wi for x, wi in zip(wa, w)); D["within_mean_relab_Health"] = sum(x * wi for x, wi in zip(wh, w))
        D["within_detect_Alcohol"] = sum(x * wi for x, wi in zip(da_, w)); D["within_detect_Health"] = sum(x * wi for x, wi in zip(dh_, w))
        D["double_arm_studies"] = ";".join(da)
        D.to_csv(DD / f"descriptive_{line}_{table}.tsv", sep="\t")
        print(line, table, "samples", len(S), "features", rel.shape[1], "kept", len(keep))
V = pd.DataFrame(versions); V.to_csv(DD / "versions.tsv", sep="\t", index=False)
print(V.to_string())

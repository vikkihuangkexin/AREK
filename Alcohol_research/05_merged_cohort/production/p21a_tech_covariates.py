#!/usr/bin/env python3
"""P21a (post-hoc, merged cohort): per-sample technical variables, within-study variation, M1b covariates, rank check.

Sources: COHORT_MERGED metadata (assay, body = material, route = analysis route, platform, instrument_model,
library_layout, 16S_region, 16S_subregion, region_used, n_runs_used); ENA run metadata (mean read length per sample over
the runs used, first_public = release date as run-batch proxy); Bracken read-length decision per shotgun run
(RUN_.../audit/bracken_readlen_20261115/run_decision.tsv; sample value = combination over its runs).
Not available in any source of the reprocessed cohort: technical_batch (empty in the old Biomni delivery as well),
sequencing centre (not in the ENA fields retrieved). analysis_set of the old Biomni delivery described its mixed
sources; all samples here were reprocessed uniformly, so the analysis route is constant within study.

M1b covariate rule (fixed before any M1b fit): a technical variable that varies within a study enters as
study-specific indicators (reference = the study's most common level); a level gets an indicator only if it has >= 3
samples (smaller levels stay with the reference). Instrument and layout in DeFilippisF_2019 coincide -> one indicator.
Rank check: every within-study-constant variable is absorbed by the Study dummies (adding its dummies does not raise the
rank of [Intercept, Case, Study]); M1b design must be full rank.
Outputs: posthoc/merged_cohort/tech/*"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib

OUT = plib.PH / "merged_cohort"; TD = OUT / "tech"; TD.mkdir(exist_ok=True)
RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
MIN_LEVEL = 3
M = pd.read_csv(lib.MERGED / "metadata/cohort_metadata_final.tsv", sep="\t", dtype=str).set_index("sample_id")
G = pd.read_csv(OUT / "genus/matrix/sample_metadata.tsv", sep="\t", index_col=0); G["stratum"] = "gut"
O = pd.read_csv(OUT / "oral/genus/matrix/sample_metadata.tsv", sep="\t", index_col=0); O["stratum"] = "oral"
S = pd.concat([G[["stratum", "Study", "Case", "technology"]], O[["stratum", "Study", "Case", "technology"]]])

# runs used per sample
man = pd.read_csv(RUN / "inputs/current_run_manifest.tsv", sep="\t", dtype=str)
man = man[man.sample_id.isin(S.index)]
excl = M.excluded_runs.fillna("").to_dict()
man = man[[r not in excl.get(s, "").split(";") for s, r in zip(man.sample_id, man.run_accession)]].copy()
ena = pd.read_csv(RUN / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str).set_index("run_accession").reindex(man.run_accession)
man["read_len"] = ena.base_count.astype(float).values / ena.read_count.astype(float).values / np.where(ena.library_layout.values == "PAIRED", 2, 1)
man["first_public"] = ena.first_public.values
rd = pd.read_csv(RUN / "audit/bracken_readlen_20261115/run_decision.tsv", sep="\t", dtype=str).set_index("run")
man["bracken_len"] = rd.new_bracken_read_len.reindex(man.run_accession).values
per = man.groupby("sample_id").agg(ena_mean_read_len=("read_len", "mean"), ena_first_public=("first_public", lambda s: ";".join(sorted(set(s.dropna())))),
                                    bracken_readlen=("bracken_len", lambda s: "+".join(sorted(set(s.dropna()), key=int))))
T = S.join(M[["assay", "body", "route", "platform", "instrument_model", "library_layout", "16S_region", "16S_subregion", "region_used", "n_runs_used"]])
T = T.rename(columns={"body": "material", "route": "analysis_route"}).join(per)
T["bracken_readlen"] = T.bracken_readlen.replace("", np.nan).where(T.technology == "shotgun", "not_applicable")
T["technical_batch"] = "not_recorded"; T["sequencing_center"] = "not_recorded"
T["ena_read_len_class"] = (T.ena_mean_read_len / 25).round().mul(25).astype("Int64").astype(str)
T.to_csv(TD / "sample_technical_variables.tsv", sep="\t")

VARS = ["assay", "material", "analysis_route", "technical_batch", "sequencing_center", "platform", "instrument_model", "library_layout", "16S_region",
        "16S_subregion", "region_used", "bracken_readlen", "ena_read_len_class", "ena_first_public", "n_runs_used"]
rows = []
for stratum, X in T.groupby("stratum"):
    for v in VARS:
        x = X[v].fillna("NA").astype(str)
        nun = x.groupby(X.Study).nunique(); var = nun[nun > 1].index.tolist()
        det = []
        for st in var:
            xs = X[X.Study == st]; ct = pd.crosstab(x[xs.index], xs.Case)
            det.append(f"{st}: " + ", ".join(f"{lv} (A{int(ct.loc[lv].get(1, 0))}/H{int(ct.loc[lv].get(0, 0))})" for lv in ct.index))
        rows.append(dict(stratum=stratum, variable=v, n_levels_overall=int(x.nunique()), n_studies_varying=len(var), studies_varying=";".join(var),
                         detail=" | ".join(det), status="varies within study" if var else "constant within study (absorbed by Study)"))
V = pd.DataFrame(rows); V.to_csv(TD / "within_study_variation.tsv", sep="\t", index=False)

# M1b indicators (gut)
SPEC = [("PRJNA867698", "16S_subregion"), ("PRJNA531203", "instrument_model"), ("DeFilippisF_2019", "instrument_model"),
        ("PRJEB76661", "bracken_readlen"), ("SchirmerM_2016", "library_layout"), ("PRJEB6337", "bracken_readlen"), ("SchirmerM_2016", "bracken_readlen"),
        ("PRJEB76661", "library_layout")]
cov = pd.DataFrame(index=T.index); log = []
for st, v in SPEC:
    xs = T[(T.Study == st)][v].fillna("NA"); vc = xs.value_counts(); ref = vc.index[0]
    for lv, n in vc.items():
        if lv == ref:
            continue
        name = f"tech__{st}__{v}={lv}".replace(" ", "_")
        if n >= MIN_LEVEL:
            cov[name] = 0.0; cov.loc[xs.index[xs == lv], name] = 1.0
            ct = T.loc[xs.index[xs == lv]].Case
            log.append(dict(study=st, variable=v, level=lv, reference=ref, n=int(n), n_alcohol=int(ct.sum()), included=True))
        else:
            log.append(dict(study=st, variable=v, level=lv, reference=ref, n=int(n), n_alcohol=int(T.loc[xs.index[xs == lv]].Case.sum()), included=False,
                            reason=f"< {MIN_LEVEL} samples: kept with reference"))
L = pd.DataFrame(log); L.to_csv(TD / "m1b_covariate_levels.tsv", sep="\t", index=False)
# DeFilippisF_2019 instrument == layout: verify identical indicator
d = T[T.Study == "DeFilippisF_2019"]
same = bool(((d.instrument_model == "Illumina HiSeq 1500") == (d.library_layout == "SINGLE")).all())
cov.loc[G.index].to_csv(TD / "m1b_covariates_gut.tsv", sep="\t")

# rank checks (gut)
Sg = G.copy()
X0 = lib.design(Sg); r0 = int(np.linalg.matrix_rank(X0.values))
absorbed = {}
for v in [x for x in VARS if (V[(V.stratum == "gut") & (V.variable == x)].n_studies_varying == 0).all()]:
    dm = pd.get_dummies(T.loc[Sg.index, v].fillna("NA").astype(str), prefix=v, drop_first=True, dtype=float)
    r = int(np.linalg.matrix_rank(np.column_stack([X0.values, dm.values]))) if dm.shape[1] else r0
    absorbed[v] = dict(levels=int(dm.shape[1] + 1), rank_M1=r0, rank_with_variable=r, absorbed=bool(r == r0))
Xb = lib.design(Sg, cov.loc[Sg.index]); rb = int(np.linalg.matrix_rank(Xb.values))
rk = dict(M1_columns=int(X0.shape[1]), M1_rank=r0, M1b_columns=int(Xb.shape[1]), M1b_rank=rb, M1b_full_rank=bool(rb == Xb.shape[1]),
          DeFilippisF_instrument_equals_layout=same, constant_variables=absorbed,
          oral_varying=V[(V.stratum == "oral") & (V.n_studies_varying > 0)].variable.tolist())
plib.write_json(TD / "rank_check.json", rk)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(V[V.n_studies_varying > 0][["stratum", "variable", "detail"]].to_string()); print(L.to_string()); print(json.dumps(rk, indent=1))

#!/usr/bin/env python3
"""P04 (post-hoc): cross-platform (gut 16S + gut shotgun) integration on a de-duplicated common genus reference.

1. Common-unit crosswalk (SILVA -> NCBI): many-to-one summed within sample; one-to-many / broad = uncertain (excluded,
   and the receiving NCBI genus is excluded too); bracket groups mapped only when verified in the Kraken2 taxonomy used.
2. Per-sample re-closure over common units, label-free filter on the pooled gut set, CLR.
3. a) pooled M1 CLR ~ Case + Study (assay nested in Study; rank recorded); b) per double-arm study OLS -> REML
   random-effects meta (I2, tau2, Q) with technology / context subgroups.
4. Unified candidate table, both-technology support flag, per-study forest data.
5. Sensitivities: drop PRJEB6337; shotgun = MetaPhlAn 4 genus table instead of Bracken.
Outputs: posthoc/cross_platform/..."""
import re, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats, optimize
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")
import yaml

OUT = plib.PH / "cross_platform"; (OUT / "tables").mkdir(parents=True, exist_ok=True)
PLAN = yaml.safe_load(open(plib.PH / "config/posthoc_plan.yaml"))
CONTEXT = PLAN["cross_platform"]["study_context"]
M = plib.MERGED

# ---------------------------------------------------------------- 1. crosswalk
cw = pd.read_csv(M / "crosswalk/genus_crosswalk.tsv", sep="\t", dtype=str).fillna("")
cw = cw[cw.silva_genus != ""]
VERIFIED_BRACKET = {  # SILVA bracket group -> NCBI genus holding the type species in ${DB_ROOT}/inspect.txt
    "[Ruminococcus] gnavus group": ("Mediterraneibacter", "inspect.txt: [Ruminococcus] gnavus under G Mediterraneibacter (Lachnospiraceae)"),
    "[Ruminococcus] torques group": ("Mediterraneibacter", "inspect.txt: [Ruminococcus] torques under G Mediterraneibacter; genus also holds [R.] lactaris"),
    "[Eubacterium] hallii group": ("Anaerobutyricum", "inspect.txt: Anaerobutyricum hallii (only species of the genus in the database)"),
    "[Eubacterium] eligens group": ("Lachnospira", "inspect.txt: Lachnospira eligens (only species of the genus in the database)"),
}
UNCERTAIN_BRACKET = {
    "[Eubacterium] ventriosum group": "type species placed in NCBI catch-all genus Eubacterium (broad)",
    "[Ruminococcus] gauvreauii group": "NCBI places R. gauvreauii in Ruminococcus (Oscillospiraceae) while SILVA places the group in Lachnospiraceae",
}
COMPOSITE_OK = {"Escherichia-Shigella"}   # SILVA composite whose union equals the NCBI union (summed on the shotgun side)
rows = []
for r in cw.itertuples():
    s, n, mt = r.silva_genus, r.ncbi_genus, r.match_type
    if s in VERIFIED_BRACKET:
        rows.append(dict(silva_genus=s, unit=VERIFIED_BRACKET[s][0], ncbi_genera=VERIFIED_BRACKET[s][0], status="verified_bracket_mapping", evidence=VERIFIED_BRACKET[s][1]))
    elif s in UNCERTAIN_BRACKET:
        rows.append(dict(silva_genus=s, unit="", ncbi_genera="Eubacterium" if "ventriosum" in s else "Ruminococcus", status="uncertain_broad", evidence=UNCERTAIN_BRACKET[s]))
    elif mt in ("exact", "candidatus_prefix"):
        rows.append(dict(silva_genus=s, unit=n, ncbi_genera=n, status="exact", evidence=mt))
    elif mt in ("suffix_many_to_one", "curated_many_to_one"):
        rows.append(dict(silva_genus=s, unit=n, ncbi_genera=n, status="many_to_one_summed", evidence=r.note or mt))
    elif mt in ("one_to_many", "curated_one_to_many"):
        if s in COMPOSITE_OK:
            rows.append(dict(silva_genus=s, unit=s, ncbi_genera=n, status="composite_union", evidence="SILVA composite = union of NCBI genera; shotgun side summed"))
        else:
            rows.append(dict(silva_genus=s, unit="", ncbi_genera=n, status="uncertain_one_to_many", evidence=r.note or mt))
    else:
        rows.append(dict(silva_genus=s, unit="", ncbi_genera=n, status=mt or "unmapped", evidence=r.note))
CW = pd.DataFrame(rows)
# an NCBI genus receiving any uncertain SILVA mapping is itself excluded
bad_ncbi = set(";".join(CW[CW.status.str.startswith("uncertain")].ncbi_genera).split(";")) - {""}
CW["receiving_genus_excluded"] = CW.ncbi_genera.apply(lambda g: bool(set(g.split(";")) & bad_ncbi))
CW.loc[CW.receiving_genus_excluded & (CW.unit != ""), "status"] = CW.status + "+excluded_receiving_genus_has_uncertain_mapping"
CW.loc[CW.receiving_genus_excluded, "unit"] = ""
CW.to_csv(OUT / "tables/genus_crosswalk_dedup.tsv", sep="\t", index=False)
unit_of_silva = CW[CW.unit != ""].set_index("silva_genus").unit.to_dict()
ncbi_of_unit = CW[CW.unit != ""].groupby("unit").ncbi_genera.first().to_dict()

# ---------------------------------------------------------------- 2. tables
mem = plib.membership(); base = mem[mem.comparison == "alcohol_vs_health"]
S16 = base[base.stratum == "gut_16S"].set_index("sample_id")[["Study", "unit_id", "Case"]]
SSG = base[base.stratum == "gut_shotgun"].set_index("sample_id")[["Study", "unit_id", "Case"]]
S16["assay"] = "16S"; SSG["assay"] = "shotgun"
X16, info16, _ = lib.load_panel("gut_16S", "16S_v6")
silva_name = pd.Series({f: f.split(";")[-1][3:] for f in X16.columns})
U16 = X16.loc[X16.index.intersection(S16.index)].T.groupby(silva_name.map(unit_of_silva).reindex(X16.columns).values).sum().T


def shotgun_units(panel):
    if panel == "bracken":
        X, info, _ = lib.load_panel("gut_shotgun", "bracken")
        names = info.label.reindex(X.columns)
    else:
        X, info, _ = lib.load_panel("gut_shotgun", "metaphlan4")
        names = pd.Series({f: f.split("|")[-1][3:] for f in X.columns})
    X = X.loc[X.index.intersection(SSG.index)]
    n2u = {}
    for u, ng in ncbi_of_unit.items():
        for g in ng.split(";"):
            n2u[g] = u
    U = X.T.groupby(names.map(n2u).reindex(X.columns).values).sum().T
    return U, names


def detect_studies(U, S):
    d = (U > 0).groupby(S.Study.reindex(U.index).values).any()
    return d.sum()


def build(panel_sg, drop_studies=()):
    USG, names = shotgun_units(panel_sg)
    common = sorted(set(U16.columns) & set(USG.columns))
    S = pd.concat([S16, SSG]); S = S[~S.Study.isin(drop_studies)]
    S["Case"] = S.Case.astype(int)
    U = pd.concat([U16.reindex(columns=common), USG.reindex(columns=common)]).fillna(0).loc[lambda d: d.index.isin(S.index)]
    S = S.loc[U.index]
    keep_rows = U.sum(axis=1) > 0
    U, S = U[keep_rows], S[keep_rows]
    info = pd.DataFrame({"label": common, "tested": True}, index=common); info["placeholder"] = False
    clr, ftab = lib.filter_and_clr(U, info)
    cov = pd.DataFrame({"n_16S_studies_detected": detect_studies(U16.reindex(columns=common).fillna(0), S16),
                        "n_shotgun_studies_detected": detect_studies(USG.reindex(columns=common).fillna(0), SSG)})
    return U, S, clr, ftab.join(cov), int((~keep_rows).sum())


def per_study(Y, S):
    rows = []
    for st, m in S.groupby("Study"):
        if m.Case.nunique() < 2:
            continue
        u1, u0 = m[m.Case == 1].unit_id.nunique(), m[m.Case == 0].unit_id.nunique()
        if min(u1, u0) < lib.MIN_UNITS_WITHIN:
            continue
        X = pd.DataFrame({"Intercept": 1.0, "Case": m.Case.astype(float)}, index=m.index)
        r = plib.ols_named(Y.loc[m.index].values, X, m.unit_id.values, ["Case"])["Case"]; r.index = Y.columns
        r["Study"] = st; r["assay"] = m.assay.iloc[0]; r["context"] = CONTEXT.get(st, "NA"); r["units_case"] = u1; r["units_ref"] = u0
        rows.append(r.rename_axis("feature_id").reset_index())
    return pd.concat(rows, ignore_index=True)


def reml(y, v):
    y, v = np.asarray(y, float), np.asarray(v, float); k = len(y)
    w0 = 1 / v; mu_fe = (w0 * y).sum() / w0.sum(); Q = float((w0 * (y - mu_fe) ** 2).sum())
    if k == 1:
        return dict(k=1, beta=y[0], se=np.sqrt(v[0]), p=2 * stats.norm.sf(abs(y[0] / np.sqrt(v[0]))), tau2=np.nan, I2=np.nan, Q=np.nan, Q_p=np.nan)

    def nll(t2):
        w = 1 / (v + t2); mu = (w * y).sum() / w.sum()
        return 0.5 * (np.log(v + t2).sum() + np.log(w.sum()) + (w * (y - mu) ** 2).sum())
    t2 = optimize.minimize_scalar(nll, bounds=(0, max(10 * np.var(y) + 10 * v.max(), 1e-6)), method="bounded").x
    t2 = 0.0 if t2 < 1e-10 else t2
    w = 1 / (v + t2); mu = (w * y).sum() / w.sum(); se = np.sqrt(1 / w.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return dict(k=k, beta=mu, se=se, p=2 * stats.norm.sf(abs(mu / se)), ci_low=mu - 1.96 * se, ci_high=mu + 1.96 * se, tau2=t2, I2=I2, Q=Q, Q_p=stats.chi2.sf(Q, k - 1))


def meta_all(PS, by=None):
    rows = []
    for f, d in PS.groupby("feature_id"):
        d = d[d.se > 0]
        r = dict(feature_id=f, **reml(d.beta, d.se ** 2))
        if by:
            sub = {g: reml(x.beta, x.se ** 2) for g, x in d.groupby(by)}
            for g, s in sub.items():
                r[f"{by}={g}__beta"] = s["beta"]; r[f"{by}={g}__se"] = s["se"]; r[f"{by}={g}__k"] = s["k"]; r[f"{by}={g}__I2"] = s["I2"]; r[f"{by}={g}__p"] = s["p"]
            if len(sub) > 1:
                th = np.array([s["beta"] for s in sub.values()]); sw = 1 / np.array([s["se"] ** 2 for s in sub.values()])
                mu = (sw * th).sum() / sw.sum(); Qb = float((sw * (th - mu) ** 2).sum())
                r[f"{by}__Q_between"] = Qb; r[f"{by}__p_between"] = stats.chi2.sf(Qb, len(sub) - 1)
        rows.append(r)
    T = pd.DataFrame(rows).set_index("feature_id"); T["q"] = lib.bh(T.p)
    return T


def run(tag, panel_sg="bracken", drop=()):
    od = OUT / tag; od.mkdir(exist_ok=True)
    U, S, clr, ftab, n_zero = build(panel_sg, drop)
    ftab.to_csv(od / "common_panel_filter_table.tsv", sep="\t")
    U.to_csv(od / "common_units_counts.tsv.gz", sep="\t", compression="gzip")
    Y = clr
    # pooled M1 and rank record
    Xd = lib.design(S); rank = int(np.linalg.matrix_rank(Xd.values))
    assay_by_study = S.groupby("Study").assay.nunique()
    pooled, diag = lib.ols_case(Y, S); pooled["q"] = lib.bh(pooled.p)
    diag.update(model_rank=rank, n_columns=Xd.shape[1], studies_with_both_assays=int((assay_by_study > 1).sum()), samples_dropped_zero_common=n_zero,
                n_common_units=int(len(ftab)), n_units_in_panel=int(ftab.kept.sum()))
    tech = {}
    for a in ["16S", "shotgun"]:
        s = S[S.assay == a]; r, d = lib.ols_case(Y.loc[s.index], s); r["q"] = lib.bh(r.p); tech[a] = r; diag[f"M1_{a}_only"] = {k: d[k] for k in ("n", "n_double_arm", "reason")}
    PS = per_study(Y, S); PS.to_csv(od / "per_study_effects.tsv", sep="\t", index=False)
    MT = meta_all(PS, by="assay"); MC = meta_all(PS, by="context")
    C = pd.DataFrame(index=Y.columns)
    C["genus_unit"] = C.index; C["ncbi_genera"] = C.index.map(lambda u: ncbi_of_unit.get(u, u))
    C["silva_genera"] = C.index.map(lambda u: ";".join(sorted(k for k, v in unit_of_silva.items() if v == u)))
    C = C.join(ftab[["prevalence", "mean_TSS", "n_16S_studies_detected", "n_shotgun_studies_detected"]])
    C = C.join(pooled[["beta", "ci_low", "ci_high", "p", "q", "method"]].add_prefix("pooled_"))
    for a, r in tech.items():
        C = C.join(r[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix(f"{a}_only_"))
    C = C.join(MT[["k", "beta", "ci_low", "ci_high", "p", "q", "tau2", "I2", "Q", "Q_p"]].add_prefix("meta_"))
    C = C.join(MT[[c for c in MT.columns if c.startswith("assay")]].add_prefix("meta_"))
    C = C.join(MC[[c for c in MC.columns if c.startswith("context")]].add_prefix("meta_"))
    C["techs_same_direction"] = np.sign(C["16S_only_beta"]) == np.sign(C["shotgun_only_beta"])
    C["both_technologies_supported"] = (C.pooled_q < .2) & (C["16S_only_q"] < .2) & (C["shotgun_only_q"] < .2) & C.techs_same_direction & \
                                       (np.sign(C["16S_only_beta"]) == np.sign(C.pooled_beta))
    C["pooled_vs_meta_same_direction"] = np.sign(C.pooled_beta) == np.sign(C.meta_beta)
    nps = PS.assign(sgn=np.sign(PS.beta)).merge(C[["pooled_beta"]], left_on="feature_id", right_index=True)
    nps["same"] = nps.sgn == np.sign(nps.pooled_beta)
    C["studies_same_direction"] = nps.groupby("feature_id").same.sum().astype(int).astype(str) + "/" + nps.groupby("feature_id").size().astype(str)
    C = C.sort_values("pooled_p")
    C.to_csv(od / "unified_candidate_table.tsv", sep="\t")
    plib.write_json(od / "model_diag.json", diag)
    S.to_csv(od / "sample_set.tsv", sep="\t")
    print(tag, {k: diag[k] for k in ("n", "n_double_arm", "model_rank", "n_columns", "studies_with_both_assays", "n_common_units", "n_units_in_panel")},
          "pooled q<0.20:", int((C.pooled_q < .2).sum()), "both-tech:", int(C.both_technologies_supported.sum()), "meta q<0.20:", int((C.meta_q < .2).sum()), flush=True)
    return C


main = run("main_bracken")
s1 = run("sens_drop_PRJEB6337", drop=("PRJEB6337",))
s2 = run("sens_metaphlan4", panel_sg="metaphlan4")
# common genus list with study coverage
L = main[["ncbi_genera", "silva_genera", "n_16S_studies_detected", "n_shotgun_studies_detected", "prevalence", "mean_TSS"]].copy()
full = pd.read_csv(OUT / "main_bracken/common_panel_filter_table.tsv", sep="\t", index_col=0)
full[["n_16S_studies_detected", "n_shotgun_studies_detected", "prevalence", "mean_TSS", "kept"]].join(
    pd.Series({u: ncbi_of_unit.get(u, u) for u in full.index}, name="ncbi_genera")).join(
    pd.Series({u: ";".join(sorted(k for k, v in unit_of_silva.items() if v == u)) for u in full.index}, name="silva_genera")).sort_values(
    ["kept", "prevalence"], ascending=False).to_csv(OUT / "tables/common_genus_list.tsv", sep="\t")
cmp = main[["pooled_beta", "pooled_q", "both_technologies_supported"]].join(s1[["pooled_beta", "pooled_q"]].add_prefix("dropPRJEB6337_"), how="left").join(
    s2[["pooled_beta", "pooled_q", "both_technologies_supported"]].add_prefix("metaphlan4_"), how="left")
cmp["dropPRJEB6337_same_dir"] = np.sign(cmp.pooled_beta) == np.sign(cmp.dropPRJEB6337_pooled_beta)
cmp["metaphlan4_same_dir"] = np.sign(cmp.pooled_beta) == np.sign(cmp.metaphlan4_pooled_beta)
cmp.to_csv(OUT / "tables/sensitivity_comparison.tsv", sep="\t")
main[main.both_technologies_supported].to_csv(OUT / "tables/both_technologies_supported.tsv", sep="\t")
print(main.head(25)[["pooled_beta", "pooled_q", "16S_only_beta", "16S_only_q", "shotgun_only_beta", "shotgun_only_q", "meta_beta", "meta_q", "meta_I2", "both_technologies_supported"]].round(3).to_string())

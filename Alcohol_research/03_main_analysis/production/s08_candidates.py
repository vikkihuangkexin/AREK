#!/usr/bin/env python3
"""Step 8: candidate evidence tables (q < 0.20, main panel of every estimable comparison) and result registers.

Per candidate: effect/CI/p/q (CR1 primary), q tier, wild bootstrap p/q, M0, LMM, MMUPHin (direction + q), actual n and
independence units, studies / double-arm studies, within-study effects (estimable count, same-direction count, per-study
betas), LOSO (estimable count, direction kept fraction, inconsistent studies), preset sensitivities (primary comparison:
direction and q per sensitivity family), disease context (same genus in AUD / ALD / cirrhosis comparisons), cross-platform
direction (gut_16S SILVA genus <-> gut_shotgun Bracken genus via crosswalk; descriptive), clinical association and function
clue (availability). Priority flag 'source_support_priority' per plan; no composite score.
Writes .../M1/tables/candidate_evidence.tsv, results/candidate_evidence_all.tsv, results/m1_all_families.tsv."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

RR = lib.RR; R = RR / "results"
defs = pd.read_csv(RR / "inputs/comparison_definitions.tsv", sep="\t", dtype=str)
cw = pd.read_csv(lib.MERGED / "crosswalk/genus_crosswalk.tsv", sep="\t", dtype=str)
cw = cw[cw.ncbi_genus.notna() & cw.silva_genus.notna()]
silva2ncbi = cw.groupby("silva_genus").ncbi_genus.apply(lambda v: ";".join(sorted(set(";".join(v).split(";"))))).to_dict()


def qtier(q):
    return "q<0.05" if q < .05 else "q<0.10" if q < .10 else "q<0.20" if q < .20 else "q>=0.20" if q == q else "NA"


def load(st, comp, tag):
    d = R / st / comp / tag / "M1" / "tables"
    if not (d / "m1_results.tsv").exists():
        return None
    return pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0)


# all families register
allf = []
for d in sorted(R.glob("*/*/*/M1/tables/m1_results.tsv")):
    t = pd.read_csv(d, sep="\t", index_col=0); allf.append(t.reset_index())
ALL = pd.concat(allf); ALL["q_tier"] = ALL.q.map(qtier); ALL.to_csv(R / "m1_all_families.tsv", sep="\t", index=False)

# genus-label lookups for cross-platform and MetaPhlAn sensitivity matching
prim = {st: load(st, "alcohol_vs_health", lib.MAIN_PANEL[st]) for st in ["gut_16S", "gut_shotgun", "oral_16S"]}
shot_by_label = prim["gut_shotgun"].reset_index().set_index("label") if prim["gut_shotgun"] is not None else None

out_all = []
for r in defs[defs.M1_status == "estimable"].itertuples():
    st, comp = r.stratum, r.comparison; panel = lib.MAIN_PANEL[st]
    d = R / st / comp / panel / "M1" / "tables"
    M = load(st, comp, panel)
    if M is None:
        continue
    C = M[M.q < 0.20].copy()
    if C.empty:
        pd.DataFrame(columns=["feature_id"]).to_csv(d / "candidate_evidence.tsv", sep="\t", index=False); continue
    C["q_tier"] = C.q.map(qtier)
    W = pd.read_csv(d / "within_study.tsv", sep="\t"); L = pd.read_csv(d / "loso.tsv", sep="\t")
    W = W[W.feature_id.isin(C.index)]; L = L[L.feature_id.isin(C.index)]
    sgn = np.sign(C.beta)
    We = W[W.method != "not_estimable"].copy(); We["same"] = np.sign(We.beta) == We.feature_id.map(sgn)
    C["within_estimable"] = We.groupby("feature_id").size().reindex(C.index).fillna(0).astype(int)
    C["within_same_direction"] = We.groupby("feature_id").same.sum().reindex(C.index).fillna(0).astype(int)
    C["within_study_betas"] = We.groupby("feature_id").apply(lambda g: "; ".join(f"{s}:{b:+.2f}[{lo:+.2f},{hi:+.2f}]" for s, b, lo, hi in zip(g.Study, g.beta, g.ci_low, g.ci_high))).reindex(C.index)
    C["within_not_estimable"] = W[W.method == "not_estimable"].groupby("feature_id").Study.apply(";".join).reindex(C.index).fillna("")
    Le = L[L.method != "not_estimable"].copy(); Le["kept"] = np.sign(Le.beta) == Le.feature_id.map(sgn)
    C["loso_estimable"] = Le.groupby("feature_id").size().reindex(C.index).fillna(0).astype(int)
    C["loso_not_estimable"] = L[L.method == "not_estimable"].groupby("feature_id").size().reindex(C.index).fillna(0).astype(int)
    C["loso_direction_kept_frac"] = Le.groupby("feature_id").kept.mean().reindex(C.index)
    C["loso_flip_when_dropping"] = Le[~Le.kept].groupby("feature_id").left_out.apply(";".join).reindex(C.index).fillna("")
    C["loso_max_q_like_p"] = Le.groupby("feature_id").p.max().reindex(C.index)
    # descriptive only (rule unchanged): studies whose own CI excludes 0 in the pooled direction; most influential LOSO
    We["ci_excl0_same"] = We.same & ((We.ci_low > 0) | (We.ci_high < 0))
    C["within_ci_excludes0_same_direction"] = We.groupby("feature_id").ci_excl0_same.sum().reindex(C.index).fillna(0).astype(int)
    idx = Le.groupby("feature_id").p.idxmax()
    C["loso_most_influential_study"] = Le.loc[idx].set_index("feature_id").left_out.reindex(C.index)
    C["loso_p_without_it"] = Le.loc[idx].set_index("feature_id").p.reindex(C.index)
    C["source_support_priority"] = (C.within_same_direction >= 2) & (C.loso_direction_kept_frac >= 0.8)
    why = []
    for f, x in C.iterrows():
        w = []
        if x.within_same_direction < 2:
            w.append(f"only {x.within_same_direction} estimable double-arm studies in the pooled direction")
        if not (x.loso_direction_kept_frac >= 0.8):
            w.append(f"LOSO direction kept {x.loso_direction_kept_frac:.0%}")
        if x.within_estimable > x.within_same_direction:
            w.append(f"{x.within_estimable - x.within_same_direction} double-arm studies opposite")
        why.append("; ".join(w))
    C["inconsistency_notes"] = why
    # MMUPHin
    mm = R / st / comp / panel / "beta/tables/mmuphin_meta_fits.tsv"
    if mm.exists():
        Mm = pd.read_csv(mm, sep="\t").set_index("feature")
        C["MMUPHin_coef"] = Mm.coef.reindex(C.index); C["MMUPHin_q"] = Mm.qval_fdr.reindex(C.index) if "qval_fdr" in Mm else Mm["qval.fdr"].reindex(C.index)
        C["MMUPHin_k_studies"] = Mm.k.reindex(C.index)
        C["MMUPHin_same_direction"] = np.sign(C.MMUPHin_coef) == sgn
    else:
        C["MMUPHin_coef"] = np.nan
    C["LMM_same_direction"] = np.sign(C.get("LMM_beta", np.nan)) == sgn
    # sensitivities (primary comparison only)
    if comp == "alcohol_vs_health":
        for sd in sorted((R / st / comp).glob("sens_*/M1/tables/m1_results.tsv")):
            tag = sd.parts[-4]; S = pd.read_csv(sd, sep="\t", index_col=0)
            if tag == "sens_metaphlan4_instead_of_bracken":
                S = S.reset_index().drop_duplicates("label").set_index("label")
                b = C.label.map(S.beta); q = C.label.map(S.q)
            else:
                b = S.beta.reindex(C.index); q = S.q.reindex(C.index)
            C[f"{tag}__beta"] = b; C[f"{tag}__q"] = q
            C[f"{tag}__same_dir"] = np.where(b.isna(), "NA", np.where(np.sign(b) == sgn, "same", "opposite"))
        sc = [c for c in C.columns if c.endswith("__same_dir")]
        C["sensitivities_same_direction"] = (C[sc] == "same").sum(1).astype(str) + "/" + (C[sc] != "NA").sum(1).astype(str)
        C["sensitivities_q_lt_0.20"] = sum((C[c.replace("__same_dir", "__q")] < .2) & (C[c] == "same") for c in sc).astype(int)
    # disease context: same genus in other comparisons (same stratum, same panel)
    ctx = []
    for oc in ["alcohol_vs_health", "AUD_vs_health", "ALD_vs_health", "cirrhosis_vs_fatty_liver_ALD"]:
        if oc == comp:
            continue
        O = load(st, oc, panel)
        if O is None:
            continue
        C[f"{oc}__beta"] = O.beta.reindex(C.index); C[f"{oc}__q"] = O.q.reindex(C.index)
    # cross-platform direction (descriptive)
    if st == "gut_16S" and comp == "alcohol_vs_health" and shot_by_label is not None:
        ng = C.label.map(silva2ncbi)
        C["ncbi_genus_crosswalk"] = ng
        C["gut_shotgun_beta"] = ng.map(lambda g: shot_by_label.beta.get(g) if isinstance(g, str) and ";" not in g else np.nan)
        C["gut_shotgun_q"] = ng.map(lambda g: shot_by_label.q.get(g) if isinstance(g, str) and ";" not in g else np.nan)
        C["cross_platform_same_direction"] = np.where(C.gut_shotgun_beta.isna(), "NA", np.where(np.sign(C.gut_shotgun_beta) == sgn, "same", "opposite"))
    if st == "gut_shotgun" and comp == "alcohol_vs_health" and prim["gut_16S"] is not None:
        inv = {}
        for s, n in silva2ncbi.items():
            for g in n.split(";"):
                inv.setdefault(g, []).append(s)
        g16 = prim["gut_16S"].reset_index().drop_duplicates("label").set_index("label")
        C["silva_genera_crosswalk"] = C.label.map(lambda g: ";".join(inv.get(g, [])))
        C["gut_16S_beta"] = C.label.map(lambda g: g16.beta.get(inv[g][0]) if g in inv and len(inv[g]) == 1 else np.nan)
        C["gut_16S_q"] = C.label.map(lambda g: g16.q.get(inv[g][0]) if g in inv and len(inv[g]) == 1 else np.nan)
        C["cross_platform_same_direction"] = np.where(C.gut_16S_beta.isna(), "NA", np.where(np.sign(C.gut_16S_beta) == sgn, "same", "opposite"))
    C["clinical_association"] = "not estimable: no clinical / demographic fields in cohort_metadata_final.tsv"
    C["function_clue"] = "per-taxon contribution tables (PICRUSt2 contrib / HUMAnN stratified) not in the frozen merged input; see function M1 tables"
    C["comparison"] = comp; C["stratum"] = st; C["panel"] = panel
    C["direction"] = np.where(C.beta > 0, "higher_in_case", "lower_in_case")
    C.rename_axis("feature_id").to_csv(d / "candidate_evidence.tsv", sep="\t")
    out_all.append(C.rename_axis("feature_id").reset_index())
    print(f"{st} {comp}: {len(C)} candidates, priority {int(C.source_support_priority.sum())}")
A = pd.concat(out_all, ignore_index=True)
A.to_csv(R / "candidate_evidence_all.tsv", sep="\t", index=False)

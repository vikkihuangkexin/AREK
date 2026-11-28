#!/usr/bin/env python3
"""P10 (post-hoc): old (Biomni/AREK, Alcohol_M1_Completed_FULL) vs new (COHORT_ANALYSIS_20261116T1708Z) comparison.
Tables in comparison_vs_biomni/tables (V*), figures in comparison_vs_biomni/figures (V*), old files used listed in
comparison_vs_biomni/tables/V0_old_files_used.tsv. The narrative report is written by p11_reports.py."""
import io, re, sys, zipfile, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
from matplotlib_venn import venn3, venn2
warnings.simplefilter("ignore")

TAB = plib.CB / "tables"; FIG = plib.CB / "figures"; OLD = plib.CB / "old_biomni_extracted"; OLD.mkdir(exist_ok=True)
ALC, HEA = "#eb6834", "#2a78d6"
zi, names = plib.biomni_members()
used = []


def old(member, **kw):
    data = zi.read(plib.BIOMNI_ROOT + member)
    dst = OLD / member.replace("/", "__"); dst.write_bytes(data)
    used.append(dict(old_file=f"{plib.BIOMNI_ZIP}::{plib.BIOMNI_INNER}::{plib.BIOMNI_ROOT}{member}", local_copy=str(dst), sha256=plib.sha256(dst)))
    return pd.read_csv(dst, sep="\t", low_memory=False, **kw)


MS = plib.master(); mem = plib.membership()
# =============================================================== 1. samples and groups
om = old("reproducibility/inputs/comparison_membership_4603.tsv.gz", dtype=str).set_index("sample_id")
op = old("reproducibility/inputs/phenotypes_4603.tsv.gz", dtype=str).set_index("sample_id")
omd = old("reproducibility/inputs/metadata_4603.tsv.gz", dtype=str).set_index("sample_id")
pop = old("population_summary.tsv")
new = mem[mem.comparison == "alcohol_vs_health"].set_index("sample_id")
D = pd.DataFrame(index=MS.index)
D["Study"] = MS.Study; D["body"] = MS.body; D["assay"] = MS.assay; D["new_stratum"] = MS.stratum
D["old_body"] = op.body.reindex(D.index); D["old_analysis_set"] = omd.analysis_set.reindex(D.index)
D["old_01_role"] = om["01_Alcohol_vs_Health"].reindex(D.index)
D["new_role"] = np.where(D.index.isin(new.index), np.where(new.Case.reindex(D.index) == "1", "case", "reference"), "excluded")
D["new_merged_group"] = MS.merged_group; D["new_reason"] = MS.in_main_comparison_reason
D["new_route"] = MS.route; D["new_qc_flag"] = MS.qc_flag


def reason(r):
    o, n = r.old_01_role, r.new_role
    if o == n:
        return "unchanged"
    if n == "excluded":
        if str(r.new_route).startswith("external"): return f"removed: external author table only, not in unified route ({r.new_route})"
        if str(r.new_qc_flag).find("excluded_low_depth") >= 0: return "removed: low depth after unified QC"
        if r.new_merged_group in ("Alcohol_OtherDisease", "NonAlcohol_Disease"): return f"removed: disease sample excluded from main comparison ({r.new_merged_group})"
        if r.new_merged_group == "Health" or r.new_merged_group == "Health_cohort_control": return "removed: health label review / not eligible as reference (" + str(r.new_reason) + ")"
        return "removed: " + str(r.new_reason)
    if o == "excluded":
        if r.new_merged_group == "Health_cohort_control": return "added: oral cohort control approved as Health_cohort_control"
        return "added: label review / unified route (" + str(r.new_merged_group) + ")"
    return f"regrouped: {o} -> {n} (label review)"


D["change"] = D.apply(reason, axis=1)
D.to_csv(TAB / "V1_sample_by_id_old_vs_new.tsv", sep="\t")
S1 = D.groupby(["body", "old_01_role", "new_role", "change"]).size().rename("n").reset_index()
S1.to_csv(TAB / "V1_sample_change_summary.tsv", sep="\t", index=False)
S1s = D.groupby(["body", "change"]).size().rename("n").reset_index().sort_values(["body", "n"], ascending=[True, False])
S1s.to_csv(TAB / "V1_sample_change_reasons.tsv", sep="\t", index=False)
# reconciliation: old gut 995/1,931 (Aitchison PERMANOVA, common_all, one specimen per working unit) vs new strata
ob = old("beta_completed_summary.tsv")
rec = []
o = ob[(ob.comparison == "01_Alcohol_vs_Health") & (ob.scope == "M1_all")]
for _, r in o.iterrows():
    rec.append(dict(version="old", body=r.body, panel=r.panel_id, metric=r.metric, n=r.n, n_case=r.n_case, n_ref=r.n_reference, R2=r.R2, location_P=r.P, dispersion_P=r.dispersion_P))
for st in plib.STRATA:
    t = pd.read_csv(lib.RR / "results" / st / "alcohol_vs_health" / lib.MAIN_PANEL[st] / "beta/tables/permanova_betadisper.tsv", sep="\t")
    for _, r in t.iterrows():
        rec.append(dict(version="new", body=st, panel=f"{st}:{r.subset}", metric=r.distance, n=r.n, n_case=r.n_case, n_ref=r.n_ref, R2=r.R2_case, location_P=r.p_case, dispersion_P=r.betadisper_p))
B = pd.DataFrame(rec); B.to_csv(TAB / "V3_beta_old_vs_new.tsv", sep="\t", index=False)
cnt_new = new.groupby(["stratum", "Case"]).agg(n=("unit_id", "size"), units=("unit_id", "nunique")).reset_index()
recon = [dict(item="old gut Aitchison PERMANOVA (gut__common_all, 1 specimen/unit)", Alcohol=995, Health=1931, note="old report numbers"),
         dict(item="old gut M1_all specimens (01 Alcohol vs Health)", Alcohol=int(pop.query("comparison=='01_Alcohol_vs_Health' and body=='gut' and scope=='M1_all'").n_case.iloc[0]),
              Health=int(pop.query("comparison=='01_Alcohol_vs_Health' and body=='gut' and scope=='M1_all'").n_reference.iloc[0]), note="population_summary.tsv"),
         dict(item="old gut working units", Alcohol=int(pop.query("comparison=='01_Alcohol_vs_Health' and body=='gut' and scope=='M1_all'").units_case.iloc[0]),
              Health=int(pop.query("comparison=='01_Alcohol_vs_Health' and body=='gut' and scope=='M1_all'").units_reference.iloc[0]), note="")]
for st in ["gut_16S", "gut_shotgun"]:
    c = cnt_new[cnt_new.stratum == st].set_index("Case")
    recon.append(dict(item=f"new {st} specimens", Alcohol=int(c.loc["1", "n"]), Health=int(c.loc["0", "n"]), note="main comparison"))
    recon.append(dict(item=f"new {st} independence units (PERMANOVA set)", Alcohol=int(c.loc["1", "units"]), Health=int(c.loc["0", "units"]), note=""))
g = cnt_new[cnt_new.stratum.isin(["gut_16S", "gut_shotgun"])].groupby("Case")[["n", "units"]].sum()
recon.append(dict(item="new gut 16S + shotgun specimens (sum)", Alcohol=int(g.loc["1", "n"]), Health=int(g.loc["0", "n"]), note="not analysed as one table except the integrated common-genus panel"))
recon.append(dict(item="new gut 16S + shotgun units (sum)", Alcohol=int(g.loc["1", "units"]), Health=int(g.loc["0", "units"]), note=""))
gm = D[(D.body == "gut")]
for k, v in gm.change.value_counts().items():
    recon.append(dict(item=f"gut by-ID change: {k}", Alcohol=int(((gm.change == k) & ((gm.old_01_role == "case") | (gm.new_role == "case"))).sum()),
                      Health=int(((gm.change == k) & ((gm.old_01_role == "reference") | (gm.new_role == "reference"))).sum()), note=f"total {v}"))
pd.DataFrame(recon).to_csv(TAB / "V1_count_reconciliation.tsv", sep="\t", index=False)

# =============================================================== 2. processing differences (per study)
P = D.groupby(["Study", "body", "old_analysis_set"], dropna=False).size().rename("n").reset_index()
P["new_route"] = P.Study.map(MS.groupby("Study").route.agg(lambda x: ";".join(sorted(set(x.dropna())))))
P["new_assay"] = P.Study.map(MS.groupby("Study").assay.first())
P["new_taxonomy"] = np.where(P.new_assay == "16S", "16S v6: VSEARCH OTU97 + SILVA 138 (v5 sensitivity)", "Kraken2 Standard-8 + Bracken (read length per study) on host-removed reads; MetaPhlAn 4 vJun23 sensitivity")
P["new_function"] = np.where(P.new_assay == "16S", "PICRUSt2 2.6 (v6)", "HUMAnN 3.9 on 10M-read subsample")
P["new_short_read_flag"] = P.Study.map(MS.groupby("Study").short_read_flag.agg(lambda x: int((x == "1").sum())))
P.to_csv(TAB / "V2_processing_by_study.tsv", sep="\t", index=False)
METH = pd.DataFrame([
    ("16S taxonomy", "per-source author tables / GMrepo / server-isolated 16S (mixed pipelines, RDP/SILVA versions differ)", "all raw 16S reprocessed: v6 = mate-aware QC, VSEARCH OTU97, SILVA 138 (v5 kept as sensitivity)"),
    ("Shotgun taxonomy", "curatedMetagenomicData MetaPhlAn 3 profiles for 2,518 specimens; author MetaPhlAn 2/4 tables; Bracken genus reports for PRJEB76661", "all raw shotgun reprocessed: host removal, Kraken2 Standard-8 + Bracken (read length matched per study); MetaPhlAn 4 vJun23 on subsampled reads as sensitivity"),
    ("Shotgun function", "not run (FAPROTAX traits from genus tables)", "HUMAnN 3.9 on 10M-read subsample (full-depth check on 20 specimens: pathway Spearman 0.984)"),
    ("16S function", "FAPROTAX genus traits; earlier PICRUSt2 runs per dataset", "PICRUSt2 2.6 on v6 OTUs (PRJNA867698 two subsets predicted separately)"),
    ("Host removal", "as in source tables (cMD) / not uniform", "uniform host removal before Kraken2/HUMAnN"),
    ("Grouping", "Alcohol / Health from frozen v4/v5 rules; AUD/ALD flags from legacy fields", "label review (health evidence tiers, Alcohol_OtherDisease and NonAlcohol_Disease out of main comparison; oral Health_cohort_control)"),
    ("Panels", "gut 16S and shotgun pooled in common panels (family::genus keys) and a full-source reference", "three strata analysed separately; cross-platform only via the post-hoc common-genus panel"),
    ("Model", "M1 CLR ~ Case + Study + analysis_set/assay/material/batch; HC3/CR1", "M1 CLR ~ Case + Study; CR1 by independence unit (HC3 if < 20 clusters); wild cluster bootstrap"),
], columns=["item", "old (Biomni/AREK)", "new (COHORT_ANALYSIS_20261116T1708Z)"])
METH.to_csv(TAB / "V2_method_differences.tsv", sep="\t", index=False)

# =============================================================== 4. differential genera
def norm(s):
    s = str(s)
    s = s.split("::")[-1]; s = s.split(";")[-1]
    s = re.sub(r"\s*\([^)]*\)$", "", re.sub(r"^g__", "", s)).replace("_", " ").strip().lower()
    return s


def old_panel(cmp, body, panel):
    t = old(f"{cmp}/{body}/M1_all/taxa/{panel}/all_results.tsv.gz")
    t["genus_norm"] = t.taxon_key.map(norm)
    return t


new16 = pd.read_csv(lib.RR / "results/gut_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
newsg = pd.read_csv(lib.RR / "results/gut_shotgun/alcohol_vs_health/bracken/M1/tables/m1_results.tsv", sep="\t", index_col=0)
newint = pd.read_csv(plib.PH / "cross_platform/main_bracken/unified_candidate_table.tsv", sep="\t", index_col=0)
newor = pd.read_csv(lib.RR / "results/oral_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
for t in (new16, newsg, newor):
    t["genus_norm"] = t.label.map(norm)
newint["genus_norm"] = newint.index.map(norm)
# integrated units also answer to their SILVA names
alias = {}
for u, r in newint.iterrows():
    for s in str(r.silva_genera).split(";"):
        if s and s != "nan": alias[norm(s)] = norm(u)
newint_by = newint.groupby("genus_norm").first()


def best_new(gn):
    out = {}
    for nm, t in [("new_16S", new16), ("new_shotgun", newsg)]:
        x = t[t.genus_norm == gn].sort_values("p")
        out[nm + "_beta"] = x.beta.iloc[0] if len(x) else np.nan; out[nm + "_q"] = x.q.iloc[0] if len(x) else np.nan
    u = alias.get(gn, gn if gn in newint_by.index else None)
    x = newint_by.loc[u] if u in newint_by.index else None
    out["new_integrated_beta"] = x.pooled_beta if x is not None else np.nan; out["new_integrated_q"] = x.pooled_q if x is not None else np.nan
    qs = [out["new_16S_q"], out["new_shotgun_q"], out["new_integrated_q"]]
    out["new_any_q020"] = any(q < .2 for q in qs if q == q)
    out["new_tested"] = any(q == q for q in qs)
    return out


rows = []
for panel in ["gut__full_source_reference", "gut__common_all", "gut__common_16S", "gut__common_shotgun"]:
    t = old_panel("01_Alcohol_vs_Health", "gut", panel)
    t = t[t.BH_q.notna()]
    for gn, d in t.groupby("genus_norm"):
        r = d.sort_values("raw_p").iloc[0]
        rows.append(dict(old_panel=panel, genus=gn, old_key=r.taxon_key, old_beta=r.beta, old_q=r.BH_q, old_q020=r.BH_q < .2, **best_new(gn)))
G = pd.DataFrame(rows)


def why(r):
    if r.old_q020 and not r.new_any_q020:
        if not r.new_tested: return "only old: genus not tested in new (absent after unified processing, name not in SILVA 138/NCBI, or removed by label-free filter)"
        nb = np.nanmean([r.new_16S_beta, r.new_shotgun_beta, r.new_integrated_beta])
        return "only old: tested in new, same direction but q>=0.20" if np.sign(nb) == np.sign(r.old_beta) else "only old: tested in new, opposite direction"
    if r.new_any_q020 and not r.old_q020:
        nb = np.nanmean([r.new_16S_beta, r.new_shotgun_beta, r.new_integrated_beta])
        return "only new: same direction in old but q>=0.20" if np.sign(nb) == np.sign(r.old_beta) else "only new: opposite direction in old (q>=0.20)"
    return "both" if r.old_q020 else "neither"


G["agreement"] = G.apply(why, axis=1)
def newb(r):
    for c in ["new_integrated_beta", "new_16S_beta", "new_shotgun_beta"]:
        if r[c] == r[c]: return r[c]
    return np.nan
G["new_beta_preferred"] = G.apply(newb, axis=1)
G["same_direction"] = np.sign(G.old_beta) == np.sign(G.new_beta_preferred)
G.to_csv(TAB / "V4_differential_genera_old_vs_new.tsv", sep="\t", index=False)
# new-only list (genera with q<0.20 in new not tested / not significant in old full reference)
fr = G[G.old_panel == "gut__full_source_reference"].set_index("genus")
newsig = set(new16[new16.q < .2].genus_norm) | set(newsg[newsg.q < .2].genus_norm) | set(newint[newint.pooled_q < .2].genus_norm)
oldsig = set(fr[fr.old_q020].index)
only_new = []
for gname in sorted(newsig - oldsig):
    r = fr.loc[gname] if gname in fr.index else None
    only_new.append(dict(genus=gname, in_old_full_reference=r is not None, old_beta=r.old_beta if r is not None else np.nan, old_q=r.old_q if r is not None else np.nan,
                         reason=("not tested in old full-source reference (absent from old tables or filtered)" if r is None else
                                 "tested in old, same direction, q>=0.20 (smaller old sample per source / different panel)" if np.sign(r.old_beta) == np.sign(r.new_beta_preferred) else
                                 "tested in old, opposite direction")))
pd.DataFrame(only_new).to_csv(TAB / "V4_only_new_genera.tsv", sep="\t", index=False)
conc = []
for panel, d in G.groupby("old_panel"):
    for tgt in ["new_integrated_beta", "new_16S_beta", "new_shotgun_beta"]:
        x = d.dropna(subset=[tgt])
        s = x[(x.old_q020) | (x[tgt.replace("beta", "q")] < .2)]
        conc.append(dict(old_panel=panel, new_target=tgt.replace("_beta", ""), n_common=len(x),
                         spearman_all=x.old_beta.corr(x[tgt], method="spearman") if len(x) > 2 else np.nan,
                         direction_agreement_all=float((np.sign(x.old_beta) == np.sign(x[tgt])).mean()) if len(x) else np.nan,
                         n_sig_either=len(s), direction_agreement_sig_either=float((np.sign(s.old_beta) == np.sign(s[tgt])).mean()) if len(s) else np.nan))
C = pd.DataFrame(conc); C.to_csv(TAB / "V4_effect_concordance.tsv", sep="\t", index=False)
# Venn: old full-reference candidates vs new 16S / shotgun candidates
s16 = set(new16[new16.q < .2].genus_norm); ssg = set(newsg[newsg.q < .2].genus_norm)
fig, ax = plt.subplots(figsize=(5.5, 4.5))
v = venn3([oldsig, s16, ssg], set_labels=("old full-source\nreference (q<0.20)", "new gut 16S\n(q<0.20)", "new gut shotgun\n(q<0.20)"), ax=ax)
for pid, col in zip(["100", "010", "001"], ["#c3c2b7", "#1baf7a", "#6250d6"]):
    if v.get_patch_by_id(pid): v.get_patch_by_id(pid).set_color(col); v.get_patch_by_id(pid).set_alpha(.5)
ax.set_title("Alcohol vs Health gut candidate genera: old vs new", fontsize=9)
venn_data = pd.DataFrame([dict(genus=gname, old=gname in oldsig, new_16S=gname in s16, new_shotgun=gname in ssg) for gname in sorted(oldsig | s16 | ssg)])
plib.savefig(fig, "V4_venn_old_vs_new_candidates", venn_data, FIG, "Overlap of v1 (full-source reference, q<0.20) and current gut 16S / gut shotgun q<0.20 candidate genera (matched on normalised genus names).")
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
fr2 = G[G.old_panel == "gut__full_source_reference"]
for ax, tgt, nm in zip(axes, ["new_integrated_beta", "new_16S_beta", "new_shotgun_beta"], ["new integrated pooled", "new gut 16S", "new gut shotgun"]):
    x = fr2.dropna(subset=[tgt]); sig = x.old_q020 | (x[tgt.replace("beta", "q")] < .2)
    ax.scatter(x.old_beta[~sig], x[tgt][~sig], s=8, color="#c3c2b7", linewidths=0)
    ax.scatter(x.old_beta[sig], x[tgt][sig], s=12, color=ALC, linewidths=0)
    for _, r in x[sig].sort_values("old_q").head(10).iterrows():
        ax.annotate(r.genus, (r.old_beta, r[tgt]), fontsize=6, xytext=(2, 2), textcoords="offset points")
    ax.axhline(0, color="#c3c2b7", lw=.7); ax.axvline(0, color="#c3c2b7", lw=.7)
    rho = x.old_beta.corr(x[tgt], method="spearman"); ag = (np.sign(x.old_beta[sig]) == np.sign(x[tgt][sig])).mean()
    ax.set_title(f"{nm}: n={len(x)}, Spearman={rho:.2f}\ndirection agreement (q<0.20 either) {ag:.0%}", fontsize=8)
    ax.set_xlabel("old β (full-source reference)"); ax.set_ylabel("new β")
plib.savefig(fig, "V4_effect_scatter_old_vs_new", fr2, FIG, "Effects of shared genera, v1 full-source reference vs current integrated/16S/shotgun; orange = q<0.20 in either version.")

# =============================================================== 5. function & clinical (comparable parts)
of = old("01_Alcohol_vs_Health/gut/M1_all/functions/candidates_q020.tsv")
of[["taxon_key", "beta", "BH_q", "n_Alcohol", "n_Health"]].to_csv(TAB / "V5_old_function_candidates_FAPROTAX.tsv", sep="\t", index=False)
oc = []
for cmp in ["01_Alcohol_vs_Health"]:
    for body in ["gut", "oral"]:
        for panel in ([("gut__common_all"), ("gut__common_shotgun"), ("gut__full_source_reference")] if body == "gut" else ["oral__common_all", "oral__common_oral_rinse"]):
            mname = f"{cmp}/{body}/M1_clinical_complete/taxa/{panel}/candidates_q020.tsv"
            if plib.BIOMNI_ROOT + mname in zi.namelist():
                t = old(mname); oc.append(dict(version="old", analysis="M1_clinical_complete (complete age/sex/BMI, M1)", body=body, panel=panel, n_candidates=len(t)))
M2n = pd.read_csv(plib.PH / "clinical/summary_M2.tsv", sep="\t")
for _, r in M2n.iterrows():
    oc.append(dict(version="new", analysis=f"{r.model} ({r.comparison})", body=r.stratum, panel=f"n_complete={r.n_complete}", n_candidates=r.get("n_q020_M2")))
pd.DataFrame(oc).to_csv(TAB / "V5_clinical_old_vs_new.tsv", sep="\t", index=False)
pd.DataFrame(used).drop_duplicates("old_file").to_csv(TAB / "V0_old_files_used.tsv", sep="\t", index=False)
print(S1s.to_string(index=False)); print(pd.DataFrame(recon).to_string(index=False)); print(C.round(3).to_string(index=False))
print(G[G.old_panel == "gut__full_source_reference"].agreement.value_counts().to_string())

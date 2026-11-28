#!/usr/bin/env python3
"""P14 (post-hoc): reagent / environmental contaminant genera.
List: Salter SJ et al. 2014, BMC Biology 12:87, Table 1 (genera detected in negative 'blank' extraction/PCR controls),
list as in the publication (https://pmc.ncbi.nlm.nih.gov/articles/PMC4228153; checked against the original by the user,
2026-11-17), plus two derived names: Caballeronia (split from Burkholderia, 2016) and Cutibacterium (formerly Propionibacterium).
Tier 'core' = environmental / reagent genera not regarded as resident human gut or oral flora -> removed in the
sensitivity analysis. Tier 'listed_human_associated' = in Salter Table 1 but genuine human gut/oral members -> flagged only.
Steps: flag genera of every panel; drop core genera BEFORE closure, recompute CLR, refit M1 (3 strata + integrated);
association of flagged genera with sequencing depth, study and batch (instrument model).
Outputs: posthoc/contaminants/..."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

OUT = plib.PH / "contaminants"; OUT.mkdir(exist_ok=True)
SALTER = {
    "Alphaproteobacteria": "Afipia Aquabacterium Asticcacaulis Aurantimonas Beijerinckia Bosea Bradyrhizobium Brevundimonas Caulobacter Craurococcus Devosia Hoeflea Mesorhizobium Methylobacterium Novosphingobium Ochrobactrum Paracoccus Pedomicrobium Phyllobacterium Rhizobium Roseomonas Sphingobium Sphingomonas Sphingopyxis",
    "Betaproteobacteria": "Acidovorax Azoarcus Azospira Burkholderia Comamonas Cupriavidus Curvibacter Delftia Duganella Herbaspirillum Janthinobacterium Kingella Leptothrix Limnobacter Massilia Methylophilus Methyloversatilis Oxalobacter Pelomonas Polaromonas Ralstonia Schlegelella Sulfuritalea Undibacterium Variovorax",
    "Gammaproteobacteria": "Acinetobacter Enhydrobacter Enterobacter Escherichia Nevskia Pseudomonas Pseudoxanthomonas Psychrobacter Stenotrophomonas Xanthomonas",
    "Actinobacteria": "Aeromicrobium Arthrobacter Beutenbergia Brevibacterium Corynebacterium Curtobacterium Dietzia Geodermatophilus Janibacter Kocuria Microbacterium Micrococcus Microlunatus Patulibacter Propionibacterium Rhodococcus Tsukamurella",
    "Firmicutes": "Abiotrophia Bacillus Brevibacillus Brochothrix Facklamia Paenibacillus Streptococcus",
    "Bacteroidetes": "Chryseobacterium Dyadobacter Flavobacterium Hydrotalea Niastella Olivibacter Pedobacter Wautersiella",
    "Deinococcus-Thermus": "Deinococcus",
}
EXTRA = {"Caballeronia": "derived name: split from Burkholderia (2016); Salter 2014 Table 1 lists Burkholderia",
         "Cutibacterium": "derived name: formerly Propionibacterium (2016); Salter 2014 Table 1 lists Propionibacterium"}
HUMAN = {"Streptococcus", "Escherichia", "Enterobacter", "Corynebacterium", "Kingella", "Propionibacterium", "Cutibacterium", "Abiotrophia", "Bacillus", "Oxalobacter", "Shigella"}
rows = []
for grp, gs in SALTER.items():
    for g in gs.split():
        rows.append(dict(genus=g, source="Salter 2014 BMC Biol 12:87 Table 1 (PMC4228153; user-verified 2026-11-17)", group=grp, tier="listed_human_associated" if g in HUMAN else "core"))
for g, note in EXTRA.items():
    rows.append(dict(genus=g, source=note, group="", tier="listed_human_associated" if g in HUMAN else "core"))
rows.append(dict(genus="Shigella", source="composite partner of Escherichia (Escherichia-Shigella)", group="Gammaproteobacteria", tier="listed_human_associated"))
CL = pd.DataFrame(rows).drop_duplicates("genus"); CL.to_csv(OUT / "contaminant_genus_list.tsv", sep="\t", index=False)
TIER = CL.set_index("genus").tier.to_dict()


def flag(label):
    parts = [p.strip() for p in str(label).replace("_", " ").split(" (")[0].split("-")]
    ts = {TIER[p] for p in parts if p in TIER}
    return "core" if "core" in ts else ("listed_human_associated" if ts else "")


MS = plib.master(); mem = plib.membership(); base = mem[mem.comparison == "alcohol_vs_health"]
summary, assoc = [], []
for st in plib.STRATA:
    panel = lib.MAIN_PANEL[st]
    X, info, _ = lib.load_panel(st, panel)
    d = lib.RR / "results" / st / "alcohol_vs_health" / panel / "M1/tables"
    S = pd.read_csv(d / "sample_set.tsv", sep="\t", index_col=0); main = pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0)
    info["contaminant_flag"] = info.label.map(flag)
    info.to_csv(OUT / f"{st}_feature_flags.tsv", sep="\t")
    keep = info.index[info.contaminant_flag != "core"]
    clr, ft = lib.filter_and_clr(X.loc[S.index, keep], info.loc[keep])
    Y = clr[[f for f in clr.columns if ft.loc[f, "tested"]]]
    r, dg = lib.ols_case(Y, S); r["q"] = lib.bh(r.p)
    T = main[["label", "beta", "q"]].rename(columns={"beta": "main_beta", "q": "main_q"}).join(r[["beta", "ci_low", "ci_high", "q"]].add_prefix("nocontam_"))
    T["contaminant_flag"] = info.contaminant_flag.reindex(T.index).fillna("")
    T.to_csv(OUT / f"{st}_M1_without_core_contaminants.tsv", sep="\t")
    mc = (T.main_q < .2) & (T.contaminant_flag != "core")
    same = np.sign(T.nocontam_beta) == np.sign(T.main_beta)
    summary.append(dict(analysis=st, core_flagged_in_main_panel=int(((T.contaminant_flag == "core") & T.main_q.notna()).sum()),
                        core_flagged_main_q020=";".join(T[(T.contaminant_flag == "core") & (T.main_q < .2)].label),
                        human_listed_main_q020=";".join(T[(T.contaminant_flag == "listed_human_associated") & (T.main_q < .2)].label),
                        main_q020_non_contaminant=int(mc.sum()), still_q020=int((mc & (T.nocontam_q < .2)).sum()), same_direction=int((mc & same).sum()),
                        new_q020=int(((T.nocontam_q < .2) & ~(T.main_q < .2)).sum())))
    # association with depth / study / batch for every flagged genus present in the panel
    P = lib.tss(X.loc[S.index]); depth = np.log10(X.loc[S.index].sum(axis=1).clip(lower=1))
    inst = MS.instrument_model.reindex(S.index).fillna("NA")
    for f in info.index[info.contaminant_flag != ""]:
        if f not in P.columns or (P[f] > 0).mean() < .02:
            continue
        y = P[f]; yc = np.log10(y + 1e-6)
        rho, p = stats.spearmanr(y, depth)
        within = []
        for s_, g in S.groupby("Study"):
            if len(g) >= 10 and y[g.index].nunique() > 2:
                within.append(stats.spearmanr(y[g.index], depth[g.index])[0])

        def eta2(groups):
            df = pd.DataFrame({"y": yc, "g": groups.values}); m = df.y.mean()
            ssb = df.groupby("g").y.apply(lambda v: len(v) * (v.mean() - m) ** 2).sum(); sst = ((df.y - m) ** 2).sum()
            return ssb / sst if sst > 0 else np.nan
        cr = T.loc[f] if f in T.index else None
        assoc.append(dict(stratum=st, feature_id=f, genus=info.at[f, "label"], contaminant_flag=info.at[f, "contaminant_flag"], prevalence=float((y > 0).mean()),
                          mean_rel_ab=float(y.mean()), spearman_vs_log_depth=rho, p_depth=p, median_within_study_spearman=float(np.median(within)) if within else np.nan,
                          n_studies_within=len(within), eta2_study=eta2(S.Study), eta2_instrument=eta2(inst), n_instruments=inst.nunique(),
                          prevalence_by_study="; ".join(f"{k}:{v:.2f}" for k, v in (y > 0).groupby(S.Study).mean().sort_values(ascending=False).head(6).items()),
                          main_beta=cr.main_beta if cr is not None else np.nan, main_q=cr.main_q if cr is not None else np.nan))
A = pd.DataFrame(assoc); A.to_csv(OUT / "contaminant_depth_study_batch_association.tsv", sep="\t", index=False)

# integrated panel
cp = plib.PH / "cross_platform/main_bracken"
U = pd.read_csv(cp / "common_units_counts.tsv.gz", sep="\t", index_col=0); SI = pd.read_csv(cp / "sample_set.tsv", sep="\t", index_col=0)
UC = pd.read_csv(cp / "unified_candidate_table.tsv", sep="\t", index_col=0)
uf = pd.Series({u: flag(u) for u in U.columns})
keep = uf.index[uf != "core"]
info = pd.DataFrame({"label": keep, "tested": True, "placeholder": False}, index=keep)
clr, ft = lib.filter_and_clr(U.loc[SI.index, keep], info)
r, _ = lib.ols_case(clr, SI); r["q"] = lib.bh(r.p)
t = {}
for a in ["16S", "shotgun"]:
    sa = SI[SI.assay == a]; ra, _ = lib.ols_case(clr.loc[sa.index], sa); ra["q"] = lib.bh(ra.p); t[a] = ra
I = UC[["pooled_beta", "pooled_q", "both_technologies_supported"]].copy(); I["contaminant_flag"] = uf.reindex(I.index).fillna("")
I = I.join(r[["beta", "q"]].add_prefix("nocontam_pooled_"))
bt = (r.q < .2) & (t["16S"].q < .2) & (t["shotgun"].q < .2) & (np.sign(t["16S"].beta) == np.sign(t["shotgun"].beta)) & (np.sign(t["16S"].beta) == np.sign(r.beta))
I["nocontam_both_tech"] = bt.reindex(I.index)
I.to_csv(OUT / "integrated_without_core_contaminants.tsv", sep="\t")
b17 = I.both_technologies_supported
summary.append(dict(analysis="integrated", core_flagged_in_main_panel=int((I.contaminant_flag == "core").sum()),
                    core_flagged_main_q020=";".join(I[(I.contaminant_flag == "core") & (I.pooled_q < .2)].index),
                    human_listed_main_q020=";".join(I[(I.contaminant_flag == "listed_human_associated") & (I.pooled_q < .2)].index),
                    main_q020_non_contaminant=int(((I.pooled_q < .2) & (I.contaminant_flag != "core")).sum()),
                    still_q020=int(((I.pooled_q < .2) & (I.contaminant_flag != "core") & (I.nocontam_pooled_q < .2)).sum()),
                    same_direction=int(((I.pooled_q < .2) & (I.contaminant_flag != "core") & (np.sign(I.nocontam_pooled_beta) == np.sign(I.pooled_beta))).sum()),
                    new_q020=int(((I.nocontam_pooled_q < .2) & ~(I.pooled_q < .2)).sum()),
                    both_tech_17_non_contaminant=int((b17 & (I.contaminant_flag != "core")).sum()), both_tech_17_still=int((b17 & I.nocontam_both_tech.fillna(False)).sum())))
SM = pd.DataFrame(summary); SM.to_csv(OUT / "summary_contaminant_sensitivity.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(SM.to_string(index=False))
print(A[A.contaminant_flag == "core"].sort_values("main_q")[["stratum", "genus", "prevalence", "mean_rel_ab", "spearman_vs_log_depth", "median_within_study_spearman", "eta2_study", "eta2_instrument", "main_beta", "main_q"]].round(3).to_string(index=False))

# contaminant_flag columns on the evidence tables
CE = pd.read_csv(plib.PH / "small_control/candidate_evidence_table_with_min10.tsv", sep="\t")
CE["contaminant_flag"] = CE.genus.map(flag)
# multi-source under the min10 rule: original multi-source criteria (LOSO kept) AND >= 2 double-arm studies with >= 10
# per group whose within-study CI excludes 0 in the same direction (most robust core, user decision 2026-11-17)
CE["multi_source_min10"] = CE.evidence_level.astype(str).str.startswith("multi-source") & (CE.within_CI_excludes0_same_direction_min10 >= 2)
CE.to_csv(plib.PH / "tables/candidate_evidence_table_posthoc.tsv", sep="\t", index=False)
UC["contaminant_flag"] = uf.reindex(UC.index).fillna("")
UC.to_csv(plib.PH / "tables/integrated_candidate_table_posthoc.tsv", sep="\t")

# figure: Ralstonia (and other core-flagged q<0.20 genera) vs depth, by study
F = A[(A.contaminant_flag == "core")].sort_values("main_q").head(4)
if len(F):
    fig, axes = plt.subplots(1, len(F), figsize=(4 * len(F), 3.6), squeeze=False)
    for ax, (_, r) in zip(axes[0], F.iterrows()):
        X, info, _ = lib.load_panel(r.stratum, lib.MAIN_PANEL[r.stratum])
        S = pd.read_csv(lib.RR / "results" / r.stratum / "alcohol_vs_health" / lib.MAIN_PANEL[r.stratum] / "M1/tables/sample_set.tsv", sep="\t", index_col=0)
        P = lib.tss(X.loc[S.index]); dep = X.loc[S.index].sum(axis=1)
        for k, (s_, g) in enumerate(S.groupby("Study")):
            ax.scatter(dep[g.index], P.loc[g.index, r.feature_id] + 1e-6, s=6, alpha=.6, label=s_, color=["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"][k % 8] if k < 8 else "#8c8b86")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("reads in genus table"); ax.set_ylabel("relative abundance (+1e-6)")
        ax.set_title(f"{r.genus} ({r.stratum})\nSpearman vs depth={r.spearman_vs_log_depth:.2f}; η² study={r.eta2_study:.2f}", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0][0].legend(fontsize=5, frameon=False, markerscale=2)
    plib.savefig(fig, "F8_contaminant_vs_depth", F, plib.CB / "figures", "Relative abundance vs sequencing depth for the core contaminant genera (the 4 with the smallest main-analysis q), coloured by study; titles give the Spearman correlation with depth and the study eta-squared.")

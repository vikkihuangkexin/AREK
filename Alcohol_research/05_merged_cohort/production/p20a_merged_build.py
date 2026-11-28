#!/usr/bin/env python3
"""P20a (post-hoc, "post-hoc"): merged gut cohort (16S + shotgun analysed as ONE cohort) at genus and family level.

Genus level: re-uses the established 85-unit common genus panel (posthoc/cross_platform/main_bracken: de-duplicated
SILVA->NCBI crosswalk, Escherichia-Shigella composite unit kept) and its sample set.

Family level: new SILVA 138 (16S_v6) <-> NCBI (Kraken2 Standard-8, inspect.txt tree) family crosswalk, derived from
genus composition through the same de-duplicated genus crosswalk. Rules fixed before any model was fitted:
  * genus mass weights = mean TSS of each genus in the gut sample set of its own technology;
  * genus-to-family placement on the NCBI side is read from the Kraken2 inspect tree (not the genus table's
    rank-above-genus column, which returns e.g. 'Klebsiella/Raoultella_group');
  * a SILVA family is CLEAN when >= 95% of its mapped genus mass goes to one NCBI family; otherwise it is split
    (one-to-many) and every NCBI family it touches is uncertain;
  * an NCBI family is a common unit when every SILVA family sending it >= 5% of its (shotgun-weighted) mapped mass is
    clean and points to it, and no split SILVA family sends it anything; contributing SILVA families are summed
    within sample (many-to-one); minor leaks (< 5% on both sides) are tolerated and recorded;
  * SILVA mass in unmapped placeholder genera stays in its SILVA family (assumption, coverage reported);
  * SILVA families without mapped genera are matched by identical NCBI family name only when that NCBI family
    receives no conflicting SILVA family.
Both levels: common units only, per-sample re-closure, label-free filter as the main analysis (prevalence >= 0.10,
mean TSS >= 1e-4) on the pooled gut set, CLR (pseudocount 1e-6 on TSS, as lib.filter_and_clr).
Contaminant flags: genus = Salter-2014 core list + pattern-removed genera (p18); family = flagged when >= 50% of the
family's mean relative abundance (average of the 16S and shotgun genus-composition shares) is from those genera.
Oral 16S (no crosswalk needed): genus and family panels built the same way for the PPT.
Outputs: posthoc/merged_cohort/{genus,family,oral}/matrix/..., posthoc/merged_cohort/crosswalk/..."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib

OUT = plib.PH / "merged_cohort"
CP = plib.PH / "cross_platform/main_bracken"
M = lib.MERGED
S_SHARE, N_SHARE = 0.95, 0.05

# ------------------------------------------------------------------ sample metadata (gut)
SI = pd.read_csv(CP / "sample_set.tsv", sep="\t", index_col=0)
TM = pd.read_csv(plib.PH / "severity_tiers/tier_membership.tsv", sep="\t").set_index("sample_id")
TM = TM[TM.comparison == "alcohol_vs_health"]


def meta_for(idx, S):
    m = S.loc[idx].copy()
    t = TM.reindex(m.index)
    m["technology"] = m.assay
    m["group"] = np.where(m.Case == 1, "Alcohol", "Health")
    m["alcohol_phenotype"] = t.alcohol_phenotype.fillna("")
    m["severity_tier"] = t.tier.fillna("")
    m["severity_tier_basis"] = t.tier_basis.fillna("")
    return m


# ------------------------------------------------------------------ NCBI genus -> family (inspect tree)
def ncbi_genus_family():
    stack, g2f = [], {}
    for line in open(lib.INSPECT):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t"); rank, raw = x[3], x[5]
        depth = (len(raw) - len(raw.lstrip(" "))) // 2
        stack = stack[:depth]; stack.append((rank, raw.strip()))
        if rank == "G":
            fam = [s for s in stack if s[0] == "F"]
            g2f[raw.strip()] = fam[-1][1] if fam else "NO_FAMILY_RANK"
    return g2f


def contaminant_genera():
    L = pd.read_csv(plib.PH / "contaminants/contaminant_genus_list.tsv", sep="\t")
    core = set(L[L.tier == "core"].genus)
    P = pd.read_csv(plib.PH / "contaminants/contaminant_pattern_check.tsv", sep="\t", index_col=0)
    core |= set(P.index[P.decision.str.startswith("remove")])
    return core, set(L[L.tier == "listed_human_associated"].genus)


CORE_CONT, HUMAN_LISTED = contaminant_genera()


def write_matrix(level, U, S, clr, ftab, extra=None):
    d = OUT / level / "matrix"; d.mkdir(parents=True, exist_ok=True)
    U.to_csv(d / "counts_common_units.tsv.gz", sep="\t", compression="gzip")
    lib.tss(U).to_csv(d / "tss_common_units.tsv.gz", sep="\t", compression="gzip")
    clr.to_csv(d / "clr_panel.tsv.gz", sep="\t", compression="gzip")
    S.to_csv(d / "sample_metadata.tsv", sep="\t")
    ft = ftab if extra is None else ftab.join(extra)
    ft.to_csv(d / "feature_table.tsv", sep="\t")
    return ft


summary = {}
# ================================================================== GENUS (reuse 85-unit panel)
U = pd.read_csv(CP / "common_units_counts.tsv.gz", sep="\t", index_col=0).loc[SI.index]
info = pd.DataFrame({"label": U.columns, "tested": True, "placeholder": False}, index=U.columns)
clr_g, ftab_g = lib.filter_and_clr(U, info)
old = pd.read_csv(CP / "unified_candidate_table.tsv", sep="\t", index_col=0)
assert set(clr_g.columns) == set(old.index), "genus panel differs from the established 85-unit panel"
cwg = pd.read_csv(plib.PH / "cross_platform/tables/genus_crosswalk_dedup.tsv", sep="\t").fillna("")
unit_ncbi = cwg[cwg.unit != ""].groupby("unit").ncbi_genera.first()
unit_silva = cwg[cwg.unit != ""].groupby("unit").silva_genus.agg(lambda s: ";".join(sorted(s)))
g2f = ncbi_genus_family()
gx = pd.DataFrame(index=U.columns)
gx["silva_genera"] = unit_silva.reindex(gx.index).fillna(gx.index.to_series())
gx["ncbi_genera"] = unit_ncbi.reindex(gx.index).fillna(gx.index.to_series())
gx["ncbi_family"] = gx.ncbi_genera.map(lambda s: ";".join(sorted({g2f.get(g, "NA") for g in s.split(";")})))
gx["contaminant_flag"] = [("core" if set(n.split(";")) & CORE_CONT or u in CORE_CONT else
                           ("listed_human_associated" if set(n.split(";")) & HUMAN_LISTED or u in HUMAN_LISTED else ""))
                          for u, n in zip(gx.index, gx.ncbi_genera)]
Sg = meta_for(U.index, SI)
ft_g = write_matrix("genus", U, Sg, clr_g, ftab_g.drop(columns=["label", "tested", "placeholder"]), gx)
summary["genus"] = dict(common_units=int(U.shape[1]), panel_units=int(clr_g.shape[1]), samples=int(len(Sg)),
                        core_contaminant_in_panel=sorted(ft_g.index[ft_g.kept & (ft_g.contaminant_flag == "core")]))

# ================================================================== FAMILY crosswalk
mem = plib.membership(); base = mem[mem.comparison == "alcohol_vs_health"]
id16 = SI.index[SI.assay == "16S"]; idsg = SI.index[SI.assay == "shotgun"]
X16g, _, _ = lib.load_panel("gut_16S", "16S_v6"); X16g = X16g.loc[id16]
Xsgg, infos, _ = lib.load_panel("gut_shotgun", "bracken"); Xsgg = Xsgg.loc[idsg]
gi = pd.read_csv(M / "gut_16S/16S_v6/taxonomy/genus_feature_info.tsv", sep="\t").set_index("feature_id")
gi = gi.reindex(X16g.columns)
gi["w16"] = lib.tss(X16g).mean()
gi["silva_genus"] = gi.index.str.split(";").str[-1].str[3:]
gtx = pd.DataFrame({"genus": infos.label.reindex(Xsgg.columns), "wsg": lib.tss(Xsgg).mean()})
wsg_by_genus = gtx.groupby("genus").wsg.sum()
s2n = cwg.set_index("silva_genus").ncbi_genera.to_dict()
E = []
for r in gi.itertuples():
    if not isinstance(r.family, str) or not r.family:
        continue
    for ng in s2n.get(r.silva_genus, "").split(";"):
        if ng:
            E.append(dict(silva_family=r.family, silva_genus=r.silva_genus, ncbi_genus=ng, ncbi_family=g2f.get(ng, "NOT_IN_KRAKEN_DB"),
                          w16=r.w16, wsg=float(wsg_by_genus.get(ng, 0.0))))
E = pd.DataFrame(E)
ED = E.groupby(["silva_family", "ncbi_family"])[["w16", "wsg"]].sum().reset_index()
ED["share_of_silva_family_16S"] = ED.w16 / ED.groupby("silva_family").w16.transform("sum")
ED["share_of_ncbi_family_shotgun"] = ED.wsg / ED.groupby("ncbi_family").wsg.transform("sum")
ED["genera"] = [";".join(sorted(set(E[(E.silva_family == a) & (E.ncbi_family == b)].silva_genus))) for a, b in zip(ED.silva_family, ED.ncbi_family)]
ED = ED.fillna(0)

# SILVA family table (16S) and NCBI family table (shotgun)
F16 = pd.read_csv(M / "gut_16S/16S_v6/taxonomy/family_counts.tsv", sep="\t", index_col=0)
F16 = F16[F16.index.str.startswith(("d__Bacteria", "d__Archaea")) & ~F16.index.str.contains("o__Chloroplast|f__Mitochondria")]
F16name = pd.Series(F16.index.str.split(";").str[-1].str[3:], index=F16.index)
FSG = pd.read_csv(M / "gut_shotgun/bracken/family_counts.tsv", sep="\t", index_col=0)
ftx = pd.read_csv(M / "gut_shotgun/bracken/family_taxonomy.tsv", sep="\t").set_index("feature_id")
dom = lib.kraken_superkingdom()
FSG = FSG[np.isin(FSG.index.map(lambda f: dom.get(f.replace("taxid_", ""))), ["Bacteria", "Archaea"])]
FSGname = ftx.family.reindex(FSG.index)
w16fam = lib.tss(F16.T.loc[id16]).mean().groupby(F16name).sum()
wsgfam = lib.tss(FSG.T.loc[idsg]).mean().groupby(FSGname).sum()

sil = pd.DataFrame(index=sorted(set(F16name) - {""}))
sil["mean_TSS_16S"] = w16fam.reindex(sil.index).fillna(0)
mapped = ED.groupby("silva_family").w16.sum()
sil["mapped_genus_mass_16S"] = mapped.reindex(sil.index).fillna(0)
top = ED.sort_values("share_of_silva_family_16S", ascending=False).drop_duplicates("silva_family").set_index("silva_family")
sil["dominant_ncbi_family"] = top.ncbi_family.reindex(sil.index).fillna("")
sil["dominant_share"] = top.share_of_silva_family_16S.reindex(sil.index)
sil["n_ncbi_families_touched"] = ED[ED.w16 > 0].groupby("silva_family").size().reindex(sil.index).fillna(0).astype(int)
ncbi_names = set(FSGname.dropna())
for f in sil.index:
    if sil.at[f, "mapped_genus_mass_16S"] > 0:
        sil.at[f, "silva_status"] = "clean" if sil.at[f, "dominant_share"] >= S_SHARE and sil.at[f, "dominant_ncbi_family"] not in ("NO_FAMILY_RANK", "NOT_IN_KRAKEN_DB") else "split_one_to_many"
    elif f in ncbi_names:
        sil.at[f, "silva_status"] = "clean"; sil.at[f, "dominant_ncbi_family"] = f; sil.at[f, "dominant_share"] = np.nan
    else:
        sil.at[f, "silva_status"] = "no_ncbi_counterpart"
split = set(sil.index[sil.silva_status == "split_one_to_many"])

rows = []
for nf in sorted(ncbi_names):
    ed = ED[ED.ncbi_family == nf]
    contrib = ed[(ed.share_of_ncbi_family_shotgun >= N_SHARE) | (ed.share_of_silva_family_16S >= N_SHARE)]
    clean_targets = sil.index[(sil.silva_status == "clean") & (sil.dominant_ncbi_family == nf)].tolist()
    problems = []
    for r in contrib.itertuples():
        if r.silva_family in split:
            problems.append(f"{r.silva_family} splits across NCBI families")
        elif sil.at[r.silva_family, "dominant_ncbi_family"] != nf:
            problems.append(f"{r.silva_family} ({r.share_of_ncbi_family_shotgun:.0%} of this family's mapped shotgun mass) belongs mainly to {sil.at[r.silva_family, 'dominant_ncbi_family']}")
    for sf in set(ed.silva_family) & split:
        if not any(sf in p for p in problems):
            problems.append(f"{sf} splits across NCBI families (minor edge)")
    leaks = [f"{r.silva_family}:{r.share_of_ncbi_family_shotgun:.1%}" for r in ed.itertuples() if r.silva_family not in clean_targets and r.silva_family not in split and r.share_of_ncbi_family_shotgun < N_SHARE]
    if problems:
        status = "uncertain_partition_differs"
    elif not clean_targets:
        status = "shotgun_only"
    elif len(clean_targets) == 1 and clean_targets[0] == nf:
        status = "exact"
    elif len(clean_targets) == 1:
        status = "renamed_one_to_one"
    else:
        status = "many_to_one_summed"
    rows.append(dict(ncbi_family=nf, unit=nf if status in ("exact", "renamed_one_to_one", "many_to_one_summed") else "", status=status,
                     silva_families=";".join(clean_targets), mean_TSS_shotgun=float(wsgfam.get(nf, 0)),
                     mean_TSS_16S_of_silva_families=float(sil.loc[clean_targets, "mean_TSS_16S"].sum()) if clean_targets else 0.0,
                     problems=" | ".join(problems), tolerated_minor_leaks=";".join(leaks)))
NC = pd.DataFrame(rows).set_index("ncbi_family")
# a clean SILVA family whose target NCBI family is uncertain is uncertain too
sil["unit"] = sil.dominant_ncbi_family.map(NC.unit).fillna("")
sil.loc[sil.silva_status != "clean", "unit"] = ""
sil["final_status"] = np.where(sil.unit != "", "in_common_unit",
                               np.where(sil.silva_status == "clean", "target_ncbi_family_uncertain", sil.silva_status))
d = OUT / "crosswalk"; d.mkdir(parents=True, exist_ok=True)
ED.sort_values(["silva_family", "share_of_silva_family_16S"], ascending=[True, False]).to_csv(d / "family_crosswalk_genus_edges.tsv", sep="\t", index=False)
sil.rename_axis("silva_family").sort_values("mean_TSS_16S", ascending=False).to_csv(d / "family_crosswalk_silva_side.tsv", sep="\t")
NC.sort_values("mean_TSS_shotgun", ascending=False).to_csv(d / "family_crosswalk_ncbi_side.tsv", sep="\t")
units = NC[NC.unit != ""]
silva_to_unit = sil[sil.unit != ""].unit.to_dict()
# coverage: share of each technology's mean abundance that lies in common units
cov = dict(silva_mass_in_units=float(sil.loc[sil.unit != "", "mean_TSS_16S"].sum() / sil.mean_TSS_16S.sum()),
           ncbi_mass_in_units=float(wsgfam.reindex(units.index).sum() / wsgfam.sum()),
           silva_mass_uncertain=float(sil.loc[sil.final_status.isin(["split_one_to_many", "target_ncbi_family_uncertain"]), "mean_TSS_16S"].sum() / sil.mean_TSS_16S.sum()),
           silva_mass_no_counterpart=float(sil.loc[sil.final_status == "no_ncbi_counterpart", "mean_TSS_16S"].sum() / sil.mean_TSS_16S.sum()),
           ncbi_mass_uncertain=float(wsgfam.reindex(NC.index[NC.status == "uncertain_partition_differs"]).sum() / wsgfam.sum()),
           n_units=int(len(units)), n_status=NC.status.value_counts().to_dict(), n_silva_status=sil.final_status.value_counts().to_dict())

# ------------------------------------------------------------------ FAMILY merged matrix
U16f = F16.T.loc[id16].T.groupby(F16name.map(silva_to_unit)).sum().T
USGf = FSG.T.loc[idsg].T.groupby(FSGname.map(lambda n: n if n in units.index else np.nan)).sum().T
common = sorted(set(U16f.columns) & set(USGf.columns))
Uf = pd.concat([U16f.reindex(columns=common), USGf.reindex(columns=common)]).fillna(0)
Uf = Uf.loc[SI.index]
zero = Uf.sum(axis=1) == 0
assert not zero.any(), f"{int(zero.sum())} samples without common family counts"
infof = pd.DataFrame({"label": common, "tested": True, "placeholder": False}, index=common)
clr_f, ftab_f = lib.filter_and_clr(Uf, infof)
# family contaminant share from genus composition (both technologies)
g16 = lib.tss(X16g).mean(); g16fam = gi.family.reindex(g16.index)
g16cont = g16[gi.silva_genus.map(lambda g: any(n in CORE_CONT for n in s2n.get(g, g).split(";")) or g in CORE_CONT).values]
s16share = (g16cont.groupby(g16fam.reindex(g16cont.index).map(silva_to_unit)).sum() / g16.groupby(g16fam.map(silva_to_unit)).sum())
gsg = lib.tss(Xsgg).mean(); gsgname = infos.label.reindex(gsg.index); gsgfam = gsgname.map(g2f)
ssgshare = gsg[gsgname.isin(CORE_CONT).values].groupby(gsgfam[gsgname.isin(CORE_CONT)]).sum() / gsg.groupby(gsgfam).sum()
fx = pd.DataFrame(index=common)
fx["silva_families"] = units.silva_families.reindex(fx.index)
fx["crosswalk_status"] = units.status.reindex(fx.index)
fx["contaminant_genus_share_16S"] = s16share.reindex(fx.index).fillna(0)
fx["contaminant_genus_share_shotgun"] = ssgshare.reindex(fx.index).fillna(0)
fx["contaminant_flag"] = np.where((fx.contaminant_genus_share_16S + fx.contaminant_genus_share_shotgun) / 2 >= 0.5, "core", "")
fx["n_16S_studies_detected"] = (U16f.reindex(columns=common).fillna(0) > 0).groupby(SI.Study.reindex(id16).values).any().sum()
fx["n_shotgun_studies_detected"] = (USGf.reindex(columns=common).fillna(0) > 0).groupby(SI.Study.reindex(idsg).values).any().sum()
Sf = meta_for(Uf.index, SI)
ft_f = write_matrix("family", Uf, Sf, clr_f, ftab_f.drop(columns=["label", "tested", "placeholder"]), fx)
summary["family"] = dict(common_units=len(common), panel_units=int(clr_f.shape[1]), samples=int(len(Sf)), coverage=cov,
                         core_contaminant_in_panel=sorted(ft_f.index[ft_f.kept & (ft_f.contaminant_flag == "core")]))

# ================================================================== ORAL 16S (genus + family; 16S only)
ob = base[base.stratum == "oral_16S"].set_index("sample_id")[["Study", "unit_id", "Case"]].copy(); ob["Case"] = ob.Case.astype(int); ob["assay"] = "16S"
Xo, info_o, _ = lib.load_panel("oral_16S", "16S_v6"); Xo = Xo.loc[Xo.index.intersection(ob.index)]
Xo = Xo[Xo.sum(axis=1) > 0]
clr_og, ftab_og = lib.filter_and_clr(Xo, info_o)
Fo = pd.read_csv(M / "oral_16S/16S_v6/taxonomy/family_counts.tsv", sep="\t", index_col=0)
Fo = Fo[Fo.index.str.startswith(("d__Bacteria", "d__Archaea")) & ~Fo.index.str.contains("o__Chloroplast|f__Mitochondria")].T.loc[Xo.index]
info_of = pd.DataFrame({"label": [f.split(";")[-1][3:] or f"unassigned_family({f.split(';')[-2][3:]})" for f in Fo.columns]}, index=Fo.columns)
info_of["tested"] = ~Fo.columns.str.endswith(";f__"); info_of["placeholder"] = ~info_of.tested
clr_of, ftab_of = lib.filter_and_clr(Fo, info_of)
So = ob.loc[Xo.index].copy(); t = TM.reindex(So.index)
So["technology"] = "16S"; So["group"] = np.where(So.Case == 1, "Alcohol", "Health"); So["severity_tier"] = t.tier.fillna("")
for lev, X_, c_, f_ in [("genus", Xo, clr_og, ftab_og), ("family", Fo, clr_of, ftab_of)]:
    dd = OUT / "oral" / lev / "matrix"; dd.mkdir(parents=True, exist_ok=True)
    X_.to_csv(dd / "counts.tsv.gz", sep="\t", compression="gzip"); lib.tss(X_).to_csv(dd / "tss.tsv.gz", sep="\t", compression="gzip")
    c_.to_csv(dd / "clr_panel.tsv.gz", sep="\t", compression="gzip"); f_.to_csv(dd / "feature_table.tsv", sep="\t"); So.to_csv(dd / "sample_metadata.tsv", sep="\t")
summary["oral"] = dict(samples=int(len(So)), genus_panel=int(clr_og.shape[1]), family_panel=int(clr_of.shape[1]),
                       studies=So.groupby("Study").Case.agg(["size", "sum"]).astype(int).to_dict("index"))
summary["rules"] = dict(S_SHARE=S_SHARE, N_SHARE=N_SHARE, prevalence_min=lib.PREV_MIN, mean_TSS_min=lib.MEAN_TSS_MIN, pseudocount=lib.EPS,
                        family_contaminant_rule=">=50% of mean relative abundance from core contaminant genera (average of 16S and shotgun)")
plib.write_json(OUT / "build_summary.json", summary)
print(json.dumps(summary, indent=1, default=str))
print(NC[NC.unit != ""][["status", "silva_families", "mean_TSS_shotgun", "mean_TSS_16S_of_silva_families"]].sort_values("mean_TSS_shotgun", ascending=False).round(4).head(60).to_string())
print(NC[NC.status == "uncertain_partition_differs"][["silva_families", "mean_TSS_shotgun", "problems"]].sort_values("mean_TSS_shotgun", ascending=False).round(4).to_string())

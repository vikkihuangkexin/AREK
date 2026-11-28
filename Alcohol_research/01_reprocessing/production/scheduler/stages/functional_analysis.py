#!/usr/bin/env python3
"""Functional downstream analysis per study.

16S: PICRUSt2 STEP05 tables are produced by 03A inside the picrust2 stage;
     here they are verified (KO/EC/MetaCyc abundance, differential when a valid
     group exists, contribution / correlation links).
Shotgun: HUMAnN merged tables are analysed with the 03A functions
     (differential_analysis, correlation_links, plot_top_bar) imported from
     Scripts/analysis/03A_run_picrust2_functional_16s_with_links.py, using the
     same STEP05 naming with a HUMANN tag, plus genus-level contributions from
     the stratified pathway table. PICRUSt2 and HUMAnN results are never pooled.
"""
import importlib.util, json
import pandas as pd
from _common import *

a = args()
t, p, deps = task(a.task_id)
study, assay = a.study, p.get("assay")
fdir = ANALYSIS / "01_results" / study / "Functional"
tab, png, pdf = fdir / "tables", fdir / "figures_png", fdir / "figures_pdf"
for d in (tab, png, pdf):
    d.mkdir(parents=True, exist_ok=True)

if assay == "16S":
    pic = [v for k, v in deps.items() if k.startswith("picrust2:")][0]
    if pic["status"] not in ("success", "reused"):
        if pic["status"] == "blocked":
            block(str(pic["reason"])[:300])
        finish("failed", f"picrust2 not successful ({pic['status']})")
    have = {k: any(tab.glob(f"STEP05_METABOLIC_PICRUST2_{k}__{study}__functional_abundance_annotated_percent.tsv")) for k in ("KO", "EC", "MetaCyc_pathway")}
    diff = any(tab.glob(f"STEP05_METABOLIC_PICRUST2_*__{study}__differential_by_metadata_group.tsv"))
    links = any(tab.glob(f"STEP05_METABOLIC_PICRUST2_*__{study}__*links*.tsv"))
    if not all(have.values()):
        finish("failed", f"STEP05 abundance tables missing: {have}")
    finish("success", f"STEP05 abundance={have}; differential={'yes' if diff else 'no valid group'}; links={'yes' if links else 'no'}")

hm = [v for k, v in deps.items() if k.startswith("humann_merge:")][0]
if hm["status"] not in ("success", "partial"):
    if hm["status"] == "blocked":
        block(str(hm["reason"])[:300])
    finish("failed", f"humann_merge not available ({hm['status']})")
spec = importlib.util.spec_from_file_location("a03", str(SCRIPTS / "analysis/03A_run_picrust2_functional_16s_with_links.py"))
a03 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a03)
mdir = RESULTS / study / "06_humann/merged"
mapf = RUN_DIR / "config/analysis" / f"{study}__reprocess_4603_sample_map.csv"
meta = pd.read_csv(mapf, dtype=str) if mapf.exists() else pd.DataFrame(columns=["Run", "Clean group"])
meta["_sample_id"] = meta["Run"]
genus_tbl = ANALYSIS / "00_standardized_inputs" / study / "taxonomy_tables" / "Genus.tsv"
files = {"MetaCyc_pathway": mdir / f"{study}_pathabundance_relab_unstratified.tsv",
         "KO": mdir / f"{study}_KO_cpm_unstratified.tsv", "EC": mdir / f"{study}_EC_cpm_unstratified.tsv"}
summary = {}
for ft, f in files.items():
    if not f.exists():
        summary[ft] = "missing"; continue
    df = pd.read_csv(f, sep="\t", dtype=str)
    df = df.rename(columns={df.columns[0]: "feature_id"})
    df.columns = [c.replace("_Abundance-RPKs", "").replace("_Abundance-CPM", "").replace("_Abundance-RELAB", "").replace("_Abundance", "") for c in df.columns]
    df = df[~df.feature_id.isin(["UNMAPPED", "UNINTEGRATED", "UNGROUPED"])]
    df = a03.normalize_to_percent(df, "feature_id")
    df.insert(0, "feature_type", ft)
    df.insert(2, "feature_name", df.feature_id.str.split(":", n=1).str[-1].str.strip())
    df.insert(3, "feature_label", df.feature_id)
    pre = f"STEP05_METABOLIC_HUMANN_{ft}__{study}"
    a03.write_tsv(df, tab / f"{pre}__functional_abundance_annotated_percent.tsv")
    gcol = "Clean group" if meta["Clean group"].nunique() >= 2 else None
    diff = a03.differential_analysis(df, meta, gcol, 3) if gcol else pd.DataFrame()
    if not diff.empty:
        a03.write_tsv(diff, tab / f"{pre}__differential_by_metadata_group.tsv")
        vc = next((c for c in ("effect_size", "log2_fold_change", "rank_biserial") if c in diff.columns), None)
        if vc:
            a03.plot_top_bar(diff, vc, "feature_label", f"{study} HUMAnN {ft}", png / f"{pre}__top_differential_effect.png", pdf / f"{pre}__top_differential_effect.pdf")
    links = a03.correlation_links(df, genus_tbl, ft)
    if not links.empty:
        a03.write_tsv(links, tab / f"{pre}__microbe_function_correlation_links.tsv")
    summary[ft] = f"features={len(df)}; differential={'yes' if not diff.empty else 'not eligible (single group or too few)'}; links={len(links)}"
st = mdir / f"{study}_pathabundance_relab_stratified.tsv"
if st.exists():
    s = pd.read_csv(st, sep="\t")
    s = s.rename(columns={s.columns[0]: "row"})
    s[["pathway", "taxon"]] = s.row.str.split("|", n=1, expand=True)
    s["genus"] = s.taxon.str.extract(r"g__([^.]+)")[0].fillna(s.taxon)
    cols = [c for c in s.columns if c not in ("row", "pathway", "taxon", "genus")]
    contrib = s.groupby(["pathway", "genus"])[cols].sum().reset_index()
    contrib.columns = [c.replace("_Abundance-RELAB", "").replace("_Abundance", "") for c in contrib.columns]
    a03.write_tsv(contrib, tab / f"STEP05_METABOLIC_HUMANN_MetaCyc_pathway__{study}__genus_contribution_relab.tsv")
    summary["contribution"] = f"{len(contrib)} pathway-genus rows"
finish("success" if all(v != "missing" for k, v in summary.items() if k in files) else "partial", json.dumps(summary)[:900])

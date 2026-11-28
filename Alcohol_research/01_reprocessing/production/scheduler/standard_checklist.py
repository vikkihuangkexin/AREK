#!/usr/bin/env python3
"""Evaluate every server-side study against the standard result checklist.

Templates: 16S = Analysis_v3/01_results/PRJNA255332 (most complete 16S study,
incl. Functional/ PICRUSt2 STEP05); shotgun = Results/PRJNA613834 layout plus
Analysis_v3/01_results/PRJNA613834. Each item is: present / missing /
not_applicable (with reason) / blocked (with reason). Only file metadata are
read (no FASTQ scanning). Output: standard_results/<Study>.tsv and SUMMARY.tsv.
"""
import json, os, sqlite3
from pathlib import Path
import pandas as pd

RUN_DIR = Path(os.environ.get("ALC_RUN_DIR", "${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"))
RES = Path("${ALCOHOL_ROOT}/Results")
A3 = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
RANKS = {"Species": "", "Genus": "genus-", "Family": "family-", "Order": "order-", "Class": "class-", "Phylum": "phylum-"}


def any_glob(d, pat):
    d = Path(d)
    return d.exists() and any(d.glob(pat))


def main():
    con = sqlite3.connect(f"file:{RUN_DIR / 'state/state.sqlite'}?mode=ro", uri=True)
    tasks = pd.read_sql("SELECT task_id, stage, study, sample_id, status, reason FROM tasks", con)
    plan = pd.read_csv(RUN_DIR / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    plan = plan[plan.planned_owner == "Server"]
    out = RUN_DIR / "standard_results"; out.mkdir(exist_ok=True)
    summary = []
    for study, g in plan.groupby("Study"):
        assay = g.assay.iloc[0]
        T = tasks[tasks.study == study]
        st = lambda stage: (T[(T.stage == stage) & (T.sample_id.fillna("") == "")].status.tolist() or ["NA"])[0]
        rs = lambda stage: (T[(T.stage == stage) & (T.sample_id.fillna("") == "")].reason.tolist() or [""])[0]
        reuse = RUN_DIR / "audit/analysis_reuse" / f"{study}.json"
        info = json.loads(reuse.read_text()) if reuse.exists() else {}
        mode = info.get("mode", "comparison" if g.group.nunique() > 1 else "single_group")
        datasets = [study] + ([d.name for d in A3.glob(f"{study}_*") if d.is_dir()] if g.body.nunique() > 1 else [])
        items = []

        def add(section, item, cond, reason_missing="", na=None, blocked=None):
            if blocked:
                items.append((section, item, "blocked", blocked))
            elif na:
                items.append((section, item, "not_applicable", na))
            else:
                items.append((section, item, "present" if cond else "missing", "" if cond else reason_missing))

        r = RES / study
        if study == "PRJEB18041":  # user decision 2026-11-06
            na = "not applicable for reprocessing: SOLiD colour-space, no conversion (user decision 2026-11-06)"
            for it in ("sample/run map", "per-run read processing", "host depletion", "Kraken2/Bracken per-rank counts", "HUMAnN"):
                add("1_input_qc" if it != "HUMAnN" else "5_functional", it, False, na=na)
            add("1_input_qc", "per-run colour-space audit", (RUN_DIR / "audit/PRJEB18041_colorspace/per_run_read_space.tsv").exists(), "missing")
            add("2_taxonomy", "external author MetaPhlAn2 classification with provenance",
                (r / "04_export_external_author_MP2/PROVENANCE.json").exists(), "missing")
            add("2_taxonomy", "full external genus/family profile (not only 13-genus candidate subset)", False,
                blocked="full author MetaPhlAn2 profile not on server/M1 package")
            add("3_diversity", "per-study diversity/association analysis", False, blocked="requires full external profile")
            df = pd.DataFrame(items, columns=["section", "item", "status", "reason"]); df.insert(0, "Study", study)
            df.to_csv(out / f"{study}.tsv", sep="\t", index=False)
            c = df.status.value_counts().to_dict()
            summary.append({"Study": study, "assay": assay, "specimens": len(g), "items": len(df),
                            **{k: c.get(k, 0) for k in ("present", "missing", "not_applicable", "blocked")}, "standard_complete": False})
            continue
        if assay == "shotgun":
            blk = "colour-space input; no validated route" if study == "PRJEB18041" else None
            add("1_input_qc", "sample/run map (specimen_run_map.tsv)", (r / "00_manifest/specimen_run_map.tsv").exists(), "study merge pending", blocked=blk)
            add("1_input_qc", "per-run read processing stats (run_info)", any_glob(r / "00_manifest/run_info", "*.run_info.tsv"), "no run completed", blocked=blk)
            add("1_input_qc", "fastp QC reports", any_glob(r / "02_qc_host_removed/reports", "*.fastp.json"), "no run completed", blocked=blk)
            add("1_input_qc", "host-depletion statistics", any_glob(r / "logs", "*.bowtie2_host.log"), "no run completed", blocked=blk)
            add("1_input_qc", "classification coverage + denominators (denominators.tsv)", (r / "04_export/denominators.tsv").exists(), "study merge pending", blocked=blk)
            add("1_input_qc", "specimen status incl. failures (specimen_status.tsv)", (r / "00_manifest/specimen_status.tsv").exists(), "study merge pending", blocked=blk)
            for rk, stem in RANKS.items():
                add("2_taxonomy", f"{rk} full estimated counts", (r / f"04_export/{stem}feature-table.tsv").exists() and (r / "04_export/REPROCESS_4603_MERGE.json").exists(), "study merge pending", blocked=blk)
                add("2_taxonomy", f"{rk} TSS table", (r / f"04_export/{stem}feature-table-TSS.tsv").exists(), "study merge pending", blocked=blk)
            add("2_taxonomy", "taxonomy lineage tables", (r / "05_taxonomy/genus-taxonomy.tsv").exists(), "study merge pending", blocked=blk)
            add("5_functional", "HUMAnN per-specimen genefamilies/pathabundance/pathcoverage", any_glob(r / "06_humann/per_sample", "*_pathabundance.tsv"), "HUMAnN pending (database download / queue)", blocked=blk)
            add("5_functional", "HUMAnN merged + normalized (CPM/relab, stratified/unstratified)", any_glob(r / "06_humann/merged", "*cpm*"), "humann_merge pending", blocked=blk)
            add("5_functional", "functional group comparison / association tables", any_glob(A3 / study / "Functional/tables", "STEP05_*HUMANN*"), "functional_analysis pending", blocked=blk)
        else:
            blk_f = "Ion Torrent multi-region policy unresolved (joint with Biomni PRJNA575744)" if study == "PRJNA634528" else None
            mp = (r / "00_manifest/manifest.tsv").exists() or (r / "00_manifest/specimen_run_map_reprocess_4603.tsv").exists()
            add("1_input_qc", "sample/run map", mp, "manifest missing")
            add("1_input_qc", "read processing summaries (demux qzv)", any_glob(r / "02_demux", "*.qzv"), "16S re-processing pending")
            add("1_input_qc", "host-depletion statistics", False, na="16S amplicon: host depletion not part of the route")
            add("2_taxonomy", "sequence-level OTU97 table (unfiltered)", (r / "04_export/feature-table.tsv").exists(), "missing")
            add("2_taxonomy", "representative sequences FASTA", (r / "04_export/rep-seqs.fasta").exists(), "missing")
            add("2_taxonomy", "taxonomy (SILVA 138-99)", (r / "05_taxonomy/taxonomy.tsv").exists(), "missing")
            pic = A3 / study / "Functional/external_tools/picrust2_out"
            add("5_functional", "PICRUSt2 KO/EC/MetaCyc unstratified", (pic / "pathways_out/path_abun_unstrat.tsv.gz").exists() and st("picrust2") in ("success", "reused"),
                f"picrust2 status={st('picrust2')}", blocked=blk_f)
            add("5_functional", "PICRUSt2 per-sequence contributions (contrib)", (pic / "KO_metagenome_out/pred_metagenome_contrib.tsv.gz").exists() and st("picrust2") in ("success", "reused"),
                f"picrust2 status={st('picrust2')}", blocked=blk_f)
            add("5_functional", "NSTI + input abundance coverage", any_glob(A3 / study / "Functional/tables", "*input_coverage_and_NSTI.tsv"), f"picrust2 status={st('picrust2')}", blocked=blk_f)
            add("5_functional", "STEP05 functional differential / microbe-function links", any_glob(A3 / study / "Functional/tables", "STEP05_METABOLIC_PICRUST2_KO__*differential*"),
                f"picrust2 status={st('picrust2')}", blocked=blk_f)
        # analysis items (both assays), per dataset
        blk_a = "colour-space input; no validated route" if study == "PRJEB18041" else None
        for ds in datasets if len(datasets) == 1 else datasets[1:]:
            for lv in ("Genus", "Family", "Species", "Order", "Class", "Phylum"):
                d = A3 / ds / lv
                req = lv in ("Genus", "Family")
                skipped = any_glob(d, "STEP99_SKIPPED*")
                if skipped and not req:
                    add("3_diversity", f"{ds} {lv} analysis", False, na="existing script skipped level (too few taxa/samples)")
                    continue
                add("2_taxonomy", f"{ds} {lv} filtered table for downstream (STEP00_INPUT)", any_glob(d / "tables", "STEP00_INPUT__*"), "analysis pending", blocked=blk_a)
                add("3_diversity", f"{ds} {lv} alpha diversity", any_glob(d / "tables", "STEP01_DIVERSITY_ALPHA__*sample_values.tsv"), "analysis pending", blocked=blk_a)
                add("3_diversity", f"{ds} {lv} beta diversity (PERMANOVA/betadisper)", any_glob(d / "tables", "STEP01_DIVERSITY_BETA__*"), "analysis pending", blocked=blk_a)
                if lv == "Genus" or True:
                    pass
                add("3_diversity", f"{ds} {lv} gamma diversity", any_glob(d / "tables", "STEP01_DIVERSITY_GAMMA*"), "analysis pending", blocked=blk_a)
                if lv != "Genus":
                    continue
                s99 = {}
                f99 = d / "tables" / f"STEP99_STATUS__{ds}__{lv}.tsv"
                if f99.exists():
                    s99 = pd.read_csv(f99, sep="\t", dtype=str).iloc[0].to_dict()

                def na99(col, default=None):
                    v = str(s99.get(col, ""))
                    return f"existing script: {col}={v}" if v and v != "done" and v != "nan" else default
                cmp_na = None if mode == "comparison" or g.group.nunique() > 1 else f"single group in roster ({g.group.iloc[0]}); no valid contrast"
                cmp_na = cmp_na or na99("differential_comparison")
                add("4_association", f"{ds} differential abundance (STEP02)", any_glob(d / "tables", "STEP02_DIFFERENTIAL__*all_taxa.tsv"), "analysis pending/none eligible", na=cmp_na, blocked=blk_a)
                add("4_association", f"{ds} alcohol/exposure regression (STEP03)", (any_glob(d / "tables", "STEP03_ALCOHOL_REGRESSION__*") or any_glob(d / "tables", "STEP03_WITHIN_COHORT_ASSOCIATION__*")), "analysis pending/none eligible",
                    na=(None if mode != "other_association_only" else "Health-only reference: no alcohol exposure variable") or na99("alcohol_or_within_cohort_regression"), blocked=blk_a)
                add("4_association", f"{ds} other clinical variable association (STEP03_OTHER)", any_glob(d / "tables", "STEP03_OTHER_METADATA_ASSOCIATION__*"), "no eligible covariate or pending", na=na99("other_metadata_association"), blocked=blk_a)
                add("4_association", f"{ds} correlation (STEP04)", any_glob(d / "tables", "STEP04_CORRELATION__*"), "no eligible continuous variable or pending", na=na99("correlation"), blocked=blk_a)
                add("4_association", f"{ds} pairwise metadata interaction (02B)", any_glob(d / "tables", "STEP03_PAIRWISE_METADATA_INTERACTION__*__*interaction*") or any_glob(d / "tables", "STEP03_PAIRWISE_METADATA_INTERACTION__*all*"), "02B pending",
                    na="02B ran: no eligible metadata pair" if any_glob(d / "tables", "STEP03_PAIRWISE_METADATA_INTERACTION__*NUMERIC_VARIABLES_DETECTED*") else None, blocked=blk_a)
                add("4_association", f"{ds} figures PNG+PDF", any_glob(d / "figures_png", "*.png") and any_glob(d / "figures_pdf", "*.pdf"), "analysis pending", blocked=blk_a)
        df = pd.DataFrame(items, columns=["section", "item", "status", "reason"])
        df.insert(0, "Study", study)
        df.to_csv(out / f"{study}.tsv", sep="\t", index=False)
        c = df.status.value_counts().to_dict()
        complete = c.get("missing", 0) == 0 and c.get("blocked", 0) == 0
        summary.append({"Study": study, "assay": assay, "specimens": len(g), "items": len(df), **{k: c.get(k, 0) for k in ("present", "missing", "not_applicable", "blocked")},
                        "standard_complete": complete})
    pd.DataFrame(summary).to_csv(out / "SUMMARY.tsv", sep="\t", index=False)
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == "__main__":
    main()

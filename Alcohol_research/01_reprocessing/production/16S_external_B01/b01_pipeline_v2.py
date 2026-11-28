#!/usr/bin/env python3
"""B01 16S pipeline on this server (user decision 2026-11-09), plus the PRJNA634528 multi-region rule.

Datasets (one at a time, at most 12 threads, so shotgun preprocessing keeps its capacity):
  plain     PRJDB4064, PRJNA690835: same route as S01 (v5 and v6 tables, taxonomy analysis, PICRUSt2 on v5).
  regional  PRJNA575744 and PRJNA634528 per amplicon, as flat datasets <Study>_<Region> (V4 V3 V6_7 V2 V8 V9). Reads were split by
            b01_region_assign.py; each region is clustered, annotated and analysed alone.
Multi-region rule: region_used is V4; if V4 has < 5,000 reads after v6 QC then V3, then V6-7; otherwise low_depth.
The study-level primary analysis (<Study>) combines, per sample, the taxon counts of its region_used. OTUs are never merged across regions.

Version 2 (2026-11-10): representative sequences exported after v5; standardization runs in a staging root so the shared summary stays untouched;
no comparative analysis (user decision: data processing only until the full-cohort merge).
Usage: b01_pipeline_v2.py plain [study ...] | regional
Every finished step leaves audit/B01/pipeline/<dataset>/<step>.done, so a restart continues where it stopped.
"""
import gzip, hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

ROOT = Path("${ALCOHOL_ROOT}")
RUN = ROOT / "Results/RUN_Alcohol_4603_Server_20261106"
RES = ROOT / "Results"; RAWH = ROOT / "rawdata/human"; A3 = ROOT / "Analysis_v3"; SCR = ROOT / "Scripts"
PIPE = RUN / "audit/B01/pipeline"; STATUS = RUN / "state/b01_pipeline_status.json"
ENV = "${CONDA_ROOT}/envs"; PY = f"{ENV}/alcohol/bin/python3"; VS = f"{ENV}/alcohol/bin/vsearch"
CONDA = "${CONDA_ROOT}/etc/profile.d/conda.sh"
SPLIT_LOG = RUN / "audit/B01/regions/run_split.log"
PLAIN = ["PRJDB4064", "PRJNA690835"]
REGIONAL = ["PRJNA634528", "PRJNA575744"]
RULE_REGIONS = ["V4", "V3", "V6_7"]; OTHER_REGIONS = ["V2", "V8", "V9"]
MIN_REGION_READS = 5000; MIN_TOTAL = 10
PIC_RULE = "roster_subset_then_total_ge10_v20261108"
LEVELS = ["Species", "Genus", "Family", "Order", "Class", "Phylum"]
TS = datetime.now(timezone.utc).strftime("%Y%m%d")


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def set_status(ds, step, state, note=""):
    d = json.loads(STATUS.read_text()) if STATUS.exists() else {}
    d.setdefault(ds, {})[step] = dict(state=state, note=str(note)[:400], utc=now())
    tmp = STATUS.with_suffix(".tmp"); tmp.write_text(json.dumps(d, indent=1)); tmp.replace(STATUS)


def plan():
    return pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)


def roster(study):
    return plan().query("Study == @study")


def runs_of(study):
    return sorted({x for v in roster(study).run_accessions.dropna() for x in v.split(";") if x})


def sh(cmd, logf=None):
    if logf:
        with open(logf, "a") as h:
            h.write(f"\n[{now()}] {cmd}\n"); h.flush()
            return subprocess.call(cmd, shell=True, executable="/bin/bash", stdout=h, stderr=subprocess.STDOUT)
    return subprocess.call(cmd, shell=True, executable="/bin/bash")


def step(ds, name, fn):
    """Run one step once; failures are recorded and stop this dataset only."""
    d = PIPE / ds; d.mkdir(parents=True, exist_ok=True)
    mark = d / f"{name}.done"
    if mark.exists():
        return True
    set_status(ds, name, "running")
    log(f"{ds}: {name} start")
    t0 = time.time()
    try:
        note = fn() or ""
    except Exception as e:  # recorded, reported by the monitor; other datasets continue
        set_status(ds, name, "failed", e)
        log(f"{ds}: {name} FAILED: {e}")
        return False
    mark.write_text(json.dumps(dict(utc=now(), seconds=round(time.time() - t0), note=note)))
    set_status(ds, name, "success", note)
    log(f"{ds}: {name} done in {time.time() - t0:.0f} s {note}")
    return True


# ------------------------------------------------------------------ inputs
def merge_rate(r1, r2, extra=""):
    p = subprocess.run(f"{VS} --fastq_mergepairs <(zcat {r1} | head -20000) --reverse <(zcat {r2} | head -20000) --fastqout /dev/null --threads 2 {extra}",
                       shell=True, executable="/bin/bash", capture_output=True, text=True)
    tot = mer = None
    for line in p.stderr.splitlines():
        line = line.strip()
        if line.endswith("Pairs"):
            tot = int(line.split()[0])
        if " Merged (" in line:
            mer = int(line.split()[0])
    return mer / tot if tot and mer is not None else None


def stage_plain(study):
    """Choose the v5 route as the S01 stage does (median merge rate) and stage FASTQ symlinks."""
    src = RAWH / study / "fastq_reprocess_4603_download"; dst = RAWH / study / "fastq"
    runs = runs_of(study)
    pe = {r: (src / f"{r}_1.fastq.gz", src / f"{r}_2.fastq.gz") for r in runs if (src / f"{r}_1.fastq.gz").exists()}
    mode, extra, med, med_st = "single_end", "", None, None
    if pe:
        if len(pe) != len(runs):
            raise RuntimeError("mixed layouts")
        v = [merge_rate(*x) for x in pe.values()]
        w = [merge_rate(*x, "--fastq_allowmergestagger") for x in pe.values()]
        v = sorted(x for x in v if x is not None); w = sorted(x for x in w if x is not None)
        med, med_st = v[len(v) // 2], w[len(w) // 2]
        if med >= 0.5:
            mode = "paired_merge"
        elif med_st >= 0.5:
            mode, extra = "paired_merge_allow_stagger", "--p-allowmergestagger"
        else:
            mode = "R1_single_end"
    if dst.exists():
        shutil.rmtree(dst) if all(x.is_symlink() for x in dst.iterdir()) else sys.exit(f"{dst} has real files")
    dst.mkdir(parents=True)
    for r in runs:
        if mode.startswith("paired"):
            for f in pe[r]:
                (dst / f.name).symlink_to(f)
        else:
            (dst / f"{r}.fastq.gz").symlink_to(pe[r][0] if pe else src / f"{r}.fastq.gz")
    (PIPE / study / "route.json").write_text(json.dumps(dict(mode=mode, merge_extra=extra, merge_rate_median=med, merge_rate_stagger_median=med_st, runs=len(runs))))
    return f"mode={mode} median_merge={med}"


def count_gz(p):
    n = 0
    with gzip.open(p, "rt", errors="replace") as h:
        for n, _ in enumerate(h, 1):
            if n >= 4:
                return True
    return False


def stage_region(ds):
    """Files without reads for this amplicon cannot enter QIIME2 import; they are set aside and listed."""
    empty = []
    for sub in ("fastq", "fastq_seq_orient"):
        d = RAWH / ds / sub; e = RAWH / ds / (sub + "_empty")
        for f in sorted(d.glob("*.fastq.gz")):
            if not count_gz(f):
                e.mkdir(exist_ok=True); shutil.move(str(f), str(e / f.name)); empty.append(f.name)
    return f"empty_files={len(set(empty))}"


# ------------------------------------------------------------------ v5, v6
def v5(ds, extra=""):
    tmpd = ROOT / "tmp" / ds; tmpd.mkdir(parents=True, exist_ok=True)
    cmd = (f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && export TMPDIR={tmpd} TMP={tmpd} TEMP={tmpd} && FORCE=1 CLASSIFIER={ROOT}/silva/silva-138-99-nb-classifier.qza "
           f"RAW_ROOT={RAWH} RESULT_ROOT={RES} THREADS=8 PERC_IDENTITY=0.97 MIN_MEDIAN_LEN=100 MERGE_EXTRA_ARGS='{extra}' bash {SCR}/run_qiime2_mate_aware_vsearch_prjna_v5.sh {ds}")
    rc = sh(cmd, PIPE / ds / "v5.log")
    shutil.rmtree(tmpd, ignore_errors=True)
    if rc:
        raise RuntimeError(f"v5 exited {rc}")
    ft = pd.read_csv(RES / ds / "04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
    rec = dict(samples=int(ft.shape[1]), features=int(ft.shape[0]), reads=int(ft.values.sum()), median_reads=float(ft.sum().median()), min_reads=float(ft.sum().min()))
    (RES / ds / "00_manifest/REPROCESS_B01_v5.json").write_text(json.dumps(rec, indent=1))
    return json.dumps(rec)


def v6(ds):
    rc = sh(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && {PY} {SCR}/reprocess_4603/v6_16s/run_v6_16s.py --study {ds} --threads 4", PIPE / ds / "v6.log")
    if rc or not (RES / ds / "16S_v6/V6_DONE").exists():
        raise RuntimeError(f"v6 exited {rc}")
    s = json.loads((RES / ds / "16S_v6/V6_SUMMARY.json").read_text())
    return json.dumps(dict(features=s["features"], samples_in_table=s["samples_in_table"], table_reads=s["table_reads"], reads=s["reads"]))


# ------------------------------------------------------------------ region rule
def region_used(study):
    qc = {}
    for r in RULE_REGIONS + OTHER_REGIONS:
        f = RES / f"{study}_{r}" / "16S_v6/02_qc/per_sample_stats.tsv"
        if f.exists():
            qc[r] = pd.read_csv(f, sep="\t").set_index("sample_id").final_reads
    if not all(r in qc for r in RULE_REGIONS):
        raise RuntimeError("v6 QC tables missing")
    rows = []
    run2sample = {x: s.sample_id for s in roster(study).itertuples() for x in str(s.run_accessions).split(";")}
    for run in runs_of(study):
        c = {r: int(qc[r].get(run, 0)) if r in qc else None for r in RULE_REGIONS + OTHER_REGIONS}
        used = next((r for r in RULE_REGIONS if c[r] >= MIN_REGION_READS), None)
        rows.append(dict(run=run, sample_id=run2sample[run], **{f"qc_reads_{k}": v for k, v in c.items()}, region_used=(used or "NA").replace("_", "-"), qc_flag="" if used else "low_depth"))
    d = pd.DataFrame(rows)
    out = RES / study / "00_manifest"; out.mkdir(parents=True, exist_ok=True)
    d.to_csv(out / "region_used.tsv", sep="\t", index=False)
    return f"region_used={d.region_used.value_counts().to_dict()}"


# ------------------------------------------------------------------ taxonomy analysis
def standardize(ds):
    """Per-level taxon tables with the aggregation that 02 uses when no standardized table exists (run_manifest_microbiome_analysis.core)."""
    sys.path.insert(0, str(SCR / "analysis"))
    import run_manifest_microbiome_analysis as legacy
    feature = legacy.core.read_feature_table(RES / ds / "04_export/feature-table.tsv")
    taxonomy = legacy.core.read_taxonomy(RES / ds / "05_taxonomy/taxonomy.tsv")
    dst = A3 / "00_standardized_inputs" / ds / "taxonomy_tables"; dst.mkdir(parents=True, exist_ok=True)
    for lv in LEVELS:
        legacy.core.aggregate_taxa(feature, taxonomy, lv).reset_index().to_csv(dst / f"{lv}.tsv", sep="\t", index=False)
    (dst.parent / "INPUT_DISCOVERY.json").write_text(json.dumps(dict(dataset=ds, source="B01 v5 feature table and SILVA taxonomy", generated=now()), indent=1))
    return f"levels={len(LEVELS)}"


def repseq(ds):
    """v5 exports the feature table only; PICRUSt2 needs 04_export/rep-seqs.fasta."""
    f = RES / ds / "04_export/rep-seqs.fasta"
    if f.exists():
        return "present"
    tmp = PIPE / ds / "repseq_export"; shutil.rmtree(tmp, ignore_errors=True)
    if sh(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && qiime tools export --input-path {RES / ds}/03_vsearch_otu97/rep-seqs.qza --output-path {tmp}", PIPE / ds / "v5.log"):
        raise RuntimeError("rep-seqs export failed")
    shutil.copy(tmp / "dna-sequences.fasta", f); shutil.rmtree(tmp, ignore_errors=True)
    return "exported"


def main_tables(study):
    """Study-level taxon tables: each sample from its region_used. Regions are joined at taxon level only."""
    u = pd.read_csv(RES / study / "00_manifest/region_used.tsv", sep="\t", dtype=str)
    u = u[u.region_used != "NA"]
    sd = A3 / "00_standardized_inputs" / study / "taxonomy_tables"; sd.mkdir(parents=True, exist_ok=True)
    for lv in LEVELS:
        parts = []
        for reg, g in u.groupby("region_used"):
            t = pd.read_csv(A3 / "00_standardized_inputs" / f"{study}_{reg.replace('-', '_')}" / "taxonomy_tables" / f"{lv}.tsv", sep="\t", index_col=0)
            parts.append(t[[r for r in g.run if r in t.columns]])
        m = pd.concat(parts, axis=1, sort=True).fillna(0)
        m.index.name = "FeatureID"
        m.to_csv(sd / f"{lv}.tsv", sep="\t")
    (A3 / "00_standardized_inputs" / study / "INPUT_DISCOVERY.json").write_text(json.dumps(dict(dataset=study, source="B01: taxon counts by region_used", generated=now(), samples=int(len(u))), indent=1))
    return f"samples={len(u)} regions={u.region_used.value_counts().to_dict()}"


def analyse(ds, study):
    """02 + 02B with a run-local manifest (group = plan group, as the shotgun stage does for studies without a curated entry)."""
    tab = pd.read_csv(A3 / "00_standardized_inputs" / ds / "taxonomy_tables/Genus.tsv", sep="\t", nrows=0)
    have = set(tab.columns[1:])
    rows = []
    for r in roster(study).itertuples():
        for run in str(r.run_accessions).split(";"):
            if run in have:
                rows.append({"Project": ds, "Analysis dataset ID": ds, "Run": run, "BioSample": r.BioSample, "Sample type": r.body, "Pooled plan group": r.group, "Clean group": r.group, "Include": "Yes"})
    mp = pd.DataFrame(rows)
    if mp.empty:
        raise RuntimeError("no roster samples in the standardized table")
    cfg = RUN / "config/analysis"; cfg.mkdir(parents=True, exist_ok=True)
    name = f"{ds}__reprocess_4603_sample_map.csv"; mp.to_csv(cfg / name, index=False)
    g = mp["Clean group"].value_counts()
    mode, ref = ("comparison", "Health") if (g >= 3).sum() >= 2 and "Health" in g.index else ("single_cohort", "")
    mf = cfg / "analysis_manifest_b01.json"
    cur = json.loads(mf.read_text()) if mf.exists() else json.loads((SCR / "analysis/analysis_manifest.json").read_text())
    cur["entries"] = [e for e in cur["entries"] if e.get("analysis_dataset_id") != ds] + [{
        "source_project": study, "analysis_dataset_id": ds, "decision_status": "reprocess_4603_plan_grouping", "study_title": ds, "host_data_type": "Human", "primary_group_description": "Pooled-plan group (Alcohol/Health)",
        "expected_group_levels": "; ".join(f"{k} (n={v})" for k, v in g.items()), "planned_contrasts_text": "Alcohol vs Health" if mode == "comparison" else "", "group_resolver": "map_file", "primary_group_col": "Primary_group",
        "group_column_candidates": [], "value_map": {}, "regex_rules": [], "id_column_candidates": ["Run", "BioSample"], "min_group_size": 3, "map_file": name, "map_filter_col": "Analysis dataset ID", "map_filter_value": ds, "group_col": "Clean group",
        "include_col": "Include", "include_values": ["Yes"], "analysis_mode": mode, "reference_group": ref, "run_qc": True, "run_descriptive_diversity": True, "run_comparative_diversity": mode == "comparison", "run_pairwise": mode == "comparison",
        "run_alcohol_regression": mode == "comparison", "run_within_cohort_association": mode == "single_cohort", "run_other_association": True, "notes": f"B01 reprocess_4603; mode={mode}"}]
    tmp = mf.with_suffix(".tmp"); tmp.write_text(json.dumps(cur, indent=1)); tmp.replace(mf)
    lf = PIPE / ds / "analysis.log"
    rc = sh(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && {PY} {SCR}/analysis/02_run_taxonomy_analysis_from_standardized.py --analysis-root {A3} --manifest {mf} --dataset {ds} --n-perm 999 --boxplot-mode significant --force", lf)
    rc2 = sh(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && {PY} {SCR}/analysis/02B_pairwise_metadata_interaction_regression.py --analysis-root {A3} --dataset {ds}", lf)
    ok = {L: (A3 / "01_results" / ds / L / "STEP99_DONE.json").exists() for L in LEVELS}
    if rc or not ok["Genus"]:
        raise RuntimeError(f"02 exit {rc}; levels {ok}")
    return f"mode={mode} groups={g.to_dict()} levels_done={sum(ok.values())}/6 02B_exit={rc2}"


# ------------------------------------------------------------------ PICRUSt2 (same rule as stages/picrust2.py)
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def picrust2(ds, study):
    fdir = A3 / "01_results" / ds / "Functional"; out = fdir / "external_tools/picrust2_out"; fin = fdir / "external_tools/picrust2_input_filtered"
    lf = PIPE / ds / "picrust2.log"
    tab = pd.read_csv(RES / ds / "04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
    fa = RES / ds / "04_export/rep-seqs.fasta"
    runs = runs_of(study); absent = [r for r in runs if r not in tab.columns]
    sub = tab[[r for r in runs if r in tab.columns]]
    tot = sub.sum(axis=1); keep = tot >= MIN_TOTAL
    filt = sub.loc[keep]; zero = [c for c in filt.columns if filt[c].sum() == 0]; filt = filt.drop(columns=zero); kept = list(filt.columns)
    if filt.empty:
        raise RuntimeError("no features pass the filter")
    fin.mkdir(parents=True, exist_ok=True)
    tsv = fin / "feature-table.filtered.tsv"
    with open(tsv, "w") as h:
        h.write("#OTU ID\t" + "\t".join(kept) + "\n"); filt.astype(int).to_csv(h, sep="\t", header=False)
    fa_out = fin / "rep-seqs.filtered.fasta"; want = set(filt.index); n = 0; cur = False
    with open(fa) as src, open(fa_out, "w") as dst:
        for line in src:
            if line.startswith(">"):
                cur = line[1:].split()[0] in want; n += cur
            if cur:
                dst.write(line)
    if n != len(want):
        raise RuntimeError(f"rep-seqs lacks {len(want) - n} features")
    biom = fin / "feature-table.filtered.biom"; biom.unlink(missing_ok=True)
    if sh(f"source {CONDA} && conda activate picrust2 && export PYTHONNOUSERSITE=1 && biom convert -i {tsv} -o {biom} --to-hdf5 --table-type='OTU table'", lf):
        raise RuntimeError("biom convert failed")
    rep = dict(rule=PIC_RULE, min_total_count=MIN_TOTAL, roster_runs=len(runs), absent_from_table=absent, zero_after_filter=zero, runs_passed=len(kept), features_nonzero=int((tot > 0).sum()), features_after_filter=int(keep.sum()),
               roster_reads=int(tot.sum()), reads_after_filter=int(tot[keep].sum()), filtered_table_sha256=sha256(tsv), filtered_fasta_sha256=sha256(fa_out), created_utc=now())
    (fin / "FILTER_REPORT.json").write_text(json.dumps(rep, indent=1))
    sm = pd.read_csv(A3 / "00_run_manifest/AREK_STANDARDIZED_INPUTS_SUMMARY.tsv", sep="\t", dtype=str).fillna("")
    dc = "dataset" if "dataset" in sm.columns else sm.columns[0]
    if not sm[dc].eq(ds).any():
        sm = pd.concat([sm, pd.DataFrame([{dc: ds}])], ignore_index=True).fillna("")
    for c, v in (("feature_table_path", biom), ("repseq_path", fa_out)):
        if c not in sm.columns:
            sm[c] = ""
        sm.loc[sm[dc].eq(ds), c] = str(v)
    sf = fin / "03A_summary_override.tsv"; sm.to_csv(sf, sep="\t", index=False)
    a03 = f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && {PY} {SCR}/analysis/03A_run_picrust2_functional_16s_with_links.py --dataset {ds} --run-picrust2 --threads 8 --summary {sf}"
    rc = sh(a03, lf)
    pw = out / "pathways_out/path_abun_unstrat.tsv.gz"; contrib = out / "EC_metagenome_out/pred_metagenome_contrib.tsv.gz"; note = "direct"
    if not pw.exists() and contrib.exists():   # very large EC contrib table: pathway step in sample batches (picrust2_split_pathways.py)
        wd = PIPE / ds / "split_pathways"; dest = wd / "pathways_out"
        if sh(f"{sys.executable} {SCR}/reprocess_4603/picrust2_split_pathways.py --picrust2-out {out} --dest {dest} --workdir {wd} --batch-size 10 --workers 4 --proc 2", lf):
            raise RuntimeError("split pathway run failed")
        (out / "pathways_out").mkdir(exist_ok=True)
        for f in ("path_abun_unstrat.tsv.gz", "path_abun_contrib.tsv.gz", "SPLIT_PATHWAYS_PROVENANCE.json"):
            shutil.copy(dest / f, out / "pathways_out" / f)
        (out / "PICRUST2_RUN_DONE.flag").write_text("done\n"); note = "split_pathways"
        rc = sh(a03, lf)
    files = [out / "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz", out / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", pw]
    if rc or not all(f.exists() for f in files):
        raise RuntimeError(f"03A exit {rc}; outputs {[f.exists() for f in files]}")
    for f in files:
        with gzip.open(f, "rt") as h:
            missing = set(kept) - set(h.readline().rstrip("\n").split("\t")[1:])
        if missing:
            raise RuntimeError(f"{len(missing)} runs absent from {f.name}")
    (out / "REPROCESS_4603_INPUT_SIGNATURE.json").write_text(json.dumps(dict(rule=PIC_RULE, filtered_table_sha256=rep["filtered_table_sha256"], filtered_fasta_sha256=rep["filtered_fasta_sha256"])))
    return f"route={note} runs={len(kept)}/{len(runs)} features={rep['features_nonzero']}->{rep['features_after_filter']}"


# ------------------------------------------------------------------ flows
def plain_flow(study):
    if not step(study, "stage", lambda: stage_plain(study)):
        return
    extra = json.loads((PIPE / study / "route.json").read_text())["merge_extra"]
    if step(study, "v5", lambda: v5(study, extra)):
        step(study, "v6", lambda: v6(study))
        if step(study, "repseq", lambda: repseq(study)) and step(study, "standardize", lambda: standardize(study)):
            step(study, "picrust2", lambda: picrust2(study, study))


def wait_split():
    while "FINISHED_exit=0" not in (SPLIT_LOG.read_text() if SPLIT_LOG.exists() else ""):
        if "FINISHED_exit=" in SPLIT_LOG.read_text():
            sys.exit("region split failed; see run_split.log")
        time.sleep(60)


def regional_flow():
    wait_split()
    for study in REGIONAL:
        ok = True
        for r in RULE_REGIONS:
            ds = f"{study}_{r}"
            ok &= step(ds, "stage", lambda: stage_region(ds)) and step(ds, "v5", lambda: v5(ds))
            ok &= step(ds, "v6", lambda: v6(ds))
        if not ok or not step(study, "region_used", lambda: region_used(study)):
            continue
        for r in OTHER_REGIONS:
            ds = f"{study}_{r}"
            if step(ds, "stage", lambda: stage_region(ds)) and step(ds, "v5", lambda: v5(ds)):
                step(ds, "v6", lambda: v6(ds))
        for r in RULE_REGIONS + OTHER_REGIONS:
            ds = f"{study}_{r}"
            if (RES / ds / "04_export/feature-table.tsv").exists() and step(ds, "repseq", lambda: repseq(ds)):
                step(ds, "standardize", lambda: standardize(ds))
        step(study, "main_tables", lambda: main_tables(study))
    for study in REGIONAL:   # V4 first: it carries the primary analysis
        for r in RULE_REGIONS + OTHER_REGIONS:
            ds = f"{study}_{r}"
            if (PIPE / ds / "standardize.done").exists():
                step(ds, "picrust2", lambda: picrust2(ds, study))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "plain":
        for s in (sys.argv[2:] or PLAIN):
            plain_flow(s)
    elif what == "regional":
        regional_flow()
    log("pipeline end")

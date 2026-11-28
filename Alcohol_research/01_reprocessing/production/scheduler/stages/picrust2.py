#!/usr/bin/env python3
"""Run/repair PICRUSt2 for one 16S study through the existing project entry
Scripts/analysis/03A_run_picrust2_functional_16s_with_links.py.

* Source: Results/<Study>/04_export/feature-table.tsv + rep-seqs.fasta (full OTU97 table).
* Input rule (user decision 2026-11-08, applied to every study): first keep only the
  roster runs (planned_owner=Server; identity-reviewed run map where present), then drop
  features whose total count over those runs is < MIN_TOTAL (10). Runs left with zero reads
  are dropped and listed. Filtered BIOM/FASTA and FILTER_REPORT.json are written to
  Analysis_v3/01_results/<Study>/Functional/external_tools/picrust2_input_filtered/ and
  passed to 03A through a per-task summary file (published inputs are not modified).
* An existing picrust2_out produced from different inputs (signature mismatch) or lacking
  complete KO/EC/pathway outputs for every retained run is archived (never deleted) and
  PICRUSt2 is re-run.
* After the run, validates sample support and writes input-coverage tables
  (roster reads, reads retained by the filter, reads retained by PICRUSt2, NSTI).
"""
import gzip, hashlib, json, shutil, subprocess
import pandas as pd
from _common import *

RULE_VERSION = "roster_subset_then_total_ge10_v20261108"
MIN_TOTAL = 10

a = args()
t, p, deps = task(a.task_id)
study = a.study
threads = os.environ.get("STAGE_THREADS", "8")
plan = pd.read_csv(RUN_DIR / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
runs = sorted({r for x in plan[(plan.Study == study) & (plan.planned_owner == "Server")].run_accessions.dropna() for r in x.split(";")})
_map = RESULTS / study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
if _map.exists():  # identity-reviewed run selection (e.g. PRJNA525701)
    runs = sorted({r for x in pd.read_csv(_map, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r})
fdir = ANALYSIS / "01_results" / study / "Functional"
out = fdir / "external_tools" / "picrust2_out"
fin = fdir / "external_tools" / "picrust2_input_filtered"
ft = RESULTS / study / "04_export/feature-table.tsv"
fa = RESULTS / study / "04_export/rep-seqs.fasta"
if not ft.exists() or not fa.exists():
    block(f"sequence-level inputs missing: {ft} / {fa}")
files = {"KO": out / "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
         "EC": out / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz",
         "PW": out / "pathways_out/path_abun_unstrat.tsv.gz"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


# ----- 1. roster subset + low-abundance filter
tab = pd.read_csv(ft, sep="\t", skiprows=1, index_col=0)
absent = [r for r in runs if r not in tab.columns]
sub = tab[[r for r in runs if r in tab.columns]]
tot = sub.sum(axis=1)
keep = tot >= MIN_TOTAL
filt = sub.loc[keep]
zero_runs = [c for c in filt.columns if filt[c].sum() == 0]
filt = filt.drop(columns=zero_runs)
kept_runs = list(filt.columns)
if not kept_runs or filt.empty:
    block(f"no roster run retains reads after the filter ({RULE_VERSION}); absent={absent[:5]}")
fin.mkdir(parents=True, exist_ok=True)
tsv = fin / "feature-table.filtered.tsv"
with open(tsv, "w") as fh:
    fh.write("#OTU ID\t" + "\t".join(kept_runs) + "\n")
    filt.astype(int).to_csv(fh, sep="\t", header=False)
fa_out = fin / "rep-seqs.filtered.fasta"
want, n_seq, cur = set(filt.index), 0, False
with open(fa) as src, open(fa_out, "w") as dst:
    for line in src:
        if line.startswith(">"):
            cur = line[1:].split()[0] in want
            n_seq += cur
        if cur:
            dst.write(line)
if n_seq != len(want):
    print(f"REASON\tpicrust2\trep-seqs.fasta lacks {len(want) - n_seq} filtered features"); sys.exit(1)
# Orientation (2026-11-10): PICRUSt2 aligns forward only, and PRJNA895096 / most of PRJNA867698 were sequenced from the reverse strand. Minus-strand
# representative sequences are reverse complemented for this input; OTU IDs, counts and the file of an all-plus study stay unchanged.
_tab = fin / "orientation.tsv"
if subprocess.call(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && vsearch --orient {fa_out} --db ${ALCOHOL_ROOT}/database/v6_16s/bac_ref_ungapped.fasta --tabbedout {_tab} --threads {threads} --quiet",
                   shell=True, executable="/bin/bash") != 0:
    print("REASON\tpicrust2\tvsearch --orient failed"); sys.exit(1)
_st = {l.split("\t")[0].split()[0]: l.split("\t")[1] for l in open(_tab) if l.strip()}
orient_counts = {k: sum(v == k for v in _st.values()) for k in "+-?"}
if orient_counts["-"]:
    _c = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")
    _r = []
    with open(fa_out) as src:
        name, buf = None, []
        for line in list(src) + [">"]:
            if line.startswith(">"):
                if name:
                    _r.append((name, "".join(buf)))
                name, buf = line.rstrip("\n"), []
            else:
                buf.append(line.strip())
    with open(fa_out, "w") as dst:
        for name, seq in _r:
            dst.write(f"{name}\n{seq.translate(_c)[::-1] if _st.get(name[1:].split()[0]) == '-' else seq}\n")
log(f"orientation of filtered representative sequences: {orient_counts}")
biom = fin / "feature-table.filtered.biom"
biom.unlink(missing_ok=True)
rc = subprocess.call(f"source {CONDA} && conda activate picrust2 && export PYTHONNOUSERSITE=1 && biom convert -i {tsv} -o {biom} --to-hdf5 "
                     f"--table-type='OTU table'", shell=True, executable="/bin/bash")
if rc != 0 or not biom.exists():
    print(f"REASON\tpicrust2\tbiom convert failed ({rc})"); sys.exit(1)
per_run = pd.DataFrame({"roster_reads": sub.sum(), "filtered_reads": sub.loc[keep].sum(),
                        "roster_features": (sub > 0).sum(), "filtered_features": (sub.loc[keep] > 0).sum()})
per_run["filter_retained_read_fraction"] = per_run.filtered_reads / per_run.roster_reads.where(per_run.roster_reads > 0)
report = {"rule": RULE_VERSION, "min_total_count": MIN_TOTAL, "source_feature_table": str(ft), "source_fasta": str(fa),
          "source_feature_table_sha256": sha256(ft), "source_fasta_sha256": sha256(fa),
          "table_columns": int(tab.shape[1]), "table_features": int(tab.shape[0]),
          "roster_runs": len(runs), "orientation_rep_seqs": orient_counts, "roster_runs_absent_from_table": absent, "roster_runs_zero_after_filter": zero_runs,
          "runs_passed_to_picrust2": len(kept_runs), "roster_features_nonzero": int((tot > 0).sum()),
          "features_after_filter": int(keep.sum()), "roster_reads": int(tot.sum()), "reads_after_filter": int(tot[keep].sum()),
          "filtered_table_sha256": sha256(tsv), "filtered_fasta_sha256": sha256(fa_out), "created_utc": now()}
(fin / "FILTER_REPORT.json").write_text(json.dumps(report, indent=1))
per_run.to_csv(fin / "per_run_filter_retention.tsv", sep="\t", na_rep="NA")
log(f"filter {RULE_VERSION}: runs {len(kept_runs)}/{len(runs)}; features {int((tot > 0).sum())} -> {int(keep.sum())}; "
    f"reads {int(tot.sum())} -> {int(tot[keep].sum())}")

# ----- 2. per-task 03A summary (only this dataset's input paths differ from the project summary)
base_summary = ANALYSIS / "00_run_manifest" / "AREK_STANDARDIZED_INPUTS_SUMMARY.tsv"
sm = pd.read_csv(base_summary, sep="\t", dtype=str).fillna("")
ds_col = "dataset" if "dataset" in sm.columns else sm.columns[0]
if not sm[ds_col].eq(study).any():
    sm = pd.concat([sm, pd.DataFrame([{ds_col: study}])], ignore_index=True).fillna("")
for col in ("feature_table_path", "repseq_path"):
    if col not in sm.columns:
        sm[col] = ""
sm.loc[sm[ds_col].eq(study), "feature_table_path"] = str(biom)
sm.loc[sm[ds_col].eq(study), "repseq_path"] = str(fa_out)
summary_f = fin / "03A_summary_override.tsv"
sm.to_csv(summary_f, sep="\t", index=False)


def cols(f):
    with gzip.open(f, "rt") as h:
        return set(h.readline().rstrip("\n").split("\t")[1:])


def complete():
    if not all(f.exists() for f in files.values()):
        return False, "missing KO/EC/pathway unstratified outputs"
    miss = {k: sorted(set(kept_runs) - cols(f)) for k, f in files.items()}
    miss = {k: v for k, v in miss.items() if v}
    return (not miss), (f"runs absent from outputs: {json.dumps(miss)[:500]}" if miss else "")


# ----- 3. run (or reuse when the existing output was made from exactly these filtered inputs)
src_sig = {"rule": RULE_VERSION, "filtered_table_sha256": report["filtered_table_sha256"],
           "filtered_fasta_sha256": report["filtered_fasta_sha256"]}
sig_f = out / "REPROCESS_4603_INPUT_SIGNATURE.json"
ok, why = complete()
if ok and sig_f.exists() and json.loads(sig_f.read_text()) == src_sig:
    log("existing PICRUSt2 output complete and made from the same filtered inputs; reusing")
else:
    if out.exists():
        arch = out.parent / f"picrust2_out_archive_{TS}"
        k = 1
        while arch.exists():
            arch = out.parent / f"picrust2_out_archive_{TS}_{k}"; k += 1
        log(f"archiving previous picrust2_out ({why or 'inputs changed (filter rule) or unverified'}) -> {arch}")
        shutil.move(str(out), str(arch))
    cmd = [sys.executable, str(SCRIPTS / "analysis/03A_run_picrust2_functional_16s_with_links.py"),
           "--dataset", study, "--run-picrust2", "--threads", threads, "--summary", str(summary_f)]
    log("run: " + " ".join(cmd))
    rc = subprocess.call(cmd)
    log(f"03A exit={rc}")
    _contrib = out / "EC_metagenome_out/pred_metagenome_contrib.tsv.gz"
    if not files["PW"].exists() and _contrib.exists():   # very large EC contrib table: pathway step in sample batches
        _wd = fin.parent / "split_pathways"; _dest = _wd / "pathways_out"
        rc2 = subprocess.call([sys.executable, str(SCRIPTS / "reprocess_4603/picrust2_split_pathways.py"), "--picrust2-out", str(out), "--dest", str(_dest), "--workdir", str(_wd), "--batch-size", "10", "--workers", "4", "--proc", "2"])
        log(f"split pathway run exit={rc2}")
        if rc2 == 0:
            (out / "pathways_out").mkdir(exist_ok=True)
            for _f in ("path_abun_unstrat.tsv.gz", "path_abun_contrib.tsv.gz", "SPLIT_PATHWAYS_PROVENANCE.json"):
                shutil.copy(_dest / _f, out / "pathways_out" / _f)
            (out / "PICRUST2_RUN_DONE.flag").write_text("done\n")
            rc = subprocess.call(cmd); log(f"03A after split pathways exit={rc}")
    ok, why = complete()
    if not ok:
        print(f"REASON\tpicrust2\t03A exit={rc}; {why}")
        sys.exit(1)
    sig_f.write_text(json.dumps(src_sig))

# ----- 4. coverage / NSTI audit
nsti = None
for c in [out / "bac_marker_predicted_and_nsti.tsv.gz", out / "combined_marker_predicted_and_nsti.tsv.gz"]:
    if c.exists():
        nsti = pd.read_csv(c, sep="\t", index_col=0)
        break
seqtab = out / "KO_metagenome_out/seqtab_norm.tsv.gz"
kept = set(pd.read_csv(seqtab, sep="\t", index_col=0).index) if seqtab.exists() else set()
rows = []
for r in runs:
    if r not in sub.columns:
        rows.append({"run_accession": r, "status": "absent_from_feature_table"}); continue
    v = sub[r]; v = v[v > 0]
    vf = v[v.index.isin(filt.index)]
    rk = vf[vf.index.isin(kept)]
    rows.append({"run_accession": r, "roster_features": len(v), "roster_reads": float(v.sum()),
                 "filtered_features": len(vf), "filtered_reads": float(vf.sum()),
                 "retained_features": len(rk), "retained_reads": float(rk.sum()),
                 "filter_retained_read_fraction": float(vf.sum() / v.sum()) if v.sum() > 0 else None,
                 "retained_read_fraction": float(rk.sum() / v.sum()) if v.sum() > 0 else None,
                 "status": "ok" if r in kept_runs else "zero_reads_after_filter"})
cov = pd.DataFrame(rows)
wn = out / "KO_metagenome_out/weighted_nsti.tsv.gz"
if wn.exists():
    cov = cov.merge(pd.read_csv(wn, sep="\t").rename(columns={"sample": "run_accession"}), on="run_accession", how="left")
(fdir / "tables").mkdir(parents=True, exist_ok=True)
cov.to_csv(fdir / "tables" / f"STEP05_METABOLIC_PICRUST2__{study}__input_coverage_and_NSTI.tsv", sep="\t", index=False, na_rep="NA")
if nsti is not None:
    nsti.to_csv(fdir / "tables" / f"STEP05_METABOLIC_PICRUST2__{study}__per_sequence_NSTI.tsv", sep="\t")
finish("success", f"PICRUSt2 complete ({RULE_VERSION}) for {len(kept_runs)}/{len(runs)} runs; features "
       f"{report['roster_features_nonzero']}->{report['features_after_filter']}; median retained read fraction "
       f"{cov.retained_read_fraction.median() if 'retained_read_fraction' in cov else 'NA'}")

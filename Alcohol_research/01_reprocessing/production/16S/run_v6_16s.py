#!/usr/bin/env python3
"""16S v6 route for one study (2026-11-15: params may set source_study + run_include to process a run subset as its own dataset) (parallel to v5; v5 outputs are never touched).

Input : Results/<Study>/01_import/{paired-end,single-end}-demux.qza (original FASTQ as imported)
Params: Scripts/reprocess_4603/v6_16s/v6_study_params.json (per-study primers, truncation, windows + rationale)
Output: Results/<Study>/16S_v6/
          00_params/   params used, primer detection, tool versions
          02_qc/       per_sample_stats.tsv (raw -> primer -> merge/trunc -> QC -> orientation)
          03_vsearch_otu97/  QIIME2 artifacts (derep, min-count filter, 97% OTU, uchime, final)
          04_export/   feature-table.biom/.tsv, rep-seqs.fasta
          05_taxonomy/ taxonomy.qza/.tsv (SILVA 138-99 NB, same classifier as v5)
          V6_SUMMARY.json, V6_DONE
Work  : ${ALCOHOL_ROOT}/tmp/v6_16s/<Study> (removed after success)
Every external command runs under `nice -n 19 ionice -c 3` (only idle CPU/IO; below shotgun/HUMAnN).
"""
import argparse, collections, gzip, json, os, shutil, subprocess, sys, zipfile
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

RES = Path("${ALCOHOL_ROOT}/Results")
HERE = Path(__file__).resolve().parent
ENV = "${CONDA_ROOT}/envs"
CUTADAPT = f"{ENV}/cutadapt/bin/cutadapt"
VSEARCH = f"{ENV}/alcohol/bin/vsearch"
QIIME = f"{ENV}/alcohol/bin/qiime"
REF = "${ALCOHOL_ROOT}/database/v6_16s/bac_ref_ungapped.fasta"
NICE = ["nice", "-n", "19", "ionice", "-c", "3"]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
        "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def run(cmd, env=None, quiet=True):
    r = subprocess.run(NICE + [str(c) for c in cmd], env=env, capture_output=quiet, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(map(str, cmd))}\n{(r.stderr or '')[-2000:]}")
    return r


def count_fastq(p):
    if not Path(p).exists():
        return 0
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as h:
        return sum(1 for _ in h) // 4


def process_sample(job):
    """Per-sample read processing; returns stats dict. Single-threaded tools (parallel over samples)."""
    sid, files, P, work = job
    w = Path(work) / "samples" / sid
    w.mkdir(parents=True, exist_ok=True)
    st = {"sample_id": sid}
    common = P["_common"]
    e, O = str(common["cutadapt_error_rate"]), str(common["cutadapt_min_overlap_3p"])
    fwd, rev = P["fwd"], P["rev"]
    if P["layout"] == "PE":
        r1, r2 = files["forward"], files["reverse"]
        st["raw_reads"] = count_fastq(r1)
        c1, c2, js = w / "ca_R1.fq", w / "ca_R2.fq", w / "cutadapt.json"
        if P["require_primers"]:
            cmd = [CUTADAPT, "-a", f"^{fwd}...{rc(rev)}", "-A", f"^{rev}...{rc(fwd)}", "--discard-untrimmed"]
        else:
            cmd = [CUTADAPT, "-a", rc(rev), "-A", rc(fwd)]
        # -m 50 (pair-filter any): drop pairs where either mate is shorter than 50 nt after trimming, so that
        # later per-mate steps (vsearch drops zero-length reads) cannot break the R1/R2 pairing
        run(cmd + ["-e", e, "-O", O, "-m", "50", "--pair-filter=any", "--json", js, "-o", c1, "-p", c2, r1, r2])
        st["after_primer"] = json.loads(Path(js).read_text())["read_counts"]["output"]
        if P.get("trunc_r2"):
            t2 = w / "ca_R2.trunc.fq"
            run([VSEARCH, "--fastq_filter", c2, "--fastq_trunclen_keep", P["trunc_r2"], "--fastqout", t2, "--threads", "1"])
            c2 = t2
        if P.get("trunc_r1"):
            t1 = w / "ca_R1.trunc.fq"
            run([VSEARCH, "--fastq_filter", c1, "--fastq_trunclen_keep", P["trunc_r1"], "--fastqout", t1, "--threads", "1"])
            c1 = t1
        merged = w / "merged.fq"
        cmd = [VSEARCH, "--fastq_mergepairs", c1, "--reverse", c2, "--fastqout", merged, "--fastq_minovlen", common["merge_minovlen"], "--threads", "1"]
        if common.get("merge_allow_stagger"):
            cmd.append("--fastq_allowmergestagger")
        run(cmd)
        st["merged"] = count_fastq(merged)
        qc = w / "qc.fq"
        lo, hi = P["merged_len"]
        run([VSEARCH, "--fastq_filter", merged, "--fastq_maxee", common["maxee"], "--fastq_maxns", common["maxns"],
             "--fastq_minlen", lo, "--fastq_maxlen", hi, "--fastqout", qc, "--threads", "1"])
    else:
        r1 = files["forward"]
        st["raw_reads"] = count_fastq(r1)
        src = r1
        if P["require_primers"]:
            ca, js = w / "ca.fq", w / "cutadapt.json"
            run([CUTADAPT, "-a", f"^{fwd}...{rc(rev)}", "--discard-untrimmed", "-e", e, "-O", O, "--json", js, "-o", ca, r1])
            st["after_primer"] = json.loads(Path(js).read_text())["read_counts"]["output"]
            src = ca
        else:
            st["after_primer"] = st["raw_reads"]
        qc = w / "qc.fq"
        qmax = ["--fastq_qmax", P["fastq_qmax"]] if P.get("fastq_qmax") else []   # Ion Torrent quality values exceed vsearch's default qmax 41 (2026-11-10)
        run([VSEARCH, "--fastq_filter", src, "--fastq_trunclen", P["trunclen"], "--fastq_maxee", common["maxee"],
             "--fastq_maxns", common["maxns"], "--fastqout", qc, "--threads", "1"] + qmax)
        st["merged"] = None
    st["qc_pass"] = count_fastq(qc)
    # orientation: keep reads that are + against the 16S reference (discard '-' and '?')
    tab = w / "orient.tsv"
    final = Path(work) / "final" / f"{sid}.fastq.gz"
    final.parent.mkdir(parents=True, exist_ok=True)
    keep = set()
    # keep_orientation: "+" (default) keeps + reads as sequenced; "-" keeps - reads, reverse-complemented by
    # vsearch --orient (2026-11-08: orientation is per run, all + or all -, in PRJNA867698 and PRJNA895096)
    # "both" (B01 Ion 16S, 2026-11-09): reads come from either strand; keep + and - and write all in + orientation
    want = P.get("keep_orientation", "+")
    if want not in ("+", "-", "both"):
        raise ValueError(f"keep_orientation must be +, - or both: {want}")
    n_plus, n_minus = 0, 0
    if st["qc_pass"] > 0:
        run([VSEARCH, "--orient", qc, "--db", REF, "--tabbedout", tab, "--fastqout", w / "oriented.fq", "--threads", "1"])
        for line in open(tab):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] == "+":
                n_plus += 1
            if len(p) >= 2 and p[1] == "-":
                n_minus += 1
            if len(p) >= 2 and (p[1] == want or (want == "both" and p[1] in "+-")):
                keep.add(p[0].split()[0])
    n = 0
    src_fq = (w / "oriented.fq") if want in ("-", "both") and st["qc_pass"] > 0 else qc
    with open(src_fq) as h, gzip.open(final, "wt", compresslevel=3) as o:
        while True:
            rec = [h.readline() for _ in range(4)]
            if not rec[0]:
                break
            if rec[0][1:].split()[0] in keep:
                o.writelines(rec); n += 1
    st["oriented_plus"] = n_plus
    st["oriented_minus"] = n_minus
    st["final_reads"] = n
    shutil.rmtree(w, ignore_errors=True)
    return st


def primer_detection(files_by_sample, P, work, n_samples=8, n_reads=5000):
    """5' primer detection rate (anchored, not required) on a read subsample, for the report."""
    d = Path(work) / "primer_probe"; d.mkdir(parents=True, exist_ok=True)
    out = {}
    sids = sorted(files_by_sample)[:: max(1, len(files_by_sample) // n_samples)][:n_samples]
    for direction, primer in (("forward", P["fwd"]), ("reverse", P["rev"])):
        if not primer:   # B01 Ion regions: kit primers are unpublished, fwd/rev are empty and there is nothing to probe (2026-11-10)
            out[direction] = {"primer": "", "status": "not_applicable"}
            continue
        sub = d / f"{direction}.fq"
        with open(sub, "w") as o:
            for sid in sids:
                f = files_by_sample[sid].get(direction)
                if not f:
                    continue
                with gzip.open(f, "rt") as h:
                    for i, line in enumerate(h):
                        if i >= 4 * n_reads:
                            break
                        o.write(line)
        if sub.stat().st_size == 0:
            continue
        js = d / f"{direction}.json"
        run([CUTADAPT, "-g", "^" + primer, "-e", "0.15", "--json", js, "-o", "/dev/null", sub])
        rc_ = json.loads(js.read_text())["read_counts"]
        out[direction] = {"primer": primer, "reads": rc_["input"], "with_primer": rc_["read1_with_adapter"],
                          "rate": round(rc_["read1_with_adapter"] / max(rc_["input"], 1), 4)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--keep-work", action="store_true")
    a = ap.parse_args()
    allp = json.loads((HERE / "v6_study_params.json").read_text())
    P = dict(allp[a.study]); P["_common"] = allp["_meta"]["common"]
    if P.get("status") == "blocked":
        log(f"{a.study} blocked: {P['why']}"); return 0
    out = RES / a.study / "16S_v6"
    if (out / "V6_DONE").exists():
        log(f"{a.study}: V6_DONE present; skip"); return 0
    work = Path(f"${ALCOHOL_ROOT}/tmp/v6_16s/{a.study}")
    shutil.rmtree(work, ignore_errors=True); (work / "raw").mkdir(parents=True)
    for sub in ("00_params", "02_qc", "03_vsearch_otu97", "04_export", "05_taxonomy", "logs"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    (out / "00_params" / "params_used.json").write_text(json.dumps(P, indent=1))
    vers = {"cutadapt": run([CUTADAPT, "--version"]).stdout.strip(),
            "vsearch": run([VSEARCH, "--version"]).stderr.strip().splitlines()[0],
            "qiime2": next((l for l in run([QIIME, "info"]).stdout.splitlines() if "QIIME 2 release" in l), "NA"),
            "orientation_reference_sha256": "b633b325659900e61b19f18725a8d3a567cfd2ca6976f9326b56da2e5e4950d3"}
    (out / "00_params" / "tool_versions.json").write_text(json.dumps(vers, indent=1))

    # 1. FASTQ: from the import artifact, or (source_fastq_dir: B01 Ion regions) from single-end files <run>.fastq.gz as sequenced
    files = collections.defaultdict(dict)
    if P.get("source_fastq_dir"):
        for f in sorted(Path(P["source_fastq_dir"]).glob("*.fastq.gz")):
            files[f.name[:-len(".fastq.gz")]]["forward"] = str(f)
        log(f"{a.study}: {len(files)} single-end FASTQ from {P['source_fastq_dir']}")
    else:
        qza = RES / P.get("source_study", a.study) / "01_import" / ("paired-end-demux.qza" if P["layout"] == "PE" else "single-end-demux.qza")
        z = zipfile.ZipFile(qza)
        man_name = next(n for n in z.namelist() if n.endswith("/data/MANIFEST"))
        for line in z.read(man_name).decode().splitlines()[1:]:
            sid, fn, direction = line.split(",")
            member = next(n for n in z.namelist() if n.endswith("/data/" + fn))
            dst = work / "raw" / fn
            with z.open(member) as src, open(dst, "wb") as o:
                shutil.copyfileobj(src, o)
            files[sid][direction] = str(dst)
        log(f"{a.study}: extracted {sum(len(v) for v in files.values())} FASTQ for {len(files)} samples from {qza.name}")
    if P.get("roster_only"):   # 2026-11-08 reruns: only runs of the 4603 roster enter clustering
        import pandas as pd
        plan = pd.read_csv(RES / "RUN_Alcohol_4603_Server_20261106/inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
        ros = {r for x in plan[(plan.Study == P.get("source_study", a.study)) & (plan.planned_owner == "Server")].run_accessions.dropna() for r in x.split(";")}
        m_ = RES / a.study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
        if m_.exists():
            ros = {r for x in pd.read_csv(m_, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r}
        files = collections.defaultdict(dict, {k: v for k, v in files.items() if k in ros})
        log(f"{a.study}: roster_only -> {len(files)} runs")
    if P.get("run_include"):   # 2026-11-15 (A2, PRJNA867698 option a): a run subset of source_study processed as its own dataset
        inc = set(P["run_include"])
        files = collections.defaultdict(dict, {k: v for k, v in files.items() if k in inc})
        log(f"{a.study}: run_include -> {len(files)} runs of {P.get('source_study', a.study)}")
        if len(files) != len(inc):
            raise SystemExit(f"run_include: {len(inc) - len(files)} runs not found")

    det = primer_detection(files, P, work)
    (out / "00_params" / "primer_detection.json").write_text(json.dumps(det, indent=1))
    log(f"primer detection: {json.dumps(det)}")

    # 2. per-sample processing
    stats = []
    with ProcessPoolExecutor(max_workers=a.threads) as ex:
        for st in ex.map(process_sample, [(sid, files[sid], P, str(work)) for sid in sorted(files)]):
            stats.append(st)
    import pandas as pd
    df = pd.DataFrame(stats)
    df.to_csv(out / "02_qc" / "per_sample_stats.tsv", sep="\t", index=False)
    tot = df[["raw_reads", "after_primer", "qc_pass", "final_reads"]].sum()
    log(f"reads raw {tot.raw_reads} -> primer {tot.after_primer} -> QC {tot.qc_pass} -> final {tot.final_reads}")

    # 3. QIIME2: same actions as v5 after an explicit low-abundance filter on unique sequences
    man = work / "manifest.tsv"
    with open(man, "w") as m:
        m.write("sample-id\tabsolute-filepath\n")
        for sid in sorted(files):
            f = work / "final" / f"{sid}.fastq.gz"
            if count_fastq(f) > 0:
                m.write(f"{sid}\t{f}\n")
    q = out / "03_vsearch_otu97"
    env = dict(os.environ, TMPDIR=str(work / "qtmp"), TMP=str(work / "qtmp"), TEMP=str(work / "qtmp"))
    (work / "qtmp").mkdir(exist_ok=True)
    T = str(a.threads)
    mc = str(P["_common"]["min_unique_total_count"])
    steps = [
        ["tools", "import", "--type", "SampleData[SequencesWithQuality]", "--input-path", man,
         "--output-path", q / "demux-v6.qza", "--input-format", "SingleEndFastqManifestPhred33V2"],
        ["vsearch", "dereplicate-sequences", "--i-sequences", q / "demux-v6.qza",
         "--o-dereplicated-table", q / "derep-table.qza", "--o-dereplicated-sequences", q / "derep-seqs.qza"],
        ["feature-table", "filter-features", "--i-table", q / "derep-table.qza", "--p-min-frequency", mc,
         "--o-filtered-table", q / "derep-table.min.qza"],
        ["feature-table", "filter-seqs", "--i-data", q / "derep-seqs.qza", "--i-table", q / "derep-table.min.qza",
         "--o-filtered-data", q / "derep-seqs.min.qza"],
        ["vsearch", "cluster-features-de-novo", "--i-table", q / "derep-table.min.qza", "--i-sequences", q / "derep-seqs.min.qza",
         "--p-perc-identity", str(P["_common"]["perc_identity"]), "--p-threads", T,
         "--o-clustered-table", q / "table.clustered.qza", "--o-clustered-sequences", q / "rep-seqs.clustered.qza"],
        ["vsearch", "uchime-denovo", "--i-table", q / "table.clustered.qza", "--i-sequences", q / "rep-seqs.clustered.qza",
         "--o-chimeras", q / "chimeras.qza", "--o-nonchimeras", q / "nonchimeras.qza", "--o-stats", q / "uchime-stats.qza"],
        ["feature-table", "filter-features", "--i-table", q / "table.clustered.qza", "--m-metadata-file", q / "nonchimeras.qza",
         "--o-filtered-table", q / "table.qza"],
        ["feature-table", "filter-seqs", "--i-data", q / "rep-seqs.clustered.qza", "--m-metadata-file", q / "nonchimeras.qza",
         "--o-filtered-data", q / "rep-seqs.qza"],
        ["feature-classifier", "classify-sklearn", "--i-classifier", P["_common"]["classifier"], "--i-reads", q / "rep-seqs.qza",
         "--p-n-jobs", "2", "--o-classification", out / "05_taxonomy" / "taxonomy.qza"],
        ["tools", "export", "--input-path", q / "table.qza", "--output-path", out / "04_export"],
        ["tools", "export", "--input-path", q / "rep-seqs.qza", "--output-path", work / "repseq_export"],
        ["tools", "export", "--input-path", out / "05_taxonomy" / "taxonomy.qza", "--output-path", out / "05_taxonomy"],
    ]
    with open(out / "logs" / "qiime_commands.log", "a") as qlog:
        for s in steps:
            log("qiime " + " ".join(map(str, s[:2])))
            qlog.write(f"[{now()}] qiime {' '.join(map(str, s))}\n"); qlog.flush()
            run([QIIME] + s, env=env)
    shutil.copy(work / "repseq_export" / "dna-sequences.fasta", out / "04_export" / "rep-seqs.fasta")
    run([f"{ENV}/alcohol/bin/biom", "convert", "-i", out / "04_export" / "feature-table.biom",
         "-o", out / "04_export" / "feature-table.tsv", "--to-tsv"])
    ft = pd.read_csv(out / "04_export" / "feature-table.tsv", sep="\t", skiprows=1, index_col=0)
    summary = {"study": a.study, "finished_utc": now(), "params": {k: v for k, v in P.items() if k != "_common"},
               "primer_detection": det, "samples": len(files), "samples_in_table": int(ft.shape[1]),
               "reads": {k: int(v) for k, v in tot.items()}, "table_reads": int(ft.values.sum()),
               "features": int(ft.shape[0]), "tool_versions": vers}
    (out / "V6_SUMMARY.json").write_text(json.dumps(summary, indent=1))
    (out / "V6_DONE").write_text(now() + "\n")
    if not a.keep_work:
        shutil.rmtree(work, ignore_errors=True)
    log(f"{a.study}: done; features {ft.shape[0]}, table reads {int(ft.values.sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

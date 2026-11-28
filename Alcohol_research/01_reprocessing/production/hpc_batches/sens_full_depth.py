#!/usr/bin/env python3
"""A3 (user 2026-11-15): full-depth HUMAnN for the 20 depth-sensitivity specimens on TACC Vista.

Separate from the production manager (vista_manager.py): no rows in vista_batches/vista_items, no task status
changes, outputs never go to Results/<Study>/06_humann/per_sample. Same Slurm script (humann_batch_v2.sbatch),
same HUMAnN call, databases and threads as production; the only difference is the input (all host-depleted reads
of the specimen instead of the 10M-read subsample). All Vista access goes through ./vssh (existing ControlMaster).

  build    count reads of the full-depth files (must equal input_reads_total of the subsample record), sha256,
           split into batches sens_001..00N (balanced by reads), write samples.tsv / input.sha256 / manifest
  upload   rsync the batches to $SCRATCH/alcohol/sensitivity/<batch>/
  submit   sbatch one single-node job per batch (PAR = specimens in the batch, THR 16)
  status   sacct of the submitted jobs
  collect  pull output/<sid>/ of finished specimens into audit/humann_sensitivity/full_depth/<sid>/

Usage: sens_full_depth.py build|upload|submit|status|collect
"""
import concurrent.futures as cf, hashlib, json, math, os, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
AUD = RUN / "audit/humann_sensitivity"
SENS = AUD / "sensitivity_specimens.tsv"
UP = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603/vista_sens")
REGEN = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603/sens_regen_20261115")
CODE = Path(__file__).resolve().parent
VSSH = str(CODE / "vssh")   # install vssh.template as ./vssh (set HPC_SSH_ALIAS and RUN_DIR)
CONF = json.loads((RUN / "config/vista.json").read_text())
RBASE = f"{CONF['scratch']}/sensitivity"
STATE = AUD / "full_depth_jobs.json"
N_BATCH = 3
H_PER_10M = CONF["est_h_per_round"]  # production: ~1.04 h per 10M-read specimen at 16 threads


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def vs(cmd, timeout=1800):
    r = subprocess.run([VSSH, cmd], capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        sys.exit(f"remote command failed rc={r.returncode}: {cmd[:160]} :: {r.stderr[-300:]}")
    return r.stdout


def rs(*args, timeout=43200):
    r = subprocess.run([VSSH, "--rsync", "-av", "--partial", "--checksum", *args], capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        sys.exit(f"rsync failed rc={r.returncode}: {' '.join(args)[:200]} :: {r.stderr[-300:]}")
    return r.stdout


def count_reads(f):
    p = subprocess.run(f"pigz -dc {f} | awk 'END{{print NR/4}}'", shell=True, capture_output=True, text=True, executable="/bin/bash")
    if p.returncode != 0:
        raise RuntimeError(f"cannot read {f}")
    return int(float(p.stdout.strip()))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def mate(name):
    return "R1" if "_R1." in name else "R2" if "_R2." in name else "SE"


def files_for(sid, study):
    rec = json.loads((RES / study / "06_humann/input_subsampled" / f"{sid}.subsample.json").read_text())
    fk = rec.get("full_depth_kept")
    if isinstance(fk, dict) and fk.get("files"):
        fs = [Path(x) for x in fk["files"]]
    else:  # regenerated (replacement specimen)
        fs = sorted((REGEN / study / "02_qc_host_removed/nonhuman_fastq").glob("*.nonhuman.fastq.gz"))
        fs = [f for f in fs if any(f.name.startswith(r + "_") or f.name.startswith(r + ".") for r in rec["runs"])]
    order = {"R1": 0, "R2": 1, "SE": 2}
    runs = rec["runs"]
    fs = sorted(fs, key=lambda f: (order[mate(f.name)], runs.index(f.name.split("_")[0].split(".")[0])))
    return rec, fs


def build():
    s = pd.read_csv(SENS, sep="\t", dtype=str)
    rows = []
    for r in s.itertuples():
        rec, fs = files_for(r.sample_id, r.Study)
        if not fs or not all(f.exists() for f in fs):
            sys.exit(f"{r.sample_id}: full-depth files missing: {fs}")
        rows.append((r, rec, fs))
    allf = [f for _, _, fs in rows for f in fs]
    with cf.ThreadPoolExecutor(12) as ex:
        n = dict(zip(allf, ex.map(count_reads, allf)))
        h = dict(zip(allf, ex.map(sha256, allf)))
    man = []
    for r, rec, fs in rows:
        tot = sum(n[f] for f in fs)
        ok = tot == rec["input_reads_total"]
        print(f"{r.sample_id}\t{len(fs)} files\t{tot:,} reads\tsubsample record {rec['input_reads_total']:,}\t{'OK' if ok else 'MISMATCH'}")
        if not ok:
            sys.exit(f"{r.sample_id}: full-depth read count differs from the subsample record")
        for f in fs:
            man.append(dict(sample_id=r.sample_id, study=r.Study, group=r.group, layout=rec["layout"], reads_specimen=tot,
                            reads_subsampled=rec["output_reads_total"], mate=mate(f.name), file=f.name, src=str(f), reads_file=n[f],
                            bytes=f.stat().st_size, sha256=h[f]))
    m = pd.DataFrame(man)
    # balance batches by reads (longest first); each batch runs all its specimens at once
    spec = m.groupby("sample_id", sort=False).reads_specimen.first().sort_values(ascending=False)
    bins = {f"sens_{i + 1:03d}": [] for i in range(N_BATCH)}
    load = {b: 0 for b in bins}
    for sid, rd in spec.items():
        b = min((b for b in bins if len(bins[b]) < math.ceil(len(spec) / N_BATCH)), key=lambda b: load[b])
        bins[b].append(sid); load[b] += rd
    m["batch"] = m.sample_id.map({sid: b for b, l in bins.items() for sid in l})
    for b, sids in bins.items():
        d = UP / b / "input"; d.mkdir(parents=True, exist_ok=True)
        g = m[m.batch == b]
        for x in g.itertuples():
            if not (d / x.file).exists():
                os.link(x.src, d / x.file)
        (UP / b / "samples.tsv").write_text("".join(f"{sid}\t{','.join(g[g.sample_id == sid].file)}\n" for sid in sids))
        (UP / b / "input.sha256").write_text("".join(f"{x.sha256}  {x.file}\n" for x in g.itertuples()))
        mx = spec[sids].max()
        print(f"{b}: {len(sids)} specimens, {load[b] / 1e6:.0f}M reads, largest {mx / 1e6:.0f}M (~{mx / 1e7 * H_PER_10M:.1f} h)")
    m.to_csv(AUD / "full_depth_input_manifest.tsv", sep="\t", index=False)
    print(f"manifest: {AUD / 'full_depth_input_manifest.tsv'}")


def upload():
    for b in sorted(p.name for p in UP.glob("sens_*")):
        bd = f"{RBASE}/{b}"
        vs(f"mkdir -p {bd}/input {bd}/output {bd}/logs")
        rs(f"{UP / b}/input/", f"vista:{bd}/input/")
        rs(str(UP / b / "samples.tsv"), str(UP / b / "input.sha256"), f"vista:{bd}/")
        print(f"{b} uploaded {now()}")


def submit():
    st = json.loads(STATE.read_text()) if STATE.exists() else {}
    m = pd.read_csv(AUD / "full_depth_input_manifest.tsv", sep="\t")
    for b, g in m.groupby("batch"):
        if b in st:
            print(f"{b}: already submitted as job {st[b]['job']}"); continue
        n = g.sample_id.nunique()
        mx = g.reads_specimen.max()
        wall = int(math.ceil(mx / 1e7 * H_PER_10M * CONF["wall_factor"] * 60 / 30) * 30) + 60
        bd = f"{RBASE}/{b}"
        exp = (f"BATCH_DIR={bd},ALC_WORK={CONF['work']},ALC_SCRATCH={CONF['scratch']},PAR={n},THR={CONF['thr']},"
               f"WALL_MIN={wall},MIN_LEFT_MIN=0,MAX_SAMPLES=0")
        out = vs(f"cd {bd}/logs && sbatch --parsable -J alc_{b} -p {CONF['partition']} -A {CONF['account']} -t {wall // 60:02d}:{wall % 60:02d}:00 "
                 f"-o job.%j.out --export=ALL,{exp} {CONF['work']}/code/{CONF['sbatch']} 2>/dev/null")
        jid = out.strip().splitlines()[-1].split(";")[0]
        if not jid.isdigit():
            sys.exit(f"sbatch returned {out[-200:]}")
        st[b] = {"job": jid, "submitted": now(), "n": n, "wall_min": wall, "par": n, "thr": CONF["thr"]}
        STATE.write_text(json.dumps(st, indent=1))
        print(f"{b}: job {jid}, {n} specimens, wall {wall} min")


def status():
    st = json.loads(STATE.read_text()) if STATE.exists() else {}
    if st:
        print(vs("sacct -n -X -P -o JobID,JobName,State,Start,End,Elapsed -j " + ",".join(v["job"] for v in st.values())))
        for b in st:
            print(b, vs(f"ls {RBASE}/{b}/output 2>/dev/null | wc -l; ls {RBASE}/{b}/output/*/DONE 2>/dev/null | wc -l; ls {RBASE}/{b}/output/*/FAILED 2>/dev/null | wc -l").split())


def collect():
    out = AUD / "full_depth"; out.mkdir(exist_ok=True)
    for b in sorted(json.loads(STATE.read_text())):
        rs("--include=*/", "--include=*_genefamilies.tsv", "--include=*_pathabundance.tsv", "--include=*_pathcoverage.tsv",
           "--include=*_metaphlan_bugs_list.tsv", "--include=DONE", "--include=FAILED", "--include=time_v.txt", "--include=*.humann.log",
           "--exclude=*", f"vista:{RBASE}/{b}/output/", f"{out}/")
        rs(f"vista:{RBASE}/{b}/logs/", f"{out}/_logs_{b}/")
    print(f"collected into {out}: {len(list(out.glob('*/DONE')))} DONE, {len(list(out.glob('*/FAILED')))} FAILED")


if __name__ == "__main__":
    {"build": build, "upload": upload, "submit": submit, "status": status, "collect": collect}[sys.argv[1]]()

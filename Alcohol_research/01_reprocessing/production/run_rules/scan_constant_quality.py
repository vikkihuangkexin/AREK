#!/usr/bin/env python3
"""Read-only scan for shotgun runs whose FASTQ base qualities are constant (user request 2026-11-08).

Completed runs: run_info fields <mate>_constant_quality (worker inspect, first 20,000 reads) and the
per-cycle mean quality curves of the fastp JSON (flat curve = constant across cycles).
Pending runs: the first 1 MiB of each ENA FASTQ (R1 and R2) is fetched by HTTP range and the quality
characters of the complete records are counted. The ENA file is a proxy: runs that will be read from
the NCBI SRA object can differ, and the worker's inspect step still catches those at run time.

Output: <run>/audit/constant_quality/{completed_runs.tsv,pending_runs_probe.tsv,CONSTANT_LIST.tsv}
Usage: scan_constant_quality.py [workers]
"""
import concurrent.futures as cf, csv, json, sqlite3, subprocess, sys, zlib
from pathlib import Path

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
OUT = RUN / "audit/constant_quality"
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 6
RANGE = 1048575


def read_kv(p):
    if not p.exists():
        return {}
    return dict(l.rstrip("\n").split("\t", 1) for l in open(p, errors="replace") if "\t" in l)


def curve_flat(j, key):
    c = (j.get(key) or {}).get("quality_curves", {}).get("mean")
    return None if not c else int(max(c) - min(c) < 1e-9)


def completed(row):
    study, run = row
    ri = read_kv(RES / study / "00_manifest/run_info" / f"{run}.run_info.tsv")
    fj = RES / study / "02_qc_host_removed/reports" / f"{run}.fastp.json"
    flat1 = flat2 = q30 = None
    if fj.exists():
        try:
            j = json.load(open(fj))
            flat1, flat2 = curve_flat(j, "read1_before_filtering"), curve_flat(j, "read2_before_filtering")
            q30 = j["summary"]["before_filtering"].get("q30_rate")
        except Exception:
            pass
    return dict(study=study, run=run, R1_constant_quality=ri.get("R1_constant_quality", "NA"), R2_constant_quality=ri.get("R2_constant_quality", "NA"),
                R1_curve_flat=flat1, R2_curve_flat=flat2, q30_rate=q30)


def probe_url(url):
    if not url.startswith(("http", "ftp://")):
        url = "https://" + url
    r = subprocess.run(["curl", "-sS", "--max-time", "90", "-r", f"0-{RANGE}", url], capture_output=True)
    if r.returncode != 0 or not r.stdout:
        return dict(status=f"curl_rc_{r.returncode}", reads=0, chars="", max_q="")
    try:
        txt = zlib.decompressobj(31).decompress(r.stdout).decode("ascii", "replace")
    except Exception as e:
        return dict(status=f"decompress_error:{e}"[:60], reads=0, chars="", max_q="")
    lines = txt.split("\n")
    n = (len(lines) - 1) // 4
    q = set()
    for i in range(n):
        q.update(lines[i * 4 + 3].strip())
    return dict(status="ok", reads=n, chars="".join(sorted(q)), max_q=max((ord(c) - 33 for c in q), default=""))


def pending(row):
    study, run, src, urls = row
    out = dict(study=study, run=run, source=src[:3])
    if not urls:
        out.update(R1_status="no_ena_url", R1_reads=0, R1_chars="", R1_max_q="", R2_status="", R2_reads="", R2_chars="", R2_max_q="")
        return out
    fs = urls.split(";")
    pair = [u for u in fs if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    fs = sorted(pair) if len(pair) == 2 else fs[:1]
    for tag, u in zip(("R1", "R2"), fs + [None]):
        if u is None:
            out.update({f"{tag}_status": "", f"{tag}_reads": "", f"{tag}_chars": "", f"{tag}_max_q": ""})
            continue
        p = probe_url(u)
        out.update({f"{tag}_status": p["status"], f"{tag}_reads": p["reads"], f"{tag}_chars": p["chars"], f"{tag}_max_q": p["max_q"]})
    return out


def write(path, rows):
    if not rows:
        path.write_text("")
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", quoting=csv.QUOTE_NONE, escapechar="\\")
        w.writeheader(); w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = sqlite3.connect(f"file:{RUN}/state/state.sqlite?mode=ro", uri=True, timeout=120)
    done = [(s, json.loads(p)["run"]) for s, p in c.execute("SELECT study,payload FROM tasks WHERE stage='shotgun_run' AND status='success'")]
    pend = [(s, json.loads(p)["run"], json.loads(p).get("source", "")) for s, p in c.execute("SELECT study,payload FROM tasks WHERE stage='shotgun_run' AND status IN ('pending','running')")]
    meta = {}
    with open(RUN / "audit/ena_run_metadata_server.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["run_accession"]] = r.get("fastq_ftp") or ""
    with cf.ThreadPoolExecutor(8) as ex:
        a = list(ex.map(completed, done))
    write(OUT / "completed_runs.tsv", a)
    with cf.ThreadPoolExecutor(WORKERS) as ex:
        b = list(ex.map(pending, [(s, r, src, meta.get(r, "")) for s, r, src in pend]))
    write(OUT / "pending_runs_probe.tsv", b)
    hits = []
    for r in a:
        why = [k for k in ("R1_constant_quality", "R2_constant_quality") if str(r[k]) == "1"] + [k for k in ("R1_curve_flat", "R2_curve_flat") if r[k] == 1]
        if why:
            hits.append(dict(status="completed", study=r["study"], run=r["run"], evidence=",".join(why), chars=""))
    for r in b:
        for tag in ("R1", "R2"):
            if r[f"{tag}_status"] == "ok" and len(r[f"{tag}_chars"]) == 1:
                hits.append(dict(status="pending", study=r["study"], run=r["run"], evidence=f"{tag}_ENA_head_constant", chars=r[f"{tag}_chars"]))
    write(OUT / "CONSTANT_LIST.tsv", hits)
    bad = [r["run"] for r in b if r["R1_status"] != "ok"]
    print(f"completed={len(a)} pending_probed={len(b)} probe_not_ok={len(bad)} constant_hits={len(hits)}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compute-node helpers for the Vista HUMAnN batch jobs (run inside the Slurm job, never on a login node).

  check-list <sha256_list> <root> <out.tsv> [procs]
      Verify every "<sha256>  <relative path>" line under <root>; writes file<TAB>status and
      exits 0 only if all files are OK.
  prepare <batch_dir> <job_id> [max_samples] [procs]
      For the specimens of <batch_dir>/samples.tsv (sample_id<TAB>file1,file2,...) without a DONE
      file, verify the sha256 of their input files against <batch_dir>/input.sha256.
      Specimens with a missing or mismatching file are skipped and recorded in
      logs/sha256_skipped_<job>.tsv. Writes logs/run_list_<job>.txt (at most max_samples specimens
      when max_samples > 0; 0 = all).
"""
import hashlib, multiprocessing as mp, os, sys
from pathlib import Path


def sha(args):
    root, rel, want = args
    p = Path(root) / rel
    if not p.is_file():
        return rel, "MISSING"
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return rel, "OK" if h.hexdigest() == want else "MISMATCH"


def read_list(path):
    out = {}
    for line in open(path):
        if line.strip():
            want, rel = line.rstrip("\n").split(None, 1)
            out[rel.lstrip("*")] = want
    return out


def check(want, root, procs):
    with mp.Pool(procs) as pool:
        return dict(pool.imap_unordered(sha, [(root, k, v) for k, v in want.items()], chunksize=8))


def check_list(a):
    want = read_list(a[0]); root, out = a[1], a[2]
    procs = int(a[3]) if len(a) > 3 else 32
    res = check(want, root, procs)
    with open(out, "w") as f:
        for k in sorted(res):
            f.write(f"{k}\t{res[k]}\n")
    bad = sum(v != "OK" for v in res.values())
    print(f"check-list: {len(res)} files, {bad} not OK")
    sys.exit(1 if bad else 0)


def prepare(a):
    bd = Path(a[0]); job = a[1]
    mx = int(a[2]) if len(a) > 2 else 0
    procs = int(a[3]) if len(a) > 3 else 32
    want = read_list(bd / "input.sha256")
    samples = []
    for line in open(bd / "samples.tsv"):
        if line.strip():
            s, files = line.rstrip("\n").split("\t")
            samples.append((s, files.split(",")))
    todo = [(s, fs) for s, fs in samples if not (bd / "output" / s / "DONE").is_file()]
    res = check({f: want.get(f, "") for s, fs in todo for f in fs}, bd / "input", procs)
    ok, skipped = [], []
    for s, fs in todo:
        bad = {f: res[f] for f in fs if res[f] != "OK"}
        (skipped.append((s, bad)) if bad else ok.append(s))
    if mx > 0:
        ok = ok[:mx]
    (bd / "logs" / f"run_list_{job}.txt").write_text("".join(s + "\n" for s in ok))
    with open(bd / "logs" / f"sha256_skipped_{job}.tsv", "w") as f:
        f.write("sample_id\tfile_status\n")
        for s, bad in skipped:
            f.write(f"{s}\t{';'.join(k + '=' + v for k, v in bad.items())}\n")
    print(f"prepare: specimens={len(samples)} todo={len(todo)} sha256_ok_to_run={len(ok)} skipped={len(skipped)}")


if __name__ == "__main__":
    {"check-list": check_list, "prepare": prepare}[sys.argv[1]](sys.argv[2:])

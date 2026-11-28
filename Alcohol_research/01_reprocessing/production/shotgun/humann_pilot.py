#!/usr/bin/env python3
"""One-specimen HUMAnN pilot watcher (added 2026-11-07).

Run in tmux session alc4603_humann_pilot. Steps:
1. Wait until the scheduler launches the first humann task (slots.humann=1, gate open).
2. Immediately set slots.humann=0 in config/scheduler.json (atomic write, backup kept) so
   no second specimen starts; the running task is unaffected.
3. Sample the task's process group (the scheduler starts each task in its own session,
   so sid == task pid) every 10 s: summed RSS and max per-process VmHWM -> peak memory.
4. When the task is terminal, verify the outputs: genefamilies/pathabundance/pathcoverage
   non-empty with data rows, and regroup genefamilies to KO and level-4 EC
   (humann_regroup_table uniref90_ko / uniref90_level4ec) with >0 grouped features.
5. Write audit/humann_pilot/PILOT_REPORT.{json,md}. If every check passes, restore
   slots.humann=4; otherwise leave it at 0 for manual review.
Every config change is appended to TASK_CONTEXT.md (change log) and logs/humann_pilot.log.
"""
import json, os, shutil, sqlite3, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path

R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
CFG = R / "config/scheduler.json"
OUT = R / "audit/humann_pilot"
LOG = R / "logs/humann_pilot.log"
CONDA = "${CONDA_ROOT}/etc/profile.d/conda.sh"
RESTORE_SLOTS = 4


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg):
    with open(LOG, "a") as f:
        f.write(f"[{now()}] {msg}\n")


def changelog(msg):
    with open(R / "TASK_CONTEXT.md", "a") as f:
        f.write(f"- {now()} [humann_pilot.py, automatic] {msg}\n")


def set_humann_slots(n, why):
    c = json.loads(CFG.read_text())
    old = c["slots"]["humann"]
    if old == n:
        return
    bk = R / "config/_backup_20261107" / f"scheduler.json.before_humann_slots_{n}_{now().replace(':', '')}"
    shutil.copy2(CFG, bk)
    c["slots"]["humann"] = n
    tmp = CFG.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(c, indent=2) + "\n")
    json.loads(tmp.read_text())
    os.replace(tmp, CFG)
    log(f"slots.humann {old} -> {n} ({why}); backup {bk}")
    changelog(f"config/scheduler.json slots.humann {old} -> {n}: {why} (backup {bk.name})")


def db():
    return sqlite3.connect(f"file:{R}/state/state.sqlite?mode=ro", uri=True, timeout=60)


def task_row(tid=None):
    con = db(); con.row_factory = sqlite3.Row
    if tid:
        r = con.execute("SELECT * FROM tasks WHERE task_id=?", (tid,)).fetchone()
    else:
        r = con.execute("SELECT * FROM tasks WHERE stage='humann' AND status='running' ORDER BY started LIMIT 1").fetchone()
    con.close()
    return dict(r) if r else None


def group_mem(sid):
    """Return (sum RSS kB, max VmHWM kB, n procs) for processes in session sid."""
    tot, hwm, n = 0, 0, 0
    for p in Path("/proc").iterdir():
        if not p.name.isdigit():
            continue
        try:
            stat = (p / "stat").read_text()
            fields = stat[stat.rindex(")") + 2:].split()
            if int(fields[3]) != sid:  # field 6 (session) -> index 3 after state
                continue
            st = (p / "status").read_text()
            d = {l.split(":")[0]: l.split(":")[1].strip() for l in st.splitlines() if ":" in l}
            tot += int(d.get("VmRSS", "0 kB").split()[0])
            hwm = max(hwm, int(d.get("VmHWM", "0 kB").split()[0]))
            n += 1
        except (FileNotFoundError, ProcessLookupError, ValueError, IndexError):
            continue
    return tot, hwm, n


def count_rows(f):
    with open(f) as h:
        head = h.readline()
        rows = [l.split("\t", 1)[0] for l in h if l.strip()]
    return head, rows


def verify(t):
    study, sid = t["study"], t["sample_id"]
    d = RES / study / "06_humann/per_sample"
    checks, ok = {}, True
    for k in ("genefamilies", "pathabundance", "pathcoverage"):
        f = d / f"{sid}_{k}.tsv"
        if not f.exists() or f.stat().st_size == 0:
            checks[k] = {"ok": False, "why": "missing/empty"}; ok = False; continue
        head, rows = count_rows(f)
        unstrat = [r for r in rows if "|" not in r]
        good = sid in head and len(unstrat) > 2
        checks[k] = {"ok": good, "bytes": f.stat().st_size, "rows": len(rows), "unstratified_rows": len(unstrat),
                     "header_has_sample": sid in head}
        ok &= good
    gf = d / f"{sid}_genefamilies.tsv"
    if gf.exists():
        try:
            vals = {}
            with open(gf) as h:
                h.readline()
                for l in h:
                    a = l.rstrip("\n").split("\t")
                    if "|" not in a[0]:
                        vals[a[0]] = float(a[1])
            tot = sum(vals.values())
            checks["genefamilies"]["unmapped_fraction_rpk"] = round(vals.get("UNMAPPED", 0) / tot, 4) if tot else None
        except Exception as e:  # informative only
            checks["genefamilies"]["unmapped_fraction_rpk"] = f"error {e}"
        for grp, name in (("uniref90_ko", "KO"), ("uniref90_level4ec", "EC")):
            o = OUT / f"{sid}_genefamilies_{name}.tsv"
            cmd = f"source {CONDA} && conda activate humann39 && humann_regroup_table -i {gf} -g {grp} -o {o}"
            rc = subprocess.call(cmd, shell=True, executable="/bin/bash", stdout=open(OUT / f"regroup_{name}.log", "w"), stderr=subprocess.STDOUT)
            if rc != 0 or not o.exists():
                checks[f"regroup_{name}"] = {"ok": False, "rc": rc}; ok = False; continue
            _, rows = count_rows(o)
            feats = [r for r in rows if "|" not in r and r not in ("UNMAPPED", "UNGROUPED")]
            checks[f"regroup_{name}"] = {"ok": len(feats) > 0, "grouped_features": len(feats), "file": str(o)}
            ok &= len(feats) > 0
    return ok, checks


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log("pilot watcher started; waiting for the first humann task")
    t = None
    while t is None:
        t = task_row()
        if t is None:
            time.sleep(10)
    tid, pid = t["task_id"], int(t["pid"])
    set_humann_slots(0, f"pilot: only {tid} may run until its outputs are verified")
    log(f"pilot task {tid} pid={pid} started={t['started']}")
    peak_rss, peak_hwm, samples = 0, 0, 0
    while True:
        r = task_row(tid)
        if r["status"] != "running":
            break
        rss, hwm, n = group_mem(pid)
        peak_rss, peak_hwm = max(peak_rss, rss), max(peak_hwm, hwm)
        samples += 1
        if samples % 60 == 0:
            log(f"running; current group RSS {rss / 1048576:.1f} GiB in {n} procs; peak {peak_rss / 1048576:.1f} GiB")
        time.sleep(10)
    r = task_row(tid)
    try:
        dur = (datetime.strptime(r["finished"], "%Y-%m-%dT%H:%M:%SZ") - datetime.strptime(r["started"], "%Y-%m-%dT%H:%M:%SZ")).total_seconds()
    except Exception:
        dur = None
    rep = {"task_id": tid, "status": r["status"], "reason": r["reason"], "started": r["started"], "finished": r["finished"],
           "duration_h": round(dur / 3600, 2) if dur else None, "threads": json.loads(CFG.read_text())["threads"]["humann"],
           "peak_group_rss_gib": round(peak_rss / 1048576, 2), "peak_single_process_vmhwm_gib": round(peak_hwm / 1048576, 2),
           "memory_samples_10s": samples, "task_log": r["log"]}
    if r["status"] == "success":
        ok, checks = verify(r)
    else:
        ok, checks = False, {"task": "not successful"}
    rep.update({"all_checks_pass": ok, "checks": checks, "report_utc": now()})
    (OUT / "PILOT_REPORT.json").write_text(json.dumps(rep, indent=1))
    md = ["# HUMAnN single-sample pilot report", "", f"- task: {tid}", f"- state: {r['status']} ({r['reason']})",
          f"- start/end: {r['started']} → {r['finished']}; elapsed {rep['duration_h']} h; threads={rep['threads']}",
          f"- peak memory: process-group RSS sum {rep['peak_group_rss_gib']} GiB; single-process VmHWM {rep['peak_single_process_vmhwm_gib']} GiB (sampled every 10 s)",
          f"- all checks passed: {ok}", "", "```json", json.dumps(checks, indent=1, ensure_ascii=False), "```"]
    (OUT / "PILOT_REPORT.md").write_text("\n".join(md) + "\n")
    log(f"pilot finished: status={r['status']} ok={ok} duration_h={rep['duration_h']} peak_rss_gib={rep['peak_group_rss_gib']}")
    if ok:
        set_humann_slots(RESTORE_SLOTS, f"pilot {tid} verified (3 outputs non-empty, KO/EC regroup OK; "
                         f"{rep['duration_h']} h, peak RSS {rep['peak_group_rss_gib']} GiB); see audit/humann_pilot/PILOT_REPORT.md")
    else:
        changelog(f"pilot {tid} did NOT pass verification; slots.humann left at 0; see audit/humann_pilot/PILOT_REPORT.md")


if __name__ == "__main__":
    main()

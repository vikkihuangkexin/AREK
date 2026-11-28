#!/usr/bin/env python3
"""Alcohol 4603 server reprocessing orchestrator.

Detached, checkpointed scheduler for the planned_owner=Server queues
(S01/S02/S03/S04). State lives in a SQLite database inside the run management
directory under Results/. Every task is (stage, unit). Stage handlers are
external scripts, so they can be fixed without restarting the scheduler.

Commands
  init      build or refresh the task table from the plan inputs (idempotent;
            never resets tasks that already succeeded)
  run       main loop (intended to run inside tmux); resumes after restart:
            tasks left 'running' by a dead process are re-queued
  status    print a summary table
  requeue   reset tasks of a stage/status back to pending
  stop      ask a running loop to finish current tasks and exit

Statuses: pending, waiting (dependency or resource), running, success,
reused, failed (retries exhausted), blocked (needs a decision or missing
resource), skipped_duplicate, not_applicable, mem_hold (terminated by memguard
under memory pressure; memguard re-queues it when memory has recovered).
"""
import argparse, json, os, re, signal, sqlite3, subprocess, shutil, sys, time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

RUN_DIR = Path(os.environ.get("ALC_RUN_DIR", "${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"))
CODE = Path(__file__).resolve().parent
RESULTS = Path("${ALCOHOL_ROOT}/Results")
SCRATCH_ROOT = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603")  # shotgun_run_worker.sh SCRATCH default
DB = RUN_DIR / "state" / "state.sqlite"
STOP = RUN_DIR / "state" / "STOP"
CFG = RUN_DIR / "config" / "scheduler.json"
# 2026-11-15: memguard writes <MG_DIR>/<task>.json just before it terminates a task that stayed paused > 30 min
MG_DIR = RUN_DIR / "state" / "memguard_terminated"

DEFAULT_CFG = {
    "slots": {"shotgun_run": 6, "specimen_aggregate": 2, "humann": 2, "study_merge": 1,
              "picrust2": 1, "s16_reprocess": 1, "study_analysis": 1, "audit": 1},
    "threads": {"shotgun_run": 8, "humann": 16, "picrust2": 8},
    "min_free_tb_for_new_download": 2.0,
    "max_attempts": 3,
    "poll_seconds": 30,
    "max_load_per_core": 0.9,
}
NO_RETRY = ("colour-space", "constant (SRA-lite", "not found on NCBI", "spot count", "unexpected ENA file count")


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def cfg():
    if not CFG.exists():
        CFG.parent.mkdir(parents=True, exist_ok=True)
        CFG.write_text(json.dumps(DEFAULT_CFG, indent=2))
    c = json.loads(CFG.read_text())
    for k, v in DEFAULT_CFG.items():
        c.setdefault(k, v)
    return c


def connect():
    DB.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(DB, timeout=60)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("""CREATE TABLE IF NOT EXISTS tasks(
        task_id TEXT PRIMARY KEY, stage TEXT, unit TEXT, queue_id TEXT, study TEXT,
        sample_id TEXT, priority INTEGER, status TEXT, attempt INTEGER DEFAULT 0,
        pid INTEGER, started TEXT, finished TEXT, reason TEXT, log TEXT,
        payload TEXT, deps TEXT, updated TEXT)""")
    con.execute("""CREATE TABLE IF NOT EXISTS events(ts TEXT, task_id TEXT, status TEXT, reason TEXT)""")
    con.execute("CREATE INDEX IF NOT EXISTS i_stage ON tasks(stage, status)")
    return con


def set_status(con, tid, status, reason=None, **kw):
    sets = {"status": status, "updated": now()}
    if reason is not None:
        sets["reason"] = reason[:2000]
    sets.update(kw)
    con.execute(f"UPDATE tasks SET {', '.join(k + '=?' for k in sets)} WHERE task_id=?", [*sets.values(), tid])
    con.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, status, (reason or "")[:500]))
    con.commit()


def upsert(con, tid, stage, unit, queue_id, study, sample_id, priority, status, payload, deps, reason=""):
    row = con.execute("SELECT status FROM tasks WHERE task_id=?", (tid,)).fetchone()
    if row is None:
        con.execute("INSERT INTO tasks(task_id,stage,unit,queue_id,study,sample_id,priority,status,payload,deps,reason,updated)"
                    " VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                    (tid, stage, unit, queue_id, study, sample_id, priority, status, json.dumps(payload), json.dumps(deps), reason, now()))
    else:
        # keep progress; refresh payload/deps/priority; allow init to (un)block non-terminal tasks
        con.execute("UPDATE tasks SET payload=?, deps=?, priority=? WHERE task_id=?", (json.dumps(payload), json.dumps(deps), priority, tid))
        old = row["status"]
        change = (old in ("pending", "waiting") and status in ("blocked", "skipped_duplicate", "not_applicable", "waiting")) or \
                 (old == "blocked" and status == "pending")  # explicit unblock by a revised init rule
        if change and status != old:
            con.execute("UPDATE tasks SET status=?, reason=? WHERE task_id=?", (status, reason, tid))


# --------------------------------------------------------------------------- init
def build(con):
    inp = RUN_DIR / "inputs"
    plan = pd.read_csv(inp / "current_4603_processing_plan.tsv", sep="\t", dtype=str)
    man = pd.read_csv(inp / "current_run_manifest.tsv", sep="\t", dtype=str)
    ena = pd.read_csv(RUN_DIR / "audit" / "ena_run_metadata_server.tsv", sep="\t", dtype=str)
    plan = plan[plan.planned_owner == "Server"].copy()
    man = man[man.planned_owner == "Server"].merge(ena, on="run_accession", how="left")
    sizes = plan.groupby("Study").size().to_dict()
    # 2026-11-08: per-run source overrides (ENA with md5) survive a re-init; without this `init` resets them to s3
    src_over = {}
    sof = RUN_DIR / "config" / "run_source_overrides.tsv"
    if sof.exists():
        for _, q in pd.read_csv(sof, sep="\t", dtype=str).iterrows():
            src_over[q.run_accession] = q.source

    def prio(r):
        p = 0 if str(r.frozen_prediction_616) in ("True", "true", "1") else 1000
        return p + min(sizes.get(r.Study, 0), 999)

    # ---------------- shotgun: run-level tasks, specimen aggregation, HUMAnN, study merge
    sg = plan[plan.assay == "shotgun"]
    run_rows = []
    for _, r in sg.iterrows():
        runs = man[man.sample_id == r.sample_id].copy()
        runs["rc"] = pd.to_numeric(runs.read_count, errors="coerce")
        runs["bc"] = pd.to_numeric(runs.base_count, errors="coerce")
        runs = runs.sort_values("run_accession")
        seen, keep, dup = {}, [], {}
        for _, x in runs.iterrows():
            key = (x.rc, x.bc)
            if pd.notna(x.rc) and key in seen:
                dup[x.run_accession] = seen[key]
            else:
                seen[key] = x.run_accession
                keep.append(x)
        # technical relationship of the retained runs
        bs = {x.sample_accession for x in keep}
        alias = {re.sub(r"_Run\d+$", "", str(x.sample_alias)) for x in keep}
        if len(keep) <= 1:
            relation = "single_run"
        elif len(bs) == 1:
            relation = "same_biosample_technical_runs"
        elif len(alias) == 1:
            relation = "same_subject_alias_run_suffix_technical_runs"
        else:
            relation = "distinct_biosamples_needs_review"
        deps = []
        for x in runs.itertuples():
            tid = f"shotgun_run:{r.Study}:{x.run_accession}"
            payload = {"run": x.run_accession, "layout": x.library_layout, "platform": x.instrument_platform,
                       "model": x.instrument_model, "read_count": x.read_count, "base_count": x.base_count,
                       "sample_accession": x.sample_accession, "sample_alias": x.sample_alias}
            if x.run_accession in dup:
                upsert(con, tid, "shotgun_run", x.run_accession, r.queue_id, r.Study, r.sample_id, prio(r),
                       "skipped_duplicate", payload, [], f"identical read/base counts to {dup[x.run_accession]} (duplicate upload)")
                continue
            if r.Study == "PRJEB18041":
                status, reason = "not_applicable", "not applicable for reprocessing (user decision 2026-11-06): SOLiD colour-space, no conversion; external author MetaPhlAn2 classification retained"
            elif r.Study == "PRJNA613834":
                raw = Path(f"${ALCOHOL_ROOT}/rawdata/human/PRJNA613834/fastq/{x.run_accession}_1.fastq.gz")
                payload["source"] = f"local:{raw},{str(raw).replace('_1.fastq.gz', '_2.fastq.gz')}"
                status, reason = "pending", ""
            else:
                payload["source"] = src_over.get(x.run_accession, f"s3:{x.read_count if pd.notna(x.rc) else 'NA'}")
                status, reason = "pending", ""
            if relation == "distinct_biosamples_needs_review" and status == "pending":
                status, reason = "blocked", "runs of this specimen map to distinct BioSamples without a shared subject alias; technical relationship unverified"
            upsert(con, tid, "shotgun_run", x.run_accession, r.queue_id, r.Study, r.sample_id, prio(r), status, payload, [], reason)
            deps.append(tid)
            run_rows.append((r.sample_id, x.run_accession, relation))
        agg = f"specimen_aggregate:{r.Study}:{r.sample_id}"
        upsert(con, agg, "specimen_aggregate", r.sample_id, r.queue_id, r.Study, r.sample_id, prio(r), "waiting",
               {"relation": relation, "runs": [d.split(":")[-1] for d in deps], "duplicates": dup}, deps)
        # 2026-11-08 (user decision): HUMAnN input = per-specimen subsample to 10M reads (5M pairs)
        sub = f"humann_subsample:{r.Study}:{r.sample_id}"
        upsert(con, sub, "humann_subsample", r.sample_id, r.queue_id, r.Study, r.sample_id, prio(r) + 2000,
               "waiting", {}, [agg])
        upsert(con, f"humann:{r.Study}:{r.sample_id}", "humann", r.sample_id, r.queue_id, r.Study, r.sample_id, prio(r) + 5000,
               "waiting", {"input": "subsampled_10M"}, [sub])
    for study, g in sg.groupby("Study"):
        q = g.queue_id.iloc[0]
        deps = [f"specimen_aggregate:{study}:{s}" for s in g.sample_id]
        upsert(con, f"study_merge:{study}", "study_merge", study, q, study, "", 10, "waiting", {"assay": "shotgun"}, deps)
        upsert(con, f"study_analysis:{study}", "study_analysis", study, q, study, "", 20, "waiting", {"assay": "shotgun"}, [f"study_merge:{study}"])
        upsert(con, f"humann_merge:{study}", "humann_merge", study, q, study, "", 30, "waiting", {"assay": "shotgun"},
               [f"humann:{study}:{s}" for s in g.sample_id])
        upsert(con, f"functional_analysis:{study}", "functional_analysis", study, q, study, "", 40, "waiting", {"assay": "shotgun"},
               [f"humann_merge:{study}", f"study_merge:{study}"])

    # ---------------- 16S study-level tasks
    s16 = plan[plan.assay == "16S"]
    for study, g in s16.groupby("Study"):
        q = g.queue_id.iloc[0]
        if study == "PRJNA525701":
            upsert(con, f"identity_review:{study}", "identity_review", study, q, study, "", 1, "pending", {}, [])
            first = [f"identity_review:{study}"]
        else:
            first = []
        reproc = {"PRJNA698746": "old OTU table retains only 1-49 reads/sample after merge-pairs (root cause of failed PICRUSt2 validation)",
                  "PRJNA378267": "old 04_export produced by DADA2 forward-only (ASV), incompatible with the frozen QIIME2/vsearch OTU97 route"}
        if study in reproc:
            upsert(con, f"s16_reprocess:{study}", "s16_reprocess", study, q, study, "", 2, "waiting" if first else "pending",
                   {"reason": reproc[study]}, first)
            first = [f"s16_reprocess:{study}"]
        pic_status, pic_reason = ("waiting", "")
        if study == "PRJNA634528":
            pic_status = "blocked"
            pic_reason = ("Ion Torrent 16S multi-region design; region assignment/integration policy must be frozen jointly "
                          "with Biomni PRJNA575744 before PICRUSt2 (see audit/PRJNA634528_multiregion)")
        if pic_status != "blocked":
            pic_status = "waiting" if first else "pending"
        upsert(con, f"picrust2:{study}", "picrust2", study, q, study, "", 3, pic_status, {"assay": "16S"}, first, pic_reason)
        upsert(con, f"study_analysis:{study}", "study_analysis", study, q, study, "", 20, "waiting", {"assay": "16S"}, first)
        upsert(con, f"functional_analysis:{study}", "functional_analysis", study, q, study, "", 40,
               "blocked" if pic_status == "blocked" else "waiting", {"assay": "16S"}, [f"picrust2:{study}", f"study_analysis:{study}"],
               pic_reason)
    con.commit()


# --------------------------------------------------------------------------- run loop
def pid_alive(pid):
    if not pid:
        return False
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    try:  # zombie check
        st = Path(f"/proc/{pid}/stat").read_text().split()[2]
        return st != "Z"
    except Exception:
        return True


_INFLIGHT = {"ts": 0, "bytes": 0}


def inflight_read_bytes(max_age=300):
    """Bytes of host-depleted reads currently held under Results/*/02_qc_host_removed/nonhuman_fastq
    (cached; file metadata only)."""
    if time.time() - _INFLIGHT["ts"] < max_age:
        return _INFLIGHT["bytes"]
    tot = 0
    for d in RESULTS.glob("*/02_qc_host_removed/nonhuman_fastq"):
        try:
            for e in os.scandir(d):
                if e.name.endswith(".fastq.gz") and e.is_file():
                    tot += e.stat().st_size
        except FileNotFoundError:
            pass
    # 2026-11-08 (subsampling): HUMAnN inputs waiting for Vista (subsampled) and the full-depth reads
    # kept for the depth-sensitivity specimens
    for pat in ("*/06_humann/input_subsampled", "*/06_humann/input_full_depth"):
        for d in RESULTS.glob(pat):
            try:
                for e in os.scandir(d):
                    if e.name.endswith(".fastq.gz") and e.is_file():
                        tot += e.stat().st_size
            except FileNotFoundError:
                pass
    # 2026-11-08 fix: also count worker scratch (raw .sra/FASTQ downloads). Failed runs used to
    # leave ~2.6 TB here that the budget never saw (only nonhuman_fastq was counted).
    for sd in SCRATCH_ROOT.iterdir() if SCRATCH_ROOT.exists() else []:
        if sd.name == "humann" or not sd.is_dir():
            continue
        for root, _, files in os.walk(sd):
            for f in files:
                try:
                    tot += os.lstat(os.path.join(root, f)).st_size
                except FileNotFoundError:
                    pass
    _INFLIGHT.update(ts=time.time(), bytes=tot)
    return tot


def projected_read_bytes(payload, bytes_per_base):
    try:
        return float(payload.get("base_count") or 0) * bytes_per_base
    except Exception:
        return 0.0


def free_tb(path="${DATA_MOUNT}"):
    return shutil.disk_usage(path).free / 1e12


def command_for(t, c):
    stage, p = t["stage"], json.loads(t["payload"] or "{}")
    log = RUN_DIR / "logs" / "tasks" / stage / (t["task_id"].replace(":", "__").replace("/", "_") + f".attempt{t['attempt'] + 1}.log")
    log.parent.mkdir(parents=True, exist_ok=True)
    k = 1
    while log.exists():  # 2026-11-08: a manual requeue resets attempt; never overwrite an earlier log
        log = log.with_name(log.name.replace(".log", "") .split(".re")[0] + f".re{k}.log"); k += 1
    env = dict(os.environ, ALC_RUN_DIR=str(RUN_DIR))
    if stage == "shotgun_run":
        env["THREADS"] = str(c["threads"]["shotgun_run"])
        cmd = ["bash", str(CODE / "shotgun_run_worker.sh"), t["study"], p["run"], p["source"]]
    else:
        script = CODE / "stages" / f"{stage}.py"
        env["STAGE_THREADS"] = str(c["threads"].get(stage, 4))
        cmd = [sys.executable, str(script), "--task-id", t["task_id"], "--study", t["study"], "--unit", t["unit"]]
    return cmd, log, env


def mg_marker(tid):
    return MG_DIR / (tid.replace(":", "__").replace("/", "_") + ".json")


def memguard_hold(con, tid, t):
    """2026-11-15 (user rule): a scheduler task that memguard terminated under memory pressure goes to 'mem_hold'
    (not launched; the attempt is not counted). memguard sets it back to 'pending' once memory has recovered."""
    mk = mg_marker(tid)
    if not mk.exists():
        return False
    try:
        info = json.loads(mk.read_text())
    except ValueError:
        info = {}
    set_status(con, tid, "mem_hold",
               f"memguard: terminated under memory pressure at {info.get('utc', '?')} (paused {info.get('paused_min', '?')} min, "
               f"{info.get('rss_gb', '?')} GB); re-queued automatically when memory recovers",
               finished=now(), pid=None, attempt=max((t["attempt"] or 1) - 1, 0))
    mk.unlink()
    log(f"{tid} -> mem_hold (terminated by memguard)")
    return True


def deps_state(con, deps):
    if not deps:
        return "ready"
    rows = con.execute(f"SELECT status FROM tasks WHERE task_id IN ({','.join('?' * len(deps))})", deps).fetchall()
    st = [r["status"] for r in rows]
    if len(st) < len(deps):
        return "missing"
    if all(s in ("success", "reused", "partial", "skipped_duplicate", "failed", "blocked", "not_applicable") for s in st):
        return "terminal"
    return "open"


def loop(args):
    c = cfg()
    con = connect()
    procs = {}
    hb = RUN_DIR / "state" / "scheduler_heartbeat.json"
    # recovery: anything 'running' without a live pid is re-queued
    adopted = {}
    for r in con.execute("SELECT task_id,pid,log FROM tasks WHERE status='running'").fetchall():
        if not pid_alive(r["pid"]):
            set_status(con, r["task_id"], "pending", "re-queued after scheduler restart (previous process not alive)")
        else:
            adopted[r["task_id"]] = (r["pid"], r["log"])
            log(f"adopted running task {r['task_id']} pid={r['pid']}")
    if STOP.exists():
        STOP.unlink()
    log(f"scheduler started pid={os.getpid()}")
    while True:
        c = cfg()
        # reap
        for tid, (pr, logf) in list(procs.items()):
            rc = pr.poll()
            if rc is None:
                continue
            del procs[tid]
            t = con.execute("SELECT * FROM tasks WHERE task_id=?", (tid,)).fetchone()
            tail = ""
            try:
                txt = Path(logf).read_text(errors="ignore")
                reasons = [l for l in txt.splitlines() if l.startswith("REASON\t")]
                tail = reasons[-1] if reasons else "\n".join(txt.splitlines()[-5:])
                status_line = [l for l in txt.splitlines() if l.startswith("STAGE_STATUS\t")]
            except Exception:
                status_line = []
            if rc == 0:
                st = status_line[-1].split("\t")[1] if status_line else "success"
                rs = status_line[-1].split("\t", 2)[2] if status_line and len(status_line[-1].split("\t")) > 2 else ""
                set_status(con, tid, st, rs, finished=now(), pid=None)
                log(f"{tid} -> {st}")
                mg_marker(tid).unlink(missing_ok=True)
            elif memguard_hold(con, tid, t):
                pass
            else:
                att = t["attempt"]
                if any(k in tail for k in NO_RETRY) or att >= c["max_attempts"]:
                    set_status(con, tid, "failed", f"exit={rc}; {tail}", finished=now(), pid=None)
                    log(f"{tid} -> failed ({tail[:120]})")
                elif rc == 3:  # handler signalled a block
                    set_status(con, tid, "blocked", tail, finished=now(), pid=None)
                else:
                    set_status(con, tid, "pending", f"retry after exit={rc}; {tail}", pid=None)
                    log(f"{tid} -> retry ({tail[:120]})")
        for tid, (pid, logf) in list(adopted.items()):
            if pid_alive(pid):
                continue
            del adopted[tid]
            txt = Path(logf).read_text(errors="ignore") if logf and Path(logf).exists() else ""
            lines = txt.splitlines()
            sl = [l for l in lines if l.startswith("STAGE_STATUS\t")]
            ok = bool(sl) or (tid.startswith("shotgun_run:") and lines and lines[-1].rstrip().endswith("complete"))
            if ok:
                parts = sl[-1].split("\t", 2) if sl else ["", "success", ""]
                set_status(con, tid, parts[1], parts[2] if len(parts) > 2 else "", finished=now(), pid=None)
            elif memguard_hold(con, tid, con.execute("SELECT * FROM tasks WHERE task_id=?", (tid,)).fetchone()):
                pass
            else:
                rs = [l for l in lines if l.startswith("REASON\t")]
                set_status(con, tid, "pending", "adopted process ended without success marker; " + (rs[-1] if rs else ""), pid=None)
            log(f"adopted {tid} ended -> {'ok' if ok else 'requeued'}")
        if STOP.exists() and not procs and not adopted:
            log("stop requested; exiting")
            break
        # promote waiting tasks whose deps are terminal
        for r in con.execute("SELECT task_id,deps FROM tasks WHERE status='waiting'").fetchall():
            ds = deps_state(con, json.loads(r["deps"] or "[]"))
            if ds in ("ready", "terminal"):
                set_status(con, r["task_id"], "pending", "dependencies terminal")
        # launch
        launched_any = False
        if not STOP.exists():
            running_by_stage = {}
            for tid in list(procs) + list(adopted):
                s = tid.split(":")[0]
                running_by_stage[s] = running_by_stage.get(s, 0) + 1
            load_ok = os.getloadavg()[0] < c["max_load_per_core"] * os.cpu_count()
            for stage, slots in c["slots"].items():
                free = slots - running_by_stage.get(stage, 0)
                if free <= 0:
                    continue
                if stage == "shotgun_run" and (free_tb() < c["min_free_tb_for_new_download"] or not load_ok):
                    continue
                gate = c.get("gates", {}).get(stage)
                if gate and not all(Path(g).exists() for g in ([gate] if isinstance(gate, str) else gate)):
                    continue  # required resource (e.g. database) not ready yet
                if stage == "humann" and not load_ok:
                    continue
                rows = con.execute("SELECT * FROM tasks WHERE stage=? AND status='pending' ORDER BY priority, task_id LIMIT ?",
                                   (stage, free)).fetchall()
                if stage == "shotgun_run":
                    # in-flight budget for host-depleted reads (user decision 2026-11-06: ~2 TB)
                    # per running/new Run: kept host-depleted reads + transient raw scratch (.sra ~0.4 B/base +
                    # uncompressed FASTQ ~2.3 B/base); 2026-11-08 fix, raw scratch was not projected before
                    bpb = c.get("nonhuman_bytes_per_base", 0.6) + c.get("raw_scratch_bytes_per_base", 2.7)
                    budget = c.get("inflight_reads_budget_tb", 2.0) * 1e12
                    used = inflight_read_bytes()
                    run_proj = sum(projected_read_bytes(json.loads(x["payload"] or "{}"), bpb)
                                   for x in con.execute("SELECT payload FROM tasks WHERE stage='shotgun_run' AND status='running'"))
                    keep = []
                    for t in rows:
                        need = projected_read_bytes(json.loads(t["payload"] or "{}"), bpb)
                        if used + run_proj + need > budget:
                            break
                        run_proj += need
                        keep.append(t)
                    rows = keep
                for t in rows:
                    if not (CODE / "stages" / f"{stage}.py").exists() and stage != "shotgun_run":
                        continue  # handler not yet deployed; leave pending
                    cmd, logf, env = command_for(t, c)
                    fh = open(logf, "w")
                    pr = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env, start_new_session=True)
                    procs[t["task_id"]] = (pr, logf)
                    set_status(con, t["task_id"], "running", "", pid=pr.pid, started=now(), log=str(logf), attempt=t["attempt"] + 1)
                    log(f"launch {t['task_id']} pid={pr.pid}")
                    launched_any = True
        # also adopt handler-less stages for the status file
        hb.write_text(json.dumps({"ts": now(), "pid": os.getpid(), "running": {**{k: v[0].pid for k, v in procs.items()}, **{k: v[0] for k, v in adopted.items()}},
                                  "free_tb": round(free_tb(), 3), "load1": os.getloadavg()[0],
                                  "inflight_reads_tb": round(inflight_read_bytes() / 1e12, 3)}, indent=1))
        time.sleep(2 if launched_any else c["poll_seconds"])


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def status(_):
    con = connect()
    df = pd.read_sql("SELECT stage, queue_id, study, status FROM tasks", con)
    print(df.pivot_table(index=["stage"], columns="status", aggfunc="size", fill_value=0).to_string())


def requeue(a):
    """Requeue tasks of one stage/status, optionally narrowed by study, reason substring or an
    explicit task-id list; --to waiting lets dependency promotion decide when they start."""
    con = connect()
    q = "UPDATE tasks SET status=?, reason=?, attempt=0, pid=NULL, updated=? WHERE stage=? AND status=?"
    args_ = [a.to, a.note or "manual requeue", now(), a.stage, a.status]
    if a.study:
        q += " AND study=?"; args_.append(a.study)
    if a.reason_like:
        q += " AND reason LIKE ?"; args_.append(f"%{a.reason_like}%")
    if a.task_ids:
        ids = [x.strip() for x in Path(a.task_ids).read_text().split() if x.strip()]
        q += f" AND task_id IN ({','.join('?' * len(ids))})"; args_ += ids
    n = con.execute(q, args_).rowcount
    con.commit()
    print(f"requeued {n} -> {a.to}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("init"); sub.add_parser("run"); sub.add_parser("status"); sub.add_parser("stop")
    rq = sub.add_parser("requeue"); rq.add_argument("--stage", required=True); rq.add_argument("--status", default="failed")
    rq.add_argument("--study"); rq.add_argument("--reason-like"); rq.add_argument("--task-ids", help="file with task ids")
    rq.add_argument("--to", default="pending", choices=["pending", "waiting"]); rq.add_argument("--note")
    a = ap.parse_args()
    if a.cmd == "init":
        con = connect(); build(con); status(a)
    elif a.cmd == "run":
        loop(a)
    elif a.cmd == "status":
        status(a)
    elif a.cmd == "stop":
        STOP.parent.mkdir(parents=True, exist_ok=True); STOP.write_text(now()); print("stop requested")
    elif a.cmd == "requeue":
        requeue(a)


if __name__ == "__main__":
    main()

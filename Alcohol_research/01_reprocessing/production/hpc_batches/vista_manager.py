#!/usr/bin/env python3
"""Server-side manager of the HUMAnN batches on TACC Vista (tmux alc4603_vista).

Runs on the server only. All Vista access goes through ./vssh: serial (flock), over the user's
ControlMaster, never opening a new connection when the master is gone. Only light operations run
on the login node (rsync, sbatch, sacct, ls, mv, rm); sha256 checks run inside the Slurm jobs.
Failure policy (user, 2026-11-08): wait >= 15 min, retry once; if it still fails, halt and raise a
"needs attention" item in PROGRESS_LATEST.md until the user logs in again (new master pid).

Batch = $SCRATCH/alcohol/batches/batch_NNN/{input,output,logs} + samples.tsv + input.sha256; one
single-node job (humann_batch.sbatch). Cycle: refresh jobs (sacct) -> list output flags -> pull DONE
specimens -> verify (verify_humann_outputs.py) -> integrate into Results/<Study>/06_humann/per_sample ->
humann task success -> delete the subsampled reads on Vista and on the server -> carry unfinished
specimens into the next batch -> build/upload/submit new batches (up to max_jobs).
Tasks in a batch have status 'remote' (ignored by the orchestrator, non-terminal for dependants).

Usage: vista_manager.py loop | once | register-batch-001 | status
Config: <run>/config/vista.json (re-read every cycle). State: tables vista_batches, vista_items,
vista_jobs in state.sqlite; state/vista_status.json for monitor.py; logs/vista/su_ledger.tsv.
"""
import concurrent.futures as cf, hashlib, json, math, os, shutil, sqlite3, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
CODE = Path(__file__).resolve().parent
VSSH = str(CODE / "vssh")   # install vssh.template as ./vssh (set HPC_SSH_ALIAS and RUN_DIR)
DB = RUN / "state/state.sqlite"; CFG = RUN / "config/vista.json"; STATUS = RUN / "state/vista_status.json"
HALT = RUN / "state/VISTA_HALT"; LEDGER = RUN / "logs/vista/su_ledger.tsv"
UP = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603/vista_upload")
BACK = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603/vista_staging")
REG = RUN / "audit/vista/batches"
VERIFY = CODE.parent / "verify_humann_outputs.py"
PY = "${CONDA_ROOT}/envs/alcohol/bin/python3"
TERMINAL = {"COMPLETED", "FAILED", "TIMEOUT", "CANCELLED", "NODE_FAIL", "OUT_OF_MEMORY", "PREEMPTED", "BOOT_FAIL", "DEADLINE"}
ACTIVE_ITEM = ("assigned",)
PM_RESUMED = RUN / "state/VISTA_PM_RESUMED"; PM_AUDIT = RUN / "state/vista_pm_audit.md"; TT_FLAG = RUN / "state/VISTA_TIMEOUT_TEST"
LOG_END_RECORD = "Output files created:"   # written by HUMAnN only on normal completion


class VistaError(RuntimeError):
    pass


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(m):
    print(f"[{now()}] {m}", flush=True)


def cfg():
    return json.loads(CFG.read_text())


def connect():
    c = sqlite3.connect(DB, timeout=120); c.row_factory = sqlite3.Row
    c.execute("""CREATE TABLE IF NOT EXISTS vista_batches(batch TEXT PRIMARY KEY, kind TEXT, status TEXT, n INTEGER, created TEXT, updated TEXT)""")
    c.execute("""CREATE TABLE IF NOT EXISTS vista_items(sample_id TEXT PRIMARY KEY, task_id TEXT, study TEXT, batch TEXT, status TEXT,
                 attempts INTEGER DEFAULT 0, reupload INTEGER DEFAULT 0, files TEXT, job_id TEXT, seconds INTEGER, peak_rss_kb INTEGER, reason TEXT, updated TEXT)""")
    c.execute("""CREATE TABLE IF NOT EXISTS vista_jobs(job_id TEXT PRIMARY KEY, batch TEXT, kind TEXT, submitted TEXT, state TEXT, start TEXT, end TEXT,
                 elapsed_s INTEGER, nodes INTEGER, su_est REAL, updated TEXT)""")
    return c


def vs(cmd, timeout=1800):
    r = subprocess.run([VSSH, cmd], capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise VistaError(f"remote command failed rc={r.returncode}: {cmd[:160]} :: {r.stderr[-300:]}")
    return r.stdout


def rs(*args, timeout=21600):
    r = subprocess.run([VSSH, "--rsync", "-av", "--partial", "--checksum", *args], capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise VistaError(f"rsync failed rc={r.returncode}: {' '.join(args)[:200]} :: {r.stderr[-300:]}")
    return r.stdout


def master_pid():
    r = subprocess.run(["ssh", "-O", "check", os.environ.get("HPC_SSH_ALIAS", "<hpc_ssh_alias>")], capture_output=True, text=True)
    return r.stderr.split("pid=")[1].split(")")[0] if r.returncode == 0 and "pid=" in r.stderr else None


def set_task(c, tid, status, reason):
    c.execute("UPDATE tasks SET status=?, reason=?, updated=? WHERE task_id=?", (status, reason[:2000], now(), tid))
    c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, status, reason[:500]))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def bdir(conf, b):
    return f"{conf['scratch']}/batches/{b}"


# ------------------------------------------------------------------ wall time and maintenance (user 2026-11-09)
def pm_time(s):
    return datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)


def pm_state(conf):
    """('none'|'pre'|'window'|'post', hours left before the maintenance start). 'post' lasts until pm-resume."""
    pm = conf.get("pm")
    if not pm or PM_RESUMED.exists():
        return "none", None
    t = datetime.now(timezone.utc); s, e = pm_time(pm["start_utc"]), pm_time(pm["end_utc"])
    left = (s - t).total_seconds() / 3600
    if left * 60 > pm["quiet_min"]:
        return "pre", left
    return ("window" if t < e else "post"), 0.0


def pm_msg(conf):
    return f"HPC maintenance until {conf['pm']['label_end']} (US Central time); log in again afterwards"


def wall_cap_h(conf):
    """Longest Slurm limit that still ends margin_h before the maintenance; None when no maintenance applies."""
    ph, left = pm_state(conf)
    return left - conf["pm"]["margin_h"] if ph == "pre" else None


def est_h(n, conf, par=None):
    return math.ceil(n / (par or conf["par"])) * conf["est_h_per_round"]


def wall_minutes(n, conf):
    """est x wall_factor rounded up to 5 min, never above the maintenance cap (rounded down to 5 min)."""
    w = 5 * math.ceil(est_h(n, conf) * conf["wall_factor"] * 60 / 5)
    cap = wall_cap_h(conf)
    return w if cap is None else min(w, 5 * math.floor(cap * 60 / 5))


def limit_hours(s):
    d, _, rest = s.rpartition("-")
    p = [int(x) for x in rest.split(":")]
    h, m, sec = [0] * (3 - len(p)) + p
    return int(d or 0) * 24 + h + m / 60 + sec / 3600


def pm_cancel_pending(c, conf):
    """A job that is still queued and could no longer end margin_h before the maintenance is cancelled and carried."""
    cap = wall_cap_h(conf)
    ids = [r["job_id"] for r in c.execute("SELECT job_id FROM vista_jobs WHERE state='PENDING'")]
    if cap is None or not ids:
        return
    for line in vs(f"squeue -h -t PD -j {','.join(ids)} -o '%i %l'; true").splitlines():
        p = line.split()
        if len(p) == 2 and p[0] in ids and p[1] not in ("UNLIMITED", "INVALID") and limit_hours(p[1]) > cap:
            vs(f"scancel {p[0]}"); log(f"cancelled queued job {p[0]}: limit {p[1]} does not fit before the maintenance (cap {cap:.2f} h)")


def pm_post(c, conf):
    """After the maintenance: when the user has logged in again, reconcile only; submission waits for pm-resume."""
    if not master_pid():
        write_status(c, conf, False, {"attention": [pm_msg(conf)]}); return
    refresh_jobs(c, conf); collect(c, conf); cleanup(c, conf)
    jobs = [dict(r) for r in c.execute("SELECT job_id,batch,kind,state,end FROM vista_jobs ORDER BY submitted")]
    open_jobs = [j for j in jobs if j["state"] not in TERMINAL]
    items = {r["status"]: r["n"] for r in c.execute("SELECT status,COUNT(*) n FROM vista_items GROUP BY status")}
    states = {}
    for j in jobs:
        states[j["state"]] = states.get(j["state"], 0) + 1
    stranded = c.execute("SELECT COUNT(*) FROM vista_items i JOIN vista_batches b ON i.batch=b.batch WHERE i.status='assigned' AND b.status='finished'").fetchone()[0]
    L = [f"# Post-maintenance check ({now()})", "", f"- job states: {json.dumps(states, ensure_ascii=False)}", f"- unfinished jobs: {[j['job_id'] for j in open_jobs] or 'none'}",
         f"- sample states: {json.dumps(items, ensure_ascii=False)}", f"- samples still 'assigned' although their batch ended: {stranded}", "", "| Job | Batch | Type | State | End |", "|---|---|---|---|---|"]
    L += [f"| {j['job_id']} | {j['batch']} | {j['kind']} | {j['state']} | {j['end']} |" for j in jobs[-40:]]
    PM_AUDIT.write_text("\n".join(L) + "\n")
    write_status(c, conf, True, {"attention": [f"HPC maintenance finished; outputs collected and checked ({PM_AUDIT}); run vista_manager.py pm-resume after review to resume submissions"]})


# ------------------------------------------------------------------ batch construction
def study_tier():
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    plan = plan[(plan.planned_owner == "Server") & (plan.assay == "shotgun")]
    g = plan.groupby("Study").agg(alc=("group", lambda s: (s == "Alcohol").sum()))
    tier = {s: (0 if r.alc > 0 else (2 if s in ("AsnicarF_2021", "SchirmerM_2016") else 1)) for s, r in g.iterrows()}
    return tier, plan.set_index("sample_id")


def write_manifest(batch, rows):
    REG.mkdir(parents=True, exist_ok=True)
    m = pd.DataFrame(rows); m.to_csv(REG / f"{batch}_manifest.tsv", sep="\t", index=False); return m


def register_batch_001():
    """Adopt the batch transferred on 2026-11-08 (83 specimens) into the manager tables."""
    conf, c = cfg(), connect()
    b = "batch_001"; m = pd.read_csv(REG / f"{b}_manifest.tsv", sep="\t")
    order = {"R1": 0, "R2": 1, "SE": 2}
    sam, sha = [], []
    for sid, g in m.groupby("sample_id", sort=False):
        g = g.sort_values("mate", key=lambda s: s.map(order))
        files = ",".join(g.file); st = g.study.iloc[0]; tid = f"humann:{st}:{sid}"
        sam.append(f"{sid}\t{files}\n"); sha += [f"{r.sha256}  {r.file}\n" for r in g.itertuples()]
        c.execute("INSERT OR REPLACE INTO vista_items(sample_id,task_id,study,batch,status,files,updated) VALUES(?,?,?,?,?,?,?)", (sid, tid, st, b, "assigned", files, now()))
        set_task(c, tid, "remote", f"vista: {b}")
    c.execute("INSERT OR REPLACE INTO vista_batches VALUES(?,?,?,?,?,?)", (b, "prod", "testing", m.sample_id.nunique(), now(), now()))
    c.commit()
    d = UP / b; (d / "samples.tsv").write_text("".join(sam)); (d / "input.sha256").write_text("".join(sha))
    rs(str(d / "samples.tsv"), str(d / "input.sha256"), f"vista:{bdir(conf, b)}/")
    print(f"registered {b}: {m.sample_id.nunique()} specimens")


# ------------------------------------------------------------------ queue congestion (user 2026-11-12)
_QMODE = {"mode": None}


def queue_congested(conf):
    """True when the partition has no idle node and many jobs pending (read-only sinfo/squeue on the login node).
    Small batches with short limits can then start earlier through backfill."""
    q = conf.get("congestion") or {}
    if not q.get("enabled"):
        return False
    p = conf["partition"]
    # count only nodes whose state is exactly 'idle' ('%A' also counts reserved nodes as idle)
    out = vs(f"echo IDLE $(sinfo -h -p {p} -o '%T %D' | awk '$1==\"idle\"{{n+=$2}} END{{print n+0}}'); echo PD $(squeue -h -p {p} -t PD | wc -l); true").split()
    try:
        idle = int(out[out.index("IDLE") + 1]); pending = int(out[out.index("PD") + 1])
    except Exception:
        return _QMODE["mode"] == "congested"   # keep the last mode when the query is unreadable
    cong = idle <= q.get("idle_max", 0) and pending >= q.get("pending_min", 10)
    mode = "congested" if cong else "normal"
    if mode != _QMODE["mode"]:
        log(f"queue mode -> {mode} ({p}: idle nodes {idle}, pending jobs {pending}); batch size "
            f"{q.get('batch_size', 18) if cong else conf['batch_size']}")
        _QMODE["mode"] = mode
    return cong


def next_batch_name(c):
    n = [int(r["batch"].split("_")[1]) for r in c.execute("SELECT batch FROM vista_batches WHERE batch LIKE 'batch_%'")]
    return f"batch_{max(n + [0]) + 1:03d}"


def build_batch(c, conf, size=None, min_b=None):
    """Assemble one new batch: carried-over specimens first, then new specimens by study priority.
    Before a maintenance the size shrinks to what fits under the wall-time cap."""
    explicit = size is not None
    size = size or conf["batch_size"]
    min_b = conf["min_batch"] if min_b is None else min_b
    cap = wall_cap_h(conf)
    if cap is not None and not explicit:
        usable = cap - conf["pm"]["upload_margin_h"]
        rounds = math.floor(usable / (conf["wall_factor"] * conf["est_h_per_round"]))
        if rounds < 1:
            return None
        size = min(size, rounds * conf["par"])
        if usable <= conf["pm"]["final_window_h"]:   # submit whatever the server has sampled so far
            min_b = conf["par"] if usable > 3 else 1
    carry = c.execute("SELECT * FROM vista_items WHERE status='carry' ORDER BY updated").fetchall()[:size]
    tier, plan = study_tier()
    rows = c.execute("""SELECT h.task_id, h.study, h.sample_id, h.priority FROM tasks h
                        JOIN tasks s ON s.task_id = 'humann_subsample:' || h.study || ':' || h.sample_id
                        WHERE h.stage='humann' AND h.status='pending' AND s.status='success'""").fetchall()
    done = {r["sample_id"] for r in c.execute("SELECT sample_id FROM vista_items")}
    new = sorted([r for r in rows if r["sample_id"] not in done], key=lambda r: (tier.get(r["study"], 9), r["priority"], r["sample_id"]))
    take = new[:max(0, size - len(carry))]
    waiting = c.execute("SELECT COUNT(*) FROM tasks WHERE stage='humann' AND status='waiting'").fetchone()[0]
    if len(carry) + len(take) < min_b and not (waiting == 0 and (carry or take)):
        return None
    b = next_batch_name(c); d = UP / b / "input"; d.mkdir(parents=True, exist_ok=True)
    order = {"R1": 0, "R2": 1, "SE": 2}; man, jobs = [], []
    for r in take:
        sid, st = r["sample_id"], r["study"]
        rec = json.loads((RES / st / "06_humann/input_subsampled" / f"{sid}.subsample.json").read_text())
        for o in sorted(rec["outputs"], key=lambda o: order[o["mate"]]):
            src = Path(o["path"]); dst = d / src.name
            if not dst.exists():
                os.link(src, dst)
            man.append(dict(sample_id=sid, study=st, group=plan.loc[sid, "group"], body=plan.loc[sid, "body"], layout=rec["layout"],
                            reads_before=rec["input_reads_total"], reads_after=rec["output_reads_total"], subsampled=rec["subsampled"],
                            seed=rec["seed"] if rec["subsampled"] else "NA", tool=rec["tool"], mate=o["mate"], file=dst.name,
                            bytes=dst.stat().st_size, md5_at_subsample=o["md5"]))
    with cf.ThreadPoolExecutor(4) as ex:
        hashes = list(ex.map(lambda x: sha256(d / x["file"]), man))
    for x, h in zip(man, hashes):
        x["sha256"] = h
    m = write_manifest(b, man) if man else pd.DataFrame(columns=["sample_id", "file", "sha256"])
    sam, sha = [], [f"{x['sha256']}  {x['file']}\n" for x in man]
    for sid, g in m.groupby("sample_id", sort=False):
        sam.append(f"{sid}\t{','.join(g.file)}\n")
    old_man = pd.concat([pd.read_csv(f, sep="\t") for f in REG.glob("batch_*_manifest.tsv")], ignore_index=True)
    mv, reup = [], []
    for it in carry:
        files = it["files"].split(",")
        sam.append(f"{it['sample_id']}\t{it['files']}\n")
        g = old_man[(old_man.sample_id == it["sample_id"])].drop_duplicates("file")
        sha += [f"{r.sha256}  {r.file}\n" for r in g.itertuples()]
        olds = UP / it["batch"] / "input"
        for f in files:
            if (olds / f).exists() and not (d / f).exists():
                os.replace(olds / f, d / f)
            (reup if it["reupload"] else mv).append((it["batch"], f))
        c.execute("UPDATE vista_items SET batch=?, status='assigned', reupload=0, updated=? WHERE sample_id=?", (b, now(), it["sample_id"]))
    for r in take:
        rec_files = ",".join(x["file"] for x in man if x["sample_id"] == r["sample_id"])
        c.execute("INSERT INTO vista_items(sample_id,task_id,study,batch,status,files,updated) VALUES(?,?,?,?,?,?,?)", (r["sample_id"], r["task_id"], r["study"], b, "assigned", rec_files, now()))
        set_task(c, r["task_id"], "remote", f"vista: {b}")
    (UP / b / "samples.tsv").write_text("".join(sam)); (UP / b / "input.sha256").write_text("".join(sha))
    (UP / b / "move_list.json").write_text(json.dumps(mv))
    (UP / b / "upload_list.txt").write_text("".join(x["file"] + "\n" for x in man) + "".join(f + "\n" for _, f in reup))
    c.execute("INSERT INTO vista_batches VALUES(?,?,?,?,?,?)", (b, "prod", "upload", len(sam), now(), now()))
    c.commit(); log(f"built {b}: {len(take)} new + {len(carry)} carried")
    return b


def upload_batch(c, conf, b):
    bd = bdir(conf, b); u = UP / b
    vs(f"mkdir -p {bd}/input {bd}/output {bd}/logs")
    mv = json.loads((u / "move_list.json").read_text()) if (u / "move_list.json").exists() else []
    if mv:
        script = "; ".join(f"[ -e {bdir(conf, ob)}/input/{f} ] && mv {bdir(conf, ob)}/input/{f} {bd}/input/" for ob, f in mv)
        vs(script + "; true")
    lst = u / "upload_list.txt"
    if lst.exists() and lst.read_text().strip():
        t0 = time.time()
        rs("--files-from", str(lst), f"{u}/input/", f"vista:{bd}/input/")
        log(f"{b} uploaded in {time.time() - t0:.0f} s")
    rs(str(u / "samples.tsv"), str(u / "input.sha256"), f"vista:{bd}/")
    rs(str(REG / f"{b}_manifest.tsv"), f"vista:{conf['work']}/manifests/") if (REG / f"{b}_manifest.tsv").exists() else None
    c.execute("UPDATE vista_batches SET status='ready', updated=? WHERE batch=?", (now(), b)); c.commit()


def submit(c, conf, b, kind="prod", max_samples=0, par=None, wall_min=None, min_left_min=None):
    bd = bdir(conf, b); par = par or conf["par"]
    n = c.execute("SELECT n FROM vista_batches WHERE batch=?", (b,)).fetchone()["n"]
    if wall_min is None:
        cap = wall_cap_h(conf)
        if cap is not None and est_h(n, conf, par) > cap:
            log(f"{b}: not submitted, estimate {est_h(n, conf, par):.2f} h does not fit the cap {cap:.2f} h before the maintenance")
            return None
        wall_min = wall_minutes(n, conf)
    min_left_min = conf["min_left_min"] if min_left_min is None else min_left_min
    exp = (f"BATCH_DIR={bd},ALC_WORK={conf['work']},ALC_SCRATCH={conf['scratch']},PAR={par},THR={conf['thr']},"
           f"WALL_MIN={wall_min},MIN_LEFT_MIN={min_left_min},MAX_SAMPLES={max_samples}")
    out = vs(f"cd {bd}/logs && sbatch --parsable -J alc_{b} -p {conf['partition']} -A {conf['account']} -t {wall_min // 60:02d}:{wall_min % 60:02d}:00 -o job.%j.out "
             f"--export=ALL,{exp} {conf['work']}/code/{conf['sbatch']} 2>/dev/null")
    jid = out.strip().splitlines()[-1].split(";")[0]
    if not jid.isdigit():
        raise VistaError(f"sbatch returned {out[-200:]}")
    c.execute("INSERT INTO vista_jobs(job_id,batch,kind,submitted,state,updated) VALUES(?,?,?,?,?,?)", (jid, b, kind, now(), "PENDING", now()))
    c.execute("UPDATE vista_batches SET status='submitted', updated=? WHERE batch=?", (now(), b)); c.commit()
    log(f"submitted {b} job {jid} kind={kind} n={n} wall_min={wall_min}")
    return jid


# ------------------------------------------------------------------ results
def refresh_jobs(c, conf):
    act = [r["job_id"] for r in c.execute("SELECT job_id,state FROM vista_jobs").fetchall() if r["state"] not in TERMINAL]
    if not act:
        return []
    ended = []
    for line in vs(f"sacct -n -X -P -j {','.join(act)} -o JobID,State,Start,End,ElapsedRaw,NNodes").splitlines():
        p = line.split("|")
        if len(p) < 6 or p[0] not in act:
            continue
        st = p[1].split()[0]; el = int(p[4] or 0); nn = int(p[5] or 1)
        c.execute("UPDATE vista_jobs SET state=?,start=?,end=?,elapsed_s=?,nodes=?,su_est=?,updated=? WHERE job_id=?",
                  (st, p[2], p[3], el, nn, round(el / 3600 * nn * conf["su_per_node_hour"], 2), now(), p[0]))
        if st in TERMINAL:
            ended.append(p[0])
            LEDGER.parent.mkdir(parents=True, exist_ok=True)
            b = c.execute("SELECT batch,kind FROM vista_jobs WHERE job_id=?", (p[0],)).fetchone()
            new = not LEDGER.exists()
            with open(LEDGER, "a") as f:
                if new:
                    f.write("job_id\tbatch\tkind\tstate\tstart\tend\telapsed_h\tnodes\tsu_est_at_rate\n")
                f.write(f"{p[0]}\t{b['batch']}\t{b['kind']}\t{st}\t{p[2]}\t{p[3]}\t{el / 3600:.2f}\t{nn}\t{el / 3600 * nn * conf['su_per_node_hour']:.2f}\n")
    c.commit()
    return ended


def verify_one(tmp, sid, rg):
    r = subprocess.run([PY, str(VERIFY), str(tmp / sid), sid, "--regroup-dir", str(rg)], capture_output=True, text=True)
    return sid, r.returncode == 0, (r.stdout + r.stderr)[-400:]


def completion_problem(src, sid):
    """Completion rule (user 2026-11-09): HUMAnN log has the normal-end record and the exit code is 0.
    DONE files of jobs submitted before humann_batch_v2 carry no exit_code; for these the log record decides."""
    done = dict(l.rstrip("\n").split("\t", 1) for l in open(src / "DONE") if "\t" in l)
    if done.get("exit_code", "0") != "0":
        return f"HUMAnN exit code {done['exit_code']}"
    log_f = src / f"{sid}.humann.log"
    if not log_f.exists() or LOG_END_RECORD not in log_f.read_text(errors="replace"):
        return "HUMAnN log has no normal-end record"
    return None


def integrate(c, conf, b, sids):
    """Pull DONE specimens, verify, move into Results, release reads on both sides."""
    if not sids:
        return 0
    tmp = BACK / b; tmp.mkdir(parents=True, exist_ok=True)
    lst = tmp / "_pull.txt"; lst.write_text("".join(s + "/\n" for s in sids))
    r = subprocess.run([VSSH, "--rsync", "-av", "-r", "--partial", "--checksum", "--files-from", str(lst), f"vista:{bdir(conf, b)}/output/", f"{tmp}/"], capture_output=True, text=True)
    if r.returncode != 0:
        raise VistaError(f"pull rsync failed {r.stderr[-300:]}")
    with cf.ThreadPoolExecutor(conf.get("verify_workers", 4)) as ex:
        res = list(ex.map(lambda s: verify_one(tmp, s, tmp / s / "regroup"), sids))
    rm, n = [], 0
    for sid, ok, why in res:
        it = c.execute("SELECT * FROM vista_items WHERE sample_id=?", (sid,)).fetchone()
        st = it["study"]; src = tmp / sid
        if not ok:
            fail_item(c, it, f"verification failed: {why}"); continue
        problem = completion_problem(src, sid)
        if problem:
            fail_item(c, it, f"completion check failed: {problem}"); continue
        dest = RES / st / "06_humann/per_sample"; rgd = RES / st / "06_humann/per_sample_regroup"
        dest.mkdir(parents=True, exist_ok=True); rgd.mkdir(parents=True, exist_ok=True)
        if (dest / f"{sid}_genefamilies.tsv").exists():
            fail_item(c, it, "destination genefamilies already exists; not overwritten"); continue
        for f in list(src.glob(f"{sid}_*.tsv")) + [src / f"{sid}.humann.log"]:
            if f.exists():
                os.replace(f, dest / f.name)
        for f in (src / "regroup").iterdir():
            os.replace(f, rgd / f.name)
        done = dict(l.rstrip("\n").split("\t", 1) for l in open(src / "DONE") if "\t" in l)
        rec_f = RES / st / "06_humann/input_subsampled" / f"{sid}.subsample.json"
        rec = json.loads(rec_f.read_text())
        (dest / f"{sid}.provenance.json").write_text(json.dumps({"sample_id": sid, "executed_on": "TACC Vista GG (aarch64)", "batch": b, "integrated_utc": now(), **done,
            "input_subsample_record": str(rec_f), "reads": rec["output_reads_total"], "time_v": (src / "time_v.txt").read_text() if (src / "time_v.txt").exists() else None}, indent=1))
        for x in rec["outputs"]:
            Path(x["path"]).unlink(missing_ok=True)
        for f in it["files"].split(","):
            (UP / b / "input" / f).unlink(missing_ok=True)
        rec["released_after_humann_utc"] = now(); rec_f.write_text(json.dumps(rec, indent=1))
        peak = done.get("peak_tree_rss_kb", "")
        c.execute("UPDATE vista_items SET status='integrated', job_id=?, seconds=?, peak_rss_kb=?, reason='', updated=? WHERE sample_id=?",
                  (done.get("job"), int(done.get("seconds", 0)), int(peak) if peak.isdigit() else None, now(), sid))
        set_task(c, it["task_id"], "success", f"HUMAnN on Vista ({b}, job {done.get('job')}, {int(done.get('seconds', 0)) / 3600:.2f} h); 3 tables + KO/EC regroup verified; subsampled reads released")
        c.commit(); n += 1
        rm += [f"{bdir(conf, b)}/input/{f}" for f in it["files"].split(",")]
        rm += [f"{bdir(conf, b)}/output/{sid}/{x}" for x in ("*.tsv", "*.log", "time_v.txt")]
        shutil.rmtree(src, ignore_errors=True)
    if rm:
        for i in range(0, len(rm), 200):
            vs("rm -f " + " ".join(rm[i:i + 200]))
    return n


def fail_item(c, it, why):
    att = (it["attempts"] or 0) + 1
    if att < cfg().get("max_attempts", 3):
        c.execute("UPDATE vista_items SET status='carry', attempts=?, reason=?, updated=? WHERE sample_id=?", (att, why[:800], now(), it["sample_id"]))
        set_task(c, it["task_id"], "remote", f"vista: retry {att}: {why[:300]}")
    else:
        c.execute("UPDATE vista_items SET status='failed', attempts=?, reason=?, updated=? WHERE sample_id=?", (att, why[:800], now(), it["sample_id"]))
        set_task(c, it["task_id"], "failed", f"vista: {why[:500]}")
    c.commit(); log(f"{it['sample_id']} attempt {att} failed: {why[:200]}")


def collect(c, conf):
    batches = [r["batch"] for r in c.execute("SELECT batch FROM vista_batches WHERE status IN ('submitted','testing','ready')")]
    total = 0
    for b in batches:
        items = {r["sample_id"]: r for r in c.execute("SELECT * FROM vista_items WHERE batch=? AND status='assigned'", (b,))}
        job_states = [r["state"] for r in c.execute("SELECT state FROM vista_jobs WHERE batch=?", (b,))]
        active = [s for s in job_states if s not in TERMINAL]
        if items:
            out = vs(f"cd {bdir(conf, b)}/output 2>/dev/null && ls -1 */DONE */FAILED 2>/dev/null; true")
            flags = out.split()
            done = [f.split("/")[0] for f in flags if f.endswith("/DONE") and f.split("/")[0] in items]
            total += integrate(c, conf, b, done)
            failed = {f.split("/")[0] for f in flags if f.endswith("/FAILED")} - set(done)
        else:
            failed = set()
        st = c.execute("SELECT status FROM vista_batches WHERE batch=?", (b,)).fetchone()["status"]
        if st == "submitted" and not active:   # job over: carry everything unfinished
            left = c.execute("SELECT * FROM vista_items WHERE batch=? AND status='assigned'", (b,)).fetchall()
            skipped = set()
            for line in vs(f"cat {bdir(conf, b)}/logs/sha256_skipped_*.tsv 2>/dev/null; true").splitlines():
                if line and not line.startswith("sample_id"):
                    skipped.add(line.split("\t")[0])
            for it in left:
                if it["sample_id"] in failed:
                    why = " ".join(vs(f"head -c 800 {bdir(conf, b)}/output/{it['sample_id']}/FAILED; true").split())
                    fail_item(c, it, "HUMAnN failed on Vista: " + why[:500])
                else:
                    c.execute("UPDATE vista_items SET status='carry', reupload=?, reason=?, updated=? WHERE sample_id=?",
                              (1 if it["sample_id"] in skipped else 0, "sha256 failed on compute node; re-upload" if it["sample_id"] in skipped else "not finished in this job", now(), it["sample_id"]))
            rd = RUN / "logs/vista/batches" / b; rd.mkdir(parents=True, exist_ok=True)
            r = subprocess.run([VSSH, "--rsync", "-a", "--partial", f"vista:{bdir(conf, b)}/logs/", f"{rd}/"], capture_output=True, text=True)
            if r.returncode != 0:
                raise VistaError(f"log pull failed {r.stderr[-200:]}")
            c.execute("UPDATE vista_batches SET status='finished', updated=? WHERE batch=?", (now(), b)); c.commit()
            log(f"{b}: job over; {len(left)} specimens left -> carry/failed")
    return total


def cleanup(c, conf):
    """Retire finished batches once nothing is left in them (moved inputs go with the next batch)."""
    for r in c.execute("SELECT batch FROM vista_batches WHERE status='finished'").fetchall():
        b = r["batch"]
        if c.execute("SELECT COUNT(*) FROM vista_items WHERE batch=? AND status IN ('assigned','carry')", (b,)).fetchone()[0] == 0:
            vs(f"rm -rf {bdir(conf, b)}/input {bdir(conf, b)}/output {bdir(conf, b)}/work")
            shutil.rmtree(UP / b, ignore_errors=True)
            c.execute("UPDATE vista_batches SET status='retired', updated=? WHERE batch=?", (now(), b)); c.commit()


def write_status(c, conf, ok, extra=None):
    jobs = [dict(r) for r in c.execute("SELECT * FROM vista_jobs ORDER BY submitted")]
    items = {r["status"]: r["n"] for r in c.execute("SELECT status,COUNT(*) n FROM vista_items GROUP BY status")}
    done = {r["job_id"]: r["n"] for r in c.execute("SELECT job_id,COUNT(*) n FROM vista_items WHERE status='integrated' GROUP BY job_id")}
    batches = {r["status"]: r["n"] for r in c.execute("SELECT status,COUNT(*) n FROM vista_batches GROUP BY status")}
    for j in jobs:
        j["integrated"] = done.get(j["job_id"], 0)
    prev = {}
    try:
        prev = json.loads(STATUS.read_text())
    except Exception:
        pass
    st = {"ts": now(), "ssh_master": ok, "enabled": conf.get("enabled"), "production": conf.get("production"), "items": items, "batches": batches,
          "jobs": jobs[-20:], "su_est_used": round(sum(j["su_est"] or 0 for j in jobs), 2), "su_per_node_hour": conf["su_per_node_hour"],
          "attention": (extra or {}).get("attention", []), "last_error": (extra or {}).get("last_error", prev.get("last_error") if not ok else None)}
    tmp = STATUS.with_suffix(".tmp"); tmp.write_text(json.dumps(st, indent=1)); os.replace(tmp, STATUS)


def cycle():
    conf, c = cfg(), connect()
    if not conf.get("enabled"):
        write_status(c, conf, bool(master_pid())); return
    phase, _ = pm_state(conf)
    if phase == "window":   # no Vista operation at all during the maintenance
        write_status(c, conf, bool(master_pid()), {"attention": [pm_msg(conf)]}); return
    if phase == "post":
        pm_post(c, conf); return
    if not master_pid():
        raise VistaError("MASTER_DOWN")
    ended = refresh_jobs(c, conf)
    collect(c, conf)
    cleanup(c, conf)
    if conf.get("production"):
        if phase == "pre":
            pm_cancel_pending(c, conf)
        for r in c.execute("SELECT batch FROM vista_batches WHERE status='upload'").fetchall():
            upload_batch(c, conf, r["batch"])
        active = lambda: c.execute("SELECT COUNT(*) FROM vista_jobs WHERE state NOT IN (%s)" % ",".join("?" * len(TERMINAL)), tuple(TERMINAL)).fetchone()[0]
        if TT_FLAG.exists():   # one-shot timeout/carry test: "<specimens> <wall minutes>"
            n, w = (int(x) for x in TT_FLAG.read_text().split())
            TT_FLAG.unlink()
            b = build_batch(c, conf, size=n, min_b=1)
            if b:
                upload_batch(c, conf, b); submit(c, conf, b, kind="timeout_test", par=n, wall_min=w, min_left_min=0)
        used = sum(r["su_est"] or 0 for r in c.execute("SELECT su_est FROM vista_jobs"))
        if used + conf["max_jobs"] * conf["wall_h"] * conf["su_per_node_hour"] > conf["su_budget"]:
            raise VistaError(f"SU budget guard: used {used:.1f} of {conf['su_budget']}")
        for r in c.execute("SELECT batch FROM vista_batches WHERE status='ready'").fetchall():
            if active() < conf["max_jobs"]:
                submit(c, conf, r["batch"])
        cong = queue_congested(conf)
        q = conf.get("congestion") or {}
        while active() + c.execute("SELECT COUNT(*) FROM vista_batches WHERE status IN ('upload','ready')").fetchone()[0] < conf["max_jobs"]:
            b = build_batch(c, conf, size=q.get("batch_size", 18), min_b=q.get("min_batch", 18)) if cong else build_batch(c, conf)
            if not b:
                break
            upload_batch(c, conf, b); submit(c, conf, b)
    write_status(c, conf, True)


def halted():
    if not HALT.exists():
        return False
    pid = master_pid()
    if pid and pid != HALT.read_text().strip():
        HALT.unlink(); log(f"new master pid {pid}: resuming"); return False
    return True


def attention(msg):
    c, conf = connect(), cfg()
    write_status(c, conf, bool(master_pid()), {"attention": [msg], "last_error": f"{now()} {msg}"})


def pm_resume():
    if not PM_AUDIT.exists():
        sys.exit("run the post-maintenance reconciliation first (state/vista_pm_audit.md is missing)")
    PM_RESUMED.write_text(now() + "\n"); print("submission resumed")


def loop():
    while True:
        if pm_state(cfg())[0] != "window" and halted():
            attention("HPC manager stopped: connection failed again after retry; log in again from the server terminal; the manager resumes automatically")
            time.sleep(120); continue
        try:
            cycle()
        except VistaError as e:
            if pm_state(cfg())[0] in ("window", "post"):   # expected during the maintenance: no retry
                log(f"cycle error during maintenance, no retry: {e}")
                attention(pm_msg(cfg())); time.sleep(cfg().get("poll_seconds", 600)); continue
            log(f"cycle error: {e}; waiting 15 min before the single retry")
            attention(f"HPC operation failed, one retry in 15 min: {str(e)[:200]}")
            time.sleep(900)
            try:
                cycle()
            except VistaError as e2:
                log(f"retry failed: {e2}; halting")
                HALT.write_text(master_pid() or "none")
                attention(f"HPC operation failed again after retry; stopped, please log in again: {str(e2)[:200]}")
        except Exception as e:
            log(f"unexpected error: {e!r}")
            attention(f"HPC manager internal error: {e!r}"[:300])
        time.sleep(cfg().get("poll_seconds", 600))


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "once"
    if a == "loop":
        loop()
    elif a == "once":
        cycle()
    elif a == "register-batch-001":
        register_batch_001()
    elif a == "pm-resume":
        pm_resume()
    elif a == "status":
        print(STATUS.read_text() if STATUS.exists() else "{}")

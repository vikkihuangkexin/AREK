#!/usr/bin/env python3
"""Memory sampler and guard for the 4603 run (2026-11-10, user request after available memory fell to ~144 GB).

Every 30 s: MemAvailable, swap and the RSS of this run's process groups (other users summed) -> audit/resource/mem_samples.tsv
(one row per minute). Guard on config/scheduler.json (read hot by the orchestrator; only new tasks are affected,
running ones are never touched):
  MemAvailable < 80 GB  -> slots.shotgun_run <= 10
  MemAvailable < 50 GB  -> slots.shotgun_run <= 6, slots.humann_subsample <= 2
  restore to the saved values once MemAvailable > 160 GB for 20 min.
If someone else changes these slots while the guard holds them, the guard stops managing and only samples.
Events: logs/memguard.log and state/memguard.json.  Usage: memguard_20261115.py

2026-11-15 (user request after humann_merge:AsnicarF_2021 grew to 277 GB and was OOM-killed, which also stopped the
scheduler's tmux scope): pause instead of letting the kernel kill.
  MemAvailable < 60 GB  -> SIGSTOP the process group of this user's pipeline processes with the largest RSS (>= 5 GB);
                           checked every 10 s; if memory is still < 60 GB after 60 s the next largest group is paused.
  MemAvailable > 120 GB for 5 min -> SIGCONT the most recently paused group (one group per 5 min).
  Never paused: the orchestrator, memguard, monitor, tmux, ssh, vscode/claude, the Vista manager.
Paused groups are listed in state/memguard.json ("paused") and at the top of PROGRESS_LATEST.md (monitor.py).

2026-11-15 v3 (user rule): a paused group whose leader is a running scheduler task (tasks.pid == pgid; the orchestrator
starts every task in its own session) is rerunnable. When it has been paused for > 30 min, memguard writes
state/memguard_terminated/<task>.json, sends SIGTERM + SIGCONT to the group (SIGKILL after 60 s); the orchestrator then
sets the task to 'mem_hold' without counting the attempt. memguard sets one mem_hold task back to 'pending' when
MemAvailable > 160 GB for 10 min and nothing is paused (one task per 10 min). A task terminated twice is not
terminated again (stays paused; PROGRESS asks for a decision). Paused groups that are not scheduler tasks (one-off
runs) are never terminated; after 30 min PROGRESS flags them for a manual decision.
Test hooks (never set in production): MG_RUN (run directory), MG_TEST_OVERRIDES (JSON file with constant overrides,
re-read every loop), MG_CAND_FILTER (only groups whose command contains this text are candidates), MG_SLEEP.
"""
import json, os, pwd, signal, sqlite3, time
from datetime import datetime, timezone
from pathlib import Path

RUN = Path(os.environ.get("MG_RUN", "${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"))
CFG = RUN / "config/scheduler.json"; ST = RUN / "state/memguard.json"
OUT = RUN / "audit/resource/mem_samples.tsv"; LOG = RUN / "logs/memguard.log"
ME = os.getuid()
LEVELS = [(50, {"shotgun_run": 6, "humann_subsample": 2}), (80, {"shotgun_run": 10})]
RESTORE_GB, RESTORE_S = 160, 1200
PAUSE_GB, PAUSE_MIN_RSS_GB, PAUSE_GAP_S = 60, 5, 60
RESUME_GB, RESUME_S = 120, 300
TERMINATE_AFTER_S, KILL_AFTER_S, MAX_TERMINATIONS = 1800, 60, 2
RELEASE_GB, RELEASE_S = 160, 600
DB = RUN / "state/state.sqlite"; MG_DIR = RUN / "state/memguard_terminated"
CAND_FILTER = os.environ.get("MG_CAND_FILTER")
PIPELINE = ("reprocess_4603", "humann", "picrust2", "metagenome_pipeline", "pathway_pipeline", "hsp.py", "place_seqs",
            "epa-ng", "hmmalign", "kraken2", "bowtie2", "samtools", "seqtk", "fasterq", "fastp", "vsearch", "qiime",
            "03A_run_picrust2", "pigz", "castor_hsp", "MinPath", "metaphlan")
NEVER = ("orchestrator.py", "memguard", "monitor.py", "vista_manager", "vssh", "tmux", "sshd", "ssh ", ".vscode-server",
         "anthropic.claude-code", "native-binary/claude", ".claude/shell-snapshots", "envs/codex/", "openai.chatgpt", "litellm")
GROUPS = {"kraken2": "kraken2", "bowtie2": "bowtie2", "samtools": "samtools", "seqtk": "seqtk_subsample", "fasterq": "fasterq_dump",
          "fastp": "fastp", "humann": "humann_merge", "metagenome_pipe": "picrust2", "picrust2": "picrust2", "place_seqs": "picrust2",
          "epa-ng": "picrust2", "hmmalign": "picrust2", "vsearch": "16S_vsearch", "qiime": "16S_qiime", "pigz": "pigz"}


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(m):
    with open(LOG, "a") as h:
        h.write(f"[{now()}] {m}\n")


def meminfo():
    d = {}
    for line in open("/proc/meminfo"):
        k, v = line.split(":"); d[k] = int(v.split()[0])
    return d["MemAvailable"] / 2**20, (d["SwapTotal"] - d["SwapFree"]) / 2**20


def rss_groups():
    g = {}
    for p in os.listdir("/proc"):
        if not p.isdigit():
            continue
        try:
            st = os.stat(f"/proc/{p}")
            cmd = open(f"/proc/{p}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="replace")
            rss = next(int(l.split()[1]) for l in open(f"/proc/{p}/status") if l.startswith("VmRSS"))
        except (OSError, StopIteration):
            continue
        if st.st_uid != ME:
            k = "other_users"
        else:
            k = next((v for s, v in GROUPS.items() if s in cmd), "<user>_other")
        g[k] = g.get(k, 0) + rss / 2**20
    return g


def pipeline_groups():
    """RSS (GB) per process group for this user's pipeline processes; groups containing a protected process are skipped."""
    g, bad = {}, set()
    for p in os.listdir("/proc"):
        if not p.isdigit():
            continue
        try:
            if os.stat(f"/proc/{p}").st_uid != ME:
                continue
            cmd = open(f"/proc/{p}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="replace")
            pg = os.getpgid(int(p))
            rss = next(int(l.split()[1]) for l in open(f"/proc/{p}/status") if l.startswith("VmRSS"))
        except (OSError, StopIteration, ProcessLookupError):
            continue
        if any(k in cmd for k in NEVER):
            bad.add(pg); continue
        if any(k in cmd for k in PIPELINE):
            e = g.setdefault(pg, {"rss_gb": 0.0, "cmd": cmd[:200], "top": 0})
            e["rss_gb"] += rss / 2**20
            if rss > e["top"]:
                e.update(top=rss, cmd=cmd[:200])
    g = {k: v for k, v in g.items() if k not in bad and k != os.getpgid(0)}
    if CAND_FILTER:
        g = {k: v for k, v in g.items() if CAND_FILTER in v["cmd"]}
    return g


def pause_guard(s, avail, t):
    s.setdefault("paused", []); s.setdefault("low_since", None); s.setdefault("resume_high_since", None)
    s.setdefault("last_pause", 0); s.setdefault("last_resume", 0)
    s["paused"] = [x for x in s["paused"] if x.get("terminating") or os.path.exists(f"/proc/{x['pgid']}") or _alive_pg(x["pgid"])]
    for x in s["paused"]:  # entries written by the previous version have no epoch time
        if "since_t" not in x:
            x["since_t"] = datetime.strptime(x["since"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc).timestamp()
            x.setdefault("task_id", sched_task(x["pgid"])); x.setdefault("rerunnable", bool(x["task_id"]))
    if avail < PAUSE_GB:
        s["resume_high_since"] = None
        if t - s["last_pause"] >= PAUSE_GAP_S:
            done = {x["pgid"] for x in s["paused"]}
            cand = sorted(((v["rss_gb"], k, v) for k, v in pipeline_groups().items() if k not in done), reverse=True)
            if cand and cand[0][0] >= PAUSE_MIN_RSS_GB:
                rss, pg, v = cand[0]
                try:
                    os.killpg(pg, signal.SIGSTOP)
                    tid = sched_task(pg)
                    s["paused"].append({"pgid": pg, "rss_gb": round(rss, 1), "cmd": v["cmd"], "since": now(), "since_t": t,
                                        "task_id": tid, "rerunnable": bool(tid)})
                    log(f"PAUSE: MemAvailable {avail:.0f} GB < {PAUSE_GB} GB; SIGSTOP process group {pg} ({rss:.0f} GB; "
                        f"{'scheduler task ' + tid if tid else 'not a scheduler task: never terminated'}): {v['cmd'][:150]}")
                except OSError as e:
                    log(f"PAUSE failed for process group {pg}: {e}")
            elif not cand or cand[0][0] < PAUSE_MIN_RSS_GB:
                if not s.get("warned_no_cand"):
                    log(f"MemAvailable {avail:.0f} GB < {PAUSE_GB} GB but no pipeline process group >= {PAUSE_MIN_RSS_GB} GB to pause")
                    s["warned_no_cand"] = True
            s["last_pause"] = t
    else:
        s["warned_no_cand"] = False
        if any(not y.get("terminating") for y in s["paused"]) and avail > RESUME_GB:
            s["resume_high_since"] = s["resume_high_since"] or t
            if t - s["resume_high_since"] >= RESUME_S and t - s["last_resume"] >= RESUME_S:
                live = [y for y in s["paused"] if not y.get("terminating")]
                if not live:
                    return
                x = live[-1]; s["paused"].remove(x)
                try:
                    os.killpg(x["pgid"], signal.SIGCONT)
                    log(f"RESUME: MemAvailable {avail:.0f} GB > {RESUME_GB} GB for {RESUME_S // 60} min; SIGCONT process group {x['pgid']} (paused since {x['since']})")
                except OSError as e:
                    log(f"RESUME failed for process group {x['pgid']}: {e}")
                s["last_resume"] = t; s["resume_high_since"] = None
        else:
            s["resume_high_since"] = None


def sched_task(pg):
    """task_id of the running scheduler task whose process is the leader of group pg, else None."""
    try:
        con = sqlite3.connect(DB, timeout=30)
        r = con.execute("SELECT task_id FROM tasks WHERE status='running' AND pid=?", (pg,)).fetchone()
        con.close()
        return r[0] if r else None
    except sqlite3.Error as e:
        log(f"state db lookup failed: {e}")
        return None


def terminate_guard(s, avail, t):
    """Escalation for paused groups (user rule 2026-11-15)."""
    s.setdefault("terminated", {})
    for x in list(s["paused"]):
        age = t - x.get("since_t", t)
        if x.get("terminating"):
            if not _alive_pg(x["pgid"]):
                s["paused"].remove(x)
                log(f"TERMINATED: process group {x['pgid']} ({x['task_id']}) has exited; the orchestrator sets the task to mem_hold")
            elif t - x["terminating"] >= KILL_AFTER_S and not x.get("killed"):
                try:
                    os.killpg(x["pgid"], signal.SIGKILL); x["killed"] = True
                    log(f"TERMINATE: process group {x['pgid']} still alive {KILL_AFTER_S} s after SIGTERM; SIGKILL")
                except OSError as e:
                    log(f"SIGKILL failed for process group {x['pgid']}: {e}")
            continue
        if age < TERMINATE_AFTER_S:
            continue
        if not x.get("rerunnable"):
            if not x.get("flagged"):
                x["flagged"] = True
                log(f"PAUSED > {TERMINATE_AFTER_S // 60} min: process group {x['pgid']} is not a scheduler task; not terminated, "
                    f"flagged in PROGRESS for a manual decision")
            continue
        tid = x["task_id"]
        if sched_task(x["pgid"]) != tid:  # task finished/changed meanwhile
            x["rerunnable"] = False; x["task_id"] = None
            continue
        n = s["terminated"].get(tid, 0)
        if n >= MAX_TERMINATIONS:
            if not x.get("flagged"):
                x["flagged"] = True
                log(f"PAUSED > {TERMINATE_AFTER_S // 60} min: {tid} was already terminated {n} times; not terminated again, "
                    f"flagged in PROGRESS for a manual decision")
            continue
        MG_DIR.mkdir(parents=True, exist_ok=True)
        mk = MG_DIR / (tid.replace(":", "__").replace("/", "_") + ".json")
        mk.write_text(json.dumps({"utc": now(), "task_id": tid, "pgid": x["pgid"], "rss_gb": x["rss_gb"],
                                  "paused_min": round(age / 60), "mem_available_gb": round(avail)}))
        try:
            os.killpg(x["pgid"], signal.SIGTERM); os.killpg(x["pgid"], signal.SIGCONT)
        except OSError as e:
            mk.unlink(missing_ok=True)
            log(f"TERMINATE failed for process group {x['pgid']} ({tid}): {e}")
            continue
        x["terminating"] = t; s["terminated"][tid] = n + 1
        log(f"TERMINATE: {tid} (process group {x['pgid']}, {x['rss_gb']} GB) paused {age / 60:.0f} min > {TERMINATE_AFTER_S // 60} min; "
            f"SIGTERM+SIGCONT (termination {n + 1}/{MAX_TERMINATIONS}); task goes to mem_hold")


def release_guard(s, avail, t):
    """Set one mem_hold task back to pending after memory has recovered."""
    s.setdefault("release_high_since", None); s.setdefault("last_release", 0)
    if avail <= RELEASE_GB or s["paused"]:
        s["release_high_since"] = None
        return
    try:
        con = sqlite3.connect(DB, timeout=30)
        held = con.execute("SELECT task_id FROM tasks WHERE status='mem_hold' ORDER BY updated").fetchall()
        if not held:
            s["release_high_since"] = None; con.close(); return
        s["release_high_since"] = s["release_high_since"] or t
        if t - s["release_high_since"] >= RELEASE_S and t - s["last_release"] >= RELEASE_S:
            tid = held[0][0]; ts = now()
            rs = f"memguard: re-queued after MemAvailable > {RELEASE_GB} GB for {RELEASE_S // 60} min ({avail:.0f} GB)"
            con.execute("UPDATE tasks SET status='pending', reason=?, updated=? WHERE task_id=? AND status='mem_hold'", (rs, ts, tid))
            con.execute("INSERT INTO events VALUES(?,?,?,?)", (ts, tid, "pending", rs))
            con.commit()
            log(f"RELEASE: {tid} mem_hold -> pending ({avail:.0f} GB available)")
            s["last_release"] = t; s["release_high_since"] = None
        con.close()
    except sqlite3.Error as e:
        log(f"state db update failed: {e}")


def apply_overrides():
    f = os.environ.get("MG_TEST_OVERRIDES")
    if f and os.path.exists(f):
        globals().update(json.loads(open(f).read()))


def _alive_pg(pg):
    try:
        os.killpg(pg, 0); return True
    except OSError:
        return False


def write_cfg(c):
    t = CFG.with_suffix(".json.memguard.tmp"); t.write_text(json.dumps(c, indent=1) + "\n"); os.replace(t, CFG)


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    s = json.loads(ST.read_text()) if ST.exists() else {"saved": None, "set": None, "managing": True, "high_since": None}
    log(f"start pid {os.getpid()} state {s}")
    last_row = 0
    while True:
        avail, swap = meminfo(); t = time.time()
        c = json.loads(CFG.read_text()); slots = c["slots"]
        if s["set"] and any(slots.get(k) != v for k, v in s["set"].items()):
            if s["managing"]:
                log(f"slots changed by someone else ({ {k: slots.get(k) for k in s['set']} } vs {s['set']}); guard stops managing")
            s["managing"] = False
        if s["managing"]:
            want = next((lv for thr, lv in LEVELS if avail < thr), None)
            if want:
                s["high_since"] = None
                new = {k: min(slots[k], v) for k, v in want.items()}
                if s["set"]:
                    new = {**s["set"], **{k: min(s["set"].get(k, slots[k]), v) for k, v in new.items()}}
                if new != (s["set"] or {}):
                    s["saved"] = s["saved"] or {k: slots[k] for k in ("shotgun_run", "humann_subsample")}
                    slots.update(new); write_cfg(c); s["set"] = new
                    log(f"MemAvailable {avail:.0f} GB: lowered {new} (saved {s['saved']})")
            elif s["set"] and avail > RESTORE_GB:
                s["high_since"] = s["high_since"] or t
                if t - s["high_since"] >= RESTORE_S:
                    slots.update(s["saved"]); write_cfg(c)
                    log(f"MemAvailable {avail:.0f} GB for {RESTORE_S // 60} min: restored {s['saved']}")
                    s.update(saved=None, set=None, high_since=None)
            else:
                s["high_since"] = None
        apply_overrides()
        pause_guard(s, avail, t)
        terminate_guard(s, avail, t)
        release_guard(s, avail, t)
        ST.write_text(json.dumps(s))
        if t - last_row >= 60:
            g = rss_groups()
            new_file = not OUT.exists()
            with open(OUT, "a") as h:
                if new_file:
                    h.write("utc\tmem_available_gb\tswap_used_gb\tshotgun_slots\tsubsample_slots\trss_gb_by_group\n")
                h.write(f"{now()}\t{avail:.1f}\t{swap:.1f}\t{slots['shotgun_run']}\t{slots['humann_subsample']}\t"
                        + json.dumps({k: round(v, 1) for k, v in sorted(g.items(), key=lambda x: -x[1])}) + "\n")
            last_row = t
        time.sleep(float(os.environ.get("MG_SLEEP", "10")))


if __name__ == "__main__":
    main()

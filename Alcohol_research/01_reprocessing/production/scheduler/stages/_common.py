"""Shared helpers for stage handlers (English-only logs).

A handler prints 'STAGE_STATUS\t<status>\t<reason>' as its last status line;
exit 0 = handled (status from that line, default success), exit 3 = blocked,
other non-zero = failure eligible for retry.
"""
import json, os, sqlite3, sys
from datetime import datetime, timezone
from pathlib import Path

RUN_DIR = Path(os.environ.get("ALC_RUN_DIR", "${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"))
RESULTS = Path("${ALCOHOL_ROOT}/Results")
ANALYSIS = Path("${ALCOHOL_ROOT}/Analysis_v3")
SCRIPTS = Path("${ALCOHOL_ROOT}/Scripts")
CONDA = "${CONDA_ROOT}/etc/profile.d/conda.sh"
TS = datetime.now(timezone.utc).strftime("%Y%m%d")


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def task(task_id):
    con = sqlite3.connect(RUN_DIR / "state" / "state.sqlite", timeout=60)
    con.row_factory = sqlite3.Row
    r = con.execute("SELECT * FROM tasks WHERE task_id=?", (task_id,)).fetchone()
    deps = json.loads(r["deps"] or "[]")
    dep_rows = {}
    if deps:
        for d in con.execute(f"SELECT * FROM tasks WHERE task_id IN ({','.join('?' * len(deps))})", deps):
            dep_rows[d["task_id"]] = dict(d)
    con.close()
    return dict(r), json.loads(r["payload"] or "{}"), dep_rows


def tasks_where(sql, params=()):
    con = sqlite3.connect(RUN_DIR / "state" / "state.sqlite", timeout=60)
    con.row_factory = sqlite3.Row
    rows = [dict(x) for x in con.execute(sql, params)]
    con.close()
    return rows


def finish(status="success", reason=""):
    print(f"STAGE_STATUS\t{status}\t{reason}", flush=True)
    sys.exit(0)


def block(reason):
    print(f"REASON\tblocked\t{reason}", flush=True)
    print(f"STAGE_STATUS\tblocked\t{reason}", flush=True)
    sys.exit(0)


def args():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--task-id", required=True)
    ap.add_argument("--study", required=True)
    ap.add_argument("--unit", required=True)
    return ap.parse_args()


def read_kv(path):
    d = {}
    if Path(path).exists():
        for line in open(path):
            p = line.rstrip("\n").split("\t", 1)
            if len(p) == 2:
                d[p[0]] = p[1]
    return d

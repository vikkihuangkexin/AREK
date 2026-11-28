#!/usr/bin/env python3
"""One-off helper (user decisions 2026-11-08) for specimen-level QC metadata.

register: list the rows of audit/specimen_qc_flags.tsv.
requeue-single-run: for the two PRJEB76661 specimens, drop the run with 0 reads after fastp from the
    specimen_aggregate task (payload.runs and deps) and requeue aggregate and subsampling. The
    aggregation code is not modified; it simply sees one run.
tag [wait_seconds]: copy runs_used / qc_flag into 00_manifest/specimen_info/<sid>.json once the
    aggregate task has succeeded (the aggregate step rewrites that file).
"""
import csv, json, os, sqlite3, sys, time
from datetime import datetime, timezone
from pathlib import Path

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
REG = RUN / "audit/specimen_qc_flags.tsv"
COLS = ["sample_id", "study", "group", "runs_used", "runs_used_list", "excluded_runs", "qc_flag", "sensitivity_exclusion_candidate", "reason", "decided"]
ROWS = [
    ["PRJEB76661__SAMEA115779604", "PRJEB76661", "Alcohol", "1_of_2", "ERR13325895", "ERR13325560", "", "no",
     "ERR13325560: 0 reads passed fastp QC (qualities only Q0/Q4/Q7/Q10; 31,585,780 input reads)", "user 2026-11-08"],
    ["PRJEB76661__SAMEA115779689", "PRJEB76661", "Alcohol", "1_of_2", "ERR13325646", "ERR13325980", "", "no",
     "ERR13325980: 0 reads passed fastp QC (qualities only Q0/Q4/Q7/Q10; 3,356,307 input reads)", "user 2026-11-08"],
    ["DeFilippisF_2019__SIDVOV96_metag", "DeFilippisF_2019", "Health", "1_of_1", "SRR8146948", "", "constant_quality_Q30", "yes",
     "SRR8146948: all base qualities constant Q30; read sequences checked as normal; quality filter off, adapter/length/N filters on", "user 2026-11-08"],
    ["SchirmerM_2016__G88701", "SchirmerM_2016", "Health", "2_of_2", "SRR5127838;SRR5128714", "", "constant_quality_Q30", "yes",
     "SRR5127838: all base qualities constant Q30; read sequences checked as normal (audit/constant_quality/read_checks.tsv); quality filter off, adapter/length/N filters on", "user 2026-11-08"],
    ["SchirmerM_2016__G88874", "SchirmerM_2016", "Health", "2_of_2", "SRR5127745;SRR5128711", "", "constant_quality_Q30", "yes",
     "SRR5127745: all base qualities constant Q30; read sequences checked as normal (audit/constant_quality/read_checks.tsv); quality filter off, adapter/length/N filters on", "user 2026-11-08"],
    ["SchirmerM_2016__G89036", "SchirmerM_2016", "Health", "1_of_1", "SRR5127518", "", "constant_quality_Q30", "yes",
     "SRR5127518: all base qualities constant Q30; read sequences checked as normal (audit/constant_quality/read_checks.tsv); quality filter off, adapter/length/N filters on", "user 2026-11-08"],
    ["SchirmerM_2016__G89128", "SchirmerM_2016", "Health", "2_of_2", "SRR5127527;SRR5128467", "", "constant_quality_Q30", "yes",
     "SRR5127527: all base qualities constant Q30; read sequences checked as normal (audit/constant_quality/read_checks.tsv); quality filter off, adapter/length/N filters on", "user 2026-11-08"],
]
SINGLE = {"PRJEB76661__SAMEA115779604": ("PRJEB76661", "ERR13325895"), "PRJEB76661__SAMEA115779689": ("PRJEB76661", "ERR13325646")}


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def db():
    return sqlite3.connect(RUN / "state/state.sqlite", timeout=120)


def register():
    with open(REG, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(COLS); w.writerows(ROWS)
    print(f"wrote {REG} ({len(ROWS)} rows)")


def requeue():
    c = db()
    for sid, (st, keep) in SINGLE.items():
        aid = f"specimen_aggregate:{st}:{sid}"; sub = f"humann_subsample:{st}:{sid}"
        p = json.loads(c.execute("SELECT payload FROM tasks WHERE task_id=?", (aid,)).fetchone()[0])
        p["runs"] = [keep]; p["relation"] = "single_usable_run_of_2"
        why = f"runs_used=1_of_2 (user 2026-11-08): only {keep}; the other run had 0 reads after fastp"
        c.execute("UPDATE tasks SET payload=?, deps=?, status='pending', attempt=0, reason=?, updated=? WHERE task_id=?",
                  (json.dumps(p), json.dumps([f"shotgun_run:{st}:{keep}"]), why, now(), aid))
        c.execute("UPDATE tasks SET status='waiting', attempt=0, reason=?, updated=? WHERE task_id=?", (why, now(), sub))
        for tid in (aid, sub):
            c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, "requeued", why[:500]))
        print("requeued", sid, "->", keep)
    c.commit()


def tag(wait):
    t0 = time.time(); todo = {r[0]: dict(zip(COLS, r)) for r in ROWS}
    while todo and time.time() - t0 <= wait:
        c = db()
        for sid in list(todo):
            r = todo[sid]
            st = c.execute("SELECT status FROM tasks WHERE task_id=?", (f"specimen_aggregate:{r['study']}:{sid}",)).fetchone()[0]
            if st == "success":
                f = RES / r["study"] / "00_manifest/specimen_info" / f"{sid}.json"
                d = json.loads(f.read_text())
                d.update({k: r[k] for k in ("runs_used", "runs_used_list", "excluded_runs", "qc_flag", "sensitivity_exclusion_candidate", "reason")})
                tmp = f.with_suffix(".tmp"); tmp.write_text(json.dumps(d, indent=1)); os.replace(tmp, f)
                print("tagged", sid, flush=True); del todo[sid]
        c.close()
        if todo:
            time.sleep(60)
    if todo:
        print("NOT TAGGED:", list(todo)); sys.exit(1)


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "register": register()
    elif a == "requeue-single-run": requeue()
    elif a == "tag": tag(int(sys.argv[2]) if len(sys.argv) > 2 else 7200)

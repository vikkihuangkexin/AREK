#!/usr/bin/env python3
"""Platform rule for shotgun specimens (user decision 2026-11-09): shotgun analysis uses Illumina runs only.

  scan     list every non-Illumina run of every shotgun study (ENA instrument_platform/instrument_model) and
           check the queue metadata against ENA. Writes audit/platform_exclusion/non_illumina_runs.tsv.
  check    for specimens that lose runs: Illumina runs left after QC and the excluded share of the reads.
           Writes audit/platform_exclusion/specimen_shares.tsv. Nothing else is written.
  install  needs a clean check. Writes config/platform_run_exclusions.tsv, removes the runs from the aggregates
           (same mechanics as aggregate_run_exclusion.py) and re-queues the aggregate chain and the study merge.
           PRJEB18041 (SOLiD, whole study not_applicable earlier) is listed by scan and otherwise left alone.

Shares use ENA counts before QC on both sides (reads doubled for PAIRED), because excluded runs were never QC'd.
After any `orchestrator.py init`, run `aggregate_run_exclusion.py apply`; it re-applies this list as well.
"""
import collections, csv, json, re, statistics, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aggregate_run_exclusion as A

OUT = A.RUN / "audit/platform_exclusion"
EARLIER = {"PRJEB18041"}  # SOLiD colour space, excluded as a whole study before this rule
SCAN = ["study", "sample_id", "run", "instrument_platform", "instrument_model", "layout", "ena_read_count", "ena_base_count",
        "run_status", "aggregate_status", "merged_in_successful_aggregate", "handling"]
SHARE = ["study", "sample_id", "excluded_runs_n", "kept_illumina_runs_n", "kept_illumina_runs_ok", "kept_runs_not_ok", "kept_illumina_reads_after_qc",
         "excluded_ena_reads", "specimen_ena_reads", "excluded_reads_share", "excluded_ena_bases", "specimen_ena_bases", "excluded_bases_share", "usable"]


def ena():
    with open(A.RUN / "audit/ena_run_metadata_server.tsv") as f:
        return {r["run_accession"]: r for r in csv.DictReader(f, delimiter="\t")}


def reads(r):
    return int(r["read_count"]) * (2 if r["library_layout"] == "PAIRED" else 1)


def queue(c):
    runs = {}
    for study, sid, run, st in c.execute("SELECT study,sample_id,unit,status FROM tasks WHERE stage='shotgun_run'").fetchall():
        runs[run] = dict(study=study, sample_id=sid, status=st)
    return runs


def aggregates(c):
    return {sid: (st, json.loads(p)) for sid, st, p in c.execute("SELECT sample_id,status,payload FROM tasks WHERE stage='specimen_aggregate'").fetchall()}


def write_tsv(path, cols, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


def scan(c):
    e, q, ag = ena(), queue(c), aggregates(c)
    missing = [r for r in q if r not in e]
    rows = []
    for run, t in sorted(q.items(), key=lambda kv: (kv[1]["study"], kv[0])):
        m = e.get(run)
        if not m or m["instrument_platform"] == "ILLUMINA":
            continue
        st, p = ag.get(t["sample_id"], ("", {}))
        merged = st == "success" and run in p.get("runs", [])
        rows.append(dict(study=t["study"], sample_id=t["sample_id"], run=run, instrument_platform=m["instrument_platform"], instrument_model=m["instrument_model"],
                         layout=m["library_layout"], ena_read_count=m["read_count"], ena_base_count=m["base_count"], run_status=t["status"], aggregate_status=st,
                         merged_in_successful_aggregate="yes" if merged else "no",
                         handling="excluded earlier (whole study, colour space)" if t["study"] in EARLIER else "platform rule"))
    write_tsv(OUT / "non_illumina_runs.tsv", SCAN, rows)
    print(f"shotgun runs {len(q)}, not in ENA table {len(missing)}, non-Illumina {len(rows)}")
    print(collections.Counter((r["study"], r["instrument_platform"], r["instrument_model"], r["run_status"], r["merged_in_successful_aggregate"]) for r in rows))
    return rows


def check(c, rows):
    e, ag, q = ena(), aggregates(c), queue(c)
    by = collections.defaultdict(list)
    for r in rows:
        if r["handling"] == "platform rule":
            by[r["sample_id"]].append(r)
    out = []
    for sid, ex in sorted(by.items()):
        study = ex[0]["study"]
        p = ag[sid][1]
        drop = {r["run"] for r in ex}
        all_runs = p.get("runs_all", p.get("runs", []))
        kept = [r for r in all_runs if r not in drop]
        qc = {r: A.qc_reads(study, r) for r in kept}
        bad = [r for r in kept if q[r]["status"] != "success" or not qc[r]]
        good = [r for r in kept if r not in bad]
        xr, tr = sum(reads(e[r]) for r in drop), sum(reads(e[r]) for r in all_runs)
        xb, tb = sum(int(e[r]["base_count"]) for r in drop), sum(int(e[r]["base_count"]) for r in all_runs)
        out.append(dict(study=study, sample_id=sid, excluded_runs_n=len(drop), kept_illumina_runs_n=len(kept), kept_illumina_runs_ok=len(good), kept_runs_not_ok=";".join(bad),
                        kept_illumina_reads_after_qc=sum(qc[r] for r in good), excluded_ena_reads=xr, specimen_ena_reads=tr, excluded_reads_share=f"{xr / tr:.6f}",
                        excluded_ena_bases=xb, specimen_ena_bases=tb, excluded_bases_share=f"{xb / tb:.6f}", usable="yes" if good and not bad else "no"))
    write_tsv(OUT / "specimen_shares.tsv", SHARE, out)
    for r in out:
        print(r["sample_id"], "excl", r["excluded_runs_n"], "kept_ok", f"{r['kept_illumina_runs_ok']}/{r['kept_illumina_runs_n']}", "qc_reads", r["kept_illumina_reads_after_qc"],
              "read_share", r["excluded_reads_share"], "base_share", r["excluded_bases_share"], r["usable"])
    return out


def base_note(c):
    """Observed SRA/ENA base ratio in the failure reasons of the 454 runs."""
    pat = re.compile(r"SRA (\d+) != ENA (\d+)")
    ratios = {}
    for run, why in c.execute("SELECT unit,reason FROM tasks WHERE stage='shotgun_run' AND study='HMP_2012' AND reason LIKE '%base count mismatch%'").fetchall():
        m = pat.search(why or "")
        if m:
            ratios[run] = int(m[1]) / int(m[2])
    return ratios


def install(c):
    rows = scan(c)
    shares = check(c, rows)
    if not shares:
        print("nothing to install"); return
    unusable = [s["sample_id"] for s in shares if s["usable"] != "yes"]
    if unusable:
        print("STOP: specimens without usable Illumina data, nothing changed:", unusable); sys.exit(2)
    ratios = base_note(c)
    (OUT / "sra_ena_base_ratio.json").write_text(json.dumps(dict(runs=len(ratios), min=min(ratios.values()), median=statistics.median(ratios.values()), max=max(ratios.values()), per_run=ratios), indent=1))
    e = ena()
    sh = {s["sample_id"]: s for s in shares}
    plist = []
    for r in rows:
        if r["handling"] != "platform rule":
            continue
        total = sh[r["sample_id"]]["specimen_ena_reads"]
        n = reads(e[r["run"]])
        plist.append(dict(study=r["study"], sample_id=r["sample_id"], run=r["run"], basis=f"platform_{r['instrument_platform'].lower().replace('ls454', '454')}", run_reads=n, specimen_reads=total,
                          share=f"{n / total:.8f}", decided_utc=A.now(), instrument_platform=r["instrument_platform"], instrument_model=r["instrument_model"]))
    with open(A.PLIST, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=A.PCOLS, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(plist)
    now = A.now()
    note = "platform rule applied: non-Illumina runs removed (user 2026-11-09)"
    c.execute("BEGIN IMMEDIATE")
    applied = sum(A.apply_row(c, r) for r in plist)
    gated = 0
    for sid in sorted(sh):
        study = sh[sid]["study"]
        aid = f"specimen_aggregate:{study}:{sid}"
        n_runs = len(json.loads(c.execute("SELECT payload FROM tasks WHERE task_id=?", (aid,)).fetchone()[0])["runs"])
        st, why = ("remote", A.GATE) if n_runs >= 2 else ("waiting", note)  # the low-read rule still applies to the remaining Illumina runs
        gated += st == "remote"
        c.execute("UPDATE tasks SET status=?, reason=?, attempt=0, pid=NULL, started=NULL, finished=NULL, updated=? WHERE task_id=? AND status='failed'", (st, why, now, aid))
        c.execute("INSERT INTO events VALUES(?,?,?,?)", (now, aid, st, note))
        for tid in (f"humann_subsample:{study}:{sid}", f"humann:{study}:{sid}"):
            c.execute("UPDATE tasks SET status='waiting', reason=?, attempt=0, pid=NULL, started=NULL, finished=NULL, updated=? WHERE task_id=? AND status IN ('failed','pending')", (note, now, tid))
            c.execute("INSERT INTO events VALUES(?,?,?,?)", (now, tid, "waiting", note))
    for study in sorted({s["study"] for s in shares}):
        for tid in (f"study_merge:{study}", f"study_analysis:{study}"):
            n = c.execute("UPDATE tasks SET status='waiting', reason=?, attempt=0, pid=NULL, started=NULL, finished=NULL, updated=? WHERE task_id=? AND status IN ('partial','success','failed')",
                          ("re-merge after " + note, now, tid)).rowcount
            c.execute("INSERT INTO events VALUES(?,?,?,?)", (now, tid, "waiting", "re-merge after " + note))
            print("requeued", tid, n)
    c.execute("COMMIT")
    A.write_outputs(c)
    print(f"list={len(plist)} applied={applied} specimens={len(sh)} gated_for_low_read_rule={gated}")


def main():
    cmd = sys.argv[1]
    c = A.db()
    if cmd == "scan":
        scan(c)
    elif cmd == "check":
        check(c, scan(c))
    elif cmd == "install":
        install(c)


if __name__ == "__main__":
    main()

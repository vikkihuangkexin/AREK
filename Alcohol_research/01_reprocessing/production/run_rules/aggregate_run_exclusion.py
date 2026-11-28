#!/usr/bin/env python3
"""Low-read run exclusion rule for shotgun specimens (user decision 2026-11-09).

Rule: in a specimen with more than one run, a run with <10,000 reads after QC that is also <1% of the
specimen's reads after QC is dropped from the specimen aggregate, whether or not its Bracken step
succeeded. Single-run specimens are not affected. "Reads after QC" = fastp summary.after_filtering.total_reads.

Implemented through an exclusion list; shotgun_run_worker.sh, orchestrator.py and the aggregate stage are
not modified. Excluded runs leave payload.runs and deps of the specimen_aggregate task.

  plan     print what ENA read_count can decide before processing; nothing is written.
  install  write the exclusion list from ENA counts, apply it, and hold every other waiting multi-run
           aggregate (status 'remote', ignored by the scheduler) for the post-QC decision.
  apply    re-apply the list (idempotent); needed after any `orchestrator.py init`, which restores payload/deps.
  loop [s] post-QC gate: when all runs of a held aggregate are terminal, apply the rule to the fastp counts
           and release the aggregate to 'waiting'. Tags specimen_info after aggregate success. Exits when
           nothing is held and everything is tagged.
  report   back-check of completed specimens and summary statistics.

ENA reads: read_count, doubled for PAIRED. ENA reads are before QC, so <10,000 also holds after QC.
Outputs: config/aggregate_run_exclusions.tsv, audit/run_qc_register.tsv (label excluded_low_read_run),
audit/specimen_qc_flags.tsv, audit/low_read_exclusion/{backcheck_completed.tsv,summary.json}.
"""
import csv, json, os, sqlite3, statistics, sys, time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import oneoff_specimen_qc_flags as F

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = RUN.parent
DB = RUN / "state/state.sqlite"
LIST = RUN / "config/aggregate_run_exclusions.tsv"
REG = RUN / "audit/run_qc_register.tsv"
OUT = RUN / "audit/low_read_exclusion"
MAX_READS, MAX_SHARE = 10_000, 0.01
GATE = "post-QC low-read exclusion gate (user 2026-11-09)"
LABEL = "excluded_low_read_run"
RULE = "reads after QC <10,000 and <1% of specimen reads after QC (user 2026-11-09)"
TERMINAL = {"success", "reused", "partial", "skipped_duplicate", "failed", "blocked", "not_applicable"}
LCOLS = ["study", "sample_id", "run", "basis", "run_reads", "specimen_reads", "share", "decided_utc"]
# Constant-quality run removed by this rule: the specimen keeps no qc_flag unless its remaining run is also constant.
CQ_DROPPED = {"SchirmerM_2016__G88869": ("SRR5128696", "SRR5127547"), "SchirmerM_2016__G88985": ("SRR5128835", "SRR5127421")}
# Platform rule (user 2026-11-09): shotgun analysis uses Illumina runs only. Separate list, same payload mechanics.
PLIST = RUN / "config/platform_run_exclusions.tsv"
PLABEL = "excluded_non_illumina_platform"
PRULE = "shotgun analysis uses Illumina runs only (user 2026-11-09)"
PCOLS = LCOLS + ["instrument_platform", "instrument_model"]


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def db():
    return sqlite3.connect(DB, timeout=120, isolation_level=None)


def ena_reads():
    out = {}
    with open(RUN / "audit/ena_run_metadata_server.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("read_count"):
                out[r["run_accession"]] = int(r["read_count"]) * (2 if r.get("library_layout") == "PAIRED" else 1)
    return out


def qc_reads(study, run):
    p = RES / study / "02_qc_host_removed/reports" / f"{run}.fastp.json"
    if p.exists():
        try:
            return int(json.loads(p.read_text())["summary"]["after_filtering"]["total_reads"])
        except Exception:
            pass
    ri = RES / study / "00_manifest/run_info" / f"{run}.run_info.tsv"
    if ri.exists():
        for line in open(ri, errors="replace"):
            if line.startswith("fastp_reads_after\t"):
                return int(float(line.split("\t")[1]))
    return None


def read_list():
    if not LIST.exists():
        return []
    with open(LIST) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_plist():
    if not PLIST.exists():
        return []
    with open(PLIST) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_list(rows):
    tmp = LIST.with_suffix(".tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=LCOLS, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    os.replace(tmp, LIST)


def hits(values):
    total = sum(values.values())
    if len(values) < 2 or total <= 0:
        return []
    return [r for r, x in values.items() if x < MAX_READS and x / total < MAX_SHARE]


def plan(c):
    ena, out, skipped = ena_reads(), [], []
    q = "SELECT study,sample_id,payload FROM tasks WHERE stage='specimen_aggregate' AND status NOT IN ('success','not_applicable','running')"
    for study, sid, payload in c.execute(q).fetchall():
        runs = json.loads(payload).get("runs", [])
        if len(runs) < 2:
            continue
        vals = {r: ena.get(r) for r in runs}
        if any(v is None for v in vals.values()):
            skipped.append(sid); continue
        total = sum(vals.values())
        for r in hits(vals):
            out.append(dict(study=study, sample_id=sid, run=r, basis="ena_read_count_before_qc", run_reads=vals[r], specimen_reads=total,
                            share=f"{vals[r] / total:.8f}", decided_utc=now()))
    return out, skipped


def apply_row(c, row):
    study, sid, run = row["study"], row["sample_id"], row["run"]
    aid, tid = f"specimen_aggregate:{study}:{sid}", f"shotgun_run:{study}:{run}"
    got = c.execute("SELECT payload,deps,status FROM tasks WHERE task_id=?", (aid,)).fetchone()
    if not got:
        print("WARN no aggregate", aid, flush=True); return False
    p, deps, st = json.loads(got[0]), json.loads(got[1] or "[]"), got[2]
    if st in ("success", "running"):
        print("WARN aggregate already", st, aid, run, flush=True); return False
    rule = PRULE if row["basis"].startswith("platform_") else RULE
    why = f"excluded from aggregate: {rule}; basis={row['basis']}; run_reads={row['run_reads']}; specimen_reads={row['specimen_reads']}; share={float(row['share']):.6f}"
    if run in p.get("runs", []):
        p.setdefault("runs_all", list(p["runs"])); p["runs"] = [r for r in p["runs"] if r != run]
        p["excluded_runs"] = sorted(set(p.get("excluded_runs", [])) | {run})
        deps = [d for d in deps if d != tid]
        c.execute("UPDATE tasks SET payload=?, deps=?, updated=? WHERE task_id=?", (json.dumps(p), json.dumps(deps), now(), aid))
        c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), aid, st, f"run {run} removed: {why}"[:500]))
    n = c.execute("UPDATE tasks SET status='not_applicable', reason=?, updated=? WHERE task_id=? AND status IN ('pending','failed','remote')",
                  (why[:2000], now(), tid)).rowcount
    if n:
        c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, "not_applicable", why[:500]))
    return True


def groups(study, cache={}):
    if study not in cache:
        m = {}
        p = RES / study / "00_manifest/group_labels_reprocess_4603.tsv"
        if p.exists():
            with open(p) as f:
                m = {r["sample_id"]: r.get("pooled_plan_label", "") for r in csv.DictReader(f, delimiter="\t")}
        cache[study] = m
    return cache[study]


def flag_rows(c):
    """Static rows of oneoff_specimen_qc_flags plus one row per specimen touched by the rule."""
    rows = {r[0]: dict(zip(F.COLS, r)) for r in F.ROWS}
    by = {}
    for r in read_list() + read_plist():
        by.setdefault(r["sample_id"], []).append(r)
    for sid, ex in by.items():
        study = ex[0]["study"]
        got = c.execute("SELECT payload FROM tasks WHERE task_id=?", (f"specimen_aggregate:{study}:{sid}",)).fetchone()
        p = json.loads(got[0]) if got else {}
        used = [x for x in p.get("runs", [])]
        n = len(p.get("runs_all", used))
        d = rows.get(sid) or {k: "" for k in F.COLS}
        d.update(sample_id=sid, study=study, group=d["group"] or groups(study).get(sid, ""), runs_used=f"{len(used)}_of_{n}", runs_used_list=";".join(used),
                 excluded_runs=";".join(sorted(x["run"] for x in ex)), decided=d["decided"] or "user 2026-11-09")
        d.setdefault("qc_flag", ""); d["sensitivity_exclusion_candidate"] = d["sensitivity_exclusion_candidate"] or "no"
        pl = [x for x in ex if x["basis"].startswith("platform_")]
        parts = [f"{x['run']} excluded: {RULE}, reads={x['run_reads']} ({x['basis']}), share={float(x['share']):.6f}" for x in ex if x not in pl]
        for basis in sorted({x["basis"] for x in pl}):
            g = [x for x in pl if x["basis"] == basis]
            parts.append(f"{basis}: {len(g)} run(s) excluded ({PRULE}); ENA reads={sum(int(x['run_reads']) for x in g)}; share of specimen ENA reads={sum(float(x['share']) for x in g):.6f}")
        note = "; ".join(parts)
        d["reason"] = f"{d['reason']}; {note}" if d["reason"] else note
        if sid in CQ_DROPPED:
            cq, rest = CQ_DROPPED[sid]
            d["reason"] += f"; constant-quality run {cq} is excluded; remaining run {rest} had 6 distinct quality values in the ENA head probe (audit/constant_quality/pending_runs_probe.tsv), so no qc_flag"
        rows[sid] = d
    return rows


def write_outputs(c):
    fr = flag_rows(c)
    tmp = F.REG.with_suffix(".tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(F.COLS)
        for d in fr.values():
            w.writerow([d.get(k, "") for k in F.COLS])
    os.replace(tmp, F.REG)
    with open(REG, newline="") as f:
        all_rows = list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    head, kept = all_rows[0], [r for r in all_rows[1:] if r[4] not in (LABEL, PLABEL)]
    for r in read_list() + read_plist():
        d = fr.get(r["sample_id"], {})
        is_p = r["basis"].startswith("platform_")
        kept.append([r["run"], r["study"], r["sample_id"], d.get("group", ""), PLABEL if is_p else LABEL,
                     f"{PRULE if is_p else RULE}; reads={r['run_reads']}; specimen_reads={r['specimen_reads']}; share={float(r['share']):.6f}; basis={r['basis']}",
                     f"runs_used={d.get('runs_used', '')}; used {d.get('runs_used_list', '')}", r["decided_utc"]])
    tmp = REG.with_suffix(".tmp")
    with open(tmp, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar="\\").writerows([head] + kept)
    os.replace(tmp, REG)


def install(c):
    rows, skipped = plan(c)
    known = {(r["study"], r["run"]) for r in read_list()}
    merged = read_list() + [r for r in rows if (r["study"], r["run"]) not in known]
    write_list(merged)
    c.execute("BEGIN IMMEDIATE")
    done = sum(apply_row(c, r) for r in merged)
    held = 0
    for tid, payload in c.execute("SELECT task_id,payload FROM tasks WHERE stage='specimen_aggregate' AND status='waiting'").fetchall():
        if len(json.loads(payload).get("runs", [])) >= 2:
            held += c.execute("UPDATE tasks SET status='remote', reason=?, updated=? WHERE task_id=? AND status='waiting'", (GATE, now(), tid)).rowcount
            c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, "remote", GATE))
    c.execute("COMMIT")
    write_outputs(c)
    print(f"list={len(merged)} applied={done} held={held} no_ena={len(skipped)}", flush=True)


def gate_cycle(c):
    released = changed = 0
    held = c.execute("SELECT task_id,study,sample_id,payload,deps FROM tasks WHERE stage='specimen_aggregate' AND status='remote' AND reason=?", (GATE,)).fetchall()
    for aid, study, sid, payload, deps in held:
        deps = json.loads(deps or "[]")
        ph = ",".join("?" * len(deps))
        st = [x[0] for x in c.execute(f"SELECT status FROM tasks WHERE task_id IN ({ph})", deps).fetchall()]
        if len(st) < len(deps) or any(s not in TERMINAL for s in st):
            continue
        runs = json.loads(payload).get("runs", [])
        vals = {r: qc_reads(study, r) for r in runs}
        c.execute("BEGIN IMMEDIATE")
        if all(v is not None for v in vals.values()):
            total = sum(vals.values())
            new = [dict(study=study, sample_id=sid, run=r, basis="fastp_after_filtering", run_reads=vals[r], specimen_reads=total,
                        share=f"{vals[r] / total:.8f}", decided_utc=now()) for r in hits(vals)]
            for r in new:
                apply_row(c, r); print("post-QC exclusion", r, flush=True)
            if new:
                write_list(read_list() + new); changed += 1
        else:
            print("no QC count, released without decision", sid, {k: v for k, v in vals.items() if v is None}, flush=True)
        c.execute("UPDATE tasks SET status='waiting', reason=?, updated=? WHERE task_id=? AND status='remote'", ("post-QC low-read rule checked", now(), aid))
        c.execute("COMMIT")
        released += 1
    if changed:
        write_outputs(c)
    return released, len(held) - released


def tag_cycle(c, done):
    pending = 0
    rows = flag_rows(c)
    for sid, r in rows.items():
        if sid in done:
            continue
        got = c.execute("SELECT status FROM tasks WHERE task_id=?", (f"specimen_aggregate:{r['study']}:{sid}",)).fetchone()
        if not got or got[0] != "success":
            pending += 1; continue
        f = RES / r["study"] / "00_manifest/specimen_info" / f"{sid}.json"
        d = json.loads(f.read_text())
        if sid in CQ_DROPPED:
            rest = CQ_DROPPED[sid][1]
            flags = {k: v for k, v in (d.get("run_info", {}).get(rest) or {}).items() if k.endswith("_constant_quality")}
            if any(str(v) == "1" for v in flags.values()):
                r["qc_flag"], r["sensitivity_exclusion_candidate"] = "constant_quality_Q30", "yes"
                print("remaining run is constant quality", sid, rest, flags, flush=True)
            r["reason"] += f"; remaining run inspect flags: {flags or 'not recorded'}"
        d.pop("runs_excluded", None)
        d.update({k: r.get(k, "") for k in ("runs_used", "runs_used_list", "excluded_runs", "qc_flag", "sensitivity_exclusion_candidate", "reason")})
        tmp = f.with_suffix(".tmp"); tmp.write_text(json.dumps(d, indent=1)); os.replace(tmp, f)
        print("tagged", sid, r.get("runs_used"), r.get("qc_flag"), flush=True); done.add(sid)
    return pending


def loop(sleep_s):
    done = set()
    while True:
        c = db()
        rel, held = gate_cycle(c)
        pending = tag_cycle(c, done)
        c.close()
        print(f"[{now()}] released={rel} held={held} tag_pending={pending} tagged={len(done)}", flush=True)
        if held == 0 and pending == 0:
            print("GATE_AND_TAGGING_COMPLETE", flush=True); return
        time.sleep(sleep_s)


def report(c):
    OUT.mkdir(parents=True, exist_ok=True)
    multi = 0; bad = []
    for study, sid, payload in c.execute("SELECT study,sample_id,payload FROM tasks WHERE stage='specimen_aggregate' AND status='success'").fetchall():
        runs = json.loads(payload).get("runs", [])
        if len(runs) < 2:
            continue
        multi += 1
        vals = {r: qc_reads(study, r) for r in runs}
        if any(v is None for v in vals.values()):
            bad.append((study, sid, "NA", "", "", "qc count missing")); continue
        total = sum(vals.values())
        for r in hits(vals):
            bad.append((study, sid, r, vals[r], total, f"{vals[r] / total:.8f}"))
    with open(OUT / "backcheck_completed.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["study", "sample_id", "run", "reads_after_qc", "specimen_reads_after_qc", "share"]); w.writerows(bad)
    rows = read_list()
    share = [float(r["share"]) for r in rows]; reads = [int(r["run_reads"]) for r in rows]
    # Pre-QC decisions: recompute the share against the post-QC reads of the specimen's kept runs once these exist.
    over = checked = 0
    for r in rows:
        if r["basis"].startswith("ena"):
            got = c.execute("SELECT payload FROM tasks WHERE task_id=?", (f"specimen_aggregate:{r['study']}:{r['sample_id']}",)).fetchone()
            kept = [qc_reads(r["study"], x) for x in json.loads(got[0]).get("runs", [])] if got else []
            if kept and all(k is not None for k in kept):
                checked += 1; over += int(r["run_reads"]) / max(sum(kept) + int(r["run_reads"]), 1) >= MAX_SHARE
    by = {}
    for r in rows:
        by[r["study"]] = by.get(r["study"], 0) + 1
    s = dict(utc=now(), rule=RULE, excluded_runs=len(rows), specimens=len({r["sample_id"] for r in rows}), by_study=by,
             basis={b: sum(r["basis"] == b for r in rows) for b in {r["basis"] for r in rows}},
             share_max=max(share, default=None), share_median=statistics.median(share) if share else None,
             reads_max=max(reads, default=None), reads_median=statistics.median(reads) if reads else None,
             completed_multi_run_specimens=multi, completed_rule_hits=len(bad),
             ena_decisions_rechecked_after_qc=checked, ena_decisions_share_ge_1pct_after_qc=over)
    (OUT / "summary.json").write_text(json.dumps(s, indent=1)); print(json.dumps(s, indent=1), flush=True)


def main():
    cmd = sys.argv[1]
    c = db()
    if cmd == "plan":
        rows, skipped = plan(c)
        print(f"would exclude {len(rows)} runs in {len({r['sample_id'] for r in rows})} specimens; no ENA count: {len(skipped)}")
    elif cmd == "install":
        install(c)
    elif cmd == "apply":
        c.execute("BEGIN IMMEDIATE")
        print("applied", sum(apply_row(c, r) for r in read_list() + read_plist())); c.execute("COMMIT"); write_outputs(c)
    elif cmd == "loop":
        c.close(); loop(int(sys.argv[2]) if len(sys.argv) > 2 else 300)
    elif cmd == "report":
        report(c)


if __name__ == "__main__":
    main()

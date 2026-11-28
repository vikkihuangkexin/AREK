#!/usr/bin/env bash
###############################################################################
# One-off (user decision 2026-11-08): shotgun runs whose FASTQ base qualities are
# all one constant value (qc_flag=constant_quality_Q30). The value carries no
# quality information, so quality-based filtering is meaningless, but the reads
# themselves must have been checked first (audit/constant_quality/).
#
# Differences from shotgun_run_worker.sh (which is NOT modified):
#   * the inspect stage's constant-quality rejection does not apply;
#   * fastp runs with --qualified_quality_phred 0 --unqualified_percent_limit 100,
#     which turns off quality filtering while keeping the N filter
#     (fastp -Q would also disable --n_base_limit), adapter trimming and
#     --length_required 50. fastp does no quality trimming by default.
# Bowtie2 host depletion uses the worker's commands. The UNCHANGED worker then
# resumes after the host stage for Kraken2, Bracken and the read accounting.
#
# Usage: oneoff_constant_quality.sh <Study> <run> <sample_id>
# Raw FASTQ: <scratch>/<Study>/<run>/<run>_{1,2}.fastq.gz (or <run>.fastq.gz), md5 from
# config/run_source_overrides.tsv.
###############################################################################
set -Eeuo pipefail
STUDY="$1"; RUN="$2"; SID="$3"
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
C=${ALCOHOL_ROOT}/Scripts/reprocess_4603
RES=${ALCOHOL_ROOT}/Results/$STUDY
SCR=${ALCOHOL_ROOT}/tmp/reprocess_4603/$STUDY/$RUN
DB=$R/state/state.sqlite
PY=${CONDA_ROOT}/envs/alcohol/bin/python3
HOST=${ALCOHOL_ROOT}/database/human_bowtie2/hg38/hg38
THREADS=8; FASTP_THREADS=4; MIN_LENGTH=50; SORT_MEM=512M
WLOG=$R/logs/tasks/shotgun_run/shotgun_run__${STUDY}__${RUN}.constant_quality.log
TID="shotgun_run:$STUDY:$RUN"
log() { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }

sqlset() { "$PY" -I - "$DB" "$@" <<'PY'
import sqlite3, sys, datetime
db, tid, st, reason = sys.argv[1:5]
c = sqlite3.connect(db, timeout=120)
now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
n = c.execute("UPDATE tasks SET status=?, reason=?, updated=?, pid=NULL, attempt=0, finished=CASE WHEN ?='success' THEN ? ELSE finished END WHERE task_id=?",
              (st, reason[:2000], now, st, now, tid)).rowcount
c.execute("INSERT INTO events VALUES(?,?,?,?)", (now, tid, st, reason[:500])); c.commit(); print(f"{tid} -> {st} ({n} row)")
PY
}

"$PY" -I - "$DB" "$TID" "$$" "$WLOG" <<'PY'
import sqlite3, sys, datetime
db, tid, pid, logf = sys.argv[1:5]
c = sqlite3.connect(db, timeout=120); now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
c.execute("UPDATE tasks SET status='running', pid=?, log=?, started=?, updated=?, reason=? WHERE task_id=?",
          (int(pid), logf, now, now, "one-off constant_quality (user 2026-11-08) running", tid)); c.commit()
PY
fail_task() { sqlset "$TID" failed "one-off constant_quality failed: $*"; log "ERROR $*"; exit 1; }
trap 'fail_task "command failed at line $LINENO"' ERR

source ${CONDA_ROOT}/etc/profile.d/conda.sh
conda activate alcohol

QC=$RES/02_qc_host_removed; NH=$QC/nonhuman_fastq; REP=$QC/reports; BAMD=$QC/bam; CLEAN=$QC/clean_fastq
STATUS=$RES/status; LOGD=$RES/logs; INFO=$RES/00_manifest/run_info/$RUN.run_info.tsv
mkdir -p "$NH" "$REP" "$BAMD" "$CLEAN" "$STATUS" "$LOGD" "$(dirname "$INFO")"
RAW1=""; RAW2=""
if [[ -s $SCR/${RUN}_1.fastq.gz && -s $SCR/${RUN}_2.fastq.gz ]]; then RAW1=$SCR/${RUN}_1.fastq.gz; RAW2=$SCR/${RUN}_2.fastq.gz; LAYOUT=PE
elif [[ -s $SCR/$RUN.fastq.gz ]]; then RAW1=$SCR/$RUN.fastq.gz; LAYOUT=SE
else fail_task "raw FASTQ missing in $SCR"; fi

SPEC=$(awk -F'\t' -v r="$RUN" '$1==r{print $2}' "$R/config/run_source_overrides.tsv")
[[ -n "$SPEC" ]] || fail_task "no source override with md5 for $RUN"
MD5S=${SPEC#*|}; IFS=';' read -ra M <<< "$MD5S"
[[ "$(md5sum "$RAW1" | cut -d' ' -f1)" == "${M[0]}" ]] || fail_task "md5 mismatch $RAW1"
if [[ $LAYOUT == PE ]]; then [[ "$(md5sum "$RAW2" | cut -d' ' -f1)" == "${M[1]}" ]] || fail_task "md5 mismatch $RAW2"; fi
log "raw md5 verified"

"$PY" -I - "$RAW1" "${RAW2:-}" "$STUDY" "$RUN" "$LAYOUT" "${SPEC%%|*}" "$(date -Iseconds)" > "$INFO.part" <<'PY'
import gzip, statistics, sys
r1, r2, study, run, layout, src, start = sys.argv[1:8]
for k, v in (("study", study), ("run", run), ("source", src), ("start", start), ("layout", layout)):
    print(f"{k}\t{v}")
for tag, p in (("R1", r1), ("R2", r2)):
    if not p:
        continue
    L, Q = [], set()
    with gzip.open(p, "rt", errors="replace") as f:
        while len(L) < 20000:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip(); f.readline(); q = f.readline().strip()
            L.append(len(s)); Q.update(q)
    print(f"{tag}_reads_scanned\t{len(L)}"); print(f"{tag}_len_min\t{min(L)}"); print(f"{tag}_len_median\t{statistics.median(L)}"); print(f"{tag}_len_max\t{max(L)}")
    print(f"{tag}_variable_length_fraction\t{sum(x != max(L) for x in L) / len(L):.4f}")
    print(f"{tag}_min_qual_ascii\t{min(ord(c) for c in Q)}"); print(f"{tag}_constant_quality\t{int(len(Q) <= 1)}")
print("upstream_length_evidence\tno_evidence")
PY

C1=$CLEAN/${RUN}_R1.clean.fastq.gz; C2=$CLEAN/${RUN}_R2.clean.fastq.gz; CS1=$CLEAN/$RUN.clean.fastq.gz
NH1=$NH/${RUN}_R1.nonhuman.fastq.gz; NH2=$NH/${RUN}_R2.nonhuman.fastq.gz; NHS=$NH/$RUN.nonhuman.fastq.gz
ARGS=(--thread "$FASTP_THREADS" --length_required "$MIN_LENGTH" --compression 1 --dont_eval_duplication
      --qualified_quality_phred 0 --unqualified_percent_limit 100
      --html "$REP/$RUN.fastp.html" --json "$REP/$RUN.fastp.json")
log "fastp $LAYOUT (quality filter off; adapter, length and N filters on)"
if [[ $LAYOUT == PE ]]; then
  fastp "${ARGS[@]}" --in1 "$RAW1" --in2 "$RAW2" --out1 "$C1.part.gz" --out2 "$C2.part.gz" --detect_adapter_for_pe > "$LOGD/$RUN.fastp.log" 2>&1
  gzip -t "$C1.part.gz"; gzip -t "$C2.part.gz"; mv -f "$C1.part.gz" "$C1"; mv -f "$C2.part.gz" "$C2"
else
  fastp "${ARGS[@]}" --in1 "$RAW1" --out1 "$CS1.part.gz" > "$LOGD/$RUN.fastp.log" 2>&1
  gzip -t "$CS1.part.gz"; mv -f "$CS1.part.gz" "$CS1"
fi
"$PY" -I - "$REP/$RUN.fastp.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1]))["filtering_result"]
print("fastp filtering_result:", f)
sys.exit(1 if f.get("low_quality_reads", 0) else 0)
PY
date -Iseconds > "$STATUS/$RUN.fastp.done"

log "bowtie2 host depletion $LAYOUT (worker commands)"
BAM=$BAMD/$RUN.unmapped.name_sorted.bam
if [[ $LAYOUT == PE ]]; then
  bowtie2 -x "$HOST" -1 "$C1" -2 "$C2" --very-sensitive --threads "$THREADS" 2> "$LOGD/$RUN.bowtie2_host.log" \
    | samtools view -@ 4 -b -f 12 -F 256 - \
    | samtools sort -@ 4 -m "$SORT_MEM" -n -T "$SCR/$RUN.sorttmp" -o "$BAM.part" -
  samtools quickcheck -v "$BAM.part"
  F1=$SCR/$RUN.R1.fifo; F2=$SCR/$RUN.R2.fifo; rm -f "$F1" "$F2"; mkfifo "$F1" "$F2"
  pigz -p 4 -4 -c < "$F1" > "$NH1.part" & P1=$!
  pigz -p 4 -4 -c < "$F2" > "$NH2.part" & P2=$!
  samtools fastq -@ 4 -n -1 "$F1" -2 "$F2" -0 /dev/null -s /dev/null "$BAM.part" > "$LOGD/$RUN.samtools_fastq.log" 2>&1
  wait "$P1"; wait "$P2"; rm -f "$F1" "$F2"
  gzip -t "$NH1.part"; gzip -t "$NH2.part"; mv -f "$NH1.part" "$NH1"; mv -f "$NH2.part" "$NH2"
else
  bowtie2 -x "$HOST" -U "$CS1" --very-sensitive --threads "$THREADS" 2> "$LOGD/$RUN.bowtie2_host.log" \
    | samtools view -@ 4 -b -f 4 -F 256 - \
    | samtools sort -@ 4 -m "$SORT_MEM" -n -T "$SCR/$RUN.sorttmp" -o "$BAM.part" -
  samtools quickcheck -v "$BAM.part"
  samtools fastq -@ 4 -n -0 /dev/stdout "$BAM.part" 2> "$LOGD/$RUN.samtools_fastq.log" | pigz -p 4 -4 -c > "$NHS.part"
  gzip -t "$NHS.part"; mv -f "$NHS.part" "$NHS"
fi
echo "$LAYOUT" > "$NH/$RUN.layout"
rm -f "$BAM.part" "$C1" "$C2" "$CS1"
date -Iseconds > "$STATUS/$RUN.host.done"
rm -f "$STATUS/$RUN".{fetch,inspect,fastp,host,kraken}.failed

log "run unchanged worker: it resumes after the host stage"
set +e; trap - ERR
ALC_RUN_DIR=$R THREADS=$THREADS bash "$C/shotgun_run_worker.sh" "$STUDY" "$RUN" "$SPEC" > "$WLOG" 2>&1
rc=$?
set -e
tail -n 5 "$WLOG"
if [[ $rc -ne 0 ]]; then sqlset "$TID" failed "one-off constant_quality: worker exit=$rc; see $WLOG"; exit $rc; fi

{ printf 'qc_flag\tconstant_quality_Q30\n'
  printf 'qc_note\tall base qualities constant; quality filtering off, adapter/length/N filters on; sensitivity-analysis exclusion candidate\n'
  printf 'qc_script\tScripts/reprocess_4603/oneoff_constant_quality.sh\n'; } >> "$INFO"
sqlset "$TID" success "one-off constant_quality (user 2026-11-08): qc_flag=constant_quality_Q30; quality filter off; log $WLOG"
# Requeue only a failed aggregate. A 'waiting' aggregate (multi-run specimen with other runs still to
# finish) is left to the scheduler, which starts it when all of its runs are done.
AGG="specimen_aggregate:$STUDY:$SID"
AGG_STATUS=$("$PY" -I - "$DB" "$AGG" <<'PY'
import sqlite3, sys
r = sqlite3.connect(sys.argv[1], timeout=120).execute("SELECT status FROM tasks WHERE task_id=?", (sys.argv[2],)).fetchone()
print(r[0] if r else "missing")
PY
)
if [[ $AGG_STATUS == failed ]]; then
  sqlset "$AGG" pending "re-queued after one-off constant_quality processing of $RUN"
  sqlset "humann_subsample:$STUDY:$SID" waiting "waiting for aggregate after one-off constant_quality processing of $RUN"
else
  log "aggregate $AGG status=$AGG_STATUS: not re-queued"
fi
log "ONEOFF_CONSTANT_QUALITY_COMPLETE $RUN"

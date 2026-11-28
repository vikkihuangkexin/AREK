#!/usr/bin/env bash
###############################################################################
# One-off (user decision 2026-11-08): PRJEB36820 run ERR3957690 is a "mixed" SRA
# run: 14,423,360 spots, 10,823,614 zero-length mate reads; fasterq-dump --split-3
# writes 18,023,106 reads (= ENA read_count) as _1/_2 pairs plus a large unpaired
# file. The generic worker keeps only _1/_2 for PE runs (would drop ~2/3 of reads).
# Decision: process ALL reads with length > 0 as single-end (layout=mixed_as_single).
#
# Steps:
#   1. vdb-validate + fasterq-dump --split-3 of the kept local .sra object.
#   2. Merge _1, _2 and unpaired reads (length > 0) into one single-end FASTQ;
#      read names get suffixes /1, /2, /u so every record name is unique.
#      Verify total reads == ENA read_count and total bases == ENA base_count.
#   3. Run the UNCHANGED shotgun_run_worker.sh with source local:<merged FASTQ>
#      (its existing single-end path: fastp SE -> bowtie2 SE hg38 -> Kraken2 ->
#      Bracken S/G/F/O/C/P). The generic paired-end logic is not modified.
#   4. Annotate run_info (layout_override=mixed_as_single + provenance), write
#      00_manifest/layout_overrides.tsv, then hand the task back to the scheduler:
#      shotgun_run -> success, specimen_aggregate -> waiting, humann -> waiting.
# Log: Results/RUN_.../logs/oneoff_ERR3957690_mixed_as_single.log
# v2 (2026-11-08T01:3xZ): v1 aborted after vdb-validate: sra-stat|grep -m1 SIGPIPE under pipefail, and
# the failure handler's python3 resolved to GraalPy in env sra_new; now absolute alcohol-env python + '|| true'.
# v3: base_count parsed from the <Run> tag only (grep -o also matched cmp_base_count -> doubled digits).
###############################################################################
set -Eeuo pipefail
STUDY=PRJEB36820; RUN=ERR3957690; SID=PRJEB36820__SAMEA6591440
ENA_READS=18023106; ENA_BASES=2479409069
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
C=${ALCOHOL_ROOT}/Scripts/reprocess_4603
RES=${ALCOHOL_ROOT}/Results/$STUDY
SCR=${ALCOHOL_ROOT}/tmp/reprocess_4603/$STUDY/$RUN
SRA=$SCR/$RUN.sra
MERGED=$SCR/$RUN.mixed_as_single.fastq.gz
DB=$R/state/state.sqlite
log() { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }
sqlset() { ${CONDA_ROOT}/envs/alcohol/bin/python3 -I - "$DB" "$@" <<'PY'
import sqlite3, sys, datetime
db, tid, st, reason = sys.argv[1:5]
c = sqlite3.connect(db, timeout=120)
now = datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")
n = c.execute("UPDATE tasks SET status=?, reason=?, updated=?, pid=NULL, finished=CASE WHEN ?='success' THEN ? ELSE finished END WHERE task_id=?",
              (st, reason, now, st, now, tid)).rowcount
c.commit(); print(f"{tid} -> {st} ({n} row)")
PY
}
source ${CONDA_ROOT}/etc/profile.d/conda.sh

WLOG=$R/logs/tasks/shotgun_run/shotgun_run__${STUDY}__${RUN}.mixed_as_single.log
log "start one-off mixed_as_single for $STUDY/$RUN ($SID)"
# Mark the run task 'running' with this script's PID and log so that dependants stay waiting and a
# scheduler restart adopts it (adoption judges success by the worker's final 'complete' line).
${CONDA_ROOT}/envs/alcohol/bin/python3 -I - "$DB" "shotgun_run:$STUDY:$RUN" "$$" "$WLOG" <<'PY'
import sqlite3, sys, datetime
db, tid, pid, logf = sys.argv[1:5]
c = sqlite3.connect(db, timeout=120); now = datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")
c.execute("UPDATE tasks SET status='running', pid=?, log=?, started=?, updated=?, reason=? WHERE task_id=?",
          (int(pid), logf, now, now, "one-off mixed_as_single (user 2026-11-08) running", tid)); c.commit()
PY
sqlset "specimen_aggregate:$STUDY:$SID" waiting "waiting for one-off mixed_as_single processing of $RUN (2026-11-08)"
sqlset "humann:$STUDY:$SID" waiting "waiting for one-off mixed_as_single processing of $RUN (2026-11-08)"
fail_task() { sqlset "shotgun_run:$STUDY:$RUN" failed "one-off mixed_as_single failed: $*"; log "ERROR $*"; exit 1; }
trap 'fail_task "command failed at line $LINENO"' ERR
[[ -s "$SRA" ]] || fail_task "$SRA missing"
conda activate sra_new
vdb-validate "$SRA" > "$SCR/vdb_validate.log" 2>&1 || fail_task "vdb-validate"
SRA_BASES=$(sra-stat --quick --xml "$SRA" 2>/dev/null | sed -n 's/.*<Run [^>]* base_count="\([0-9]*\)".*/\1/p' | head -n1 | tr -dc '0-9' || true)
[[ "$SRA_BASES" == "$ENA_BASES" ]] || fail_task "SRA bases $SRA_BASES != ENA $ENA_BASES"
rm -f "$SCR"/*.fastq
fasterq-dump --split-3 -e 6 -t "$SCR" -O "$SCR" -o "$RUN.fastq" "$SRA" > "$SCR/fasterq_dump.log" 2>&1
cat "$SCR/fasterq_dump.log"
conda activate alcohol
# merge: _1 -> /1, _2 -> /2, unpaired -> /u ; keep length > 0 ; count reads and bases
STATS=$SCR/merge_stats.tsv; rm -f "$STATS"
{ for f in "$SCR/${RUN}_1.fastq:1" "$SCR/${RUN}_2.fastq:2" "$SCR/${RUN}.fastq:u"; do
    path=${f%:*}; tag=${f##*:}
    [[ -s "$path" ]] || continue
    awk -v tag="$tag" -v st="$STATS" 'NR%4==1{h=$1} NR%4==2{s=$0} NR%4==3{p=$0} NR%4==0{
        if (length(s)>0) { print h "/" tag; print s; print "+"; print $0; n++; b+=length(s) } else z++ }
        END{ printf "%s\t%d\t%d\t%d\n", tag, n, b, z >> st }' "$path"
  done; } | pigz -p 8 -c > "$MERGED.part"
gzip -t "$MERGED.part"; mv "$MERGED.part" "$MERGED"
cat "$STATS"
TOT_R=$(awk -F'\t' '{s+=$2} END{print s}' "$STATS"); TOT_B=$(awk -F'\t' '{s+=$3} END{print s}' "$STATS")
log "merged reads=$TOT_R bases=$TOT_B (ENA $ENA_READS / $ENA_BASES)"
[[ "$TOT_R" == "$ENA_READS" && "$TOT_B" == "$ENA_BASES" ]] || fail_task "merged counts $TOT_R/$TOT_B differ from ENA"
MD5=$(md5sum "$MERGED" | cut -d' ' -f1); BYTES=$(stat -c %s "$MERGED")
rm -f "$SCR"/*.fastq   # extracted split files no longer needed (merged file + .sra kept until worker success)

log "run unchanged worker on single-end merged input"
set +e; trap - ERR
ALC_RUN_DIR=$R THREADS=8 bash "$C/shotgun_run_worker.sh" "$STUDY" "$RUN" "local:$MERGED" > "$WLOG" 2>&1
rc=$?
set -e
tail -n 5 "$WLOG"
if [[ $rc -ne 0 ]]; then
  sqlset "shotgun_run:$STUDY:$RUN" failed "one-off mixed_as_single worker exit=$rc; see $WLOG"
  log "ERROR worker exit $rc"; exit $rc
fi
INFO=$RES/00_manifest/run_info/$RUN.run_info.tsv
{ printf 'layout_override\tmixed_as_single\n'
  printf 'mixed_as_single_source\tfasterq-dump --split-3 of NCBI SRA object; _1,_2,unpaired reads with length>0 concatenated as single-end (names suffixed /1 /2 /u)\n'
  awk -F'\t' '{printf "mixed_as_single_reads_%s\t%s\nmixed_as_single_bases_%s\t%s\nmixed_as_single_zero_len_%s\t%s\n",$1,$2,$1,$3,$1,$4}' "$STATS"
  printf 'mixed_as_single_total_reads\t%s\nmixed_as_single_total_bases\t%s\n' "$TOT_R" "$TOT_B"
  printf 'sra_base_count\t%s\nena_base_count\t%s\nena_read_count\t%s\n' "$SRA_BASES" "$ENA_BASES" "$ENA_READS"
  printf 'mixed_as_single_merged_md5\t%s\nmixed_as_single_merged_bytes\t%s\n' "$MD5" "$BYTES"
  printf 'mixed_as_single_script\tScripts/reprocess_4603/oneoff_ERR3957690_mixed_as_single.sh\n'; } >> "$INFO"
LO=$RES/00_manifest/layout_overrides.tsv
[[ -s "$LO" ]] || printf 'run_accession\tsample_id\tlayout\treason\tdecided\tscript\n' > "$LO"
printf '%s\t%s\tmixed_as_single\tmixed SRA run: 10.8M zero-length mates, unpaired reads majority; all reads with length>0 processed as single-end\tuser 2026-11-08\tScripts/reprocess_4603/oneoff_ERR3957690_mixed_as_single.sh\n' "$RUN" "$SID" >> "$LO"
rm -f "$RES/status/$RUN.fetch.failed"
sqlset "shotgun_run:$STUDY:$RUN" success "one-off mixed_as_single (user 2026-11-08): all reads length>0 as single-end; $TOT_R reads; log $WLOG"
log "done; scheduler will promote specimen_aggregate and later humann"

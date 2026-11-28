#!/usr/bin/env bash
# Alcohol 4603: one HUMAnN batch = one single-node Vista GG job (submitted from the server).
# 1. Verifies the HUMAnN databases on $SCRATCH (restores from $WORK and re-verifies if needed).
# 2. Verifies the sha256 of the batch inputs; specimens that fail are skipped and recorded.
# 3. Runs $PAR specimens at once with $THR threads, starting the next as one finishes. No specimen
#    starts with less than $MIN_LEFT_MIN minutes of wall time left; specimens without output/<sid>/DONE
#    are carried into the next batch by the server.
# v2 (2026-11-09): wall time in minutes (WALL_MIN is the Slurm limit); DONE needs exit code 0 and the
# HUMAnN normal-end record in the log; a specimen killed by the time limit or scancel (rc >= 128) writes
# no FAILED, so it is carried without using a retry.
# HUMAnN call identical to the server (stages/humann.py): reads concatenated in the listed order,
# MetaPhlAn index mpa_vJun23_CHOCOPhlAnSGB_202307, ChocoPhlAn v201901_v31, UniRef90 201901b.
#SBATCH -N 1
#SBATCH -n 144
set -uo pipefail
: "${BATCH_DIR:?}" "${ALC_WORK:?}" "${ALC_SCRATCH:?}"
PAR=${PAR:-9}; THR=${THR:-16}; MIN_LEFT_MIN=${MIN_LEFT_MIN:-75}; WALL_MIN=${WALL_MIN:?}; MAX_SAMPLES=${MAX_SAMPLES:-0}
ENV="$ALC_WORK/envs/humann39"; DB="$ALC_SCRATCH/db"; HELP="$ALC_WORK/code/vista_job_helper.py"
LOGD="$BATCH_DIR/logs"; JOB="$SLURM_JOB_ID"
mkdir -p "$LOGD" "$BATCH_DIR/output" "$BATCH_DIR/work"
export PATH="$ENV/bin:$PATH"
unset OMP_NUM_THREADS   # TACC default is 1; the server had it unset
T0=$(date +%s); END=$((T0 + WALL_MIN*60))
printf 'job\t%s\nhost\t%s\nstart\t%s\npar\t%s\nthr\t%s\nmax_samples\t%s\n' "$JOB" "$(hostname)" "$T0" "$PAR" "$THR" "$MAX_SAMPLES" > "$LOGD/job_$JOB.tsv"

DBLIST="$ALC_WORK/manifests/humann_db_sha256_server.txt"
if ! python "$HELP" check-list "$DBLIST" "$DB" "$LOGD/db_check_$JOB.tsv" 64; then
  echo "scratch DB check failed: restoring from WORK on this compute node"
  cp -a "$ALC_WORK/db/." "$DB/"
  python "$HELP" check-list "$DBLIST" "$DB" "$LOGD/db_check_${JOB}_after_restore.tsv" 64 || { echo "DB_CHECK_FAILED"; exit 5; }
fi
python "$HELP" prepare "$BATCH_DIR" "$JOB" "$MAX_SAMPLES" 64 || { echo "PREPARE_FAILED"; exit 6; }
printf 'prepared\t%s\n' "$(date +%s)" >> "$LOGD/job_$JOB.tsv"

( while true; do echo "$(date +%s) $(free -b | awk '/^Mem:/{print $3}')"; sleep 30; done ) > "$LOGD/node_mem_$JOB.txt" &
SAMPLER=$!
TIMEV=""; [[ -x /usr/bin/time ]] && TIMEV="/usr/bin/time -v -o"

run_one() {
  local sid="$1"
  local out="$BATCH_DIR/output/$sid" work="$BATCH_DIR/work/$sid"
  [[ -s "$out/DONE" ]] && return 0
  if (( END - $(date +%s) < MIN_LEFT_MIN*60 )); then echo -e "$sid\tnot_started_time_limit" >> "$LOGD/not_started_$JOB.tsv"; return 0; fi
  rm -rf "$work" "$out/FAILED"; mkdir -p "$work" "$out"
  local t1 files=() f
  t1=$(date +%s)
  IFS=',' read -ra files <<< "$(awk -F'\t' -v s="$sid" '$1==s{print $2}' "$BATCH_DIR/samples.tsv")"
  ( cd "$BATCH_DIR/input" && cat "${files[@]}" ) > "$work/$sid.fastq.gz"
  ( while true; do s=0; for p in $( { pgrep -f -- "--output-basename $sid " ; pgrep -f -- "$work/" ; } | sort -u ); do
      r=$(awk '/VmRSS/{print $2}' "/proc/$p/status" 2>/dev/null); s=$((s + ${r:-0})); done; echo "$s"; sleep 20; done ) > "$work/rss_kb.txt" &
  local samp=$!
  local tv=(); [[ -n "$TIMEV" ]] && tv=(/usr/bin/time -v -o "$out/time_v.txt")
  "${tv[@]}" humann --input "$work/$sid.fastq.gz" --output "$work" --output-basename "$sid" \
     --threads "$THR" --nucleotide-database "$DB/chocophlan" --protein-database "$DB/uniref" \
     --metaphlan-options "--bowtie2db $DB/metaphlan --index mpa_vJun23_CHOCOPhlAnSGB_202307 --nproc $THR" \
     --o-log "$work/$sid.humann.log" > "$work/stdout.txt" 2>&1
  local rc=$?
  kill "$samp" 2>/dev/null; wait "$samp" 2>/dev/null
  local peak t2
  peak=$(sort -n "$work/rss_kb.txt" | tail -n1); t2=$(date +%s)
  cp "$work/$sid.humann.log" "$out/" 2>/dev/null
  local end_ok=0
  grep -q "Output files created:" "$work/$sid.humann.log" 2>/dev/null && end_ok=1
  if (( rc >= 128 )); then   # killed by the time limit or scancel: not a HUMAnN failure, the server carries it
    echo -e "$sid\tkilled_rc_$rc" >> "$LOGD/not_started_$JOB.tsv"; rm -rf "$work"; return 0
  fi
  if [[ $rc -eq 0 && $end_ok -eq 1 && -s "$work/${sid}_genefamilies.tsv" && -s "$work/${sid}_pathabundance.tsv" && -s "$work/${sid}_pathcoverage.tsv" ]]; then
    mv "$work/${sid}_genefamilies.tsv" "$work/${sid}_pathabundance.tsv" "$work/${sid}_pathcoverage.tsv" "$out/"
    cp "$work/${sid}_humann_temp/"*metaphlan_bugs_list.tsv "$out/${sid}_metaphlan_bugs_list.tsv" 2>/dev/null
    printf 'sample_id\t%s\nhost\t%s\njob\t%s\nstart\t%s\nend\t%s\nseconds\t%s\npeak_tree_rss_kb\t%s\nthreads\t%s\nexit_code\t%s\nlog_end_record\t%s\n' \
      "$sid" "$(hostname)" "$JOB" "$t1" "$t2" "$((t2-t1))" "${peak:-NA}" "$THR" "$rc" "$end_ok" > "$out/DONE.part"
    mv "$out/DONE.part" "$out/DONE"
    rm -rf "$work"
  else
    { printf 'rc\t%s\nlog_end_record\t%s\nseconds\t%s\njob\t%s\n' "$rc" "$end_ok" "$((t2-t1))" "$JOB"; tail -n 30 "$work/stdout.txt" 2>/dev/null; } > "$out/FAILED"
    rm -rf "$work"
  fi
}
export -f run_one
export BATCH_DIR LOGD JOB END MIN_LEFT_MIN THR DB TIMEV
xargs -a "$LOGD/run_list_$JOB.txt" -P "$PAR" -I{} bash -c 'run_one "$1"' _ {}
kill "$SAMPLER" 2>/dev/null
printf 'end\t%s\n' "$(date +%s)" >> "$LOGD/job_$JOB.tsv"

#!/usr/bin/env bash
###############################################################################
# Per-run shotgun worker for the Alcohol 4603 server reprocessing task.
#
# Reproduces the historical shotgun route of
#   Scripts/run_PRJNA613834_metagenome_taxonomy_v2.sh
# (fastp -> Bowtie2 hg38 --very-sensitive host depletion -> Kraken2 standard
#  8GB 2022-12-09 -> Bracken threshold 10) for ONE run accession, writing
# into the same Results/<Study>/ directory layout and stage .done flags.
#
# Differences vs v2 (documented in the protocol lock):
#   * single-end support (fastp SE, bowtie2 -U, keep -f 4 reads)
#   * Bracken also at O and C ranks in addition to S/G/F/P
#   * Bracken read length = available k-mer distribution nearest to the post-fastp median (2026-11-15; before: raw
#     (pre-trim) read length (v2 used 150 for its 2x150 project)
#   * QC'd host-depleted reads (02_qc_host_removed/nonhuman_fastq) are KEPT
#     for HUMAnN; fastp-only reads, the host BAM and downloaded raw FASTQ are
#     removed after verification (raw MD5/size recorded; re-downloadable).
#   * when a valid Kraken2 report already exists from the same protocol, the
#     Kraken2/Bracken stages are reused (only reads are regenerated).
#
# Usage: shotgun_run_worker.sh <Study> <run_accession> <source_spec>
#   source_spec: "local:<R1>[,<R2>]"  |  "ena:<url1>[;<url2>]|<md5_1>[;<md5_2>]"
#                |  "s3:<expected_spots>"  (NCBI SRA Open Data object + fasterq-dump)
# Exit 0 on success; non-zero with a reason line "REASON\t..." on stderr.
###############################################################################
set -Eeuo pipefail

STUDY="$1"; RUN="$2"; SRC="$3"

RESULTS_ROOT="${RESULTS_ROOT:-${ALCOHOL_ROOT}/Results}"
OUT_ROOT="${RESULTS_ROOT}/${STUDY}"
SCRATCH="${SCRATCH:-${ALCOHOL_ROOT}/tmp/reprocess_4603}/${STUDY}/${RUN}"
KRAKEN_DB="${KRAKEN_DB:-${DB_ROOT}}"
HOST_BT2_DB="${HOST_BT2_DB:-${ALCOHOL_ROOT}/database/human_bowtie2/hg38/hg38}"
THREADS="${THREADS:-8}"
FASTP_THREADS="${FASTP_THREADS:-4}"
MIN_LENGTH="${MIN_LENGTH:-50}"
BRACKEN_THRESHOLD="${BRACKEN_THRESHOLD:-10}"
SAMTOOLS_SORT_MEM="${SAMTOOLS_SORT_MEM:-512M}"
KEEP_RAW="${KEEP_RAW:-0}"
BRACKEN_LEVELS=(S G F O C P)

source ${CONDA_ROOT}/etc/profile.d/conda.sh
conda activate alcohol && export PYTHONNOUSERSITE=1
export PATH="${DB_ROOT}/KRAKEN2_DIR:${PATH}"

QC_DIR="${OUT_ROOT}/02_qc_host_removed"
CLEAN_DIR="${QC_DIR}/clean_fastq"; NONHUMAN_DIR="${QC_DIR}/nonhuman_fastq"
QC_REPORT_DIR="${QC_DIR}/reports"; HOST_BAM_DIR="${QC_DIR}/bam"
KRAKEN_REPORT_DIR="${OUT_ROOT}/03_kraken2_bracken/kraken2_reports"
BRACKEN_DIR="${OUT_ROOT}/03_kraken2_bracken/bracken"
STATUS_DIR="${OUT_ROOT}/status"; LOG_DIR="${OUT_ROOT}/logs"
RUNINFO_DIR="${OUT_ROOT}/00_manifest/run_info"
mkdir -p "$CLEAN_DIR" "$NONHUMAN_DIR" "$QC_REPORT_DIR" "$HOST_BAM_DIR" "$KRAKEN_REPORT_DIR" \
         "$STATUS_DIR" "$LOG_DIR" "$RUNINFO_DIR" "$SCRATCH"
for L in "${BRACKEN_LEVELS[@]}"; do mkdir -p "${BRACKEN_DIR}/${L}"; done

log() { printf '[%s] [%s/%s] %s\n' "$(date '+%F %T')" "$STUDY" "$RUN" "$*"; }
STAGE="init"
# 2026-11-08: on failure remove uncompressed FASTQ extracted into scratch (regenerable from the kept
# .sra / verified .fastq.gz download); failed runs previously left ~2.5 TB of extracted FASTQ behind.
scratch_cleanup() { [[ -n "${SCRATCH:-}" && -d "$SCRATCH" ]] && rm -f "$SCRATCH"/*.fastq "$SCRATCH"/*.fifo 2>/dev/null; return 0; }
fail() { printf 'REASON\t%s\t%s\n' "$STAGE" "$*" >&2; date -Iseconds > "${STATUS_DIR}/${RUN}.${STAGE}.failed"; scratch_cleanup; exit 2; }
trap 'printf "REASON\t%s\tcommand failed at line %s: %s\n" "$STAGE" "$LINENO" "$BASH_COMMAND" >&2; date -Iseconds > "${STATUS_DIR}/${RUN}.${STAGE}.failed"; scratch_cleanup' ERR
done_flag() { [[ -s "${STATUS_DIR}/${RUN}.$1.done" ]]; }
mark_done() { date -Iseconds > "${STATUS_DIR}/${RUN}.$1.done"; rm -f "${STATUS_DIR}/${RUN}.$1.failed"; }
gz_ok() { [[ -s "$1" ]] && gzip -t "$1" 2>/dev/null; }

INFO="${RUNINFO_DIR}/${RUN}.run_info.tsv"
info() { printf '%s\t%s\n' "$1" "$2" >> "$INFO.part"; }

NH1="${NONHUMAN_DIR}/${RUN}_R1.nonhuman.fastq.gz"
NH2="${NONHUMAN_DIR}/${RUN}_R2.nonhuman.fastq.gz"
NHS="${NONHUMAN_DIR}/${RUN}.nonhuman.fastq.gz"
KREPORT="${KRAKEN_REPORT_DIR}/${RUN}.kreport"

all_bracken_ok() { for L in "${BRACKEN_LEVELS[@]}"; do [[ -s "${BRACKEN_DIR}/${L}/${RUN}.bracken.tsv" ]] || return 1; done; }
reads_ok() { if [[ -s "${NONHUMAN_DIR}/${RUN}.layout" ]] && [[ "$(cat "${NONHUMAN_DIR}/${RUN}.layout")" == "PE" ]]; then gz_ok "$NH1" && gz_ok "$NH2"; else gz_ok "$NHS"; fi; }

if done_flag done && all_bracken_ok && reads_ok; then log "already complete"; exit 0; fi
# Host-depleted reads may have been released after verified HUMAnN (disk policy); the run is complete.
if done_flag done && all_bracken_ok && done_flag reads_released; then log "already complete (reads released after HUMAnN)"; exit 0; fi
log "start source=${SRC%%|*}"
SKIP_FETCH=0
[[ -s "$INFO" && ! -s "$INFO.part" ]] && grep -v -E "^(end|bracken_read_len|raw_read_len_max|clean_read_len_median|fastp_reads_|kraken_|nonhuman_layout)\b" "$INFO" > "$INFO.part"
if reads_ok && done_flag host && [[ -s "$INFO.part" ]]; then
  SKIP_FETCH=1; log "host-depleted reads present; resume after host stage"; info resumed "$(date -Iseconds)"
else
  : > "$INFO.part"; info study "$STUDY"; info run "$RUN"; info source "${SRC%%|*}"; info start "$(date -Iseconds)"
fi

###############################################################################
# 1. Obtain raw FASTQ
###############################################################################
DOWNLOADED=0
if [[ $SKIP_FETCH == 0 ]]; then
STAGE="fetch"
RAW1=""; RAW2=""; DOWNLOADED=0
case "$SRC" in
  local:*)
    IFS=',' read -r RAW1 RAW2 <<< "${SRC#local:}"
    [[ -s "$RAW1" ]] || fail "local R1 missing: $RAW1"
    [[ -z "$RAW2" || -s "$RAW2" ]] || fail "local R2 missing: $RAW2"
    ;;
  ena:*)
    spec="${SRC#ena:}"; urls="${spec%%|*}"; md5s="${spec#*|}"
    IFS=';' read -ra U <<< "$urls"; IFS=';' read -ra M <<< "$md5s"
    # Paired runs on ENA can list an extra unpaired file (<run>.fastq.gz); keep _1/_2.
    SEL=()
    for i in "${!U[@]}"; do [[ "${U[$i]}" =~ _[12]\.fastq\.gz$ ]] && SEL+=("$i"); done
    [[ ${#SEL[@]} -eq 2 ]] || SEL=("${!U[@]}")
    [[ ${#SEL[@]} -ge 1 && ${#SEL[@]} -le 2 ]] || fail "unexpected ENA file count ${#U[@]}"
    n=0
    for i in "${SEL[@]}"; do
      n=$((n+1)); url="${U[$i]}"; [[ "$url" == http* || "$url" == ftp://* ]] || url="https://${url}"
      dest="${SCRATCH}/$(basename "$url")"
      if [[ -s "$dest" ]] && [[ "$(md5sum "$dest" | cut -d' ' -f1)" == "${M[$i]}" ]]; then
        log "reuse verified download $(basename "$dest")"
      else
        log "download $(basename "$dest")"
        ok=0
        for attempt in 1 2 3 4; do
          if wget -q -c --tries=3 --timeout=120 -O "$dest" "$url"; then
            if [[ "$(md5sum "$dest" | cut -d' ' -f1)" == "${M[$i]}" ]]; then ok=1; break; fi
            log "md5 mismatch attempt $attempt"; rm -f "$dest"
          fi
          sleep $((attempt*30))
        done
        [[ $ok == 1 ]] || fail "download/md5 failed for $(basename "$dest")"
      fi
      info "raw_file_$n" "$(basename "$dest")"; info "raw_md5_$n" "${M[$i]}"; info "raw_bytes_$n" "$(stat -c %s "$dest")"
      if [[ $n == 1 ]]; then RAW1="$dest"; else RAW2="$dest"; fi
    done
    DOWNLOADED=1
    ;;
  s3:*)
    # NCBI SRA Open Data (AWS) object download + local fasterq-dump.
    # spec: s3:<expected_spots>   (expected spots from ENA read_count; NA if unknown)
    EXPECT="${SRC#s3:}"
    SRA="${SCRATCH}/${RUN}.sra"
    url="https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN}/${RUN}"
    size=$(curl -sI "$url" | awk 'tolower($1)=="content-length:"{print $2+0}')
    [[ -n "$size" && "$size" -gt 0 ]] || fail "SRA object not found on NCBI open data: $url"
    if [[ ! -s "$SRA" || "$(stat -c %s "$SRA")" != "$size" ]]; then
      log "download SRA object ($((size/1000000)) MB)"
      ok=0
      for attempt in 1 2 3 4; do
        curl -s -S --retry 5 --retry-delay 20 -C - -o "$SRA" "$url" 2>> "${LOG_DIR}/${RUN}.download.log" || true
        [[ -s "$SRA" && "$(stat -c %s "$SRA")" == "$size" ]] && { ok=1; break; }
        sleep $((attempt*30))
      done
      [[ $ok == 1 ]] || fail "SRA download incomplete"
    fi
    info raw_source_url "$url"; info raw_sra_bytes "$size"
    conda activate sra_new && export PYTHONNOUSERSITE=1
    vdb-validate "$SRA" > "${LOG_DIR}/${RUN}.vdb_validate.log" 2>&1 || { conda activate alcohol && export PYTHONNOUSERSITE=1; fail "vdb-validate failed"; }
    SRA_BASES=$(sra-stat --quick --xml "$SRA" 2>/dev/null | sed -n 's/.*<Run [^>]* base_count="\([0-9]*\)".*/\1/p' | head -n1 | tr -dc '0-9' || true)
    rm -f "$SCRATCH/${RUN}"*.fastq
    fasterq-dump --split-3 -e 6 -t "$SCRATCH" -O "$SCRATCH" -o "${RUN}.fastq" "$SRA" > "${LOG_DIR}/${RUN}.fasterq_dump.log" 2>&1 \
      || { conda activate alcohol && export PYTHONNOUSERSITE=1; fail "fasterq-dump failed"; }
    conda activate alcohol && export PYTHONNOUSERSITE=1
    if [[ -s "$SCRATCH/${RUN}_1.fastq" && -s "$SCRATCH/${RUN}_2.fastq" ]]; then
      RAW1="$SCRATCH/${RUN}_1.fastq"; RAW2="$SCRATCH/${RUN}_2.fastq"
    elif [[ -s "$SCRATCH/${RUN}.fastq" ]]; then RAW1="$SCRATCH/${RUN}.fastq"
    else fail "fasterq-dump produced no FASTQ"; fi
    SPOTS=$(grep -m1 -E '^spots read' "${LOG_DIR}/${RUN}.fasterq_dump.log" | tr -dc '0-9')
    info sra_spots_read "${SPOTS:-NA}"; info ena_read_count "$EXPECT"
    # Count check (2026-11-08): ENA read_count is spots for most runs, but for some paired runs ENA
    # counts reads (= 2 x spots). Accept spots == read_count, or (paired) 2 x spots == read_count; in
    # both cases the SRA base_count (sra-stat) must equal ENA base_count whenever ENA lists it, and the
    # 2x rule is only accepted with that base cross-check.
    READS_W=$(grep -m1 -E '^reads written' "${LOG_DIR}/${RUN}.fasterq_dump.log" | tr -dc '0-9' || true)
    ENA_META="${ALC_RUN_DIR:-${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106}/audit/ena_run_metadata_server.tsv"
    ENA_BASES=$(awk -F'\t' -v r="$RUN" 'NR==1{for(i=1;i<=NF;i++) if($i=="base_count") c=i; next} $1==r && c {print $c; exit}' "$ENA_META" 2>/dev/null || true)
    info sra_base_count "${SRA_BASES:-NA}"; info ena_base_count "${ENA_BASES:-NA}"; info fasterq_reads_written "${READS_W:-NA}"
    if [[ "$EXPECT" =~ ^[0-9]+$ && -n "$SPOTS" ]]; then
      RULE=""
      if [[ "$SPOTS" == "$EXPECT" ]]; then RULE="spots_eq_read_count"
      elif [[ -n "$RAW2" && $((SPOTS * 2)) -eq $EXPECT ]]; then RULE="paired_2x_spots_eq_read_count"; fi
      BASES_OK=NA
      if [[ "$ENA_BASES" =~ ^[0-9]+$ && "$SRA_BASES" =~ ^[0-9]+$ ]]; then
        if [[ "$SRA_BASES" == "$ENA_BASES" ]]; then BASES_OK=yes; else BASES_OK=no; fi
      fi
      info count_check_rule "${RULE:-none}"; info base_count_match "$BASES_OK"
      if [[ -z "$RULE" ]]; then
        fail "spot count ${SPOTS} != ENA read_count ${EXPECT} (reads written ${READS_W:-NA}; SRA bases ${SRA_BASES:-NA}, ENA bases ${ENA_BASES:-NA})"
      fi
      if [[ "$BASES_OK" == no ]]; then fail "base count mismatch: SRA ${SRA_BASES} != ENA ${ENA_BASES} (rule ${RULE})"; fi
      if [[ "$RULE" == paired_2x_spots_eq_read_count && "$BASES_OK" != yes ]]; then
        fail "2x read_count rule needs the base_count cross-check (SRA ${SRA_BASES:-NA}, ENA ${ENA_BASES:-NA})"
      fi
    fi
    [[ -s "$SCRATCH/${RUN}.fastq" && -n "$RAW2" ]] && info unpaired_reads_ignored "$(( $(wc -l < "$SCRATCH/${RUN}.fastq") / 4 ))"
    rm -f "$SRA"
    DOWNLOADED=1
    ;;
  *) fail "unknown source spec";;
esac
LAYOUT=SE; [[ -n "$RAW2" ]] && LAYOUT=PE
info layout "$LAYOUT"

###############################################################################
# 2. Read-format / upstream-processing evidence (first 20000 reads)
###############################################################################
STAGE="inspect"
python3 - "$RAW1" "${RAW2:-}" >> "$INFO.part" <<'PY'
import gzip, sys, statistics
QCH = set()
def scan(p, n=20000):
    op = gzip.open if p.endswith(".gz") else open
    L, Q, cs, nreads, ids = [], [], 0, 0, []
    global QCH
    with op(p, "rt", errors="replace") as f:
        while nreads < n:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); q = f.readline().strip()
            nreads += 1; L.append(len(s)); ids.append(h.split()[0])
            if s[:1] in "ACGTN" and set(s[1:]) <= set("0123."): cs += 1
            if q: Q.append(min(ord(c) for c in q)); QCH.update(q)
    return L, Q, cs, nreads
for tag, p in (("R1", sys.argv[1]), ("R2", sys.argv[2])):
    if not p: continue
    L, Q, cs, n = scan(p)
    if not n:
        print(f"{tag}_reads_scanned\t0"); continue
    print(f"{tag}_reads_scanned\t{n}")
    print(f"{tag}_len_min\t{min(L)}"); print(f"{tag}_len_median\t{statistics.median(L)}"); print(f"{tag}_len_max\t{max(L)}")
    print(f"{tag}_variable_length_fraction\t{sum(1 for x in L if x != max(L))/n:.4f}")
    print(f"{tag}_colorspace_fraction\t{cs/n:.4f}")
    print(f"{tag}_min_qual_ascii\t{min(Q) if Q else 'NA'}")
    print(f"{tag}_constant_quality\t{int(len(QCH) <= 1)}")
    QCH.clear()
PY
CS=$(awk -F'\t' '$1=="R1_colorspace_fraction"{print $2}' "$INFO.part")
awk -v c="$CS" 'BEGIN{exit !(c>0.5)}' && fail "colour-space reads detected; base-space tools are not applicable"
CONSTQ=$(awk -F'\t' '$1=="R1_constant_quality"{print $2}' "$INFO.part")
[[ "$CONSTQ" == "1" ]] && fail "quality scores are constant (SRA-lite style); quality trimming would be invalid"
VARFRAC=$(awk -F'\t' '$1=="R1_variable_length_fraction"{print $2}' "$INFO.part")
UPSTREAM="no_evidence"
awk -v v="$VARFRAC" 'BEGIN{exit !(v>0.2)}' && UPSTREAM="suspected_trimmed_by_submitter"
info upstream_length_evidence "$UPSTREAM"

###############################################################################
# 3. fastp
###############################################################################
STAGE="fastp"
C1="${CLEAN_DIR}/${RUN}_R1.clean.fastq.gz"; C2="${CLEAN_DIR}/${RUN}_R2.clean.fastq.gz"; CS1="${CLEAN_DIR}/${RUN}.clean.fastq.gz"
if reads_ok && done_flag host; then
  log "host-depleted reads already present; skip fastp/host"
else
  log "fastp $LAYOUT"
  ARGS=(--thread "$FASTP_THREADS" --length_required "$MIN_LENGTH" --compression 1 --dont_eval_duplication
        --html "${QC_REPORT_DIR}/${RUN}.fastp.html" --json "${QC_REPORT_DIR}/${RUN}.fastp.json")
  if [[ $LAYOUT == PE ]]; then
    fastp "${ARGS[@]}" --in1 "$RAW1" --in2 "$RAW2" --out1 "$C1.part.gz" --out2 "$C2.part.gz" --detect_adapter_for_pe \
      > "${LOG_DIR}/${RUN}.fastp.log" 2>&1
    gz_ok "$C1.part.gz" && gz_ok "$C2.part.gz" || fail "fastp output invalid"
    mv -f "$C1.part.gz" "$C1"; mv -f "$C2.part.gz" "$C2"
  else
    fastp "${ARGS[@]}" --in1 "$RAW1" --out1 "$CS1.part.gz" > "${LOG_DIR}/${RUN}.fastp.log" 2>&1
    gz_ok "$CS1.part.gz" || fail "fastp output invalid"
    mv -f "$CS1.part.gz" "$CS1"
  fi
  mark_done fastp
  # 2026-11-15 (user rule A1): post-fastp median read length, R1+R2 together (first 1,000,000 reads per mate)
  if [[ $LAYOUT == PE ]]; then CLEAN_FILES=("$C1" "$C2"); else CLEAN_FILES=("$CS1"); fi
  CMED=$(for f in "${CLEAN_FILES[@]}"; do { pigz -dc "$f" 2>/dev/null | head -n 4000000 | awk 'NR%4==2{print length($0)}'; } || true; done | sort -n | awk '{a[NR]=$1} END{if(NR==0){print 0}else if(NR%2){print a[(NR+1)/2]}else{print (a[NR/2]+a[NR/2+1])/2}}')
  info clean_read_len_median "$CMED"

  #############################################################################
  # 4. Bowtie2 host depletion
  #############################################################################
  STAGE="host"
  log "bowtie2 host depletion $LAYOUT"
  BAM="${HOST_BAM_DIR}/${RUN}.unmapped.name_sorted.bam"
  if [[ $LAYOUT == PE ]]; then
    bowtie2 -x "$HOST_BT2_DB" -1 "$C1" -2 "$C2" --very-sensitive --threads "$THREADS" 2> "${LOG_DIR}/${RUN}.bowtie2_host.log" \
      | samtools view -@ 4 -b -f 12 -F 256 - \
      | samtools sort -@ 4 -m "$SAMTOOLS_SORT_MEM" -n -T "${SCRATCH}/${RUN}.sorttmp" -o "$BAM.part" -
    samtools quickcheck -v "$BAM.part"
    F1="${SCRATCH}/${RUN}.R1.fifo"; F2="${SCRATCH}/${RUN}.R2.fifo"; rm -f "$F1" "$F2"; mkfifo "$F1" "$F2"
    pigz -p 4 -4 -c < "$F1" > "$NH1.part" & P1=$!
    pigz -p 4 -4 -c < "$F2" > "$NH2.part" & P2=$!
    samtools fastq -@ 4 -n -1 "$F1" -2 "$F2" -0 /dev/null -s /dev/null "$BAM.part" > "${LOG_DIR}/${RUN}.samtools_fastq.log" 2>&1
    wait "$P1"; wait "$P2"; rm -f "$F1" "$F2"
    gz_ok "$NH1.part" && gz_ok "$NH2.part" || fail "non-human FASTQ invalid"
    mv -f "$NH1.part" "$NH1"; mv -f "$NH2.part" "$NH2"
  else
    bowtie2 -x "$HOST_BT2_DB" -U "$CS1" --very-sensitive --threads "$THREADS" 2> "${LOG_DIR}/${RUN}.bowtie2_host.log" \
      | samtools view -@ 4 -b -f 4 -F 256 - \
      | samtools sort -@ 4 -m "$SAMTOOLS_SORT_MEM" -n -T "${SCRATCH}/${RUN}.sorttmp" -o "$BAM.part" -
    samtools quickcheck -v "$BAM.part"
    samtools fastq -@ 4 -n -0 /dev/stdout "$BAM.part" 2> "${LOG_DIR}/${RUN}.samtools_fastq.log" | pigz -p 4 -4 -c > "$NHS.part"
    gz_ok "$NHS.part" || fail "non-human FASTQ invalid"
    mv -f "$NHS.part" "$NHS"
  fi
  echo "$LAYOUT" > "${NONHUMAN_DIR}/${RUN}.layout"
  rm -f "$BAM.part" "$C1" "$C2" "$CS1"
  mark_done host
fi
fi
grep -m1 'overall alignment rate' "${LOG_DIR}/${RUN}.bowtie2_host.log" | awk '{print "host_overall_alignment_rate\t"$1}' >> "$INFO.part" || true
LAYOUT=$(cat "${NONHUMAN_DIR}/${RUN}.layout")

###############################################################################
# 5. Kraken2
###############################################################################
STAGE="kraken"
if [[ -s "$KREPORT" ]] && done_flag kraken; then
  log "reuse Kraken2 report"
else
  log "kraken2 $LAYOUT"
  if [[ $LAYOUT == PE ]]; then
    kraken2 --db "$KRAKEN_DB" --threads "$THREADS" --paired --gzip-compressed --use-names \
      --report "$KREPORT.part" --output /dev/null "$NH1" "$NH2" > "${LOG_DIR}/${RUN}.kraken2.log" 2>&1
  else
    kraken2 --db "$KRAKEN_DB" --threads "$THREADS" --gzip-compressed --use-names \
      --report "$KREPORT.part" --output /dev/null "$NHS" > "${LOG_DIR}/${RUN}.kraken2.log" 2>&1
  fi
  [[ -s "$KREPORT.part" ]] || fail "empty Kraken2 report"
  mv -f "$KREPORT.part" "$KREPORT"; mark_done kraken
fi

###############################################################################
# 6. Bracken (read length = k-mer distribution nearest to the post-fastp median read length)
###############################################################################
STAGE="bracken"
if [[ $LAYOUT == PE ]]; then FQ=("$NH1" "$NH2"); else FQ=("$NHS"); fi
# 2026-11-15 (user rule A1): the post-fastp median read length (R1+R2 together, recorded after fastp as
# clean_read_len_median) chooses the distribution; until 2026-11-15 the raw maximum read length was used.
# When fastp was skipped on resume, the median is taken from the host-depleted reads (fastp output minus host reads).
MED=$(awk -F'\t' '$1=="clean_read_len_median"{print $2}' "$INFO.part" | tail -1)
if [[ -z "$MED" || "$MED" == "0" ]]; then
  MED=$(for f in "${FQ[@]}"; do { pigz -dc "$f" 2>/dev/null | head -n 4000000 | awk 'NR%4==2{print length($0)}'; } || true; done | sort -n | awk '{a[NR]=$1} END{if(NR==0){print 0}else if(NR%2){print a[(NR+1)/2]}else{print (a[NR/2]+a[NR/2+1])/2}}')
  info clean_read_len_median "$MED"
fi
RAWMAX=$(awk -F'\t' '$1=="R1_len_max"{print int($2)}' "$INFO.part" | tail -1)
# nearest available k-mer distribution (ties -> shorter), e.g. 149/151 -> 150, 101 -> 100, 83 -> 75
RL=0; BEST=999999
for k in 50 75 100 150 200 250 300; do
  [[ -s "${KRAKEN_DB}/database${k}mers.kmer_distrib" ]] || continue
  d=$(awk -v k="$k" -v m="$MED" 'BEGIN{d=k-m; if(d<0)d=-d; printf "%.3f", d}')
  if awk -v d="$d" -v b="$BEST" 'BEGIN{exit !(d<b)}'; then BEST=$d; RL=$k; fi
done
awk -v m="$MED" 'BEGIN{exit !(m>0)}' && [[ $RL -gt 0 ]] || fail "cannot choose Bracken read length (post-fastp median ${MED})"
info bracken_read_len_rule "nearest distribution to post-fastp median (user 2026-11-15)"
info raw_read_len_max "${RAWMAX:-NA}"; info bracken_read_len "$RL"
for L in "${BRACKEN_LEVELS[@]}"; do
  OUT="${BRACKEN_DIR}/${L}/${RUN}.bracken.tsv"
  if [[ -s "$OUT" ]] && done_flag "bracken.${L}"; then continue; fi
  bracken -d "$KRAKEN_DB" -i "$KREPORT" -o "$OUT.part" -w "${SCRATCH}/${RUN}.${L}.breport" -r "$RL" -l "$L" -t "$BRACKEN_THRESHOLD" \
    > "${LOG_DIR}/${RUN}.bracken.${L}.log" 2>&1 || fail "bracken failed level $L"
  [[ -s "$OUT.part" ]] || fail "empty Bracken output level $L"
  mv -f "$OUT.part" "$OUT"; mark_done "bracken.${L}"
done

###############################################################################
# 7. Read accounting and cleanup
###############################################################################
STAGE="finalize"
python3 - "${QC_REPORT_DIR}/${RUN}.fastp.json" "$KREPORT" >> "$INFO.part" <<'PY'
import json, sys
try:
    j = json.load(open(sys.argv[1]))
    print(f"fastp_reads_before\t{j['summary']['before_filtering']['total_reads']}")
    print(f"fastp_reads_after\t{j['summary']['after_filtering']['total_reads']}")
except Exception:
    print("fastp_reads_before\tNA"); print("fastp_reads_after\tNA")
un = cl = None
for line in open(sys.argv[2]):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 6 and p[3] == "U": un = int(p[1])
    if len(p) >= 6 and p[3] == "R" and p[5].strip() == "root": cl = int(p[1])
print(f"kraken_unclassified_fragments\t{un if un is not None else 'NA'}")
print(f"kraken_classified_fragments\t{cl if cl is not None else 'NA'}")
PY
info nonhuman_layout "$LAYOUT"
info end "$(date -Iseconds)"
tac "$INFO.part" | awk -F'\t' '!seen[$1]++' | tac > "$INFO"   # keep the latest value per key
rm -f "$INFO.part"
mark_done done
# scratch only holds downloads/temporary files; raw downloads are re-obtainable (source + checksums recorded)
if [[ $KEEP_RAW == 0 ]]; then rm -rf "${SCRATCH:?}"; fi
log "complete"

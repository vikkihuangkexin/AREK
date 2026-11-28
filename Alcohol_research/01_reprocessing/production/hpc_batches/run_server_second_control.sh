#!/usr/bin/env bash
# Second consistency control (user request 2026-11-08, item 3d): one batch_001 specimen of a different
# study, run on the server with bowtie2 2.5.4 (env humann39_bt254) and compared with its Vista result.
# Input: the same subsampled files sent to Vista, concatenated R1 then R2 as in humann_batch.sbatch.
# Unlike the first control, the alignment intermediates are measured and kept.
set -euo pipefail
SID=PRJNA1104421__SAMN41077597
BASE=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/humann_bowtie2_comparison/second_control
IN=$BASE/input
OUT=$BASE/server_bt254
KEEP=$BASE/server_bt254_intermediates
WORK=${ALCOHOL_ROOT}/tmp/reprocess_4603/humann_second_control/$SID
DB=${ALCOHOL_ROOT}/database/humann
THR=16
source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate humann39_bt254
rm -rf "$WORK"; mkdir -p "$WORK" "$OUT" "$KEEP"
cat "$IN/${SID}_R1.fastq.gz" "$IN/${SID}_R2.fastq.gz" > "$WORK/$SID.fastq.gz"
sha256sum "$WORK/$SID.fastq.gz"
bowtie2 --version | head -n 1
diamond version
date -u +start=%FT%TZ
humann --input "$WORK/$SID.fastq.gz" --output "$WORK" --output-basename "$SID" --threads $THR \
  --nucleotide-database $DB/chocophlan --protein-database $DB/uniref \
  --metaphlan-options "--bowtie2db $DB/metaphlan --index mpa_vJun23_CHOCOPhlAnSGB_202307 --nproc $THR" \
  --o-log "$WORK/$SID.humann.log"
for k in genefamilies pathabundance pathcoverage; do mv "$WORK/${SID}_$k.tsv" "$OUT/"; done
cp "$WORK/$SID.humann.log" "$OUT/"
cp "$WORK/${SID}_humann_temp/"*metaphlan_bugs_list.tsv "$OUT/${SID}_metaphlan_bugs_list.tsv"
: > "$KEEP/intermediates_md5_lines.tsv"
for f in "$WORK/${SID}_humann_temp/"*_bowtie2_aligned.tsv "$WORK/${SID}_humann_temp/"*_diamond_aligned.tsv; do
  printf '%s\t%s\t%s\n' "$(basename "$f")" "$(md5sum "$f" | cut -d' ' -f1)" "$(wc -l < "$f")" >> "$KEEP/intermediates_md5_lines.tsv"
  pigz -p 4 -c "$f" > "$KEEP/$(basename "$f").gz"
done
rm -rf "$WORK"
date -u +end=%FT%TZ; echo SECOND_CONTROL_COMPLETE

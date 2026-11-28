#!/usr/bin/env bash
# Option B (user decision 2026-11-08): the HUMAnN pilot specimen on the server with real bowtie2 2.5.4.
# Env humann39_bt254 = clone of humann39 with only bin/bowtie2* replaced by the bioconda bowtie2-2.5.4 files.
# Same input file and HUMAnN command as the pilot (stages/humann.py).
set -euo pipefail
SID=PRJNA1172418__SAMN44272032
IN=${ALCOHOL_ROOT}/tmp/reprocess_4603/vista_upload/pilot_input/$SID.fastq.gz
OUT=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/humann_bowtie2_comparison/server_bt254
WORK=${ALCOHOL_ROOT}/tmp/reprocess_4603/humann_bt254/$SID
DB=${ALCOHOL_ROOT}/database/humann
THR=16
source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate humann39_bt254
rm -rf "$WORK"; mkdir -p "$WORK" "$OUT"
cp "$IN" "$WORK/$SID.fastq.gz"
sha256sum "$WORK/$SID.fastq.gz"
date -u +start=%FT%TZ
humann --input "$WORK/$SID.fastq.gz" --output "$WORK" --output-basename "$SID" --threads $THR \
  --nucleotide-database $DB/chocophlan --protein-database $DB/uniref \
  --metaphlan-options "--bowtie2db $DB/metaphlan --index mpa_vJun23_CHOCOPhlAnSGB_202307 --nproc $THR" \
  --o-log "$WORK/$SID.humann.log"
for k in genefamilies pathabundance pathcoverage; do mv "$WORK/${SID}_$k.tsv" "$OUT/"; done
cp "$WORK/$SID.humann.log" "$OUT/"
cp "$WORK/${SID}_humann_temp/"*metaphlan_bugs_list.tsv "$OUT/${SID}_metaphlan_bugs_list.tsv"
rm -rf "$WORK"
date -u +end=%FT%TZ; echo OPTION_B_COMPLETE

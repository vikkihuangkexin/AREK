#!/usr/bin/env bash
# Create an isolated conda env for HUMAnN 3.9 + MetaPhlAn 4 and download reference databases.
# Free public resources only. Idempotent: existing env/databases are reused.
set -Eeuo pipefail
source ${CONDA_ROOT}/etc/profile.d/conda.sh
ENV=humann39
DB_ROOT=${DB_ROOT:-${ALCOHOL_ROOT}/database/humann}
mkdir -p "$DB_ROOT" "$DB_ROOT/_flags"
# [2026-11-08] Completion flags live in $DB_ROOT/_flags: HUMAnN 3.9 rejects any file in the ChocoPhlAn/UniRef
# directories whose name lacks the database version (a .done there made every run exit 1).
if ! conda env list | awk '{print $1}' | grep -qx "$ENV"; then
  echo "[$(date -Is)] creating env $ENV"
  conda create -y -n "$ENV" -c conda-forge -c bioconda -c biobakery --strict-channel-priority \
    python=3.10 humann=3.9 metaphlan=4.1.1 diamond=2.0.15 bowtie2 samtools
fi
conda activate "$ENV"
# The bioconda noarch humann package may link into a different python site-packages; repair if needed.
python -c "import humann" 2>/dev/null || pip install --no-deps humann==3.9
humann --version; metaphlan --version
if [[ ! -s "$DB_ROOT/_flags/metaphlan.done" ]]; then
  echo "[$(date -Is)] installing MetaPhlAn database"
  metaphlan --install --bowtie2db "$DB_ROOT/metaphlan" --nproc 8 && date -Is > "$DB_ROOT/_flags/metaphlan.done"
fi
# [2026-11-07 frozen copy] HUMAnN 3.9 only accepts MetaPhlAn profiles built with database vJun23
# (humann/config.py metaphlan_v4_db_version="vJun23"). The default install above resolved
# mpa_latest = mpa_vJan26_CHOCOPhlAnSGB_202605, which HUMAnN 3.9 rejects. Install the matching
# index explicitly; stages/humann.py passes --index mpa_vJun23_CHOCOPhlAnSGB_202307.
# Runs BEFORE ChocoPhlAn/UniRef/utility_mapping and aborts on failure, so the humann gate
# (.done flags) cannot open without this index.
MPA_INDEX=mpa_vJun23_CHOCOPhlAnSGB_202307
if [[ ! -s "$DB_ROOT/_flags/metaphlan_$MPA_INDEX.done" ]]; then
  echo "[$(date -Is)] installing MetaPhlAn database $MPA_INDEX"
  metaphlan --install --index "$MPA_INDEX" --bowtie2db "$DB_ROOT/metaphlan" --nproc 8 || { echo "[$(date -Is)] ERROR: $MPA_INDEX install failed"; exit 1; }
  ls "$DB_ROOT/metaphlan/$MPA_INDEX".*bt2* "$DB_ROOT/metaphlan/$MPA_INDEX.pkl" >/dev/null || { echo "[$(date -Is)] ERROR: $MPA_INDEX files missing"; exit 1; }
  date -Is > "$DB_ROOT/_flags/metaphlan_$MPA_INDEX.done"
fi
if [[ ! -s "$DB_ROOT/_flags/chocophlan.done" ]]; then
  echo "[$(date -Is)] downloading ChocoPhlAn"
  humann_databases --download chocophlan full "$DB_ROOT" --update-config yes && date -Is > "$DB_ROOT/_flags/chocophlan.done"
fi
if [[ ! -s "$DB_ROOT/_flags/uniref.done" ]]; then
  echo "[$(date -Is)] downloading UniRef90 diamond"
  humann_databases --download uniref uniref90_diamond "$DB_ROOT" --update-config yes && date -Is > "$DB_ROOT/_flags/uniref.done"
fi
if [[ ! -s "$DB_ROOT/_flags/utility_mapping.done" ]]; then
  echo "[$(date -Is)] downloading utility mapping"
  humann_databases --download utility_mapping full "$DB_ROOT" --update-config yes && date -Is > "$DB_ROOT/_flags/utility_mapping.done"
fi
humann_config --print
echo "[$(date -Is)] HUMANN_SETUP_DONE"

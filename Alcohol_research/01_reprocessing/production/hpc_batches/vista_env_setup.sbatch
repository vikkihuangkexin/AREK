#!/usr/bin/env bash
# Alcohol 4603: build the HUMAnN stack on a Vista Grace (aarch64) compute node.
# Versions equal the server env humann39: HUMAnN 3.9, MetaPhlAn 4.1.1, bowtie2 2.5.4, DIAMOND 2.0.15,
# python 3.10.14, glpk 5.0. DIAMOND 2.0.15 has no linux-aarch64 conda build: compiled from the v2.0.15
# source tag with GCC 11 (user approval 2026-11-08; DIAMOND <2.1.3 segfaults with GCC 12 on ARM64).
# conda pulls a newer diamond as a phylophlan dependency; it is replaced by the source build below.
#SBATCH -N 1
#SBATCH -n 144
set -euo pipefail
BASE=$WORK/alcohol/envs
DB=$SCRATCH/alcohol/db
mkdir -p "$BASE"/{bin,src,logs}
cd "$BASE"
echo "host=$(hostname) arch=$(uname -m) cores=$(nproc) start=$(date -u +%FT%TZ)"
free -g | sed -n 2p
curl -sS -m 30 -o /dev/null -w "internet check conda.anaconda.org: HTTP %{http_code}\n" https://conda.anaconda.org/conda-forge/noarch/repodata.json.zst
echo "OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset} nproc=$(nproc) nproc_all=$(nproc --all) affinity: $(taskset -cp $$ 2>&1)"
unset OMP_NUM_THREADS
echo "after unset: nproc=$(nproc)"
# micromamba and the DIAMOND source are downloaded on the server and rsynced to src/ (streaming download on the node was truncated, job 1130203)
( cd src && sha256sum -c SHA256SUMS )
if [[ ! -x bin/micromamba ]]; then
  tar -xjf src/micromamba-2.0.5-linux-aarch64.tar.bz2 -C "$BASE" bin/micromamba
fi
export MAMBA_ROOT_PREFIX="$BASE/mamba"
MM="$BASE/bin/micromamba"; "$MM" --version
ENV="$BASE/humann39"
[[ "${RESET_ENV:-0}" == 1 ]] && { echo "RESET_ENV=1: removing $ENV"; rm -rf "$ENV"; }
if [[ ! -x "$ENV/bin/metaphlan" ]]; then
  "$MM" create -y -p "$ENV" -c conda-forge -c bioconda \
    python=3.10.14 metaphlan=4.1.1 bowtie2=2.5.4 glpk=5.0 numpy=1.26.4 pandas=2.3.3 scipy=1.15.2 \
    biopython=1.88 dendropy=5.1.3 biom-format=2.1.17 h5py=3.9.0 matplotlib-base=3.10.1 requests \
    blast=2.16.0 pigz 2>&1 | tail -n 40
fi
# humann's setup.py downloads x86 bowtie2/diamond and compiles glpk 4.55 when they are not on PATH (job 1130220):
# the env must be first on PATH so that the conda aarch64 binaries are found and left alone.
PATH="$ENV/bin:$PATH" "$ENV/bin/pip" install --no-deps --no-cache-dir humann==3.9 2>&1 | tail -n 2
BUILD="$BASE/build_gcc11"
if [[ ! -x "$BUILD/bin/g++" ]]; then
  "$MM" create -y -p "$BUILD" -c conda-forge gcc=11 gxx=11 cmake make zlib 2>&1 | tail -n 10
fi
"$BUILD/bin/g++" --version | head -n1
echo "conda-provided diamond (to be replaced): $(file -b "$ENV/bin/diamond" 2>&1 | cut -c1-120) :: $("$ENV/bin/diamond" version 2>&1 | tail -n1 || true)"
cd "$BASE/src"
rm -rf diamond-2.0.15; tar xzf diamond-2.0.15.tar.gz; cd diamond-2.0.15; mkdir -p build; cd build
PATH="$BUILD/bin:$PATH" cmake .. -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$BUILD/bin/gcc" -DCMAKE_CXX_COMPILER="$BUILD/bin/g++" \
    -DZLIB_ROOT="$BUILD" -DCMAKE_INSTALL_PREFIX="$BASE/diamond-2.0.15" -DCMAKE_INSTALL_RPATH="$BUILD/lib" -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON 2>&1 | tail -n 12
PATH="$BUILD/bin:$PATH" make -j 96 2>&1 | tail -n 4
PATH="$BUILD/bin:$PATH" make install 2>&1 | tail -n 2
install -m 755 "$BASE/diamond-2.0.15/bin/diamond" "$ENV/bin/diamond"
cd "$BASE"
"$ENV/bin/humann_config" --update database_folders nucleotide "$DB/chocophlan" >/dev/null
"$ENV/bin/humann_config" --update database_folders protein "$DB/uniref" >/dev/null
"$ENV/bin/humann_config" --update database_folders utility_mapping "$DB/utility_mapping" >/dev/null
export PATH="$ENV/bin:$PATH"
{
  echo "arch $(uname -m)"; echo "humann: $(humann --version 2>&1)"; echo "metaphlan: $(metaphlan --version 2>&1 | tail -n1)"
  echo "bowtie2: $(bowtie2 --version 2>&1 | head -n1)"; echo "diamond: $(diamond version 2>&1)"; echo "python: $(python --version 2>&1)"
  echo "glpsol: $(glpsol --version 2>&1 | head -n1)"; echo "pigz: $(pigz --version 2>&1)"
  echo "file diamond: $(file -b "$(command -v diamond)" 2>/dev/null)"; ldd "$(command -v diamond)"
  for b in bowtie2-align-s bowtie2-build-s blastn glpsol python; do echo "binary $b: $(file -b "$(readlink -f "$(command -v $b)")" 2>/dev/null | cut -c1-70)"; done
  echo "usr_bin_time: $([[ -x /usr/bin/time ]] && echo yes || echo no)"; echo "pgrep: $(command -v pgrep || echo no)"
} | tee "$BASE/logs/versions.txt"
fail=0
for b in bowtie2-align-s bowtie2-align-l bowtie2-build-s bowtie2-build-l diamond glpsol; do
  file -b "$(readlink -f "$ENV/bin/$b")" | grep -q aarch64 || { echo "NOT_AARCH64 $b"; fail=1; }
done
bowtie2 --version 2>&1 | head -n1 | grep -q "version 2.5.4" || { echo "BOWTIE2_VERSION_MISMATCH"; fail=1; }
diamond version 2>&1 | grep -q "2.0.15" || { echo "DIAMOND_VERSION_MISMATCH"; fail=1; }
glpsol --version 2>&1 | head -n1 | grep -q "5.0" || { echo "GLPK_VERSION_MISMATCH"; fail=1; }
humann --version 2>&1 | grep -q "3.9" || { echo "HUMANN_VERSION_MISMATCH"; fail=1; }
metaphlan --version 2>&1 | grep -q "4.1.1" || { echo "METAPHLAN_VERSION_MISMATCH"; fail=1; }
[[ $fail == 0 ]] || { echo "ENV_CHECK_FAILED"; exit 7; }
echo "ENV_CHECK_OK: all binaries aarch64, versions match the server"
humann_config --print | tee "$BASE/logs/humann_config.txt"
"$MM" list -p "$ENV" > "$BASE/logs/humann39_vista_conda_list.txt"
"$ENV/bin/pip" list --format=freeze > "$BASE/logs/humann39_vista_pip_freeze.txt" 2>/dev/null
T=$(mktemp -d "$BASE/src/dmd_test.XXXX")
printf ">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWAAEHFKA\n" > "$T/p.faa"
printf ">r1\nATGAAAACCGCGTATATTGCGAAACAGCGCCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGCCAGCTGGAAGAACGCCTGGGCCTGATTGAAGTGCAGGCG\n" > "$T/r.fna"
diamond makedb --in "$T/p.faa" -d "$T/p" --quiet
diamond blastx -q "$T/r.fna" -d "$T/p" -o "$T/hits.tsv" --quiet
echo "diamond smoke test hits: $(wc -l < "$T/hits.tsv")" | tee -a "$BASE/logs/versions.txt"
rm -rf "$T"
diamond dbinfo -d "$DB/uniref/uniref90_201901b_full.dmnd" 2>&1 | tail -n 6 | tee -a "$BASE/logs/versions.txt"
echo "ENV_BUILD_COMPLETE $(date -u +%FT%TZ)"

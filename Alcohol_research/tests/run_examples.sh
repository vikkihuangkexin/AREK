#!/usr/bin/env bash
# Run every module on the example data and compare the results with examples/expected_outputs/.
#   PYTHON           Python interpreter (default: python3)
#   RSCRIPT          Rscript with maaslin3, ALDEx2, MicrobiomeStat (LinDA), fgsea, data.table (default: Rscript)
#   RSCRIPT_MMUPHIN  Rscript with MMUPHin (default: $RSCRIPT)
#   NCORES           cores for the R models (default 4)
#   OUT              output directory (default: <package>/outputs)
# R steps whose packages are missing are skipped and reported; 08 then falls back to the reference 07 tables.
set -uo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PYTHON:-python3}"; RS="${RSCRIPT:-Rscript}"; RSM="${RSCRIPT_MMUPHIN:-$RS}"; NC="${NCORES:-4}"; OUT="${OUT:-$PKG/outputs}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" PYTHONNOUSERSITE=1 MPLBACKEND=Agg
cd "$PKG"; mkdir -p "$OUT"; status=0; SKIPPED=()
step() {  # name, command...
  local name="$1"; shift; local t0=$SECONDS
  "$@"; local rc=$?
  if [[ $rc -eq 0 ]]; then echo "[ok]      $name ($((SECONDS - t0)) s)"
  elif [[ $rc -eq 3 || $rc -eq 127 ]]; then echo "[skipped] $name (optional dependency missing)"; SKIPPED+=("$name")
  else echo "[FAILED]  $name (exit $rc)"; status=1; fi
}
step "03 main analysis"            $PY 03_main_analysis/run_example.py --out "$OUT/03_main_analysis"
step "05 MMUPHin (R, optional)"    $RSM 05_merged_cohort/mmuphin_example.R examples/data "$OUT/05_merged_cohort"
step "05 merged cohort"            $PY 05_merged_cohort/run_example.py --out "$OUT/05_merged_cohort"
step "06 disease groups"           $PY 06_disease_groups/run_example.py --out "$OUT/06_disease_groups"
step "07 prepare"                  $PY 07_function/prepare_example.py --out "$OUT/07_function"
step "07 MaAsLin3/ALDEx2/LinDA/fgsea (R)" $RS 07_function/function_example.R "$OUT/07_function" "$NC"
step "07 integrate"                $PY 07_function/integrate_example.py --out "$OUT/07_function"
step "08 function overlap"         $PY 08_function_overlap/run_example.py --function-dir "$OUT/07_function" --out "$OUT/08_function_overlap"
echo "---- comparison with examples/expected_outputs"
MODS=(03_main_analysis 05_merged_cohort 06_disease_groups 07_function 08_function_overlap)
if printf '%s\n' "${SKIPPED[@]}" | grep -q "^07 MaAsLin"; then
  echo "07 R step skipped: 07 not compared; 08 was run on the reference 07 tables"; MODS=(03_main_analysis 05_merged_cohort 06_disease_groups 08_function_overlap)
fi
if printf '%s\n' "${SKIPPED[@]}" | grep -q "^05 MMUPHin"; then
  echo "MMUPHin skipped: 05 differential tables lack the MMUPHin columns and are not compared"; MODS=("${MODS[@]/05_merged_cohort/}")
fi
$PY tests/compare_outputs.py "$OUT" examples/expected_outputs ${MODS[@]} || status=1
exit $status

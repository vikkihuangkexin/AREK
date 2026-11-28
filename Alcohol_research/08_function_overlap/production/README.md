# 08_function_overlap/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [fo01_overlap.py](fo01_overlap.py) | FO01 (post-hoc, function_overlap): overlap of significant functional features between 16S PICRUSt2 and shotgun HUMAnN. |

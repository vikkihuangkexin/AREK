#!/usr/bin/env python3
"""Resume the B01 regional flow for PRJNA634528 only (2026-11-10).

The running b01_pipeline_v2.py (tmux alc4603_b01_v2) skipped PRJNA634528 after its v6 step failed for V4, V3 and V6-7
(empty-primer probe crash, then vsearch qmax 41 below Ion quality 44; both fixed in run_v6_16s.py / v6_study_params.json).
That process now works on PRJNA575744 and is not touched. This driver reuses its functions for PRJNA634528:
v6 for the rule regions, region_used, V2/V8/V9, repseq, standardize, main_tables. PICRUSt2 is left to the running
pipeline's final loop, which handles every dataset with standardize.done (V4 first) and skips finished ones.
Steps are idempotent (.done markers), so this can be restarted.
"""
import sys
sys.path.insert(0, "${ALCOHOL_ROOT}/Scripts/reprocess_4603/b01")
import b01_pipeline_v2 as B

STUDY = "PRJNA634528"


def main():
    ok = True
    for r in B.RULE_REGIONS:
        ds = f"{STUDY}_{r}"
        ok &= B.step(ds, "stage", lambda: B.stage_region(ds)) and B.step(ds, "v5", lambda: B.v5(ds))
        ok &= B.step(ds, "v6", lambda: B.v6(ds))
    if not ok or not B.step(STUDY, "region_used", lambda: B.region_used(STUDY)):
        B.log(f"{STUDY}: stopped before region_used"); return 1
    for r in B.OTHER_REGIONS:
        ds = f"{STUDY}_{r}"
        if B.step(ds, "stage", lambda: B.stage_region(ds)) and B.step(ds, "v5", lambda: B.v5(ds)):
            B.step(ds, "v6", lambda: B.v6(ds))
    for r in B.RULE_REGIONS + B.OTHER_REGIONS:
        ds = f"{STUDY}_{r}"
        if (B.RES / ds / "04_export/feature-table.tsv").exists() and B.step(ds, "repseq", lambda: B.repseq(ds)):
            B.step(ds, "standardize", lambda: B.standardize(ds))
    B.step(STUDY, "main_tables", lambda: B.main_tables(STUDY))
    B.log(f"{STUDY}: resume driver end (PICRUSt2 by the main pipeline's final loop)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

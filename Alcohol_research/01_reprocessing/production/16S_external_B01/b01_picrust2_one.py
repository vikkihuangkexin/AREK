#!/usr/bin/env python3
"""Run the B01 PICRUSt2 step for one regional dataset outside the serial regional loop (user request 2026-11-13: run the
remaining PICRUSt2 jobs in parallel).

Uses step()/picrust2() of b01_pipeline_v2.py unchanged, so markers (audit/B01/pipeline/<ds>/picrust2.done), the status
file and outputs are identical to a loop run. Refuses to start when the dataset already has picrust2.done, when a
picrust2_out from an earlier attempt is still in place (archive it first), or when another run of the same dataset is
active (lock file). The picrust2 conda env carries PYTHONNOUSERSITE=1 (2026-11-13) so the env's own numpy/pandas are used.

Usage: b01_picrust2_one.py <Study> <Region>     e.g. b01_picrust2_one.py PRJNA634528 V4
"""
import fcntl, sys
import b01_pipeline_v2 as P

study, region = sys.argv[1], sys.argv[2]
ds = f"{study}_{region}"
d = P.PIPE / ds
if (d / "picrust2.done").exists():
    sys.exit(f"{ds}: picrust2.done exists; nothing to do")
if not (d / "standardize.done").exists():
    sys.exit(f"{ds}: standardize not done")
out = P.A3 / "01_results" / ds / "Functional/external_tools/picrust2_out"
if out.exists():
    sys.exit(f"{ds}: {out} exists; archive it before a re-run")
lock = open(d / "picrust2.lock", "w")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError:
    sys.exit(f"{ds}: another picrust2 run holds the lock")
ok = P.step(ds, "picrust2", lambda: P.picrust2(ds, study))
P.log(f"{ds}: picrust2 one-off run {'ok' if ok else 'FAILED'}")
sys.exit(0 if ok else 1)

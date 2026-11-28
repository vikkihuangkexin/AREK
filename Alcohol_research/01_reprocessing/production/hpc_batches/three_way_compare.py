#!/usr/bin/env python3
"""Three-way bowtie2/architecture comparison on the HUMAnN pilot specimen (user decision 2026-11-08).

a) server bowtie2 2.2.3 vs server bowtie2 2.5.4 (version effect)
b) server bowtie2 2.5.4 vs Vista bowtie2 2.5.4 (architecture effect; primary gate)
c) server bowtie2 2.2.3 vs Vista bowtie2 2.5.4
Pass rule for each: Spearman >= 0.99 and detected-count difference < 1% for pathabundance, KO, EC.
Gate for production: b) passes and DIAMOND translated search on Vista <= 3,636 s (server 2,424 s x 1.5).
Writes audit/humann_bowtie2_comparison/{a,b,c}.json, GATE.json and THREE_WAY_REPORT_zh.md.
"""
import json, re, subprocess, sys
from pathlib import Path

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
A = RUN / "audit/humann_bowtie2_comparison"
SID = "PRJNA1172418__SAMN44272032"
S223 = Path("${ALCOHOL_ROOT}/Results/PRJNA1172418/06_humann/full_depth/per_sample")
S254 = A / "server_bt254"; V254 = A / "vista_bt254"
PY = "${CONDA_ROOT}/envs/alcohol/bin/python3"
CMP = Path(__file__).resolve().parent / "compare_humann_outputs.py"
LIMIT = 3636
PAIRS = [("a", S223, S254, "server 2.2.3,server 2.5.4", "version difference"), ("b", S254, V254, "server 2.5.4,HPC 2.5.4", "architecture difference (main criterion)"),
         ("c", S223, V254, "server 2.2.3,HPC 2.5.4", "total difference")]


def timings(d):
    txt = (d / f"{SID}.humann.log").read_text(errors="ignore")
    return {m.group(1).strip(): int(m.group(2)) for m in re.finditer(r"TIMESTAMP: Completed\s+(.+?)\s+:\s+(\d+)\s+seconds", txt)}


def bt(d):
    txt = (d / f"{SID}.humann.log").read_text(errors="ignore")
    m = re.search(r"Using bowtie2 version (\S+)", txt)
    return m.group(1) if m else "NA"


res = {}
for k, x, y, lab, _ in PAIRS:
    r = subprocess.run([PY, str(CMP), str(x), str(y), SID, str(A / f"{k}.json"), "--labels", lab], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"compare {k} failed: {r.stderr[-800:]}")
    res[k] = json.loads((A / f"{k}.json").read_text())
T = {n: timings(d) for n, d in (("server_2.2.3", S223), ("server_2.5.4", S254), ("vista_2.5.4", V254))}
dia = T["vista_2.5.4"].get("translated alignment")
gate = {"b_pass": res["b"]["pass"], "vista_translated_alignment_s": dia, "limit_s": LIMIT, "diamond_pass": bool(dia is not None and dia <= LIMIT)}
gate["pass"] = gate["b_pass"] and gate["diamond_pass"]
gate["bowtie2_reported"] = {n: bt(d) for n, d in (("server_2.2.3", S223), ("server_2.5.4", S254), ("vista_2.5.4", V254))}
(A / "GATE.json").write_text(json.dumps(gate, indent=1))
L = ["# HUMAnN three-way comparison: pilot sample PRJNA1172418__SAMN44272032", "",
     f"**Decision: {'PASS, production can start' if gate['pass'] else 'FAIL, stop and wait for a decision'}** (criterion: item b pathabundance, KO and EC per-sample Spearman >= 0.99 and detected-feature difference < 1%, and DIAMOND translated search on the HPC <= {LIMIT} s).", "",
     f"bowtie2 versions recorded in the logs: {gate['bowtie2_reported']}. Same input file for all runs, not subsampled, 10,553,692 reads.", "",
     "| Comparison | Meaning | Table | Spearman | Bray-Curtis | Detected A | Detected B | Detected difference | Top-100 overlap | Pass |", "|---|---|---|---:|---:|---:|---:|---:|---:|---|"]
for k, _, _, lab, mean in PAIRS:
    for t in ("pathabundance", "KO", "EC", "genefamilies"):
        v = res[k]["tables"][t]; p = res[k]["pass_by_table"].get(t, "—")
        L.append(f"| {k}) {lab.replace(',', ' Comparison ')} | {mean} | {t} | {v['spearman']} | {v['bray_curtis']} | {v['detected_A']} | {v['detected_B']} | {v['detected_rel_diff'] * 100:.2f}% | {v['top100_overlap']} | {p} |")
L += ["", "genefamilies are shown for reference only and are not part of the criterion.", "", "## Time per step (s)", "", "| Step | server 2.2.3 | server 2.5.4 | HPC 2.5.4 |", "|---|---:|---:|---:|"]
for s in sorted({x for v in T.values() for x in v}):
    L.append(f"| {s} | {T['server_2.2.3'].get(s, '—')} | {T['server_2.5.4'].get(s, '—')} | {T['vista_2.5.4'].get(s, '—')} |")
L += ["", f"DIAMOND translated search on the HPC {dia} s, limit {LIMIT} s: {'PASS' if gate['diamond_pass'] else 'FAIL'}. The server was under heavy load during both server runs; timings are approximate."]
(A / "THREE_WAY_REPORT_zh.md").write_text("\n".join(L) + "\n")
print(json.dumps(gate, indent=1))

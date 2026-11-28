#!/usr/bin/env python3
"""DG06 (post-hoc, disease groups): cross-group summary.
1. Summary table (genus and family, merged panel, main model): every key unit = the 15 final core genera
   (posthoc/contaminants/core_genera_final.tsv, genus level) + every unit with q < 0.20 in any comparison of this family
   (A or the AUD_vs_POP within-study estimate or an indirect comparison). Columns: POP / AUD / ALD vs HEALTH (beta, 95% CI, q),
   ALD vs AUD (within PRJNA525701), indirect AUD - POP and ALD - POP (beta, CI, q), direct (exploratory) beta / q,
   flags († contaminant, ≠ 16S vs shotgun opposite in any comparison).
2. Classification for the three questions (rules fixed here, applied to the main model, genus and family):
   already_in_AUD   : AUD vs HEALTH q < 0.20 (and, where ALD vs HEALTH is estimable, same sign there);
   ALD_only         : ALD vs HEALTH q < 0.20, AUD vs HEALTH q >= 0.20 (or not testable), and the AUD estimate is closer to 0
                      than the ALD estimate or of opposite sign;
   POP_vs_patients  : indirect AUD - POP or ALD - POP q < 0.20 (consistent with direct when direct is available).
   Pathways: the same classification on the function tables (PICRUSt2 for AUD / ALD vs HEALTH, HUMAnN for POP / ALD vs
   HEALTH and ALD - POP).
3. q<0.20 count table of every comparison x level x panel / line.
Outputs: disease_groups/summary/*"""
import json
import numpy as np, pandas as pd
import dglib as D
from dglib import plib
TX = D.DG / "taxa"; OD = D.DG / "summary"; OD.mkdir(exist_ok=True); Q = D.Q
CORE = pd.read_csv(D.PH / "contaminants/core_genera_final.tsv", sep="\t", index_col=0)
CORE15 = CORE.index[CORE.core_final.astype(bool)].tolist()


def rd(p):
    return pd.read_csv(p, sep="\t", index_col=0) if p.exists() else None


out = {}
for level in ["genus", "family"]:
    A = {c: rd(TX / f"{c}/{level}/tables/differential_full.tsv") for c in ["POP_vs_HEALTH", "AUD_vs_HEALTH", "ALD_vs_HEALTH", "ALD_vs_AUD", "AUD_vs_POP"]}
    B = {c: rd(TX / f"B_{c}/{level}/indirect_direct.tsv") for c in ["AUD_vs_POP", "ALD_vs_POP", "ALD_vs_AUD"]}
    units = set(CORE15) if level == "genus" else set()
    for c, T in A.items():
        units |= set(T.index[T.main_q < Q])
    for c, T in B.items():
        units |= set(T.index[T.indirect_q < Q])
    ref = A["ALD_vs_HEALTH"]
    S = pd.DataFrame(index=sorted(units & set(ref.index)))
    S["core15"] = S.index.isin(CORE15)
    S["contaminant_flag"] = ref.contaminant_flag.reindex(S.index).fillna("")
    neq = pd.Series(False, index=S.index)
    for c, T in A.items():
        for col in ["main_beta", "main_ci_low", "main_ci_high", "main_q", "BC_beta", "BC_q"]:
            S[f"{c}__{col.replace('main_', '')}"] = T[col].reindex(S.index)
        neq |= (T.tech_direction.reindex(S.index) == "opposite").fillna(False)
    for c, T in B.items():
        for col in ["indirect_beta", "indirect_ci_low", "indirect_ci_high", "indirect_q", "direct_beta", "direct_q"]:
            if col in T:
                S[f"B_{c}__{col}"] = T[col].reindex(S.index)
    S["tech_opposite_any"] = neq
    S["grey_flag"] = pd.Series(np.where(S.contaminant_flag == "core", "†", ""), index=S.index) + pd.Series(np.where(S.tech_opposite_any, "≠", ""), index=S.index)
    a, l, p = S["AUD_vs_HEALTH__q"], S["ALD_vs_HEALTH__q"], S["POP_vs_HEALTH__q"]
    ab, lb = S["AUD_vs_HEALTH__beta"], S["ALD_vs_HEALTH__beta"]
    S["already_in_AUD"] = (a < Q) & ((l.isna()) | (np.sign(ab) == np.sign(lb)))
    S["ALD_only"] = (l < Q) & ~(a < Q) & ((ab.abs() < lb.abs()) | (np.sign(ab) != np.sign(lb)) | ab.isna())
    S["POP_vs_HEALTH_sig"] = p < Q
    ind = pd.Series(False, index=S.index)
    for c in ["AUD_vs_POP", "ALD_vs_POP"]:
        k = f"B_{c}__indirect_q"
        if k in S:
            cons = (S[k] < Q) & ((S.get(f"B_{c}__direct_beta").isna()) | (np.sign(S[f"B_{c}__direct_beta"]) == np.sign(S[f"B_{c}__indirect_beta"])))
            S[f"{c}_indirect_consistent"] = cons; ind |= cons
    S["patients_vs_population"] = ind
    S.to_csv(OD / f"key_units_{level}.tsv", sep="\t")
    out[level] = dict(n_units=len(S), already_in_AUD=sorted(S.index[S.already_in_AUD]), ALD_only=sorted(S.index[S.ALD_only]),
                      AUD_vs_POP=sorted(S.index[S.get("AUD_vs_POP_indirect_consistent", False) == True]),
                      ALD_vs_POP=sorted(S.index[S.get("ALD_vs_POP_indirect_consistent", False) == True]),
                      POP_vs_HEALTH=sorted(S.index[S.POP_vs_HEALTH_sig]))
    print(level, json.dumps(out[level], ensure_ascii=False)[:2500])

# q<0.20 count table
rows = []
for f in sorted(TX.glob("*/*/diag.json")):
    d = json.load(open(f))
    for panel, nm in [("main", "merged panel (main)"), ("16S", "16S only"), ("shotgun", "shotgun only")]:
        if panel not in d["diag"]:
            continue
        rows.append(dict(comparison=("oral_" if d["oral"] else "") + d["comparison"], level=d["level"], panel=nm if not d["oral"] else "oral 16S",
                         n_group1=d["n_group1"], n_group2=d["n_group2"], q020=d["q020"].get(panel), reason=d["diag"][panel].get("reason", ""),
                         double_arm=";".join(d["diag"][panel].get("double_arm", []) or [])))
bc = json.load(open(TX / "summary_bc_B.json"))
for k, v in bc["BC"].items():
    comp, level = k.rsplit("_", 1)
    rows.append(dict(comparison=comp, level=level, panel="batch-corrected (MMUPHin) + Study", q020=v["BC_q020"], reason=v["BC_reason"]))
for k, v in bc["B"].items():
    comp, level = k.rsplit("_", 1)
    for m in ["indirect", "indirect_BC", "direct", "within_study"]:
        if v.get(f"{m}_q020") is not None:
            rows.append(dict(comparison=comp, level=level, panel={"indirect": "indirect via HEALTH (main)", "indirect_BC": "indirect, batch-corrected",
                                                                  "direct": "direct ~ Group + technology (exploratory)", "within_study": "within-study"}[m], q020=v[f"{m}_q020"]))
fs = D.DG / "function/tables/job_summary.tsv"
if fs.exists():
    for r in pd.read_csv(fs, sep="\t").itertuples():
        rows.append(dict(comparison=r.comparison, level=f"{r.line} {r.table}", panel={"FE": "~ Group + Study (main)", "RE": "~ Group + (1|Study)", "direct": "~ Group (direct, exploratory)"}[r.model],
                         n_group1=r.n_g1, n_group2=r.n_g2, q020=r.sig_abundance, reason=f"up {r.up} / down {r.down}; prevalence {r.sig_prevalence}"))
C = pd.DataFrame(rows); C.to_csv(OD / "q020_counts.tsv", sep="\t", index=False)
plib.write_json(OD / "classification.json", out)
print(C.to_string(index=False))

#!/usr/bin/env python3
"""DG05b (post-hoc, disease groups): MaAsLin 3 job table for the function comparisons.
HUMAnN: function_deep relative abundance tables (pathway 309 / KO 1486 features; samples of the HUMAnN set).
PICRUSt2: contaminant-removed tables from DG05a (PICRUSt2decon_*).
Jobs (FE = ~ Group + Study, main; RE = ~ Group + (1|Study), sensitivity; only where a double-arm study exists):
  HUMAnN   ALD_vs_HEALTH FE/RE, POP_vs_HEALTH FE/RE, AUD_vs_POP within-study FE (PRJNA613834),
           direct (exploratory, ~ Group; one technology): AUD_vs_POP, ALD_vs_POP.  AUD_vs_HEALTH: not estimable (no study
           with HUMAnN AUD and HEALTH samples) -> recorded, no RE fallback.
  PICRUSt2 AUD_vs_HEALTH FE/RE, ALD_vs_HEALTH FE/RE, ALD_vs_AUD FE/RE (PRJNA525701). POP absent from 16S.
Output: disease_groups/function/jobs.tsv, function/meta/<job>.tsv"""
import pandas as pd
import dglib as D

FD = D.PH / "function_deep/data"; OD = D.DG / "function"; (OD / "meta").mkdir(parents=True, exist_ok=True)
G = D.gut_meta()
DATA = {("HUMAnN", t): str(FD / f"HUMAnN_{t}_relab.tsv.gz") for t in ["pathway", "KO"]}
DATA.update({("PICRUSt2", t): str(OD / f"data/PICRUSt2decon_{t}_relab.tsv.gz") for t in ["pathway", "KO"]})
SPEC = [("HUMAnN", "ALD", "HEALTH", "FE"), ("HUMAnN", "ALD", "HEALTH", "RE"), ("HUMAnN", "POP", "HEALTH", "FE"), ("HUMAnN", "POP", "HEALTH", "RE"),
        ("HUMAnN", "AUD", "POP", "FE"), ("HUMAnN", "AUD", "POP", "direct"), ("HUMAnN", "ALD", "POP", "direct"),
        ("PICRUSt2", "AUD", "HEALTH", "FE"), ("PICRUSt2", "AUD", "HEALTH", "RE"), ("PICRUSt2", "ALD", "HEALTH", "FE"), ("PICRUSt2", "ALD", "HEALTH", "RE"),
        ("PICRUSt2", "ALD", "AUD", "FE"), ("PICRUSt2", "ALD", "AUD", "RE")]
rows = []
for line, g1, g2, mod in SPEC:
    m = pd.read_csv(FD / f"meta_{line}.tsv", sep="\t", index_col=0)
    m["dgroup"] = G.dgroup.reindex(m.index)
    T = D.subset(m, g1, g2); da = D.double_arm(T)
    assert mod == "direct" or da, (line, g1, g2)
    T["Group"] = T.Case
    for tb in ["pathway", "KO"]:
        job = f"{line}_{tb}_{g1}_vs_{g2}_{mod}"
        T[["Study", "unit_id", "Group", "dgroup"]].to_csv(OD / "meta" / f"{job}.tsv", sep="\t")
        f = {"FE": "~ Group + Study", "RE": "~ Group + (1|Study)", "direct": "~ Group"}[mod]
        rows.append(dict(job=job, line=line, table=tb, comparison=D.cname(g1, g2), model=mod, formula=f, data=DATA[(line, tb)],
                         n_group1=int((T.Case == 1).sum()), n_group2=int((T.Case == 0).sum()), double_arm=";".join(da)))
J = pd.DataFrame(rows)
# smaller jobs first
J["size"] = (J.n_group1 + J.n_group2) * J.table.map({"pathway": 1, "KO": 5}) * J.model.map({"FE": 1, "direct": 1, "RE": 2.5})
J.sort_values("size").drop(columns="size").to_csv(OD / "jobs.tsv", sep="\t", index=False)
print(J.drop(columns=["data"]).to_string(index=False))
pd.DataFrame([dict(line="HUMAnN", comparison="AUD_vs_HEALTH", status="not estimable: no study with HUMAnN samples of both AUD and HEALTH (AUD only in PRJNA613834)"),
              dict(line="HUMAnN", comparison="ALD_vs_AUD", status="not estimable: no study with HUMAnN samples of both ALD and AUD"),
              dict(line="PICRUSt2", comparison="POP_vs_HEALTH / AUD_vs_POP / ALD_vs_POP", status="not estimable: no population drinkers in gut 16S")]) \
    .to_csv(OD / "not_estimable.tsv", sep="\t", index=False)

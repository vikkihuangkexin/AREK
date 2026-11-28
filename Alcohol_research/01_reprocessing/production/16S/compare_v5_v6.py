#!/usr/bin/env python3
"""v5 vs v6 16S comparison (2026-11-08). Read-only on v5/v6 outputs; writes
Results/RUN_Alcohol_4603_Server_20261106/audit/v6_16s/compare/ :
  features_and_retention.tsv      per study: features, raw reads, table reads, retained fraction (v5, v6)
  genus_spearman_per_sample.tsv   per sample Spearman rho of genus relative-abundance profiles (union of genera)
  alpha_per_sample.tsv            Shannon / observed at genus level and OTU level (rarefied, seed 1)
  alpha_summary.tsv               per study medians and paired Wilcoxon p (v6 vs v5)
  m1_candidates_v5_v6.tsv         M1 Alcohol-vs-Health candidate genera: mean relative abundance and within-study
                                  Alcohol/Health log2 ratio direction in v5 and v6 (studies with both groups)
  COMPARE_V5_V6_zh.md             summary report
Only roster runs (current_4603_processing_plan, planned_owner=Server) are used.
"""
import io, json, re, sys, zipfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon

RES = Path("${ALCOHOL_ROOT}/Results")
RUN = RES / "RUN_Alcohol_4603_Server_20261106"
OUT = RUN / "audit/v6_16s/compare"
STUDIES = ["PRJNA1065830", "PRJNA378267", "PRJNA434300", "PRJNA434312", "PRJNA529415", "PRJNA698746", "PRJNA867698", "PRJNA895096", "PRJNA525701"]
RAREFY = 1000
rng = np.random.default_rng(1)


def roster(study):
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    runs = {r for x in plan[(plan.Study == study) & (plan.planned_owner == "Server")].run_accessions.dropna() for r in x.split(";")}
    m = RES / study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
    if m.exists():
        runs = {r for x in pd.read_csv(m, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r}
    return runs


def genus_of(tax):
    parts = [p.strip() for p in str(tax).split(";")]
    g = next((p[3:] for p in parts if p.startswith("g__")), "")
    if g and not re.match(r"(?i)^(uncultured|unidentified|metagenome)", g):
        return g
    lowest = next((p for p in reversed(parts) if len(p) > 3 and p[1:3] == "__"), "unassigned")
    return f"unassigned({lowest})"


def load(study, ver):
    base = RES / study / ("16S_v6" if ver == "v6" else "")
    ft = pd.read_csv(base / "04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
    tx = pd.read_csv(base / "05_taxonomy/taxonomy.tsv", sep="\t", index_col=0)
    keep = [c for c in ft.columns if c in roster(study)]
    ft = ft[keep]
    g = ft.groupby(tx.reindex(ft.index)["Taxon"].map(genus_of).fillna("unassigned")).sum()
    return ft, g


def rarefy(col, depth):
    v = col.values.astype(int)
    if v.sum() < depth:
        return None
    idx = np.repeat(np.arange(len(v)), v)
    pick = rng.choice(idx, depth, replace=False)
    return np.bincount(pick, minlength=len(v))


def shannon(v):
    v = np.asarray(v, float); v = v[v > 0]; p = v / v.sum()
    return float(-(p * np.log(p)).sum())


def md_table(df):
    """Markdown table without the optional 'tabulate' dependency."""
    if df is None or len(df) == 0:
        return "none"
    cols = list(df.columns)
    fmt = lambda v: "" if v is None or (isinstance(v, float) and np.isnan(v)) else (f"{v:.4g}" if isinstance(v, float) else str(v))
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(fmt(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def m1_candidates():
    z = zipfile.ZipFile(RUN / "inputs/M1/Alcohol_M1_Completed_FULL.zip")
    rows = []
    for n in z.namelist():
        m = re.match(r".*/01_Alcohol_vs_Health/(gut|oral)/M1_all/taxa/([^/]+)/candidates_q020\.tsv$", n)
        if m:
            d = pd.read_csv(io.BytesIO(z.read(n)), sep="\t")
            for _, r in d.iterrows():
                rows.append({"body": m.group(1), "panel": m.group(2), "genus": str(r.get("genus_name")), "taxon_key": r.get("taxon_key"),
                             "M1_beta": r.get("beta"), "M1_BH_q": r.get("BH_q")})
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    labels = pd.read_csv(RUN / "audit/group_labels/ALL_group_labels.tsv", sep="\t", dtype=str)
    feat_rows, rho_rows, alpha_rows, m1_rows = [], [], [], []
    cand = m1_candidates()
    for s in STUDIES:
        if not (RES / s / "16S_v6/V6_DONE").exists():
            feat_rows.append({"study": s, "status": "v6 not finished"}); continue
        ft5, g5 = load(s, "v5"); ft6, g6 = load(s, "v6")
        st6 = pd.read_csv(RES / s / "16S_v6/02_qc/per_sample_stats.tsv", sep="\t", index_col=0)
        ros = sorted(roster(s) & set(st6.index))
        raw = st6.loc[ros, "raw_reads"].sum()
        feat_rows.append({"study": s, "roster_samples": len(ros), "raw_reads_roster": int(raw),
                          "v5_features_nonzero_roster": int((ft5.sum(axis=1) > 0).sum()), "v6_features_nonzero_roster": int((ft6.sum(axis=1) > 0).sum()),
                          "v5_table_reads_roster": int(ft5.values.sum()), "v6_table_reads_roster": int(ft6.values.sum()),
                          "v5_retained_fraction": round(ft5.values.sum() / raw, 4) if raw else None,
                          "v6_retained_fraction": round(ft6.values.sum() / raw, 4) if raw else None,
                          "v6_primer_pass_fraction": round(st6.loc[ros, "after_primer"].sum() / raw, 4) if raw else None,
                          "v6_qc_pass_fraction": round(st6.loc[ros, "qc_pass"].sum() / raw, 4) if raw else None,
                          "v6_plus_orientation_fraction": round(st6.loc[ros, "final_reads"].sum() / raw, 4) if raw else None,
                          "v5_genera": int((g5.sum(axis=1) > 0).sum()), "v6_genera": int((g6.sum(axis=1) > 0).sum())})
        genera = g5.index.union(g6.index)
        r5 = g5.reindex(genera, fill_value=0); r6 = g6.reindex(genera, fill_value=0)
        for sid in sorted(set(r5.columns) & set(r6.columns)):
            a, b = r5[sid], r6[sid]
            if a.sum() == 0 or b.sum() == 0:
                rho_rows.append({"study": s, "run": sid, "rho": None, "note": "empty in one version"}); continue
            a, b = a / a.sum(), b / b.sum()
            nz = (a > 0) | (b > 0)
            rho_rows.append({"study": s, "run": sid, "rho": spearmanr(a[nz], b[nz]).correlation, "genera_union_nonzero": int(nz.sum()),
                             "v5_reads": int(r5[sid].sum()), "v6_reads": int(r6[sid].sum())})
            row = {"study": s, "run": sid}
            for ver, G, F in (("v5", r5, ft5), ("v6", r6, ft6)):
                row[f"{ver}_genus_shannon"] = shannon(G[sid])
                rg = rarefy(G[sid], RAREFY); row[f"{ver}_genus_observed_r{RAREFY}"] = int((rg > 0).sum()) if rg is not None else None
                ro = rarefy(F[sid], RAREFY)
                row[f"{ver}_otu_observed_r{RAREFY}"] = int((ro > 0).sum()) if ro is not None else None
                row[f"{ver}_otu_shannon_r{RAREFY}"] = shannon(ro) if ro is not None else None
            alpha_rows.append(row)
        # M1 candidate genera
        lab = labels[labels.Study == s].copy()
        run2grp = {}
        for _, r in lab.iterrows():
            for run in str(r.run_accessions).split(";"):
                run2grp[run] = r.pooled_plan_label
        body = lab.body.mode().iloc[0] if len(lab) else ""
        cg = cand[cand.body == body]
        for gname in sorted(set(cg.genus)):
            panels = ";".join(sorted(set(cg[cg.genus == gname].panel)))
            beta = cg[cg.genus == gname].M1_beta.astype(float).median()
            rec = {"study": s, "body": body, "genus": gname, "M1_panels": panels, "M1_beta_median": beta,
                   "M1_direction": "Alcohol>Health" if beta > 0 else "Alcohol<Health"}
            for ver, G in (("v5", r5), ("v6", r6)):
                rel = G.div(G.sum(axis=0).replace(0, np.nan), axis=1)
                v = rel.loc[gname] if gname in rel.index else pd.Series(0.0, index=rel.columns)
                rec[f"{ver}_mean_rel"] = float(v.mean())
                grp = pd.Series({c: run2grp.get(c) for c in rel.columns})
                al, he = v[grp == "Alcohol"], v[grp == "Health"]
                if len(al) >= 3 and len(he) >= 3:
                    rec[f"{ver}_n_Alcohol"], rec[f"{ver}_n_Health"] = int(len(al)), int(len(he))
                    if al.mean() == 0 and he.mean() == 0:
                        rec[f"{ver}_log2_Alc_vs_Health"] = None; rec[f"{ver}_direction"] = "absent (n/a)"
                    else:
                        lr = np.log2((al.mean() + 1e-6) / (he.mean() + 1e-6))
                        rec[f"{ver}_log2_Alc_vs_Health"] = float(lr)
                        rec[f"{ver}_direction"] = "Alcohol>Health" if lr > 0 else ("Alcohol<Health" if lr < 0 else "tie (n/a)")
                else:
                    rec[f"{ver}_log2_Alc_vs_Health"] = None; rec[f"{ver}_direction"] = "single group (n/a)"
            both = "n/a" not in rec["v5_direction"] and "n/a" not in rec["v6_direction"]
            rec["v5_v6_direction_consistent"] = (rec["v5_direction"] == rec["v6_direction"]) if both else None
            rec["v5_matches_M1"] = (rec["v5_direction"] == rec["M1_direction"]) if "n/a" not in rec["v5_direction"] else None
            rec["v6_matches_M1"] = (rec["v6_direction"] == rec["M1_direction"]) if "n/a" not in rec["v6_direction"] else None
            m1_rows.append(rec)
    F = pd.DataFrame(feat_rows); RHO = pd.DataFrame(rho_rows); AL = pd.DataFrame(alpha_rows); M1 = pd.DataFrame(m1_rows)
    F.to_csv(OUT / "features_and_retention.tsv", sep="\t", index=False)
    RHO.to_csv(OUT / "genus_spearman_per_sample.tsv", sep="\t", index=False)
    AL.to_csv(OUT / "alpha_per_sample.tsv", sep="\t", index=False)
    M1.to_csv(OUT / "m1_candidates_v5_v6.tsv", sep="\t", index=False)
    summ = []
    for s, d in AL.groupby("study"):
        rec = {"study": s, "n": len(d)}
        for m in ("genus_shannon", f"genus_observed_r{RAREFY}", f"otu_observed_r{RAREFY}", f"otu_shannon_r{RAREFY}"):
            x = d[[f"v5_{m}", f"v6_{m}"]].dropna()
            rec[f"v5_{m}_median"] = round(x[f"v5_{m}"].median(), 3) if len(x) else None
            rec[f"v6_{m}_median"] = round(x[f"v6_{m}"].median(), 3) if len(x) else None
            try:
                rec[f"{m}_wilcoxon_p"] = float(wilcoxon(x[f"v5_{m}"], x[f"v6_{m}"]).pvalue) if len(x) >= 6 else None
            except ValueError:
                rec[f"{m}_wilcoxon_p"] = None
        r = RHO[RHO.study == s].rho.dropna()
        rec["genus_rho_median"] = round(r.median(), 3) if len(r) else None
        rec["genus_rho_p10"] = round(r.quantile(0.1), 3) if len(r) else None
        summ.append(rec)
    S = pd.DataFrame(summ); S.to_csv(OUT / "alpha_summary.tsv", sep="\t", index=False)
    if len(M1):
        MS = M1.groupby("study").agg(candidates=("genus", "size"),
                                      direction_estimable=("v5_v6_direction_consistent", lambda x: int(x.notna().sum())),
                                      v5_v6_consistent=("v5_v6_direction_consistent", lambda x: int((x == True).sum())),
                                      v5_matches_M1=("v5_matches_M1", lambda x: int((x == True).sum())),
                                      v6_matches_M1=("v6_matches_M1", lambda x: int((x == True).sum()))).reset_index()
        MS.to_csv(OUT / "m1_direction_summary.tsv", sep="\t", index=False)
    else:
        MS = pd.DataFrame()
    md = ["# 16S v5 vs v6 comparison", "", f"Roster runs only; rarefaction depth {RAREFY} (seed 1); genus = SILVA g__ (no genus name -> unassigned(lowest known rank)).", "",
          "## Feature counts and retained reads", "", md_table(F), "", "## Genus-level profile correlation (per-sample Spearman) and alpha diversity", "", md_table(S), "",
          "## M1 Alcohol vs Health candidate genera: direction agreement summary", "", "M1 direction: beta>0 = Alcohol>Health; directions compared only when a study has >= 3 Alcohol and >= 3 Health samples.", "", md_table(MS), "",
          "## M1 candidate genera, details", "", md_table(M1), ""]
    (OUT / "COMPARE_V5_V6_zh.md").write_text("\n".join(md))
    print(F.to_string()); print(S.to_string())


if __name__ == "__main__":
    main()

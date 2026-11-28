#!/usr/bin/env python3
"""P06 (post-hoc): contributing genera for selected KOs, from per-study stratified outputs (not in the frozen merge):
  - HUMAnN 3.9 KO CPM stratified tables: Results/<Study>/06_humann/merged/<Study>_KO_cpm_stratified.tsv (gut shotgun)
  - PICRUSt2 2.6 KO contrib: Analysis_v3/01_results/<dataset>_16Sv6/.../KO_metagenome_out/pred_metagenome_contrib.tsv.gz
    (gut 16S; OTU -> genus via the dataset's SILVA 138 taxonomy.tsv; run -> sample_id via merge_id_map_16S.tsv)
Per sample, each genus's share of the KO total (HUMAnN: genus-resolved rows + 'unclassified'; PICRUSt2: all OTUs).
Summaries per group (Alcohol / Health) over the alcohol_vs_health sample set, per study, and case-minus-reference.
KOs: K00001 (adh), K00128 (aldh), K04072 (adhE), butyrate K00929 (buk), K00634 (ptb), K01034/K01035, K00248, K00074, K17865.
Outputs: posthoc/function_contributors/..."""
import gzip, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib

OUT = plib.PH / "function_contributors"; OUT.mkdir(exist_ok=True)
KOS = {"K00001": "adh (alcohol dehydrogenase)", "K00128": "aldh (aldehyde dehydrogenase, NAD+)", "K04072": "adhE (acetaldehyde/alcohol dehydrogenase)",
       "K00929": "buk (butyrate kinase)", "K00634": "ptb (phosphate butyryltransferase)", "K01034": "atoD (acetate CoA-transferase alpha)",
       "K01035": "atoA (acetate CoA-transferase beta)", "K00248": "bcd (butyryl-CoA dehydrogenase)", "K00074": "hbd (3-hydroxybutyryl-CoA dehydrogenase)",
       "K17865": "crt (3-hydroxybutyryl-CoA dehydratase)"}
PAT = "|".join(KOS)
mem = plib.membership(); base = mem[mem.comparison == "alcohol_vs_health"].copy(); base["Case"] = base.Case.astype(int)
ROOT = Path("${ALCOHOL_ROOT}")


def grep_lines(path, pattern, header_pattern=None):
    cmd = f"zcat -f '{path}' | grep -E '{pattern}'"
    r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    return r.stdout.splitlines()


# ------------------------------------------------------------------ HUMAnN
def humann_study(study):
    p = ROOT / f"Results/{study}/06_humann/merged/{study}_KO_cpm_stratified.tsv"
    if not p.exists():
        return None
    with open(p) as f:
        hdr = f.readline().rstrip("\n").split("\t")
    cols = [c.replace("_Abundance-CPM", "").replace("_Abundance", "") for c in hdr[1:]]
    lines = grep_lines(p, f"^({PAT})\\|")
    if not lines:
        return pd.DataFrame()
    rows = [l.split("\t") for l in lines]
    D = pd.DataFrame([r[1:] for r in rows], columns=cols, dtype=float)
    D["KO"] = [r[0].split("|")[0] for r in rows]
    tax = [r[0].split("|", 1)[1] for r in rows]
    D["genus"] = [t.split(".s__")[0].replace("g__", "") if t.startswith("g__") else "unclassified" for t in tax]
    keep = [c for c in cols if c in set(base.sample_id)]
    L = D.groupby(["KO", "genus"])[keep].sum().stack().rename("cpm").reset_index().rename(columns={"level_2": "sample_id"})
    L["Study"] = study
    return L


shot_studies = sorted(base[base.stratum == "gut_shotgun"].Study.unique())
CACHE = (OUT / "humann_KO_genus_contrib_long.tsv.gz").exists() and (OUT / "picrust2_KO_genus_contrib_long.tsv.gz").exists() and "--reuse" in sys.argv
if CACHE:
    H = pd.read_csv(OUT / "humann_KO_genus_contrib_long.tsv.gz", sep="\t"); Pp = pd.read_csv(OUT / "picrust2_KO_genus_contrib_long.tsv.gz", sep="\t")
    idm = pd.read_csv(ROOT / "Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge/merge_id_map_16S.tsv", sep="\t", dtype=str)
    dss = sorted(idm[idm.sample_id.isin(base[base.stratum == "gut_16S"].sample_id)].dataset_function.unique())
if not CACHE:
  with ThreadPoolExecutor(8) as ex:
      H = [x for x in ex.map(humann_study, shot_studies) if x is not None and len(x)]
  H = pd.concat(H, ignore_index=True)
  H = H[H.cpm > 0]
  tot = H.groupby(["KO", "sample_id"]).cpm.transform("sum"); H["share"] = H.cpm / tot
  H.to_csv(OUT / "humann_KO_genus_contrib_long.tsv.gz", sep="\t", index=False, compression="gzip")

  # ------------------------------------------------------------------ PICRUSt2
  idm = pd.read_csv(ROOT / "Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge/merge_id_map_16S.tsv", sep="\t", dtype=str)
  g16 = base[base.stratum == "gut_16S"]
  idm = idm[idm.sample_id.isin(g16.sample_id)]


  def picrust_ds(ds):
      p = ROOT / f"Analysis_v3/01_results/{ds}_16Sv6/Functional/external_tools/picrust2_out/KO_metagenome_out/pred_metagenome_contrib.tsv.gz"
      taxds = ds.replace("_feces", "").replace("_saliva", "")
      tx = pd.read_csv(ROOT / f"Results/{taxds}/16S_v6/05_taxonomy/taxonomy.tsv", sep="\t", dtype=str).set_index("Feature ID").Taxon
      gen = tx.map(lambda t: next((x[3:] for x in t.split(";") if x.startswith("g__")), "") or "unassigned_genus")
      lines = grep_lines(p, "\tko:(" + PAT + ")\t")
      rows = [l.split("\t") for l in lines]
      D = pd.DataFrame(rows, columns=["run", "function", "taxon", "taxon_abun", "taxon_rel_abun", "genome_function_count", "taxon_function_abun",
                                      "taxon_rel_function_abun", "norm_taxon_function_contrib"])
      D["KO"] = D.function.str.replace("ko:", ""); D["genus"] = D.taxon.map(gen).fillna("unassigned_genus")
      D["abun"] = D.taxon_function_abun.astype(float)
      r2s = idm[idm.dataset_function == ds].set_index("run").sample_id
      D["sample_id"] = D.run.map(r2s)
      D = D[D.sample_id.notna()]
      L = D.groupby(["KO", "genus", "sample_id"]).abun.sum().reset_index(); L["dataset"] = ds
      return L


  dss = sorted(idm.dataset_function.unique())
  with ThreadPoolExecutor(8) as ex:
      Pp = list(ex.map(picrust_ds, dss))
  Pp = pd.concat(Pp, ignore_index=True)
  Pp["Study"] = Pp.sample_id.str.split("__").str[0]
  Pp = Pp[Pp.abun > 0]
  Pp["share"] = Pp.abun / Pp.groupby(["KO", "sample_id"]).abun.transform("sum")
  Pp.to_csv(OUT / "picrust2_KO_genus_contrib_long.tsv.gz", sep="\t", index=False, compression="gzip")


# ------------------------------------------------------------------ summaries
def summarise(L, stratum, method):
    S = base[base.stratum == stratum].set_index("sample_id")
    L = L[L.sample_id.isin(S.index)].copy(); L["Case"] = L.sample_id.map(S.Case)
    out = []
    for ko, d in L.groupby("KO"):
        n_s = d.groupby("Case").sample_id.nunique()
        # mean share per group: average over all samples of the group that carry the KO (absent genus = 0 share)
        wide = d.pivot_table(index="sample_id", columns="genus", values="share", aggfunc="sum", fill_value=0)
        case = wide.index.map(S.Case)
        m1, m0 = wide[case == 1].mean(), wide[case == 0].mean()
        st = wide.index.map(S.Study)
        da = [s for s, g in S.groupby("Study") if g.Case.nunique() == 2]
        within = {}
        for s in da:
            w = wide[st == s]; c = w.index.map(S.Case)
            if (c == 1).sum() >= 3 and (c == 0).sum() >= 3:
                within[s] = w[c == 1].mean() - w[c == 0].mean()
        Wd = pd.DataFrame(within)
        T = pd.DataFrame({"mean_share_case": m1, "mean_share_ref": m0, "mean_share_all": wide.mean()})
        T["diff_case_minus_ref"] = T.mean_share_case - T.mean_share_ref
        T["n_double_arm_same_sign"] = (np.sign(Wd).eq(np.sign(T.diff_case_minus_ref), axis=0)).sum(axis=1).reindex(T.index) if len(Wd) else 0
        T["n_double_arm"] = Wd.shape[1]
        T["within_study_diff"] = Wd.apply(lambda r: "; ".join(f"{s}:{v:+.3f}" for s, v in r.items()), axis=1).reindex(T.index) if len(Wd) else ""
        T = T.sort_values("mean_share_all", ascending=False).head(15).reset_index().rename(columns={"index": "genus"})
        T.insert(0, "KO", ko); T.insert(1, "KO_name", KOS[ko]); T.insert(2, "method", method); T.insert(3, "stratum", stratum)
        T["n_samples_case"] = int(n_s.get(1, 0)); T["n_samples_ref"] = int(n_s.get(0, 0))
        out.append(T)
    return pd.concat(out, ignore_index=True)


A = pd.concat([summarise(H, "gut_shotgun", "HUMAnN3.9_stratified_CPM"), summarise(Pp, "gut_16S", "PICRUSt2_contrib")], ignore_index=True)
A.to_csv(OUT / "top_contributing_genera.tsv", sep="\t", index=False)
cov = pd.DataFrame([dict(method="HUMAnN", studies=";".join(shot_studies), n_samples=H.sample_id.nunique()),
                    dict(method="PICRUSt2", datasets=";".join(dss), n_samples=Pp.sample_id.nunique())])
cov.to_csv(OUT / "coverage.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(A.groupby(["method", "KO"]).head(4)[["method", "KO", "genus", "mean_share_case", "mean_share_ref", "diff_case_minus_ref", "n_double_arm_same_sign", "n_double_arm"]].round(3).to_string(index=False))

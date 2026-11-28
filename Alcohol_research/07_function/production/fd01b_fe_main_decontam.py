#!/usr/bin/env python3
"""FD01b (post-hoc, function_deep; 2026-11-25 update, aligned with disease_groups):
1. Main model switched to the study fixed effect (~ Case + Study, version 'all_FE'); the random intercept
   (~ Case + (1|Study), version 'all') becomes a sensitivity analysis. FE counterparts are added for every sensitivity
   subset (one_per_subject_FE, cov_FE, cc_FE, noPRJEB6337_FE; pop3_FE existed). versions.tsv gets a 'role' column.
2. PICRUSt2 line: contributions of contaminant genera removed before any model, exactly as disease_groups DG05a
   (Salter 2014 core list + pattern-check removals (Bacillus, Acinetobacter) + Taonella; composite SILVA names split on '-';
   contaminant fraction per sample x function from the stratified contribution tables; decontaminated abundance =
   unstratified relab x (1 - fraction), re-closed over all functions; same filter prevalence >= 0.10, mean >= 1e-4).
   The per-dataset extraction function is imported from disease_groups/code/dg05a_picrust2_decontam.py (one code path).
   Counts for ALDEx2 = rounded original predicted abundance x (1 - fraction).
   The kept-feature tables are checked to be identical to the disease_groups decontaminated tables; the decontaminated
   genus contributions (DG05a output) are copied for the contributor decomposition.
The pre-decontamination PICRUSt2 data are moved (not deleted) to data/_pre_decontam_20261125/.
Outputs (data/): PICRUSt2_{pathway,KO}_relab.tsv.gz, PICRUSt2_{pathway,KO}_counts.tsv.gz, PICRUSt2_KO_relab_allfeatures.tsv.gz
(for the custom gene-set supplement), filter_PICRUSt2_*.tsv, descriptive_PICRUSt2_*.tsv, contrib_PICRUSt2_pathway_genus.tsv.gz,
picrust2_decontam_summary.json, versions.tsv."""
import json, shutil, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd

FD = Path(__file__).resolve().parents[1]; DD = FD / "data"; PH = FD.parent
sys.path.insert(0, str(PH / "disease_groups/code")); import dg05a_picrust2_decontam as A   # noqa: E402
import dglib as D   # noqa: E402

ROOT = Path("${ALCOHOL_ROOT}"); DGD = PH / "disease_groups/function/data"
ARC = DD / "_pre_decontam_20261125"
POP3 = ["PRJEB36820", "PRJEB9576", "PRJNA531203"]


def estimable(S):
    n = S.Case.value_counts(); ct = pd.crosstab(S.Study, S.Case)
    da = int(((ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)).sum())
    ok = n.get(0, 0) >= 10 and n.get(1, 0) >= 10 and da > 0
    return bool(ok), f"n Alcohol {n.get(1, 0)}, Health {n.get(0, 0)}, double-arm studies (>=3/arm) {da}"


def descriptive(X, S):
    c = S.Case
    Dd = pd.DataFrame({"mean_relab_Alcohol": X[c == 1].mean(), "mean_relab_Health": X[c == 0].mean(),
                       "detect_Alcohol": (X[c == 1] > 0).mean(), "detect_Health": (X[c == 0] > 0).mean()})
    ct = pd.crosstab(S.Study, S.Case); da = ct.index[(ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)]
    wa, wh, da_, dh_, wts = [], [], [], [], []
    for s in da:
        m = S.Study == s; a, h = X[m & (c == 1)], X[m & (c == 0)]
        wa.append(a.mean()); wh.append(h.mean()); da_.append((a > 0).mean()); dh_.append((h > 0).mean()); wts.append(1 / (1 / len(a) + 1 / len(h)))
    w = np.array(wts) / sum(wts)
    Dd["within_mean_relab_Alcohol"] = sum(x * wi for x, wi in zip(wa, w)); Dd["within_mean_relab_Health"] = sum(x * wi for x, wi in zip(wh, w))
    Dd["within_detect_Alcohol"] = sum(x * wi for x, wi in zip(da_, w)); Dd["within_detect_Health"] = sum(x * wi for x, wi in zip(dh_, w))
    Dd["double_arm_studies"] = ";".join(da)
    return Dd


if __name__ == "__main__":
    # ---- 1. versions.tsv with FE counterparts and roles
    V = pd.read_csv(DD / "versions.tsv", sep="\t", keep_default_na=False)
    if "role" not in V.columns:
        new = []
        for line in ["HUMAnN", "PICRUSt2"]:
            S = pd.read_csv(DD / f"meta_{line}.tsv", sep="\t", index_col=0)
            have = set(V[V.line == line].version)
            for r in V[(V.line == line) & (V.effects == "RE")].itertuples():
                fe = "all_FE" if r.version == "all" else f"{r.version}_FE"
                if fe in have:
                    continue
                Sx = S if r.subset == "all" else S[S[r.subset].astype(bool)]
                if r.covariates:
                    Sx = Sx[Sx[r.covariates.split("+")].notna().all(1)]
                ok, why = estimable(Sx)
                new.append(dict(line=line, version=fe, subset=r.subset, effects="FE", covariates=r.covariates, n=len(Sx),
                                n_alcohol=int(Sx.Case.sum()), n_health=int((Sx.Case == 0).sum()), n_studies=Sx.Study.nunique(),
                                estimable=ok, note=why, formula=r.formula.replace("(1|Study)", "Study")))
        V = pd.concat([V, pd.DataFrame(new)], ignore_index=True)
        V["role"] = np.where(V.version == "all_FE", "main", np.where(V.version == "all", "sensitivity_random_intercept",
                             np.where(V.effects == "FE", "sensitivity", "sensitivity_random_intercept")))
        order = ["all_FE", "all", "one_per_subject_FE", "one_per_subject", "cov_FE", "cov", "cc_FE", "cc",
                 "noPRJEB6337_FE", "noPRJEB6337", "pop3_FE", "pop3"]
        V["o"] = V.version.map({v: i for i, v in enumerate(order)}); V = V.sort_values(["line", "o"]).drop(columns="o")
        V.to_csv(DD / "versions.tsv", sep="\t", index=False)
    print(V[["line", "version", "role", "formula", "n", "estimable"]].to_string())

    # ---- 2. PICRUSt2 decontamination
    ARC.mkdir(exist_ok=True)
    for f in ["PICRUSt2_pathway_relab.tsv.gz", "PICRUSt2_KO_relab.tsv.gz", "PICRUSt2_pathway_counts.tsv.gz", "PICRUSt2_KO_counts.tsv.gz",
              "filter_PICRUSt2_pathway.tsv", "filter_PICRUSt2_KO.tsv", "descriptive_PICRUSt2_pathway.tsv", "descriptive_PICRUSt2_KO.tsv",
              "contrib_PICRUSt2_pathway_genus.tsv.gz", "supp_custom/PICRUSt2_KO_relab.tsv.gz"]:
        src, dst = DD / f, ARC / f.replace("/", "__")
        if src.exists() and not dst.exists():
            shutil.move(src, dst)
    meta = pd.read_csv(DD / "meta_PICRUSt2.tsv", sep="\t", index_col=0)
    idm = pd.read_csv(ROOT / "Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge/merge_id_map_16S.tsv", sep="\t", dtype=str)
    idm = idm[idm.sample_id.isin(meta.index)]
    CNT = {"pathway": "gut_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance.tsv", "KO": "gut_16S/16S_v6/function_picrust2/KO_abundance.tsv"}
    summ = {"contaminant_genera": sorted(A.CONT)}
    for tb, (src, sub) in A.SRC.items():
        rel = pd.read_csv(D.plib.MERGED / src, sep="\t", index_col=0)[meta.index].T
        rel = rel.loc[:, ~rel.columns.isin(["UNMAPPED", "UNINTEGRATED", "UNGROUPED"])]
        cnt = pd.read_csv(D.plib.MERGED / CNT[tb], sep="\t", index_col=0)[meta.index].T.reindex(columns=rel.columns).fillna(0)
        jobs = [(ds, sub, g.set_index("run").sample_id, None) for ds, g in idm.groupby("dataset_function")]
        with ProcessPoolExecutor(4) as ex:
            R = list(ex.map(A.one_ds, jobs))
        T = pd.concat([r[0] for r in R]).groupby(level=[0, 1]).sum(); C = pd.concat([r[1] for r in R]).groupby(level=[0, 1]).sum()
        frac = (C / T).reindex(T.index).fillna(0).unstack().reindex(index=rel.index, columns=rel.columns).fillna(0)
        dec = rel * (1 - frac); dec = dec.div(dec.sum(axis=1), axis=0)
        dcnt = (cnt * (1 - frac)).round().astype(int)
        F = pd.DataFrame(dict(prevalence=(dec > 0).mean(), mean_relab=dec.mean(), mean_contaminant_fraction=frac.mean(),
                              max_study_contaminant_fraction=frac.groupby(meta.Study).mean().max(),
                              prevalence_before=(rel > 0).mean(), mean_relab_before=rel.mean()))
        F["kept"] = (F.prevalence >= 0.10) & (F.mean_relab >= 1e-4)
        F["kept_before"] = (F.prevalence_before >= 0.10) & (F.mean_relab_before >= 1e-4)
        F.to_csv(DD / f"filter_PICRUSt2_{tb}.tsv", sep="\t")
        keep = F.index[F.kept]
        # identity check against the disease_groups decontaminated table
        G = pd.read_csv(DGD / f"PICRUSt2decon_{tb}_relab.tsv.gz", sep="\t", index_col=0)
        assert list(G.columns) == list(keep) and np.allclose(G.loc[dec.index].values, dec[keep].values, atol=1e-12), f"{tb}: differs from DG05a"
        dec[keep].to_csv(DD / f"PICRUSt2_{tb}_relab.tsv.gz", sep="\t", compression="gzip")
        dcnt[keep].to_csv(DD / f"PICRUSt2_{tb}_counts.tsv.gz", sep="\t", compression="gzip")
        if tb == "KO":
            dec.loc[:, F.prevalence >= 0.10].to_csv(DD / "PICRUSt2_KO_relab_allfeatures.tsv.gz", sep="\t", compression="gzip")
        descriptive(dec[keep], meta).to_csv(DD / f"descriptive_PICRUSt2_{tb}.tsv", sep="\t")
        summ[tb] = dict(features_kept=int(F.kept.sum()), features_kept_before=int(F.kept_before.sum()),
                        dropped_by_filter=sorted(set(F.index[F.kept_before]) - set(keep)), added_by_filter=sorted(set(keep) - set(F.index[F.kept_before])),
                        mean_contaminant_fraction=float(frac.values.mean()),
                        by_study=frac.mean(axis=1).groupby(meta.Study).mean().round(4).to_dict())
        print(tb, {k: v for k, v in summ[tb].items()})
    shutil.copy2(DGD / "contrib_PICRUSt2decon_pathway_genus.tsv.gz", DD / "contrib_PICRUSt2_pathway_genus.tsv.gz")
    (DD / "picrust2_decontam_summary.json").write_text(json.dumps(summ, indent=1, ensure_ascii=False))
    print("FD01B_DONE")

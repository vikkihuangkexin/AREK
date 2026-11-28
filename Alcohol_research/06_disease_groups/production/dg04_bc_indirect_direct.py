#!/usr/bin/env python3
"""DG04 (post-hoc, disease groups): batch-corrected parallel version, and patients vs population drinkers.

1. Batch-corrected (per comparison x level, DG03 MMUPHin counts): closure over the panel, CLR, CLR ~ Group + Study
   (CR1 / HC3 rule and testability rule as DG02). Added to taxa/<cmp>/<level>/tables/differential_full.tsv (BC_*).
2. Indirect comparison (main for B): for g1 vs g2 with HEALTH as common reference,
   effect = beta(g1 vs HEALTH) - beta(g2 vs HEALTH), SE = sqrt(SE1^2 + SE2^2), normal p, BH over the units estimable in
   both; done for the main model (merged panel) and for the batch-corrected version. Assumption: the HEALTH samples of
   the studies that identify each comparison are comparable (no residual study-level differences in the reference).
3. Direct comparison (exploratory): CLR ~ Group + technology (16S / shotgun) on the merged panel with the two groups'
   samples, CR1 by unit; confounded by sequencing technology and study (labelled as such).
   AUD_vs_POP also has a within-study estimate (PRJNA613834, DG02 main model), listed alongside.
4. Side-by-side table: indirect / direct / within-study, with the units whose indirect q < 0.20 and direction agrees.
Outputs: disease_groups/taxa/<cmp>/<level>/tables/differential_full.tsv, disease_groups/taxa/B_<g1>_vs_<g2>/<level>/*"""
import json, warnings
import numpy as np, pandas as pd
from scipy import stats
import dglib as D
from dglib import lib, plib
import dg02_taxa_models as M
warnings.simplefilter("ignore")
TX = D.DG / "taxa"


def clr_closed(X):
    P = lib.tss(X); P = P.mask(P <= 0, lib.EPS); P = P.div(P.sum(axis=1), axis=0); L = np.log(P)
    return L.sub(L.mean(axis=1), axis=0)


def bc(comp, level, oral=False):
    d = TX / (("oral_" if oral else "") + comp) / level
    T = pd.read_csv(d / "samples.tsv", sep="\t", index_col=0)
    Tab = pd.read_csv(d / "tables/differential.tsv", sep="\t", index_col=0)
    A = pd.read_csv(d / "batch_corrected/mmuphin_adjusted_counts.tsv.gz", sep="\t", index_col=0).loc[T.index]
    Ya = clr_closed(A)
    U = pd.read_csv(D.MC / ("oral/" + level + "/matrix/counts.tsv.gz" if oral else level + "/matrix/counts_common_units.tsv.gz"), sep="\t", index_col=0)
    r, dg = M.fit(Ya[[c for c in Ya.columns if c in Tab.index]], T, None, U=U)
    Tab = Tab.join(r[["beta", "se", "ci_low", "ci_high", "p", "q"]].add_prefix("BC_"))
    Tab["main_BC_agree"] = np.where(Tab.main_q.isna() | Tab.BC_q.isna(), "", np.where((Tab.main_q < D.Q) & (Tab.BC_q < D.Q) & (np.sign(Tab.main_beta) == np.sign(Tab.BC_beta)), "both q<0.20 same sign", ""))
    # alpha on adjusted counts
    al = M.alpha(A); ar, _ = lib.ols_case(al, T)
    pd.concat([pd.read_csv(d / "tables/alpha_models.tsv", sep="\t"), ar.rename_axis("metric").reset_index().assign(model="alpha ~ Group + Study (MMUPHin-adjusted counts)")]) \
        .to_csv(d / "tables/alpha_models_full.tsv", sep="\t", index=False)
    Tab.to_csv(d / "tables/differential_full.tsv", sep="\t")
    return dict(BC_q020=int((r.q < D.Q).sum()), BC_reason=dg["reason"], both=int((Tab.main_BC_agree != "").sum()))


def indirect(g1, g2, level, prefix="main"):
    a = pd.read_csv(TX / f"{g1}_vs_HEALTH/{level}/tables/differential_full.tsv", sep="\t", index_col=0)
    b = pd.read_csv(TX / f"{g2}_vs_HEALTH/{level}/tables/differential_full.tsv", sep="\t", index_col=0)
    R = pd.DataFrame(index=a.index)
    R["beta"] = a[f"{prefix}_beta"] - b[f"{prefix}_beta"]; R["se"] = np.sqrt(a[f"{prefix}_se"] ** 2 + b[f"{prefix}_se"] ** 2)
    R["p"] = 2 * stats.norm.sf(np.abs(R.beta / R.se)); R["ci_low"] = R.beta - 1.96 * R.se; R["ci_high"] = R.beta + 1.96 * R.se
    R["q"] = lib.bh(R.p)
    R[f"beta_{g1}_vs_HEALTH"] = a[f"{prefix}_beta"]; R[f"beta_{g2}_vs_HEALTH"] = b[f"{prefix}_beta"]
    return R


def direct(g1, g2, level):
    S = D.gut_meta(level); T = D.subset(S, g1, g2)
    Y = pd.read_csv(D.MC / level / "matrix/clr_panel.tsv.gz", sep="\t", index_col=0).loc[T.index]
    U = pd.read_csv(D.MC / level / "matrix/counts_common_units.tsv.gz", sep="\t", index_col=0).loc[T.index, Y.columns]
    test = Y.columns[(U > 0).sum() >= M.MIN_DET]
    X = pd.DataFrame({"Intercept": 1.0, "Case": T.Case.astype(float)}, index=T.index)
    if T.technology.nunique() > 1:
        X["shotgun"] = (T.technology == "shotgun").astype(float)
    r = plib.ols_named(Y[test].values, X, T.unit_id.values, ["Case"])["Case"]; r.index = test; r["q"] = lib.bh(r.p)
    tech = pd.crosstab(T.dgroup, T.technology)
    return r.reindex(Y.columns), dict(n_group1=int((T.Case == 1).sum()), n_group2=int((T.Case == 0).sum()), technology=tech.to_dict(), method=r.method.iloc[0])


if __name__ == "__main__":
    out = {"BC": {}, "B": {}}
    for level in ["genus", "family"]:
        for g1, g2 in D.COMP_A + [("AUD", "POP")]:
            out["BC"][f"{D.cname(g1, g2)}_{level}"] = bc(D.cname(g1, g2), level)
        out["BC"][f"oral_POP_vs_HEALTH_{level}"] = bc("POP_vs_HEALTH", level, oral=True)
        for g1, g2 in D.INDIRECT:
            comp = D.cname(g1, g2); od = TX / f"B_{comp}" / level; od.mkdir(parents=True, exist_ok=True)
            F = pd.read_csv(TX / f"{g1}_vs_HEALTH/{level}/tables/differential_full.tsv", sep="\t", index_col=0)
            ind = indirect(g1, g2, level); indb = indirect(g1, g2, level, "BC")
            T = pd.DataFrame(index=ind.index)
            T["label"] = F.label if "label" in F else T.index
            T["contaminant_flag"] = F.contaminant_flag
            T = T.join(ind.add_prefix("indirect_")).join(indb[["beta", "ci_low", "ci_high", "q"]].add_prefix("indirect_BC_"))
            info = {}
            if (g1, g2) in D.COMP_B:
                dr, info = direct(g1, g2, level); T = T.join(dr[["beta", "se", "ci_low", "ci_high", "p", "q"]].add_prefix("direct_"))
                T["agree_indirect_direct"] = np.where(T.direct_beta.isna() | T.indirect_beta.isna(), "", np.where(np.sign(T.direct_beta) == np.sign(T.indirect_beta), "same", "opposite"))
            ws = TX / f"{comp}/{level}/tables/differential_full.tsv"
            if ws.exists():
                W = pd.read_csv(ws, sep="\t", index_col=0)
                T = T.join(W[["main_beta", "main_ci_low", "main_ci_high", "main_q"]].rename(columns=lambda c: c.replace("main_", "within_study_")))
            T["grey_flag"] = np.where(T.contaminant_flag.fillna("") == "core", "†", "")
            sel = (T.indirect_q < D.Q)
            if "direct_beta" in T:
                sel &= T.agree_indirect_direct == "same"
            T["indirect_q020_direction_consistent"] = sel
            T.sort_values("indirect_p").to_csv(od / "indirect_direct.tsv", sep="\t")
            out["B"][f"{comp}_{level}"] = dict(indirect_q020=int((T.indirect_q < D.Q).sum()), indirect_BC_q020=int((T.indirect_BC_q < D.Q).sum()),
                                                direct_q020=int((T.direct_q < D.Q).sum()) if "direct_q" in T else None,
                                                within_study_q020=int((T.within_study_q < D.Q).sum()) if "within_study_q" in T else None,
                                                consistent=sorted(T.index[sel]), direct_info=info)
            print(comp, level, json.dumps({k: v for k, v in out["B"][f"{comp}_{level}"].items() if k != "direct_info"}))
    print(json.dumps(out["BC"], indent=0))
    plib.write_json(TX / "summary_bc_B.json", out)

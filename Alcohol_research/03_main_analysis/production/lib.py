"""Shared functions for the Alcohol cohort analysis (config/analysis_plan.yaml).

Panels, label-free filtering, CLR, M1 (CLR ~ Case + Study) vectorised over features with CR1 (cluster = independence
unit) or HC3 robust SE, null-imposed wild cluster bootstrap-t, within-study fits, LOSO, BH.
"""
import hashlib, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

RR = Path(__file__).resolve().parents[1]
MERGED = Path("${ALCOHOL_ROOT}/Results/COHORT_MERGED_20261116")
INSPECT = Path("${DB_ROOT}/inspect.txt")
SEED = 20261116
PREV_MIN, MEAN_TSS_MIN, EPS = 0.10, 1e-4, 1e-6
MIN_UNITS_ARM, MIN_DF, MIN_CLUSTERS, MIN_UNITS_WITHIN = 5, 10, 20, 3
PLACEHOLDER = re.compile(r"(?:uncultured|unidentified|metagenome|UCG-|_group$|group$|Incertae|_bacterium$|aceae$|ales$|GGB\d|_unclassified|^g__$)", re.I)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def master():
    return pd.read_csv(RR / "inputs/sample_master.tsv", sep="\t", dtype=str).set_index("sample_id")


# ------------------------------------------------------------------ panels
_kraken_dom = None


def kraken_superkingdom():
    """taxid -> superkingdom name from the Kraken2 inspect report (indentation tree)."""
    global _kraken_dom
    if _kraken_dom is None:
        dom, cur = {}, None
        for line in open(INSPECT):
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            rank, taxid, name = x[3], x[4], x[5].strip()
            if rank == "D":
                cur = name
            elif rank in ("R", "R1", "U") or rank.startswith("R"):
                cur = None if rank != "D" else cur
            dom[taxid] = cur
        _kraken_dom = dom
    return _kraken_dom


PANEL_FILES = {
    ("gut_16S", "16S_v6"): "gut_16S/16S_v6/taxonomy/genus_counts.tsv", ("oral_16S", "16S_v6"): "oral_16S/16S_v6/taxonomy/genus_counts.tsv",
    ("gut_16S", "16S_v5"): "gut_16S/16S_v5/taxonomy/genus_counts.tsv", ("oral_16S", "16S_v5"): "oral_16S/16S_v5/taxonomy/genus_counts.tsv",
    ("gut_shotgun", "bracken"): "gut_shotgun/bracken/genus_counts.tsv", ("gut_shotgun", "metaphlan4"): "gut_shotgun/metaphlan4/genus_relab_percent.tsv",
}
MAIN_PANEL = {"gut_16S": "16S_v6", "oral_16S": "16S_v6", "gut_shotgun": "bracken"}


def genus_label(fid, panel, info=None):
    if panel.startswith("16S"):
        g = fid.split(";")[-1]
        f = next((x for x in fid.split(";") if x.startswith("f__")), "")
        if not g[3:]:
            return f"unassigned_genus({f[3:]})"
        if re.match(r"^(uncultured|Incertae_Sedis|unidentified|UCG-\d+|RF39|NK4A214_group)$", g[3:]):
            return f"{g[3:]} ({f[3:]})"      # ambiguous SILVA placeholder: show the family
        return g[3:]
    if panel == "bracken":
        return info.get(fid, fid) if info is not None else fid
    return fid.split("|")[-1][3:]


def load_panel(stratum, panel):
    """samples x features table restricted to Bacteria/Archaea, feature info frame (label, tested flag, placeholder)."""
    p = MERGED / PANEL_FILES[(stratum, panel)]
    t = pd.read_csv(p, sep="\t", index_col=0)
    if panel.startswith("16S"):
        keep = t.index.str.startswith(("d__Bacteria", "d__Archaea")) & ~t.index.str.contains("o__Chloroplast|f__Mitochondria")
        t = t[keep]
        tested = ~t.index.str.endswith(";g__")
        lab = {f: genus_label(f, panel) for f in t.index}
    elif panel == "bracken":
        dom = kraken_superkingdom()
        tx = pd.read_csv(MERGED / "gut_shotgun/bracken/genus_taxonomy.tsv", sep="\t").set_index("feature_id")
        sk = t.index.map(lambda f: dom.get(f.replace("taxid_", "")))
        t = t[np.isin(sk, ["Bacteria", "Archaea"])]
        tested = np.ones(len(t), bool)
        lab = tx.genus.reindex(t.index).fillna(pd.Series(t.index, index=t.index)).to_dict()
    else:
        t = t[t.index.str.startswith(("k__Bacteria", "k__Archaea"))]
        tested = np.ones(len(t), bool)
        lab = {f: genus_label(f, panel) for f in t.index}
    info = pd.DataFrame({"feature_id": t.index, "label": [lab[f] for f in t.index], "tested": tested})
    info["placeholder"] = info.label.str.contains(PLACEHOLDER) | ~info.tested
    return t.T.astype(float), info.set_index("feature_id"), str(p)


def tss(X):
    s = X.sum(axis=1)
    return X.div(s.replace(0, np.nan), axis=0)


def filter_and_clr(X, info):
    """X: samples x features (counts or relative). Label-free filter on this sample set, CLR per plan."""
    P = tss(X)
    prev = (X > 0).mean(); mean = P.mean()
    keep = (prev >= PREV_MIN) & (mean >= MEAN_TSS_MIN)
    ftab = pd.DataFrame({"prevalence": prev, "mean_TSS": mean, "kept": keep}).join(info)
    K = P.loc[:, keep].copy()
    K = K.mask(K <= 0, EPS)
    K = K.div(K.sum(axis=1), axis=0)
    L = np.log(K)
    clr = L.sub(L.mean(axis=1), axis=0)
    return clr, ftab


# ------------------------------------------------------------------ models
def design(meta, extra=None):
    """Case + Study dummies (reference = first study alphabetically). Returns X (DataFrame), dropped-col note."""
    st = pd.get_dummies(meta.Study, prefix="Study", drop_first=True, dtype=float)
    X = pd.concat([pd.Series(1.0, index=meta.index, name="Intercept"), meta.Case.astype(float).rename("Case"), st], axis=1)
    if extra is not None:
        X = pd.concat([X, extra], axis=1)
    return X[[c for c in X.columns if c == "Intercept" or X[c].std() > 0]]


def gates(meta):
    nu1 = meta[meta.Case == 1].unit_id.nunique(); nu0 = meta[meta.Case == 0].unit_id.nunique()
    da = meta.groupby("Study").Case.agg(lambda c: c.nunique() == 2)
    return dict(n_case=int((meta.Case == 1).sum()), n_ref=int((meta.Case == 0).sum()), units_case=int(nu1), units_ref=int(nu0),
                n_studies=int(meta.Study.nunique()), n_double_arm=int(da.sum()), double_arm_studies=";".join(sorted(da[da].index)),
                n_units=int(meta.unit_id.nunique()))


def ols_case(Y, meta, se="auto", extra=None):
    """Vectorised OLS of every column of Y on Case + Study; robust SE for Case.
    Returns DataFrame per feature: beta, se, t, df, p, ci_low, ci_high, method, plus a dict of design diagnostics."""
    g = gates(meta)
    X = design(meta, extra)
    n, k = X.shape
    reason = None
    if "Case" not in X.columns:
        reason = "Case constant"
    elif np.linalg.matrix_rank(X.values) < k:
        reason = "design rank deficient"
    elif g["n_double_arm"] < 1:
        reason = "no double-arm study"
    elif min(g["units_case"], g["units_ref"]) < MIN_UNITS_ARM:
        reason = f"< {MIN_UNITS_ARM} units in an arm"
    elif n - k < MIN_DF:
        reason = f"residual df < {MIN_DF}"
    diag = dict(g, n=n, k=k, resid_df=n - k, reason=reason or "")
    cols = Y.columns
    if reason:
        out = pd.DataFrame({"beta": np.nan, "se": np.nan, "t": np.nan, "df": np.nan, "p": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                            "method": "not_estimable", "reason": reason}, index=cols)
        return out, diag
    Xv = X.values; XtXi = np.linalg.inv(Xv.T @ Xv)
    j = list(X.columns).index("Case")
    B = XtXi @ Xv.T @ Y.values
    E = Y.values - Xv @ B
    a = XtXi[:, j]; w = Xv @ a                          # b_case = w' y
    units = meta.unit_id.values
    G = len(np.unique(units))
    # identifying variation: Case residualised on the other columns
    others = [c for c in X.columns if c != "Case"]
    Xo = X[others].values
    rc = meta.Case.values - Xo @ np.linalg.lstsq(Xo, meta.Case.values.astype(float), rcond=None)[0]
    diag.update(case_resid_var=float(np.var(rc)), max_case_leverage=float((w ** 2).max() / (w ** 2).sum()), n_clusters=G)
    if (se == "auto" and G >= MIN_CLUSTERS) or se == "CR1":
        S = pd.DataFrame(w[:, None] * E).groupby(units).sum().values
        var = (S ** 2).sum(0) * G / (G - 1) * (n - 1) / (n - k)
        df = G - 1; method = "OLS_CR1_unit"
    else:
        h = np.einsum("ij,jk,ik->i", Xv, XtXi, Xv)
        var = ((w[:, None] * E / (1 - h)[:, None]) ** 2).sum(0)
        df = n - k; method = "OLS_HC3"
    s = np.sqrt(var); b = B[j]; t = b / s
    p = 2 * stats.t.sf(np.abs(t), df); q = stats.t.ppf(0.975, df)
    out = pd.DataFrame({"beta": b, "se": s, "t": t, "df": df, "p": p, "ci_low": b - q * s, "ci_high": b + q * s, "method": method, "reason": ""}, index=cols)
    return out, diag


def wild_cluster_boot(Y, meta, B=9999, seed=SEED + 1, chunk=250):
    """Null-imposed wild cluster bootstrap-t (Rademacher by unit) for Case in CLR ~ Case + Study, CR1 t statistic."""
    X = design(meta); Xv = X.values; n, k = Xv.shape; j = list(X.columns).index("Case")
    XtXi = np.linalg.inv(Xv.T @ Xv); a = XtXi[:, j]; w = Xv @ a
    Xr = X.drop(columns="Case").values
    Yv = Y.values; Yhat_r = Xr @ np.linalg.lstsq(Xr, Yv, rcond=None)[0]; Er = Yv - Yhat_r
    units, uidx = np.unique(meta.unit_id.values, return_inverse=True); G = len(units)
    adj = G / (G - 1) * (n - 1) / (n - k)
    from scipy import sparse
    M = sparse.csr_matrix((np.ones(n), (uidx, np.arange(n))), shape=(G, n))   # cluster aggregation (sparse)
    XtXiXt = XtXi @ Xv.T

    def tstat(Ymat):
        b = w @ Ymat
        E = Ymat - Xv @ (XtXiXt @ Ymat)
        S = M @ (w[:, None] * E)
        return b / np.sqrt((S ** 2).sum(0) * adj)

    t_obs = tstat(Yv)
    rng = np.random.default_rng(seed)
    exceed = np.zeros(Yv.shape[1])
    done = 0
    while done < B:
        m = min(chunk, B - done)
        V = rng.choice([-1.0, 1.0], size=(m, G))
        for r in range(m):
            Ys = Yhat_r + V[r][uidx][:, None] * Er
            exceed += np.abs(tstat(Ys)) >= np.abs(t_obs)
        done += m
    return pd.Series((exceed + 1) / (B + 1), index=Y.columns), pd.Series(t_obs, index=Y.columns)


def bh(p):
    p = pd.Series(p, dtype=float); q = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.sum():
        v = p[ok].values; o = np.argsort(v); m = len(v)
        r = v[o] * m / np.arange(1, m + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(m); qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q


def within_study(Y, meta):
    """Per double-arm study OLS CLR ~ Case (CR1 by unit if >= 20 clusters else HC3)."""
    res = []
    for study, m in meta.groupby("Study"):
        if m.Case.nunique() < 2:
            continue
        u1, u0 = m[m.Case == 1].unit_id.nunique(), m[m.Case == 0].unit_id.nunique()
        if min(u1, u0) < MIN_UNITS_WITHIN:
            res.append(pd.DataFrame({"Study": study, "beta": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p": np.nan, "units_case": u1, "units_ref": u0,
                                     "method": "not_estimable", "reason": f"< {MIN_UNITS_WITHIN} units in an arm"}, index=Y.columns))
            continue
        Xv = np.column_stack([np.ones(len(m)), m.Case.values.astype(float)]); n = len(m)
        XtXi = np.linalg.inv(Xv.T @ Xv); Ys = Y.loc[m.index].values
        Bm = XtXi @ Xv.T @ Ys; E = Ys - Xv @ Bm; w = Xv @ XtXi[:, 1]
        G = m.unit_id.nunique()
        if G >= MIN_CLUSTERS:
            S = pd.DataFrame(w[:, None] * E).groupby(m.unit_id.values).sum().values
            var = (S ** 2).sum(0) * G / (G - 1) * (n - 1) / (n - 2); df = G - 1; meth = "OLS_CR1_unit"
        else:
            h = np.einsum("ij,jk,ik->i", Xv, XtXi, Xv); var = ((w[:, None] * E / (1 - h)[:, None]) ** 2).sum(0); df = n - 2; meth = "OLS_HC3"
        s = np.sqrt(var); b = Bm[1]; qt = stats.t.ppf(0.975, df)
        res.append(pd.DataFrame({"Study": study, "beta": b, "ci_low": b - qt * s, "ci_high": b + qt * s, "p": 2 * stats.t.sf(np.abs(b / s), df),
                                 "units_case": u1, "units_ref": u0, "method": meth, "reason": ""}, index=Y.columns))
    return pd.concat(res).rename_axis("feature_id").reset_index() if res else pd.DataFrame()


def loso(Y, meta):
    rows = []
    for study in sorted(meta.Study.unique()):
        keep = meta.Study != study
        o, d = ols_case(Y[keep.values], meta[keep])
        o = o.assign(left_out=study, n=d["n"], n_double_arm=d["n_double_arm"])
        rows.append(o.rename_axis("feature_id").reset_index())
    return pd.concat(rows)

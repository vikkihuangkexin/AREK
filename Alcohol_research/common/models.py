"""Per-feature linear models used across modules (ported from the production library, same rules).

M1: CLR_j ~ Case + Study (study fixed effect), OLS per feature, vectorised over features.
Robust SE for Case: CR1 clustered by independent unit when >= 20 clusters (df = G - 1), otherwise HC3 (df = n - k).
Estimability gates: >= 5 units per arm, residual df >= 10, >= 1 double-arm study.
Also: null-imposed wild cluster bootstrap-t, within-study fits, leave-one-study-out (LOSO), BH.
"""
import numpy as np
import pandas as pd
from scipy import stats, sparse

MIN_UNITS_ARM, MIN_DF, MIN_CLUSTERS, MIN_UNITS_WITHIN = 5, 10, 20, 3


def design(meta, extra=None):
    """Intercept + Case + Study dummies (reference = first study alphabetically) [+ extra columns]; constant columns dropped."""
    st = pd.get_dummies(meta.Study, prefix="Study", drop_first=True, dtype=float)
    X = pd.concat([pd.Series(1.0, index=meta.index, name="Intercept"), meta.Case.astype(float).rename("Case"), st], axis=1)
    if extra is not None:
        X = pd.concat([X, extra.loc[meta.index].astype(float)], axis=1)
    return X[[c for c in X.columns if c == "Intercept" or X[c].std() > 0]]


def double_arm_studies(meta):
    ct = pd.crosstab(meta.Study, meta.Case)
    if 0 not in ct or 1 not in ct:
        return []
    return sorted(ct.index[(ct[0] > 0) & (ct[1] > 0)])


def gates(meta):
    nu1 = meta[meta.Case == 1].unit_id.nunique(); nu0 = meta[meta.Case == 0].unit_id.nunique()
    da = double_arm_studies(meta)
    return dict(n_case=int((meta.Case == 1).sum()), n_ref=int((meta.Case == 0).sum()), units_case=int(nu1), units_ref=int(nu0),
                n_studies=int(meta.Study.nunique()), n_double_arm=len(da), double_arm_studies=";".join(da), n_units=int(meta.unit_id.nunique()))


def ols_case(Y, meta, se="auto", extra=None):
    """Y: samples x features; meta: Case (0/1), Study, unit_id. Returns (per-feature frame, design diagnostics)."""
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
    w = Xv @ XtXi[:, j]                                  # b_case = w' y
    units = meta.unit_id.values
    G = len(np.unique(units))
    diag.update(n_clusters=G)
    if (se == "auto" and G >= MIN_CLUSTERS) or se == "CR1":
        S = pd.DataFrame(w[:, None] * E).groupby(units).sum().values
        var = (S ** 2).sum(0) * G / (G - 1) * (n - 1) / (n - k)
        df = G - 1; method = "OLS_CR1_unit"
    else:
        h = np.einsum("ij,jk,ik->i", Xv, XtXi, Xv)
        var = ((w[:, None] * E / (1 - h)[:, None]) ** 2).sum(0)
        df = n - k; method = "OLS_HC3"
    s = np.sqrt(var); b = B[j]; t = b / s
    p = 2 * stats.t.sf(np.abs(t), df); qt = stats.t.ppf(0.975, df)
    out = pd.DataFrame({"beta": b, "se": s, "t": t, "df": df, "p": p, "ci_low": b - qt * s, "ci_high": b + qt * s,
                        "method": method, "reason": ""}, index=cols)
    return out, diag


def wild_cluster_boot(Y, meta, B=999, seed=20261117, chunk=250):
    """Null-imposed wild cluster bootstrap-t (Rademacher weights by unit) for Case in CLR ~ Case + Study (CR1 t)."""
    X = design(meta); Xv = X.values; n, k = Xv.shape; j = list(X.columns).index("Case")
    XtXi = np.linalg.inv(Xv.T @ Xv); w = Xv @ XtXi[:, j]
    Xr = X.drop(columns="Case").values
    Yv = Y.values; Yhat_r = Xr @ np.linalg.lstsq(Xr, Yv, rcond=None)[0]; Er = Yv - Yhat_r
    units, uidx = np.unique(meta.unit_id.values, return_inverse=True); G = len(units)
    adj = G / (G - 1) * (n - 1) / (n - k)
    M = sparse.csr_matrix((np.ones(n), (uidx, np.arange(n))), shape=(G, n))
    XtXiXt = XtXi @ Xv.T

    def tstat(Ymat):
        b = w @ Ymat
        E = Ymat - Xv @ (XtXiXt @ Ymat)
        S = M @ (w[:, None] * E)
        return b / np.sqrt((S ** 2).sum(0) * adj)

    t_obs = tstat(Yv)
    rng = np.random.default_rng(seed)
    exceed = np.zeros(Yv.shape[1]); done = 0
    while done < B:
        m = min(chunk, B - done)
        V = rng.choice([-1.0, 1.0], size=(m, G))
        for r in range(m):
            exceed += np.abs(tstat(Yhat_r + V[r][uidx][:, None] * Er)) >= np.abs(t_obs)
        done += m
    return pd.Series((exceed + 1) / (B + 1), index=Y.columns)


def bh(p):
    """Benjamini-Hochberg; NaN p-values are not counted in m."""
    p = pd.Series(p, dtype=float); q = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.sum():
        v = p[ok].values; o = np.argsort(v, kind="mergesort"); m = len(v)
        r = v[o] * m / np.arange(1, m + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(m); qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q


def within_study(Y, meta):
    """Per double-arm study: OLS CLR ~ Case (CR1 by unit if >= 20 clusters, else HC3)."""
    res = []
    for study, m in meta.groupby("Study"):
        if m.Case.nunique() < 2:
            continue
        u1, u0 = m[m.Case == 1].unit_id.nunique(), m[m.Case == 0].unit_id.nunique()
        if min(u1, u0) < MIN_UNITS_WITHIN:
            res.append(pd.DataFrame({"Study": study, "beta": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p": np.nan, "units_case": u1,
                                     "units_ref": u0, "method": "not_estimable", "reason": f"< {MIN_UNITS_WITHIN} units in an arm"}, index=Y.columns))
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


def loso(Y, meta, **kw):
    rows = []
    for study in sorted(meta.Study.unique()):
        keep = (meta.Study != study).values
        o, d = ols_case(Y[keep], meta[keep], **kw)
        rows.append(o.assign(left_out=study, n=d["n"], n_double_arm=d["n_double_arm"]).rename_axis("feature_id").reset_index())
    return pd.concat(rows)


def loso_summary(full, L):
    """Share of estimable LOSO refits keeping the pooled direction, per feature."""
    L = L[L.method != "not_estimable"].copy()
    L["same"] = np.sign(L.beta.values) == np.sign(full.beta.reindex(L.feature_id).values)
    g = L.groupby("feature_id").same.agg(["sum", "count"])
    return (g["sum"] / g["count"]).rename("loso_same_direction_share"), g["count"].rename("loso_estimable")

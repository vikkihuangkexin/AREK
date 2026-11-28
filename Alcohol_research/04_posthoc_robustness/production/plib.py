"""Shared helpers for the post-hoc ("post-hoc") analyses.

All post-hoc outputs live under posthoc/ and comparison_vs_biomni/; the frozen main analysis (results/, reports/) is
read-only here. Every post-hoc test family is separate from the main families (BH within the post-hoc family only).
"""
import hashlib, json, sys, zipfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

CODE = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE.parents[1] / "code")); sys.path.insert(0, str(CODE / "_vendor"))
import lib  # noqa: E402  (main-analysis library, read-only reuse)

RR = lib.RR
PH = RR / "posthoc"; CB = RR / "comparison_vs_biomni"
MERGED = lib.MERGED
LEG = PH / "metadata/legacy_sources"
BIOMNI_ZIP = Path("${ALCOHOL_ROOT}/Results/biomni/Biomni_lab_downloads_20261031_235706.zip")
BIOMNI_INNER = "Alcohol_M1_Completed_FULL.zip"
BIOMNI_ROOT = "Alcohol_Independent_Comparisons_M1/"
POSTHOC_TAG = "post-hoc"
SEED = 20261117


def sha256(p):
    return lib.sha256(p)


def biomni_open(member):
    """Read one file of the old Biomni package directly from the nested zip (no extraction into the project)."""
    with zipfile.ZipFile(BIOMNI_ZIP) as z:
        with z.open(BIOMNI_INNER) as inner:
            import io
            zi = zipfile.ZipFile(io.BytesIO(inner.read()))
    return zi.open(BIOMNI_ROOT + member)


def biomni_members():
    import io
    with zipfile.ZipFile(BIOMNI_ZIP) as z:
        zi = zipfile.ZipFile(io.BytesIO(z.read(BIOMNI_INNER)))
    return zi, [n[len(BIOMNI_ROOT):] for n in zi.namelist() if n.startswith(BIOMNI_ROOT)]


def master():
    return lib.master()


def membership():
    return pd.read_csv(RR / "inputs/comparison_membership.tsv", sep="\t", dtype=str)


# ------------------------------------------------------------------ general OLS with robust SE for named coefficients
def ols_named(Y, X, units, coefs, min_clusters=lib.MIN_CLUSTERS):
    """Y: n x p array/DataFrame; X: DataFrame design (full rank required). Robust SE (CR1 by unit if >= min_clusters
    clusters, else HC3) for each coefficient in `coefs` and for linear contrasts given as dict name -> weight vector.
    Returns dict coef -> DataFrame(beta, se, df, p, ci_low, ci_high, method)."""
    Yv = np.asarray(Y, float); Xv = X.values.astype(float); n, k = Xv.shape
    if np.linalg.matrix_rank(Xv) < k:
        raise np.linalg.LinAlgError("rank deficient design")
    XtXi = np.linalg.inv(Xv.T @ Xv); B = XtXi @ Xv.T @ Yv; E = Yv - Xv @ B
    G = len(np.unique(units)); cols = list(X.columns)
    out = {}
    for name in coefs:
        c = np.asarray(coefs[name], float) if isinstance(coefs, dict) else np.eye(k)[cols.index(name)]
        a = XtXi @ c; w = Xv @ a; b = c @ B
        if G >= min_clusters:
            S = pd.DataFrame(w[:, None] * E).groupby(np.asarray(units)).sum().values
            var = (S ** 2).sum(0) * G / (G - 1) * (n - 1) / (n - k); df = G - 1; meth = "OLS_CR1_unit"
        else:
            h = np.einsum("ij,jk,ik->i", Xv, XtXi, Xv)
            var = ((w[:, None] * E / (1 - h)[:, None]) ** 2).sum(0); df = n - k; meth = "OLS_HC3"
        s = np.sqrt(var); t = b / s; qt = stats.t.ppf(0.975, df)
        out[name] = pd.DataFrame({"beta": b, "se": s, "df": df, "p": 2 * stats.t.sf(np.abs(t), df), "ci_low": b - qt * s, "ci_high": b + qt * s,
                                  "method": meth})
    return out


def study_dummies(meta, prefix="Study"):
    return pd.get_dummies(meta.Study, prefix=prefix, drop_first=True, dtype=float)


# ------------------------------------------------------------------ figures
def savefig(fig, stem, data=None, outdir=None, caption=None):
    """Save PNG/PDF/SVG plus the plotting data (TSV) and an optional Chinese caption."""
    outdir = Path(outdir or CB / "figures"); outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(outdir / f"{stem}.{ext}", dpi=200 if ext == "png" else None, bbox_inches="tight")
    if data is not None:
        data.to_csv(outdir / f"{stem}.data.tsv", sep="\t", index=isinstance(data.index, pd.MultiIndex) or data.index.name is not None)
    if caption:
        (outdir / f"{stem}.caption_zh.md").write_text(caption + "\n", encoding="utf-8")
    import matplotlib.pyplot as plt
    plt.close(fig)


GROUP_COLORS = {"Alcohol": "#c0392b", "Health": "#2e86c1", "Health_cohort_control": "#2e86c1"}
STRATA = ["gut_16S", "gut_shotgun", "oral_16S"]
STRATUM_ZH = {"gut_16S": "gut 16S", "gut_shotgun": "gut shotgun", "oral_16S": "oral 16S", "gut_integrated": "gut integrated (16S+shotgun)"}


def write_json(p, obj):
    Path(p).write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=str), encoding="utf-8")

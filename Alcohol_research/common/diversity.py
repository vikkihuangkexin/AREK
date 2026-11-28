"""Alpha and beta diversity (genus level).

Alpha: Shannon (natural log) and Gini-Simpson on TSS; Observed = genera detected after rarefying every sample to the
10th percentile of sample totals (fixed seed). Beta: Bray-Curtis on TSS of all domain-restricted genera, Aitchison =
Euclidean distance on the CLR panel. PERMANOVA with sequential terms Study + Case (Case adjusted for Study), samples
permuted freely within Study blocks. Dispersion: distance of each sample to its group centroid in PCoA space (positive
axes), ANOVA F, permutations within Study.
NOTE: the production runs used vegan::adonis2 / betadisper(type = "median") in R; this module is a NumPy port of the same
design for the examples (identical PERMANOVA statistic; dispersion uses the centroid instead of the spatial median).
"""
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

from .compositional import tss


def alpha(counts, seed=20261118, depth=None):
    """counts: samples x features (non-negative). Returns (alpha frame, rarefaction depth)."""
    P = tss(counts)
    sh = -(P * np.log(P.where(P > 0))).sum(axis=1)
    gs = 1 - (P ** 2).sum(axis=1)
    C = counts.round().astype(np.int64)
    tot = C.sum(axis=1)
    depth = int(np.percentile(tot, 10)) if depth is None else depth
    rng = np.random.default_rng(seed)
    obs = {}
    for s in C.index:
        if tot[s] < depth:
            obs[s] = np.nan; continue
        draw = rng.multivariate_hypergeometric(C.loc[s].values, depth, method="marginals")
        obs[s] = int((draw > 0).sum())
    return pd.DataFrame({"Shannon": sh, "GiniSimpson": gs, "Observed": pd.Series(obs)}), depth


def bray_curtis(counts):
    P = tss(counts).fillna(0).values
    return squareform(pdist(P, metric="braycurtis"))


def aitchison(clr_panel):
    return squareform(pdist(clr_panel.values, metric="euclidean"))


def _gower(D):
    n = D.shape[0]; A = -0.5 * D ** 2; J = np.eye(n) - np.ones((n, n)) / n
    return J @ A @ J


def _hat(X):
    return X @ np.linalg.pinv(X)


def permanova(D, meta, n_perm=999, seed=20261118):
    """Sequential PERMANOVA dist ~ Study + Case, permutations within Study. Returns dict (R2, F, p) for Case."""
    G = _gower(D); n = len(meta)
    st = pd.get_dummies(meta.Study, drop_first=True, dtype=float).values
    X1 = np.column_stack([np.ones(n), st]) if st.size else np.ones((n, 1))
    X2 = np.column_stack([X1, meta.Case.values.astype(float)])
    H1, H2 = _hat(X1), _hat(X2)
    df1 = np.linalg.matrix_rank(X2) - np.linalg.matrix_rank(X1); dfr = n - np.linalg.matrix_rank(X2)
    M1, Mr = H2 - H1, np.eye(n) - H2
    sst = np.trace(G)

    def stat(Gm):
        ss = np.sum(M1 * Gm); ssr = np.sum(Mr * Gm)
        return ss, (ss / df1) / (ssr / dfr)

    ss, F = stat(G)
    blocks = [np.where(meta.Study.values == s)[0] for s in pd.unique(meta.Study.values)]
    rng = np.random.default_rng(seed); ge = 0
    for _ in range(n_perm):
        perm = np.arange(n)
        for b in blocks:
            perm[b] = rng.permutation(b)
        ge += stat(G[np.ix_(perm, perm)])[1] >= F - 1e-12
    return dict(R2=ss / sst, F=F, p=(ge + 1) / (n_perm + 1), df_case=int(df1), df_resid=int(dfr), n=n, permutations=n_perm)


def dispersion(D, meta, n_perm=999, seed=20261119):
    """Distance to group centroid in PCoA space (positive eigenvalues); ANOVA F; permutations within Study."""
    G = _gower(D); ev, V = np.linalg.eigh(G)
    pos = ev > 1e-10 * ev.max()
    Z = V[:, pos] * np.sqrt(ev[pos])
    g = meta.Case.values

    def dists(labels):
        d = np.empty(len(labels))
        for c in np.unique(labels):
            i = labels == c; d[i] = np.sqrt(((Z[i] - Z[i].mean(0)) ** 2).sum(1))
        return d

    def fstat(labels):
        d = dists(labels); grand = d.mean(); ks = np.unique(labels)
        ssb = sum((labels == c).sum() * (d[labels == c].mean() - grand) ** 2 for c in ks)
        ssw = sum(((d[labels == c] - d[labels == c].mean()) ** 2).sum() for c in ks)
        return (ssb / (len(ks) - 1)) / (ssw / (len(d) - len(ks))), d

    F, d = fstat(g)
    blocks = [np.where(meta.Study.values == s)[0] for s in pd.unique(meta.Study.values)]
    rng = np.random.default_rng(seed); ge = 0
    for _ in range(n_perm):
        lab = g.copy()
        for b in blocks:
            lab[b] = rng.permutation(g[b])
        ge += fstat(lab)[0] >= F - 1e-12
    return dict(F=F, p=(ge + 1) / (n_perm + 1), mean_dist_case=float(d[g == 1].mean()), mean_dist_ref=float(d[g == 0].mean()))

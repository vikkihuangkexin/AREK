"""Compositional preprocessing shared by all modules (rules from configs/analysis/analysis_plan.yaml).

- Domain restriction before TSS: 16S keeps d__Bacteria / d__Archaea and drops chloroplast and mitochondria;
  Bracken keeps taxa whose Kraken2 superkingdom is Bacteria or Archaea.
- Label-free filter on the analysis sample set: prevalence >= 0.10 and mean TSS >= 1e-4 (denominator = measured samples).
- CLR: TSS -> keep filtered features -> zeros replaced by 1e-6 -> re-close -> natural log -> row-centre.
"""
import re
import numpy as np
import pandas as pd

PREV_MIN, MEAN_TSS_MIN, EPS = 0.10, 1e-4, 1e-6
PLACEHOLDER = re.compile(r"(?:uncultured|unidentified|metagenome|UCG-|_group$|group$|Incertae|_bacterium$|aceae$|ales$|GGB\d|_unclassified|^g__$)", re.I)


def tss(X):
    """Rows = samples. Total-sum scaling; all-zero rows become NaN."""
    s = X.sum(axis=1)
    return X.div(s.replace(0, np.nan), axis=0)


def silva_genus_label(lineage):
    """SILVA lineage 'd__...;f__X;g__Y' -> genus label; ambiguous placeholders keep the family in brackets."""
    parts = lineage.split(";")
    g = parts[-1]; f = next((x for x in parts if x.startswith("f__")), "")
    if not g.startswith("g__") or not g[3:]:
        return f"unassigned_genus({f[3:]})"
    if re.match(r"^(uncultured|Incertae_Sedis|unidentified|UCG-\d+|RF39|NK4A214_group)$", g[3:]):
        return f"{g[3:]} ({f[3:]})"
    return g[3:]


def restrict_16S(counts):
    """counts: features (SILVA lineage index) x samples. Returns samples x features and a feature-info frame.
    Lineages unassigned at genus stay in the TSS/CLR denominator but are flagged untested."""
    keep = counts.index.str.startswith(("d__Bacteria", "d__Archaea")) & ~counts.index.str.contains("o__Chloroplast|f__Mitochondria")
    t = counts[keep]
    info = pd.DataFrame({"label": [silva_genus_label(f) for f in t.index], "tested": ~t.index.str.endswith(";g__")}, index=t.index)
    info["placeholder"] = info.label.str.contains(PLACEHOLDER) | ~info.tested
    return t.T.astype(float), info


def restrict_bracken(table):
    """table: features x [name, superkingdom, samples...]. Keeps Bacteria / Archaea."""
    t = table[table.superkingdom.isin(["Bacteria", "Archaea"])]
    info = pd.DataFrame({"label": t.name.astype(str), "tested": True}, index=t.index)
    info["placeholder"] = info.label.str.contains(PLACEHOLDER)
    return t.drop(columns=["name", "superkingdom"]).T.astype(float), info


def filter_features(X, prev_min=PREV_MIN, mean_min=MEAN_TSS_MIN):
    """Label-free filter computed on all samples of X (samples x features). Returns boolean Series + table."""
    P = tss(X)
    prev = (X > 0).mean(); mean = P.mean()
    keep = (prev >= prev_min) & (mean >= mean_min)
    return keep, pd.DataFrame({"prevalence": prev, "mean_TSS": mean, "kept": keep})


def clr(X, keep):
    """CLR of the kept features after TSS over ALL features of X (zeros -> EPS, re-closed)."""
    K = tss(X).loc[:, keep].copy()
    K = K.mask(K <= 0, EPS)
    K = K.div(K.sum(axis=1), axis=0)
    L = np.log(K)
    return L.sub(L.mean(axis=1), axis=0)


def filter_and_clr(X, info=None, prev_min=PREV_MIN, mean_min=MEAN_TSS_MIN):
    """Returns (CLR of kept features, feature table). Kept-but-untested features (16S lineages unassigned at genus)
    stay in the CLR (they are part of the geometric-mean reference); callers test only columns with ftab.test."""
    keep, ftab = filter_features(X, prev_min, mean_min)
    if info is not None:
        ftab = ftab.join(info)
    tested = ftab["tested"].fillna(True).astype(bool) if "tested" in ftab else pd.Series(True, index=ftab.index)
    ftab["test"] = keep & tested
    return clr(X, keep), ftab

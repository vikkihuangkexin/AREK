"""Shared definitions for the disease-group analyses (post-hoc, "post-hoc"; separate test family).

Groups use the established severity tiers (posthoc/severity_tiers/tier_membership.tsv, P15); nothing is redefined:
  HEALTH = main-analysis Health reference (oral: the 161 cohort controls), POP = a_population_drinker,
  AUD = b_AUD_no_liver_disease, ALD = c_ALD_or_cirrhosis; 'unclassified' (hangover study PRJNA529415) is excluded.
Comparisons:
  A (within-study estimable, main): AUD_vs_HEALTH, ALD_vs_HEALTH, POP_vs_HEALTH, ALD_vs_AUD (PRJNA525701 has both)
  B (patients vs population drinkers): AUD_vs_POP, ALD_vs_POP, indirect via HEALTH (main) and direct (exploratory).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

CODE = Path(__file__).resolve().parent
DG = CODE.parent
PH = DG.parent
sys.path.insert(0, str(PH / "code")); import plib  # noqa: E402
from plib import lib  # noqa: E402,F401

MC = PH / "merged_cohort"
TIER2GROUP = {"Health": "HEALTH", "a_population_drinker": "POP", "b_AUD_no_liver_disease": "AUD", "c_ALD_or_cirrhosis": "ALD"}
GROUP_ZH = {"HEALTH": "healthy controls", "POP": "population drinkers", "AUD": "AUD (no liver disease recorded)", "ALD": "ALD/cirrhosis"}
COMP_A = [("AUD", "HEALTH"), ("ALD", "HEALTH"), ("POP", "HEALTH"), ("ALD", "AUD")]
COMP_B = [("AUD", "POP"), ("ALD", "POP")]
INDIRECT = [("AUD", "POP"), ("ALD", "POP"), ("ALD", "AUD")]      # g1 - g2, both vs HEALTH
SEED = 20261124
Q = 0.20


def cname(g1, g2):
    return f"{g1}_vs_{g2}"


def gut_meta(level="genus"):
    S = pd.read_csv(MC / level / "matrix/sample_metadata.tsv", sep="\t", index_col=0)
    S["dgroup"] = S.severity_tier.map(TIER2GROUP)
    return S


def oral_meta(level="genus"):
    S = pd.read_csv(MC / "oral" / level / "matrix/sample_metadata.tsv", sep="\t", index_col=0)
    S["dgroup"] = S.severity_tier.map(TIER2GROUP)
    return S


def subset(S, g1, g2):
    """Samples of the two groups; Case = 1 for g1, 0 for g2 (reference)."""
    T = S[S.dgroup.isin([g1, g2])].copy()
    T["Case"] = (T.dgroup == g1).astype(int)
    return T


def double_arm(T):
    ct = pd.crosstab(T.Study, T.Case)
    if 0 not in ct or 1 not in ct:
        return []
    return sorted(ct.index[(ct[0] > 0) & (ct[1] > 0)])


def full_rank_cov(T, cov):
    """Technical indicators restricted to T: drop constant columns and any column that does not raise the rank of
    [Intercept, Case, Study] (collinear within this sample set). Returns (cov or None, dropped list)."""
    if cov is None:
        return None, []
    c = cov.loc[T.index]; c = c.loc[:, c.std() > 0]
    X = lib.design(T).values; r = np.linalg.matrix_rank(X); keep, drop = [], []
    for col in c.columns:
        Xn = np.column_stack([X, c[col].values])
        rn = np.linalg.matrix_rank(Xn)
        if rn > r:
            X, r = Xn, rn; keep.append(col)
        else:
            drop.append(col)
    return (c[keep] if keep else None), drop

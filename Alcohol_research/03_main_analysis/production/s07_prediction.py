#!/usr/bin/env python3
"""Step 7 (extension after the main analysis): genus-panel classifiers with leave-one-study-out outer CV.
Everything data-driven (genus filter, CLR feature set, training-internal M1 screen, tuning) is done inside training.
Inner CV: GroupKFold(5) by Study when >= 3 training studies, else by unit; scorer = Brier (defined for one-class folds).
Models: elastic-net logistic (standardised in training, 12 configs), random forest (6 configs); panels: full filtered CLR panel and training-internal
M1 q < 0.20 genera; controls: prior-only, technical (log10 genus-table depth), missingness-only (fraction zero genera).
AUROC/AUPRC are reported per test study only when it holds both classes, and pooled over double-arm test studies;
single-arm test studies contribute only class-specific accuracy. Threshold 0.5, no rejection.
Writes results/<stratum>/<comparison>/<panel>/prediction/tables/."""
import json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from joblib import Parallel, delayed
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, balanced_accuracy_score, brier_score_loss, confusion_matrix
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib
warnings.filterwarnings("ignore")

RR = lib.RR
mem = pd.read_csv(RR / "inputs/comparison_membership.tsv", sep="\t", dtype=str)
TASKS = [("gut_16S", "alcohol_vs_health"), ("gut_shotgun", "alcohol_vs_health"), ("oral_16S", "alcohol_vs_health"),
         ("gut_16S", "AUD_vs_health"), ("gut_16S", "ALD_vs_health")]
EN = [dict(l1_ratio=l, C=c) for l in (0.1, 0.5, 0.9) for c in (0.01, 0.1, 1, 10)]
RF = [dict(max_features=m, min_samples_leaf=s) for m in ("sqrt", 0.1) for s in (1, 5, 10)]


def make(model, cfg, seed):
    if model == "EN":
        return make_pipeline(StandardScaler(), LogisticRegression(penalty="elasticnet", solver="saga", max_iter=3000, tol=1e-3,
                                                                  class_weight="balanced", random_state=seed, **cfg))
    return RandomForestClassifier(n_estimators=500, class_weight="balanced", n_jobs=16, random_state=seed, **cfg)


def clr_with(P, feats):
    K = P[feats].copy(); K = K.mask(K <= 0, lib.EPS); K = K.div(K.sum(1), axis=0); L = np.log(K)
    return L.sub(L.mean(1), axis=0)


def tune(model, X, y, groups, seed):
    ng = len(np.unique(groups)); k = min(5, ng)
    splits = [(tr, va) for tr, va in GroupKFold(k).split(X, y, groups) if len(np.unique(y[tr])) == 2]

    def score(cfg):
        sc = [brier_score_loss(y[va], make(model, cfg, seed).fit(X[tr], y[tr]).predict_proba(X[va])[:, 1], pos_label=1) for tr, va in splits]
        return np.mean(sc) if sc else np.inf
    grid = EN if model == "EN" else RF
    scores = Parallel(n_jobs=12)(delayed(score)(c) for c in grid) if model == "EN" else [score(c) for c in grid]
    i = int(np.argmin(scores))
    return grid[i], scores[i]


def metrics(y, p):
    out = dict(n=len(y), n_case=int(y.sum()), n_ref=int((1 - y).sum()))
    if len(np.unique(y)) == 2:
        out.update(AUROC=roc_auc_score(y, p), AUPRC=average_precision_score(y, p))
    yh = (p >= 0.5).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, yh, labels=[0, 1]).ravel()
    out.update(TP=tp, FP=fp, TN=tn, FN=fn, sensitivity=tp / (tp + fn) if tp + fn else np.nan, specificity=tn / (tn + fp) if tn + fp else np.nan,
               F1=f1_score(y, yh, zero_division=0), balanced_accuracy=balanced_accuracy_score(y, yh) if len(np.unique(y)) == 2 else np.nan,
               Brier=brier_score_loss(y, p, pos_label=1))
    if len(np.unique(y)) == 2:
        lg = np.log(np.clip(p, 1e-6, 1 - 1e-6) / (1 - np.clip(p, 1e-6, 1 - 1e-6)))
        cal = LogisticRegression(penalty=None).fit(lg[:, None], y)
        out.update(calibration_slope=float(cal.coef_[0, 0]), calibration_intercept=float(cal.intercept_[0]))
    return out


for st, comp in TASKS:
    panel = lib.MAIN_PANEL[st]
    S = mem[(mem.comparison == comp) & (mem.stratum == st)].set_index("sample_id")[["Study", "unit_id", "Case"]]
    S["Case"] = S.Case.astype(int)
    assert S.groupby("unit_id").Study.nunique().max() == 1, "unit spans studies"
    Xc, info, src = lib.load_panel(st, panel)
    Xc = Xc.loc[S.index]; P = lib.tss(Xc)
    depth = np.log10(Xc.sum(1).clip(lower=1))
    out = RR / "results" / st / comp / panel / "prediction" / "tables"; out.mkdir(parents=True, exist_ok=True)
    y_all = S.Case.values
    oof = S.copy(); oof["fold_test_study"] = S.Study
    chosen = []
    for k, test in enumerate(sorted(S.Study.unique())):
        tr = (S.Study != test).values; te = ~tr
        seed = lib.SEED + 7 + k
        if len(np.unique(y_all[tr])) < 2:
            chosen.append(dict(test_study=test, note="training holds one class")); continue
        Str = S[tr]
        prev = (Xc[tr] > 0).mean(); mean = P[tr].mean()
        feats = list(prev.index[(prev >= lib.PREV_MIN) & (mean >= lib.MEAN_TSS_MIN)])
        Ztr, Zte = clr_with(P[tr], feats), clr_with(P[te], feats)
        tested = [f for f in feats if info.loc[f, "tested"]]
        r, d = lib.ols_case(Ztr[tested], Str)
        small = list(r.index[lib.bh(r.p) < 0.20]) if not d["reason"] else []
        groups = Str.Study.values if Str.Study.nunique() >= 3 else Str.unit_id.values
        for pname, cols in (("full", feats), ("small_q20", small)):
            if len(cols) < 2:
                chosen.append(dict(test_study=test, panel=pname, note=f"panel has {len(cols)} features (training M1: {d['reason'] or 'ok'})")); continue
            for model in ("EN", "RF"):
                cfg, sc = tune(model, Ztr[cols].values, y_all[tr], groups, seed)
                m = make(model, cfg, seed).fit(Ztr[cols].values, y_all[tr])
                oof.loc[te, f"p_{model}_{pname}"] = m.predict_proba(Zte[cols].values)[:, 1]
                chosen.append(dict(test_study=test, panel=pname, model=model, n_features=len(cols), config=json.dumps(cfg), inner_brier=sc))
        oof.loc[te, "p_prior_only"] = y_all[tr].mean()
        for cname, feat in (("technical_depth", depth.values[:, None]), ("missingness_only", (Xc[feats] == 0).mean(1).values[:, None])):
            m = LogisticRegression(class_weight="balanced", max_iter=2000).fit(feat[tr], y_all[tr])
            oof.loc[te, f"p_{cname}"] = m.predict_proba(feat[te])[:, 1]
    oof.to_csv(out / "oof_predictions.tsv", sep="\t")
    pd.DataFrame(chosen).to_csv(out / "fold_configs.tsv", sep="\t", index=False)
    pcols = [c for c in oof.columns if c.startswith("p_")]
    da = oof.groupby("Study").Case.nunique(); dstud = list(da[da == 2].index)
    rows = []
    for c in pcols:
        ok = oof[c].notna()
        for scope, mask in [("all_samples_pooled_confounded_by_study", ok), ("double_arm_studies_pooled", ok & oof.Study.isin(dstud))] + \
                           [(f"test_study:{s}", ok & (oof.Study == s)) for s in sorted(oof.Study.unique())]:
            if mask.sum() == 0:
                continue
            mt = metrics(oof.loc[mask, "Case"].values, oof.loc[mask, c].values)
            rows.append(dict(predictor=c[2:], scope=scope, coverage=float(mask.sum() / len(oof)), **mt))
    M = pd.DataFrame(rows); M.to_csv(out / "prediction_metrics.tsv", sep="\t", index=False)
    show = M[M.scope == "double_arm_studies_pooled"][["predictor", "n", "AUROC", "AUPRC", "balanced_accuracy", "Brier"]]
    print(f"== {st} {comp}\n" + show.round(3).to_string(index=False), flush=True)

#!/usr/bin/env python3
"""DG05d (post-hoc, disease groups): testability rule of the taxa models (DG02: a feature is tested only if detected in
>= 3 samples of the double-arm studies) applied to the function inputs of every MaAsLin 3 job (DG05b), plus a stricter
per-arm diagnostic (>= 3 detections in EACH arm of the double-arm studies). Direct jobs: all samples identify the effect.
If the rule excludes no feature, the job input is unchanged and the MaAsLin 3 results stand as they are (no rerun).
Output: disease_groups/function/tables/testability_function.tsv, testability_function_features.tsv"""
import pandas as pd
import dglib as D
FN = D.DG / "function"; MIN_DET = 3
J = pd.read_csv(FN / "jobs.tsv", sep="\t"); cache = {}; rows, feats = [], []
for j in J.itertuples():
    if j.data not in cache:
        cache[j.data] = pd.read_csv(j.data, sep="\t", index_col=0)
    m = pd.read_csv(FN / f"meta/{j.job}.tsv", sep="\t", index_col=0); X = cache[j.data].loc[m.index]
    X = X.loc[:, (X > 0).sum() >= 2]                       # DG05b input filter (>= 2 non-zero samples)
    da = m.Study.unique().tolist() if j.model == "direct" else [s for s in m.Study.unique() if m[m.Study == s].Group.nunique() == 2]
    I = m[m.Study.isin(da)]
    tot = (X.loc[I.index] > 0).sum(); a1 = (X.loc[I.index[I.Group == 1]] > 0).sum(); a0 = (X.loc[I.index[I.Group == 0]] > 0).sum()
    R = pd.read_csv(FN / f"maaslin3/{j.job}.tsv", sep="\t"); R = R[R.model == "abundance"].set_index("feature")
    sig = set(R.index[R.qval_individual < 0.2])
    ex_tot = tot.index[tot < MIN_DET]; ex_arm = tot.index[(a1 < MIN_DET) | (a0 < MIN_DET)]
    rows.append(dict(job=j.job, double_arm=";".join(da) if j.model != "direct" else "(direct: all samples)", n_features=X.shape[1],
                     excluded_rule_total=len(ex_tot), excluded_rule_total_q020=len(set(ex_tot) & sig),
                     per_arm_lt3=len(ex_arm), per_arm_lt3_q020=len(set(ex_arm) & sig), rerun_needed=bool(len(ex_tot))))
    for f in ex_arm:
        feats.append(dict(job=j.job, feature=f, detected_double_arm_total=int(tot[f]), detected_group1=int(a1[f]), detected_group2=int(a0[f]),
                          excluded_by_rule=bool(tot[f] < MIN_DET), q=R.qval_individual.get(f)))
T = pd.DataFrame(rows); T.to_csv(FN / "tables/testability_function.tsv", sep="\t", index=False)
pd.DataFrame(feats, columns=["job", "feature", "detected_double_arm_total", "detected_group1", "detected_group2", "excluded_by_rule", "q"]) \
    .to_csv(FN / "tables/testability_function_features.tsv", sep="\t", index=False)
print(T.to_string(index=False))

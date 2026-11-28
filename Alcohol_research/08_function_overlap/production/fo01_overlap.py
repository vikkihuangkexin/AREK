#!/usr/bin/env python3
"""FO01 (post-hoc, function_overlap): overlap of significant functional features between 16S PICRUSt2 and shotgun HUMAnN.

Inputs (no model is re-fitted; all results are the existing MaAsLin 3 main models, study fixed effect):
  function_deep  (Alcohol vs Health; ~ Case + Study; PICRUSt2 with contaminant-genus contributions removed)
  disease_groups (ALD/AUD/POP vs HEALTH, ALD vs AUD; ~ Group + Study; PICRUSt2 contaminant-removed)
Significance = abundance model q < 0.20 (also reported at q < 0.05); direction = sign of the abundance coefficient
(log2 fold). Features with no estimate (q missing) count as not tested.

Per comparison (query line vs target line, matched on MetaCyc id or KO):
  1. tested features per side, common features, features only on one side (split into: present in the other line's
     output but removed by its prevalence/abundance filter, or absent from the other line's output = database difference)
  2. on the common features: both significant same direction (up / down), both significant opposite, only query,
     only target, neither
  3. hypergeometric test per direction with the common features as background: N = common, K = target significant in
     that direction, n = query significant in that direction, x = both; expected = K n / N; P = P(X >= x)
  4. effect agreement: Spearman of log2 folds and sign agreement on all common features, on features significant on
     either side, and on features significant on both sides
  5. table of features significant on both sides in the same direction: full name, fold and 95% CI and q per side, main
     contributing genera per side (largest within-study contribution to the difference in the direction of the
     pathway, unclassified excluded, at most 3; from the existing decomposition tables), functional category (rule-based
     on the MetaCyc name, see categories.tsv)
Comparisons: main  a) all alcohol vs HEALTH, b) ALD vs HEALTH (PICRUSt2 vs HUMAnN);
             exploratory (different comparisons / populations) X1 PICRUSt2 AUD-H -> HUMAnN ALD-H,
             X2a HUMAnN POP-H -> PICRUSt2 AUD-H, X2b HUMAnN POP-H -> PICRUSt2 ALD-H, X3 PICRUSt2 ALD-AUD -> HUMAnN ALD-H.
KO level: same analysis; plus the correlation structure of the KO (and pathway) tables (effective number of
independent features, Li & Ji 2005, from the eigenvalues of the Spearman correlation matrix across samples).
Outputs: function_overlap/tables/*.tsv, function_overlap/summary.json"""
import json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

FO = Path(__file__).resolve().parents[1]; PH = FO.parent; TD = FO / "tables"; TD.mkdir(exist_ok=True)
FDT, DGT = PH / "function_deep/tables", PH / "disease_groups/function/tables"
sys.path.insert(0, str(PH / "code")); import fnlabels as FL   # noqa: E402
QS = [0.20, 0.05]
LN = {"PICRUSt2": "16S PICRUSt2", "HUMAnN": "shotgun HUMAnN"}


def src(line, tb, comp):
    """(result table, contributor table, label)"""
    if comp == "ALL":
        return (FDT / f"da_{line}_{tb}_all_FE.tsv", FDT / f"contrib_{line}_genus_decomposition.tsv", "all alcohol vs HEALTH")
    lab = {"ALD_vs_HEALTH": "ALD vs HEALTH", "AUD_vs_HEALTH": "AUD vs HEALTH", "POP_vs_HEALTH": "POP vs HEALTH",
           "ALD_vs_AUD": "ALD vs AUD"}[comp]
    return (DGT / f"da_{line}_{tb}_{comp}.tsv", DGT / f"contrib_{line}_pathway_{comp}_FE.tsv", lab)


COMPS = [  # key, kind, query (line, comp), target (line, comp), title
    ("A_all", "main", ("PICRUSt2", "ALL"), ("HUMAnN", "ALL"), "all alcohol-related vs HEALTH"),
    ("B_ALD", "main", ("PICRUSt2", "ALD_vs_HEALTH"), ("HUMAnN", "ALD_vs_HEALTH"), "ALD/cirrhosis vs HEALTH"),
    ("X1", "explor", ("PICRUSt2", "AUD_vs_HEALTH"), ("HUMAnN", "ALD_vs_HEALTH"), "16S AUD vs HEALTH -> shotgun ALD vs HEALTH"),
    ("X2a", "explor", ("HUMAnN", "POP_vs_HEALTH"), ("PICRUSt2", "AUD_vs_HEALTH"), "shotgun POP vs HEALTH -> 16S AUD vs HEALTH"),
    ("X2b", "explor", ("HUMAnN", "POP_vs_HEALTH"), ("PICRUSt2", "ALD_vs_HEALTH"), "shotgun POP vs HEALTH -> 16S ALD vs HEALTH"),
    ("X3", "explor", ("PICRUSt2", "ALD_vs_AUD"), ("HUMAnN", "ALD_vs_HEALTH"), "16S ALD vs AUD (PRJNA525701) -> shotgun ALD vs HEALTH"),
]

# ---------------- functional categories (rule-based on the MetaCyc name; first matching rule wins) ----------------
AA = r"(L-)?(lysine|arginine|ornithine|citrulline|methionine|threonine|isoleucine|valine|leucine|histidine|tryptophan|phenylalanine|tyrosine|serine|glycine|cysteine|glutamate|glutamine|aspartate|asparagine|proline|alanine|homoserine|chorismate|branched[- ]chain amino acid|aromatic amino acid|amino acid)"
CAT_RULES = [
    ("cell wall / LPS / capsule", r"peptidoglycan|lipid IV|Kdo|lipopolysaccharide|O-antigen|teichoic|muramoyl|ADP-L-glycero|common antigen|colanic|dTDP-|CMP-|GDP-|UDP-N-acetyl|UDP-sugar|mycolate|polymyxin|lipid A"),
    ("nucleotide metabolism", r"purine|pyrimidine|nucleotide|nucleoside|inosine|adenosine(?! ?cobal)|guanosine|deoxyribonucleotid|\bUMP\b|uridine|cytidine|ppGpp|5-aminoimidazole"),
    ("cofactor / vitamin biosynthesis", r"folate|tetrahydrofolate|thiamin|riboflavin|flavin|\bNAD\b|NAD\(P\)|pyridoxal|pyridoxine|cobalamin|cobyrinate|biotin|pantothenate|coenzyme A|menaquinol|ubiquinol|ubiquinone|heme|siroheme|tetrapyrrole|porphyrin|lipoate|molybd|queuosine|pterin|pteridine|phylloquinol|vitamin|cofactor|coenzyme|NADH|glutathione|S-adenosyl|mycothiol|tetrahydromethanopterin|factor 420|coenzyme M|F420"),
    ("amino acid biosynthesis", AA + r".*biosynthesis|biosynthesis.*" + AA),
    ("amino acid degradation / fermentation", AA + r".*(degradation|fermentation|utilization)|(degradation|fermentation) .*" + AA + r"|Stickland|4-aminobutanoate|GABA|urea cycle|creatinine|putrescine|spermidine|polyamine|taurine|choline|betaine|carnitine"),
    ("fatty acid / lipid metabolism", r"fatty acid|lipid|phospholipid|phosphatidyl|CDP-diacylglycerol|palmit|oleate|stearate|vaccenate|dodec|mycolate|glycerol|sterol|cardiolipin|β-oxidation|beta-oxidation"),
    ("carbohydrate biosynthesis / storage", r"(sucrose|glycogen|starch|trehalose|glucan|mannan|cellulose|galactan) .*biosynthesis|biosynthesis of .*(glycogen|sucrose)"),
    ("terpenoid / isoprenoid biosynthesis", r"methylerythritol|mevalonate|isopren|farnes|geranyl|polyprenyl|terpen|carotenoid"),
    ("carbohydrate degradation", r"(glucose|galactose|lactose|sucrose|starch|glycogen|fucose|rhamnose|mannan|mannose|galactitol|mannitol|sorbitol|hexitol|glucuronate|galacturonate|xylose|arabinose|ribose|fructose|maltose|trehalose|melibiose|raffinose|cellulose|chitin|sugar|glucarate|galactarate|gluconate|N-acetylglucosamine|sialate|pectin|xylan|inositol|N-acetylneuraminate|hexuronide|hexuronate|allantoin|glycerate|1,2-propanediol|polysaccharide|stachyose|inulin|levan|β-D-glucuronide|D-galacturonate).*(degradation|utilization|catabolism|fermentation)|(degradation|utilization) of .*(sugar|saccharide)|Bifidobacterium shunt|homolactic|heterolactic|Leloir"),
    ("central carbon / energy metabolism / fermentation", r"energy metabolism|glycolysis|gluconeogenesis|TCA|tricarboxylic|glyoxylate|pentose phosphate|Calvin|Entner|pyruvate|fermentation|acetyl-CoA|acetate|lactate|butanoate|butyrate|propanoate|succinate|formate|hydrogen|respiration|methanogenesis|NAD/NADH|Wood-Ljungdahl|reductive|glycerol-3-phosphate|ethanol|acetone|2-oxoglutarate|photosynth|nitrate|sulfate|sulfur|ATP"),
    ("aromatic compound / xenobiotic degradation", r"catechol|protocatechuate|benzoate|toluene|phenylacetate|hydroxyphenylacetate|nitrobenzene|chloro|xylene|phenol|naphthalene|aromatic compound|gallate|vanillin|cinnamate|salicylate|anthranilate|toluate|3-phenylpropanoate|dichloro"),
    ("tRNA / other", r"tRNA|."),
]
CAT_OVERRIDE = {   # manual review of the rule output (names where the first matching rule would be misleading)
    "PWY-7094": "fatty acid / lipid metabolism",            # fatty acid salvage
    "PWY0-1479": "tRNA / other",                 # tRNA processing
    "HEME-BIOSYNTHESIS-II": "cofactor / vitamin biosynthesis", "HEME-BIOSYNTHESIS-II-1": "cofactor / vitamin biosynthesis",
    "PWY-6147": "cofactor / vitamin biosynthesis",           # 6-hydroxymethyl-dihydropterin diphosphate biosynthesis I
    "PWY-7539": "cofactor / vitamin biosynthesis",           # 6-hydroxymethyl-dihydropterin diphosphate biosynthesis III
    "PWY-6859": "terpenoid / isoprenoid biosynthesis",          # all-trans-farnesol biosynthesis
    "PWY0-301": "carbohydrate degradation",               # L-ascorbate degradation I (bacterial, anaerobic)
    "GALACTITOLCAT-PWY": "carbohydrate degradation",
    "PWY-5913": "central carbon / energy metabolism / fermentation",    # partial TCA cycle (obligate autotrophs)
    "P122-PWY": "carbohydrate degradation",               # heterolactic fermentation
    "ANAEROFRUCAT-PWY": "carbohydrate degradation",        # homolactic fermentation
    "P124-PWY": "carbohydrate degradation",               # Bifidobacterium shunt
    "PWY-6588": "central carbon / energy metabolism / fermentation",    # pyruvate fermentation to acetone
    "PWY-5677": "amino acid degradation / fermentation",             # succinate fermentation to butanoate
    "P162-PWY": "amino acid degradation / fermentation",             # L-glutamate degradation V (via hydroxyglutarate)
    "PWY-6961": "carbohydrate degradation",               # L-ascorbate degradation II
    "PWY-7013": "carbohydrate degradation",               # (S)-propane-1,2-diol degradation (fucose / rhamnose fermentation product)
    "GOLPDLCAT-PWY": "central carbon / energy metabolism / fermentation",  # glycerol degradation to 1,3-propanediol (fermentation)
    "PWY-5837": "cofactor / vitamin biosynthesis",           # 2-carboxy-1,4-naphthoquinol (menaquinone precursor)
    "PWY-6609": "nucleotide metabolism",                  # adenine and adenosine salvage III
    "PWY-6608": "nucleotide metabolism",                  # guanosine nucleotides degradation III
    "SALVADEHYPOX-PWY": "nucleotide metabolism",
    "PWY-5838": "cofactor / vitamin biosynthesis", "PWY-5840": "cofactor / vitamin biosynthesis", "PWY-5850": "cofactor / vitamin biosynthesis",
    "PWY-5860": "cofactor / vitamin biosynthesis", "PWY-5861": "cofactor / vitamin biosynthesis", "PWY-5862": "cofactor / vitamin biosynthesis",
    "PWY-5896": "cofactor / vitamin biosynthesis", "PWY-5897": "cofactor / vitamin biosynthesis", "PWY-5898": "cofactor / vitamin biosynthesis",
    "PWY-5899": "cofactor / vitamin biosynthesis",           # menaquinol / demethylmenaquinol biosynthesis
}


def category(pid, name):
    if pid in CAT_OVERRIDE:
        return CAT_OVERRIDE[pid], "manual"
    n = FL.clean(name)
    for c, rx in CAT_RULES:
        if re.search(rx, n, flags=re.I):
            return c, "rule"
    return "tRNA / other", "rule"


# ---------------- core ----------------
def load(line, tb, comp):
    f, _, _ = src(line, tb, comp)
    T = pd.read_csv(f, sep="\t", index_col=0)
    T = T[T.ab_q.notna() & T.ab_coef.notna()]
    return T


def raw_features(line, tb):
    F = pd.read_csv(PH / f"function_deep/data/filter_{line}_{tb}.tsv", sep="\t", index_col=0)
    return set(F.index[F.prevalence > 0])


def classify(a, b, qa, qb, q):
    sa = np.where(qa < q, np.sign(a), 0); sb = np.where(qb < q, np.sign(b), 0)
    cat = np.select([(sa != 0) & (sa == sb) & (sa > 0), (sa != 0) & (sa == sb) & (sa < 0), (sa != 0) & (sb != 0) & (sa != sb),
                     (sa != 0) & (sb == 0), (sa == 0) & (sb != 0)],
                    ["both_up", "both_down", "both_opposite", "only_query", "only_target"], "neither")
    return sa.astype(int), sb.astype(int), cat


def hyper(N, K, n, x):
    E = K * n / N if N else np.nan
    p = float(stats.hypergeom.sf(x - 1, N, K, n)) if N and K and n else 1.0
    return E, p


def agree(a, b):
    if len(a) < 3:
        return dict(n=int(len(a)), spearman=np.nan, spearman_p=np.nan, sign_agreement=float((np.sign(a) == np.sign(b)).mean()) if len(a) else np.nan)
    r, p = stats.spearmanr(a, b)
    return dict(n=int(len(a)), spearman=float(r), spearman_p=float(p), sign_agreement=float((np.sign(a) == np.sign(b)).mean()))


TOPC = {}


def top_contrib(line, comp, tb, pids, dirs):
    if tb != "pathway":
        return {p: "" for p in pids}
    _, f, _ = src(line, "pathway", comp)
    if f not in TOPC:
        TOPC[f] = pd.read_csv(f, sep="\t")
    C = TOPC[f]; out = {}
    for p in pids:
        d = C[C.pathway == p]
        if d.empty:
            out[p] = "(not decomposed)"; continue
        c = d[(np.sign(d.delta_within) == dirs[p]) & ~d.genus.isin(["unclassified", "unassigned_genus"]) & ~d.genus.str.contains("unclassified|uncultured", case=False)]
        c = c.reindex(c.delta_within.abs().sort_values(ascending=False).index).head(3)
        out[p] = "; ".join(f"{g} ({v:.0f}%)" for g, v in zip(c.genus, c.pct_of_delta_within)) if len(c) else "(no same-direction contributor)"
    return out


summary, rows_sum, rows_hyp, rows_agr, rows_only = {}, [], [], [], []
for tb in ["pathway", "KO"]:
    for key, kind, (lq, cq), (lt, ct), title in COMPS:
        Tq, Tt = load(lq, tb, cq), load(lt, tb, ct)
        _, _, labq = src(lq, tb, cq); _, _, labt = src(lt, tb, ct)
        common = sorted(set(Tq.index) & set(Tt.index))
        only_q, only_t = sorted(set(Tq.index) - set(Tt.index)), sorted(set(Tt.index) - set(Tq.index))
        rq, rt = raw_features(lt, tb), raw_features(lq, tb)     # is the feature in the OTHER line's raw output?
        fq_, ft_ = set(pd.read_csv(src(lt, tb, ct)[0], sep="\t", index_col=0).index), set(pd.read_csv(src(lq, tb, cq)[0], sep="\t", index_col=0).index)

        def why(f, other_tab, other_raw):
            if f in other_tab:
                return "tested in the other line but no estimate in this comparison (e.g. not detected in double-arm studies)"
            return "present in the other line's output but filtered out (prevalence/abundance)" if f in other_raw else "absent from the other line's output (database/version difference)"
        rows_only += [dict(table=tb, comparison=key, side=f"only {LN[lq]}", feature=f, name=FL.clean(Tq.at[f, "name"]),
                           in_other_line_output=f in rq, reason=why(f, fq_, rq),
                           significant_q020=bool(Tq.at[f, "ab_q"] < 0.20)) for f in only_q]
        rows_only += [dict(table=tb, comparison=key, side=f"only {LN[lt]}", feature=f, name=FL.clean(Tt.at[f, "name"]),
                           in_other_line_output=f in rt, reason=why(f, ft_, rt),
                           significant_q020=bool(Tt.at[f, "ab_q"] < 0.20)) for f in only_t]
        a, b = Tq.loc[common, "ab_coef"].values, Tt.loc[common, "ab_coef"].values
        qa, qb = Tq.loc[common, "ab_q"].values, Tt.loc[common, "ab_q"].values
        W = pd.DataFrame(index=pd.Index(common, name="feature"))
        W["name"] = [FL.clean(Tt.at[f, "name"]) or FL.clean(Tq.at[f, "name"]) for f in common]
        for side, T, l, lab in [("query", Tq, lq, labq), ("target", Tt, lt, labt)]:
            W[f"{side}_line"] = LN[l]; W[f"{side}_comparison"] = lab
            for c in ["ab_coef", "ab_se", "fold", "fold_ci_low", "fold_ci_high", "ab_q"]:
                W[f"{side}_{c}"] = T.loc[common, c].values
        for q in QS:
            sa, sb, cat = classify(a, b, qa, qb, q); tag = f"q{int(q * 100):03d}"
            W[f"query_dir_{tag}"], W[f"target_dir_{tag}"], W[f"class_{tag}"] = sa, sb, cat
            vc = pd.Series(cat).value_counts()
            rows_sum.append(dict(table=tb, comparison=key, kind=kind, title=title, query=f"{LN[lq]} {labq}", target=f"{LN[lt]} {labt}", q=q,
                                 tested_query=len(Tq), tested_target=len(Tt), common=len(common), features_only_query=len(only_q), features_only_target=len(only_t),
                                 sig_query_common=int((sa != 0).sum()), sig_target_common=int((sb != 0).sum()),
                                 sig_query_all=int((Tq.ab_q < q).sum()), sig_target_all=int((Tt.ab_q < q).sum()),
                                 **{c: int(vc.get(c, 0)) for c in ["both_up", "both_down", "both_opposite", "only_query", "only_target", "neither"]}))
            N = len(common)
            for d, nm in [(1, "up"), (-1, "down")]:
                K, n, x = int((sb == d).sum()), int((sa == d).sum()), int(((sa == d) & (sb == d)).sum())
                E, p = hyper(N, K, n, x)
                rows_hyp.append(dict(table=tb, comparison=key, kind=kind, q=q, direction=nm, N_common=N, K_target_sig=K, n_query_sig=n,
                                     observed=x, expected=E, ratio=x / E if E else np.nan, p_hypergeom=p))
            K, n, x = int((sb != 0).sum()), int((sa != 0).sum()), int(((sa != 0) & (sb != 0)).sum())
            E, p = hyper(N, K, n, x)
            rows_hyp.append(dict(table=tb, comparison=key, kind=kind, q=q, direction="both significant (any direction)", N_common=N,
                                 K_target_sig=K, n_query_sig=n, observed=x, expected=E, ratio=x / E if E else np.nan, p_hypergeom=p))
            for subset, m in [("all common", np.ones(N, bool)), ("significant on either side", (sa != 0) | (sb != 0)),
                              ("significant on both sides", (sa != 0) & (sb != 0)), ("significant in query", sa != 0)]:
                rows_agr.append(dict(table=tb, comparison=key, kind=kind, q=q, subset=subset, **agree(a[m], b[m])))
        # both significant, same direction (q < 0.20): contributors + categories
        W["both_same_q020"] = W.class_q020.isin(["both_up", "both_down"]); W["both_same_q005"] = W.class_q005.isin(["both_up", "both_down"])
        if tb == "pathway":
            cc = [category(f, n) for f, n in zip(W.index, W.name)]
            W["category"] = [c for c, _ in cc]; W["category_source"] = [s for _, s in cc]
            S = W.index[W.both_same_q020 | (W.class_q020 == "both_opposite")]
            W.loc[S, "query_top_genera"] = pd.Series(top_contrib(lq, cq, tb, S, W.loc[S, "query_dir_q020"].to_dict()))
            W.loc[S, "target_top_genera"] = pd.Series(top_contrib(lt, ct, tb, S, W.loc[S, "target_dir_q020"].to_dict()))
        W.sort_values(["both_same_q020", "class_q020", "target_ab_q"], ascending=[False, True, True]).to_csv(TD / f"overlap_{tb}_{key}.tsv", sep="\t")
        summary[f"{tb}_{key}"] = dict(both_same_q020=sorted(W.index[W.both_same_q020]), both_opposite_q020=sorted(W.index[W.class_q020 == "both_opposite"]))

S = pd.DataFrame(rows_sum); H = pd.DataFrame(rows_hyp); A = pd.DataFrame(rows_agr); O = pd.DataFrame(rows_only)
S.to_csv(TD / "overlap_summary.tsv", sep="\t", index=False); H.to_csv(TD / "overlap_hypergeometric.tsv", sep="\t", index=False)
A.to_csv(TD / "overlap_effect_agreement.tsv", sep="\t", index=False); O.to_csv(TD / "features_only_one_side.tsv", sep="\t", index=False)
pd.DataFrame([dict(order=i, category=c, regex=r) for i, (c, r) in enumerate(CAT_RULES)] +
             [dict(order="override", category=v, regex=k) for k, v in CAT_OVERRIDE.items()]).to_csv(TD / "categories_rules.tsv", sep="\t", index=False)

# ---------------- support across technologies and populations (pathways, q < 0.20) ----------------
COLS = [("PICRUSt2", "ALL", "16S all alcohol"), ("HUMAnN", "ALL", "shotgun all alcohol"), ("PICRUSt2", "ALD_vs_HEALTH", "16S ALD"),
        ("HUMAnN", "ALD_vs_HEALTH", "shotgun ALD"), ("PICRUSt2", "AUD_vs_HEALTH", "16S AUD"), ("HUMAnN", "POP_vs_HEALTH", "shotgun POP"),
        ("PICRUSt2", "ALD_vs_AUD", "16S ALD vs AUD")]
M = {}
for l, c, lab in COLS:
    T = load(l, "pathway", c)
    M[lab] = pd.Series(np.where(T.ab_q < 0.20, np.sign(T.ab_coef), 0), index=T.index).astype(int)
M = pd.DataFrame(M)
core = sorted(set(summary["pathway_A_all"]["both_same_q020"]) | set(summary["pathway_B_ALD"]["both_same_q020"]))
SP = M.loc[core].copy()
cons = pd.Series({p: int(np.sign(SP.loc[p, ["16S all alcohol", "shotgun all alcohol", "16S ALD", "shotgun ALD"]].sum())) for p in core})
SP["direction"] = cons
vs_cols = [c for c in M.columns if c != "16S ALD vs AUD"]
SP["n_support_same"] = [(SP.loc[p, vs_cols] == cons[p]).sum() for p in core]
SP["n_contra"] = [((SP.loc[p, vs_cols] != 0) & (SP.loc[p, vs_cols] != cons[p])).sum() for p in core]
SP["both_tech_all"] = [p in summary["pathway_A_all"]["both_same_q020"] for p in core]
SP["both_tech_ALD"] = [p in summary["pathway_B_ALD"]["both_same_q020"] for p in core]
SP["other_population_support"] = [", ".join(c for c in ["16S AUD", "shotgun POP"] if SP.at[p, c] == cons[p]) for p in core]
NM = pd.read_csv(TD / "overlap_pathway_A_all.tsv", sep="\t", index_col=0).name.combine_first(pd.read_csv(TD / "overlap_pathway_B_ALD.tsv", sep="\t", index_col=0).name)
SP.insert(0, "name", NM.reindex(core).values)
SP.insert(1, "category", [category(p, n)[0] for p, n in zip(core, SP.name)])
SP.sort_values(["n_support_same", "n_contra"], ascending=[False, True]).to_csv(TD / "support_across_comparisons_pathway.tsv", sep="\t")

# ---------------- correlation structure (effective number of independent features) ----------------
def meff(X):
    R = stats.spearmanr(X.values).correlation if X.shape[1] > 1 else np.ones((1, 1))
    R = np.nan_to_num(R, nan=0.0); np.fill_diagonal(R, 1.0)
    ev = np.abs(np.linalg.eigvalsh(R))
    m = float(np.sum((ev >= 1).astype(float) + (ev - np.floor(ev))))
    iu = np.triu_indices_from(R, 1)
    return m, float(np.median(np.abs(R[iu]))), float(np.mean(np.abs(R[iu]) > 0.5))


CS = []
for line in ["PICRUSt2", "HUMAnN"]:
    for tb in ["KO", "pathway"]:
        X = pd.read_csv(PH / f"function_deep/data/{line}_{tb}_relab.tsv.gz", sep="\t", index_col=0)
        if X.shape[0] < X.shape[1] and X.index.str.startswith(("K", "PWY")).mean() > 0.5:
            X = X.T
        T = load(line, tb, "ALL"); X = X.reindex(columns=T.index).dropna(axis=1, how="all").fillna(0)
        for subset, cols in [("all tested", X.columns), ("significant q<0.20 (all alcohol vs HEALTH)", T.index[T.ab_q < 0.20])]:
            cols = [c for c in cols if c in X.columns]
            m, med, f05 = meff(X[cols])
            CS.append(dict(line=line, table=tb, subset=subset, samples=X.shape[0], features=len(cols), effective_independent=round(m, 1),
                           ratio=round(m / len(cols), 3), median_abs_spearman=round(med, 3), share_pairs_abs_r_gt_0_5=round(f05, 3)))
pd.DataFrame(CS).to_csv(TD / "correlation_structure.tsv", sep="\t", index=False)
print(pd.DataFrame(CS).to_string())
summary["main_model"] = "MaAsLin 3 ~ Group + Study (study fixed effect); PICRUSt2 contaminant genera removed"
(FO / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
pd.set_option("display.width", 250)
print(S[S.table == "pathway"][["comparison", "q", "tested_query", "tested_target", "common", "features_only_query", "features_only_target", "both_up", "both_down", "both_opposite", "only_query", "only_target", "neither"]].to_string())
print(H[(H.table == "pathway")].round(4).to_string())
print(A[(A.table == "pathway") & (A.q == 0.2)].round(3).to_string())
print(S[S.table == "KO"][["comparison", "q", "common", "both_up", "both_down", "both_opposite", "only_query", "only_target", "neither"]].to_string())
print("FO01_DONE")

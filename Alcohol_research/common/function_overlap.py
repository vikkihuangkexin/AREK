"""Functional overlap utilities: MetaCyc functional categories, significance classes, hypergeometric test per
direction, effect agreement and the effective number of independent features (Li & Ji 2005).
Categories are keyword rules on the MetaCyc pathway name (first matching rule wins) plus a manual override list,
because no MetaCyc class hierarchy was available for the analysis.
"""
import html
import re
import numpy as np
import pandas as pd
from scipy import stats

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


def clean_name(s):
    if s is None or (isinstance(s, float) and np.isnan(s)):
        return ""
    s = html.unescape(html.unescape(str(s)))
    s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"\s+", " ", s).strip()


def category(pid, name):
    if pid in CAT_OVERRIDE:
        return CAT_OVERRIDE[pid], "manual"
    n = clean_name(name)
    for c, rx in CAT_RULES:
        if re.search(rx, n, flags=re.I):
            return c, "rule"
    return "tRNA / other", "rule"


def classify(a, b, qa, qb, q):
    """Direction-aware significance class of each common feature (query a, target b)."""
    sa = np.where(qa < q, np.sign(a), 0); sb = np.where(qb < q, np.sign(b), 0)
    cat = np.select([(sa != 0) & (sa == sb) & (sa > 0), (sa != 0) & (sa == sb) & (sa < 0), (sa != 0) & (sb != 0) & (sa != sb),
                     (sa != 0) & (sb == 0), (sa == 0) & (sb != 0)],
                    ["both_up", "both_down", "both_opposite", "only_query", "only_target"], "neither")
    return sa.astype(int), sb.astype(int), cat


def hyper(N, K, n, x):
    """Background N common features, K target-significant in a direction, n query-significant in that direction,
    x both. Returns (expected = K n / N, one-sided P(X >= x))."""
    E = K * n / N if N else np.nan
    p = float(stats.hypergeom.sf(x - 1, N, K, n)) if N and K and n else 1.0
    return E, p


def agree(a, b):
    if len(a) < 3:
        return dict(n=int(len(a)), spearman=np.nan, spearman_p=np.nan,
                    sign_agreement=float((np.sign(a) == np.sign(b)).mean()) if len(a) else np.nan)
    r, p = stats.spearmanr(a, b)
    return dict(n=int(len(a)), spearman=float(r), spearman_p=float(p), sign_agreement=float((np.sign(a) == np.sign(b)).mean()))


def meff(X):
    """Effective number of independent features from the eigenvalues of the across-sample Spearman correlation matrix."""
    R = stats.spearmanr(X.values).correlation if X.shape[1] > 1 else np.ones((1, 1))
    R = np.nan_to_num(np.atleast_2d(R), nan=0.0); np.fill_diagonal(R, 1.0)
    ev = np.abs(np.linalg.eigvalsh(R))
    m = float(np.sum((ev >= 1).astype(float) + (ev - np.floor(ev))))
    iu = np.triu_indices_from(R, 1)
    return m, float(np.median(np.abs(R[iu]))), float(np.mean(np.abs(R[iu]) > 0.5))

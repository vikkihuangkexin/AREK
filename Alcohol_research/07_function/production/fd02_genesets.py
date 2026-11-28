#!/usr/bin/env python3
"""FD02 (post-hoc, function_deep): gene sets for KO-level enrichment.
KEGG snapshot retrieved 2026-11-23 from the KEGG REST API (reference/kegg_20261123/, SHA256.txt there):
  - KEGG pathways: ko-prefixed pathway membership (link/pathway/ko); class from BRITE ko00001 (A / B levels).
    Excluded before testing: A = Human Diseases, Organismal Systems, BRITE hierarchies, Not included in pathway or BRITE;
    B = Global and overview maps (01100-01xxx, these aggregate other maps).
  - KEGG modules: link/module/ko; class from BRITE ko00002 (Pathway / Signature module, B and C levels).
  - Custom alcohol-related sets (pre-specified, listed below with sources). Every KO is checked against its KEGG
    definition (an expected gene symbol must appear in it) so that a mistyped KO id stops the script.
Output: data/genesets_long.tsv (collection, set_id, set_name, class_A, class_B, KO) and
        tables/custom_genesets_KO_list.tsv (set, KO, symbol, KEGG definition, source)."""
import json, re, sys
from pathlib import Path
import pandas as pd

FD = Path(__file__).resolve().parents[1]; K = FD / "reference/kegg_20261123"; (FD / "tables").mkdir(exist_ok=True)
DEF = pd.read_csv(K / "list_ko.tsv", sep="\t", header=None, names=["KO", "definition"]).set_index("KO").definition

# ---------------------------------------------------------------- custom sets: (KO, expected symbol in KEGG definition)
SRC = {
    "butyrate_synthesis": "Vital M, Howe AC, Tiedje JM. mBio 2014;5:e00889-14 (acetyl-CoA, glutarate, 4-aminobutyrate and lysine pathways; "
                          "atoD/atoA as the KEGG proxy for butyryl-CoA:acetate CoA-transferase)",
    "acetate_propionate_synthesis": "Reichardt N et al. ISME J 2014;8:1323-1335 (succinate, acrylate, propanediol pathways); "
                                    "Louis P, Flint HJ. Environ Microbiol 2017;19:29-41; acetate: ackA/pta",
    "ethanol_acetaldehyde_metabolism": "KEGG map00010 (ethanol branch) and map00620; Salaspuro MP. Ann Med 1996;28:195-200 (microbial "
                                       "ethanol oxidation to acetaldehyde)",
    "bile_acid_bsh_bai": "Ridlon JM, Kang DJ, Hylemon PB. J Lipid Res 2006;47:241-259 (bsh, bai operon, HSDH); KEGG map00121",
    "LPS_lipidA_lpx": "KEGG module M00060 (KDO2-lipid A, Raetz pathway) + lpxL/lpxM; Raetz CRH, Whitfield C. Annu Rev Biochem 2002;71:635-700",
    "tryptophan_indole_metabolism": "Roager HM, Licht TR. Nat Commun 2018;9:3294 (tnaA, tdc, iaaM, ipdC); Dodd D et al. Nature 2017;551:648-652 (fldBC)",
    "TMA_production_cutC_cntA": "Craciun S, Balskus EP. PNAS 2012;109:21307-21312 (cutC/D); Zhu Y et al. PNAS 2014;111:4268-4273 (cntA/B); "
                                "Rath S et al. Microbiome 2017;5:54 (cutC, cntA, grdH, torA)",
}
CUSTOM = {
    "butyrate_synthesis": [("K00626", "atoB"), ("K00074", "hbd"), ("K01715", "crt"), ("K17865", "croR"), ("K00248", "bcd"),
                           ("K03521", "etfB"), ("K03522", "etfA"), ("K00634", "ptb"), ("K00929", "buk"), ("K01034", "atoD"),
                           ("K01035", "atoA"), ("K01039", "gctA"), ("K01040", "gctB"), ("K01615", "gcdA"), ("K14534", "abfD"),
                           ("K01843", "kamA"), ("K01844", "kamD"), ("K18011", "kamE"), ("K18012", "kdd"), ("K18013", "kce"), ("K18014", "kal")],
    "acetate_propionate_synthesis": [("K00925", "ackA"), ("K00625", "pta"), ("K13788", "pta"), ("K01604", "mmdA"), ("K11264", "mmcD"),
                                     ("K20626", "lcdA"), ("K20627", "lcdB"), ("K20143", "acrC"), ("K01026", "pct"), ("K13922", "pduP"),
                                     ("K01699", "pduC")],
    "ethanol_acetaldehyde_metabolism": [("K00001", "ADH"), ("K04072", "adhE"), ("K13951", "ADH1_7"), ("K13953", "adhP"), ("K13954", "yiaY"),
                                        ("K00128", "ALDH"), ("K00138", "aldB"), ("K00129", "ALDH3"), ("K04021", "eutE"), ("K04073", "mhpF"),
                                        ("K18366", "acetaldehyde"), ("K00132", "acetaldehyde"), ("K01568", "pdc")],
    "bile_acid_bsh_bai": [("K01442", "bsh"), ("K15868", "baiB"), ("K15869", "baiA"), ("K15870", "baiCD"), ("K15871", "baiF"),
                          ("K15872", "baiE"), ("K15873", "baiH"), ("K15874", "baiI"), ("K07007", "baiN"), ("K22604", "3alpha-hydroxycholanate"),
                          ("K22605", "baiA"), ("K22606", "3beta-hydroxycholanate"), ("K22607", "3beta-hydroxycholanate"), ("K00076", "hdhA"),
                          ("K23231", "7beta-hydroxysteroid")],
    "LPS_lipidA_lpx": [("K02517", "lpxL"), ("K02560", "lpxM")],                               # + M00060 members below
    "tryptophan_indole_metabolism": [("K01667", "tnaA"), ("K01593", "TDC"), ("K00466", "iaaM"), ("K04103", "ipdC"), ("K23110", "fldB"),
                                     ("K23111", "fldC")],
    "TMA_production_cutC_cntA": [("K20038", "cutC"), ("K20037", "cutD"), ("K22443", "cntA"), ("K22444", "cntB"), ("K21579", "grdH"),
                                 ("K07811", "torA"), ("K07812", "torZ")],
}
ZH = {"butyrate_synthesis": "butyrate synthesis", "acetate_propionate_synthesis": "acetate/propionate synthesis", "ethanol_acetaldehyde_metabolism": "ethanol and acetaldehyde metabolism",
      "bile_acid_bsh_bai": "bile acid transformation (bsh/bai/HSDH)", "LPS_lipidA_lpx": "LPS lipid A synthesis (lpx)", "tryptophan_indole_metabolism": "tryptophan and indole metabolism",
      "TMA_production_cutC_cntA": "TMA production (cutC/cntA)"}

lm = pd.read_csv(K / "link_ko_module.tsv", sep="\t", header=None, names=["KO", "M"]); lm["KO"] = lm.KO.str[3:]; lm["M"] = lm.M.str[3:]
m60 = sorted(lm[lm.M == "M00060"].KO)
CUSTOM["LPS_lipidA_lpx"] = [(k, None) for k in m60] + CUSTOM["LPS_lipidA_lpx"]
rows, bad = [], []
for s, kos in CUSTOM.items():
    for k, sym in kos:
        d = DEF.get(k)
        if d is None or (sym and sym.lower() not in d.lower()):
            bad.append((s, k, sym, d))
        rows.append(dict(set=s, set_zh=ZH[s], KO=k, expected_symbol=sym or "(KEGG M00060 member)", kegg_definition=d, source=SRC[s]))
if bad:
    sys.exit(f"custom gene-set KO check failed: {bad}")
C = pd.DataFrame(rows).drop_duplicates(["set", "KO"]); C.to_csv(FD / "tables/custom_genesets_KO_list.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- KEGG pathways with BRITE classes
br = json.load(open(K / "br_ko00001.json")); pcls = {}
for A in br["children"]:
    for B in A["children"]:
        for Cc in B.get("children", []):
            m = re.match(r"(\d{5}) (.*?)(?: \[PATH:ko\d{5}\])?$", Cc["name"])
            if m and "[PATH:" in Cc["name"]:
                pcls[m.group(1)] = (A["name"].split(" ", 1)[1], B["name"].split(" ", 1)[1], m.group(2))
EXCL_A = {"Human Diseases", "Organismal Systems", "Brite Hierarchies", "Not Included in Pathway or Brite"}
lp = pd.read_csv(K / "link_ko_pathway.tsv", sep="\t", header=None, names=["KO", "P"])
lp = lp[lp.P.str.startswith("path:ko")].copy(); lp["KO"] = lp.KO.str[3:]; lp["pid"] = lp.P.str[7:]
lp = lp[lp.pid.isin(pcls)]
lp["class_A"] = lp.pid.map(lambda p: pcls[p][0]); lp["class_B"] = lp.pid.map(lambda p: pcls[p][1]); lp["set_name"] = lp.pid.map(lambda p: pcls[p][2])
lp = lp[~lp.class_A.isin(EXCL_A) & (lp.class_B != "Global and overview maps")]
P = lp.assign(collection="KEGG_pathway", set_id="ko" + lp.pid)[["collection", "set_id", "set_name", "class_A", "class_B", "KO"]]

# ---------------------------------------------------------------- KEGG modules with BRITE classes
bm = json.load(open(K / "br_ko00002.json")); mcls = {}
for A in bm["children"]:
    for B in A["children"]:
        for Cc in B.get("children", []):
            for D in Cc.get("children", []):
                m = re.match(r"(M\d{5})\s+(.*?)(?: \[PATH:.*\])?$", D["name"])
                if m:
                    mcls[m.group(1)] = (A["name"], B["name"], m.group(2))
lm = lm[lm.M.isin(mcls)].copy()
M = pd.DataFrame(dict(collection="KEGG_module", set_id=lm.M, set_name=lm.M.map(lambda x: mcls[x][2]), class_A=lm.M.map(lambda x: mcls[x][0]),
                      class_B=lm.M.map(lambda x: mcls[x][1]), KO=lm.KO))
Cs = C.assign(collection="custom_alcohol", set_id=C.set, set_name=C.set_zh, class_A="custom", class_B="custom")[["collection", "set_id", "set_name", "class_A", "class_B", "KO"]]
G = pd.concat([P, M, Cs]).drop_duplicates(["collection", "set_id", "KO"])
G.to_csv(FD / "data/genesets_long.tsv", sep="\t", index=False)
print(G.groupby("collection").set_id.nunique().to_dict(), "custom KOs", len(C))
print(C.groupby("set").KO.count().to_dict())

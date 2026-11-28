#!/usr/bin/env python3
"""B5 (user 2026-11-15): SILVA 138 (16S) <-> NCBI (Kraken2 Standard-8 2022-12-09, shotgun) crosswalk built only from
names that occur in the tables used for the merge (MERGE_PLAN section 6). Genus and phylum levels.

Rules, in order:
  placeholder   uncultured / metagenome / Incertae_Sedis / unidentified / empty / UCG-, CAG-, NK4A..-type clusters and
                other SILVA placeholder groups -> unclassified, not mapped
  exact         identical name after '_' -> ' ' normalisation
  curated       known synonyms, splits and renamings (CURATED below; one_to_many for composite SILVA names)
  composite     SILVA names joined by '-' (e.g. Escherichia-Shigella): one_to_many to every part present in NCBI
  suffix        SILVA numbered or sensu-stricto clades (Prevotella_9, Clostridium sensu stricto 1) -> base genus when
                the base genus occurs in NCBI (many_to_one; the shotgun side is not split)
  bracket       '[Genus] species group' names -> unmapped (NCBI places these species outside a genus of that name)
  unmapped      everything else; kept in its own table, never forced
Writes audit/cohort_merge/crosswalk/genus_crosswalk.tsv, phylum_crosswalk.tsv, crosswalk_summary.json.
Usage: build_genus_crosswalk.py
"""
import json, re
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); RUN = R / "RUN_Alcohol_4603_Server_20261106"; CM = RUN / "audit/cohort_merge"
OUT = CM / "crosswalk"; OUT.mkdir(exist_ok=True)
idm = pd.read_csv(CM / "merge_id_map_16S.tsv", sep="\t", dtype=str)
man = pd.read_csv(CM / "merge_input_manifest.tsv", sep="\t", dtype=str)

PLACEHOLDER_WORDS = re.compile(r"(uncultured|metagenome|incertae[_ ]sedis|unidentified|unknown|chloroplast|mitochondria)", re.I)
PLACEHOLDER_FORM = re.compile(r"(^$|^NA$|UCG-|^CAG-|NK\d[A-Z]\d+|_group$|^[A-Z]{1,4}\d|^\d|^[a-z]|aceae$|ales$|_gut_group)")


class _P:  # placeholder: SILVA cluster/placeholder names and family/order-level labels in the genus field
    @staticmethod
    def search(x):
        return PLACEHOLDER_WORDS.search(x) or PLACEHOLDER_FORM.search(x)


PLACEHOLDER = _P()
CURATED = {  # silva genus -> (ncbi genera, match_type, note)
    "Escherichia-Shigella": (["Escherichia", "Shigella"], "one_to_many", "SILVA does not separate the two genera; merge both on the shotgun side"),
    "Clostridium sensu stricto 1": (["Clostridium"], "curated_many_to_one", "SILVA clade of the type-species group"),
    "Clostridium sensu stricto 13": (["Clostridium"], "curated_many_to_one", ""),
    "Clostridium sensu stricto 18": (["Clostridium"], "curated_many_to_one", ""),
    "Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium": (["Allorhizobium", "Neorhizobium", "Pararhizobium", "Rhizobium"], "one_to_many", ""),
    "Burkholderia-Caballeronia-Paraburkholderia": (["Burkholderia", "Caballeronia", "Paraburkholderia"], "one_to_many", ""),
    "Peptoclostridium": (["Clostridioides", "Paraclostridium"], "curated_one_to_many", "SILVA 138 Peptoclostridium includes C. difficile (NCBI Clostridioides)"),
    "Absconditabacteriales (SR1)": ([], "unmapped", "order-level placeholder"),
}
PHYLUM = {  # SILVA 138 -> NCBI 2022 names seen in Kraken2 Standard-8
    "Bacteroidota": "Bacteroidota", "Firmicutes": "Firmicutes", "Proteobacteria": "Proteobacteria", "Actinobacteriota": "Actinobacteria",
    "Fusobacteriota": "Fusobacteria", "Verrucomicrobiota": "Verrucomicrobia", "Desulfobacterota": "Proteobacteria",
    "Campylobacterota": "Campylobacterota", "Spirochaetota": "Spirochaetes", "Synergistota": "Synergistetes", "Patescibacteria": "Candidatus Saccharibacteria",
    "Cyanobacteria": "Cyanobacteria", "Euryarchaeota": "Euryarchaeota", "Halobacterota": "Euryarchaeota", "Thermoplasmatota": "Candidatus Thermoplasmatota",
    "Chloroflexi": "Chloroflexi", "Acidobacteriota": "Acidobacteria", "Deinococcota": "Deinococcus-Thermus", "Elusimicrobiota": "Elusimicrobia",
    "Gemmatimonadota": "Gemmatimonadetes", "Planctomycetota": "Planctomycetes", "Bdellovibrionota": "Proteobacteria", "Myxococcota": "Proteobacteria",
    "Nitrospirota": "Nitrospirae", "Deferribacterota": "Deferribacteres", "Armatimonadota": "Armatimonadetes", "Chlamydiae": "Chlamydiae",
    "Crenarchaeota": "Crenarchaeota", "Thermotogota": "Thermotogae", "Dependentiae": "Candidatus Dependentiae",
}


def norm(x):
    return str(x).replace("_", " ").strip()


def lineage_rank(t, p):
    for part in str(t).split(";"):
        part = part.strip()
        if part.startswith(p + "__"):
            return part[3:]
    return ""


# ---- names that occur: 16S v6 (main) and v5 (sensitivity), mapped runs only, count > 0
s16 = {}
for ver, tcol in (("v6", "v6_table"), ("v5", "v5_table")):
    for tbl, g in idm.groupby(tcol):
        tbl = Path(tbl); tax = tbl.parent.parent / "05_taxonomy/taxonomy.tsv"
        if not tbl.exists() or not tax.exists():
            continue
        t = pd.read_csv(tbl, sep="\t", skiprows=1, index_col=0)
        t = t[[c for c in set(g.run) if c in t.columns]]
        if t.empty:
            continue
        ab = t.sum(axis=1); ab = ab[ab > 0]
        tx = pd.read_csv(tax, sep="\t", index_col=0).Taxon
        for fid, n in ab.items():
            lin = tx.get(fid, "")
            for rank in ("g", "p"):
                nm = norm(lineage_rank(lin, rank))
                k = (rank, nm)
                e = s16.setdefault(k, {"reads_v6": 0, "reads_v5": 0, "studies": set()})
                e[f"reads_{ver}"] += float(n); e["studies"].add(g.Study.iloc[0])
# ---- shotgun NCBI names
ncbi = {"g": {}, "p": {}}
for s in man[(man.assay == "shotgun") & (man.data_type == "taxonomy_bracken_genus_counts")].study.unique():
    for rank, lvl in (("g", "genus"), ("p", "phylum")):
        cnt = pd.read_csv(R / s / f"04_export/{lvl}-feature-table.tsv", sep="\t", index_col=0).sum(axis=1)
        tax = pd.read_csv(R / s / f"05_taxonomy/{lvl}-taxonomy.tsv", sep="\t", index_col=0).Taxon
        for tid, n in cnt[cnt > 0].items():
            nm = norm(lineage_rank(tax.get(tid, ""), rank))
            e = ncbi[rank].setdefault(nm, {"taxids": set(), "reads": 0, "studies": set()})
            e["taxids"].add(str(tid).replace("taxid_", "")); e["reads"] += float(n); e["studies"].add(s)

# genera present in the Kraken2 database (inspect.txt, rank G): distinguishes "absent from the database" from "not detected"
KDB = {}
for line in open("${DB_ROOT}/inspect.txt"):
    p_ = line.rstrip("\n").split("\t")
    if len(p_) >= 6 and p_[3] == "G":
        KDB[norm(p_[5])] = p_[4]
rows = []
for (rank, nm), e in sorted(s16.items(), key=lambda x: -x[1]["reads_v6"]):
    if rank != "g":
        continue
    N = ncbi["g"]
    targets, mt, note = [], "unmapped", ""
    if nm in CURATED:
        targets, mt, note = CURATED[nm]
        targets = [t for t in targets if t in N] if mt != "unmapped" else []
        if not targets and mt != "unmapped":
            mt, note = "unmapped", note + "; curated target not present in the shotgun tables"
    elif nm.startswith("["):
        mt, note = "unmapped_bracket_group", "bracketed SILVA group; NCBI places these species outside a genus of that name (manual review)"
    elif PLACEHOLDER.search(nm.replace(" ", "_")) and nm not in N:
        mt, note = "unclassified_placeholder", "SILVA placeholder/cluster name; not mapped"
    elif nm in N:
        targets, mt = [nm], "exact"
    elif "-" in nm and all(p in N for p in nm.split("-") if p):
        targets, mt, note = [p for p in nm.split("-") if p], "one_to_many", "composite SILVA name"
    else:
        base = re.sub(r"(\s+sensu stricto\s*\d*|\s+\d+)$", "", nm)
        if base != nm and base in N:
            targets, mt, note = [base], "suffix_many_to_one", f"SILVA clade '{nm}' -> NCBI genus {base}"
        elif nm.startswith("Candidatus ") and nm[11:] in N:
            targets, mt = [nm[11:]], "candidatus_prefix"
        elif ("Candidatus " + nm) in N:
            targets, mt = ["Candidatus " + nm], "candidatus_prefix"
        else:
            mt = "unmapped"
            note = (f"genus in the Kraken2 database (taxid {KDB[nm]}) but not detected in any shotgun table" if nm in KDB
                    else "genus absent from the Kraken2 Standard-8 database (capped 8 GB index); cannot be detected by shotgun")
    rows.append(dict(silva_genus=nm, ncbi_genus=";".join(targets), ncbi_taxid=";".join(sorted({t for g in targets for t in ncbi["g"][g]["taxids"]})),
                     match_type=mt, curated_by="rule" if nm not in CURATED else "curated_list_20261115", note=note,
                     reads_16S_v6=int(e["reads_v6"]), reads_16S_v5=int(e["reads_v5"]), n_16S_studies=len(e["studies"]),
                     shotgun_reads=int(sum(ncbi["g"][g]["reads"] for g in targets)) if targets else 0))
gx = pd.DataFrame(rows)
gx.to_csv(OUT / "genus_crosswalk.tsv", sep="\t", index=False)
prow = []
for (rank, nm), e in sorted(s16.items(), key=lambda x: -x[1]["reads_v6"]):
    if rank != "p":
        continue
    tgt = PHYLUM.get(nm, nm if nm in ncbi["p"] else "")
    tgt = tgt if tgt in ncbi["p"] else ""
    prow.append(dict(silva_phylum=nm, ncbi_phylum=tgt, match_type=("exact" if tgt == nm else "curated" if tgt else "unmapped"),
                     note="SILVA 138 splits Proteobacteria (Desulfobacterota, Bdellovibrionota, Myxococcota); merged into NCBI Proteobacteria" if nm in ("Desulfobacterota", "Bdellovibrionota", "Myxococcota") else "",
                     reads_16S_v6=int(e["reads_v6"]), ncbi_taxid=";".join(sorted(ncbi["p"][tgt]["taxids"])) if tgt else ""))
pd.DataFrame(prow).to_csv(OUT / "phylum_crosswalk.tsv", sep="\t", index=False)
tot = gx.reads_16S_v6.sum()
summ = {"genus_names_16S": len(gx), "by_match_type": gx.match_type.value_counts().to_dict(),
        "16S_v6_reads_fraction_mapped": round(gx[gx.ncbi_genus != ""].reads_16S_v6.sum() / tot, 4),
        "16S_v6_reads_fraction_placeholder": round(gx[gx.match_type == "unclassified_placeholder"].reads_16S_v6.sum() / tot, 4),
        "16S_v6_reads_fraction_unmapped": round(gx[gx.match_type == "unmapped"].reads_16S_v6.sum() / tot, 4),
        "top_unmapped_by_reads": gx[gx.match_type == "unmapped"].head(25)[["silva_genus", "reads_16S_v6", "note"]].to_dict("records"),
        "ncbi_genera_in_shotgun": len(ncbi["g"]), "kraken_db_genera": len(KDB),
        "unmapped_absent_from_db": int(gx.note.str.startswith("genus absent").sum())}
(OUT / "crosswalk_summary.json").write_text(json.dumps(summ, indent=1))
print(json.dumps({k: v for k, v in summ.items() if k != "top_unmapped_by_reads"}, indent=1))
print(gx[gx.match_type == "unmapped"].head(25)[["silva_genus", "reads_16S_v6", "n_16S_studies"]].to_string())

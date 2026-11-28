#!/usr/bin/env python3
"""Harmonise MetaPhlAn 4 (mpa_vJun23) high-level names to the Bracken / Kraken2 Standard-8 2022-12-09 (NCBI) naming
(user 2026-11-16). vJun23 places a few clades under p__Bacillota while all others are under p__Firmicutes, which splits
one phylum (and the classes / orders / families / genera below it) into two rows.

Name map (only synonyms actually present; derived from the data, see crosswalk/metaphlan4_to_bracken_name_map.tsv):
  phylum  Bacillota -> Firmicutes   (Bracken phylum taxid 1239 is named 'Firmicutes')
Other MetaPhlAn names absent from the Bracken tables (Candidatus_Melainabacteria, Lentisphaerae, eukaryotic phyla) are
not old/new synonyms of a Bracken name and are kept.

Steps: move gut_shotgun/metaphlan4/ to gut_shotgun/_archive_metaphlan4_before_name_harmonization_<date>/, rename the
lineage of every row at every level (kingdom..SGB), sum rows that become identical, write the tables and TSS again,
update MERGE_LOG.json (tables + metaphlan4_name_harmonization) and write the name map with affected rows / samples /
abundance. Usage: metaphlan_harmonize_names.py MERGE_DIR
"""
import json, shutil, sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(sys.argv[1]); MP = OUT / "gut_shotgun/metaphlan4"
ARCH = OUT / f"gut_shotgun/_archive_metaphlan4_before_name_harmonization_{datetime.now(timezone.utc):%Y%m%d}"
LEVELS = ["kingdom", "phylum", "class", "order", "family", "genus", "species", "SGB"]
MAP = [("phylum", "p__Bacillota", "p__Firmicutes", "Bracken (NCBI 2022-12-09) phylum taxid 1239 is 'Firmicutes'; vJun23 uses 'Bacillota' for a few clades")]
assert not ARCH.exists(), ARCH
bracken_phyla = set(pd.read_csv(OUT / "gut_shotgun/bracken/phylum_taxonomy.tsv", sep="\t").phylum)
for _, old, new, _ in MAP:
    assert new.split("__", 1)[1] in bracken_phyla and old.split("__", 1)[1] not in bracken_phyla, (old, new)


def rename(lineage):
    parts = lineage.split("|")
    for lv, old, new, _ in MAP:
        i = {"phylum": 1, "class": 2, "order": 3}[lv]
        if len(parts) > i and parts[i] == old:
            parts[i] = new
    return "|".join(parts)


shutil.move(str(MP), str(ARCH)); MP.mkdir()
LOG = json.loads((OUT / "MERGE_LOG.json").read_text())
info = {}; maprows = []
for lv in LEVELS:
    rel = f"gut_shotgun/metaphlan4/{lv}_relab_percent.tsv"
    t = pd.read_csv(ARCH / f"{lv}_relab_percent.tsv", sep="\t", index_col=0)
    new_ids = t.index.map(rename)
    changed = t.index[new_ids != t.index]
    n = t.groupby(new_ids).sum(); n = n[sorted(n.columns)].sort_index(); n.index.name = "feature_id"
    n.to_csv(MP / f"{lv}_relab_percent.tsv", sep="\t")
    tot = n.sum(); (n / tot).to_csv(MP / f"{lv}_relab_percent_TSS.tsv", sep="\t", float_format="%.10g")
    merged_into_existing = sorted(set(new_ids[new_ids != t.index]) & set(t.index))
    for old in changed:
        maprows.append(dict(level=lv, metaphlan4_feature_id=old, harmonised_feature_id=rename(old),
                            merged_with_existing_row=rename(old) in set(t.index), n_samples=int((t.loc[old] > 0).sum()),
                            pct_sum_over_samples=round(float(t.loc[old].sum()), 4), pct_max=round(float(t.loc[old].max()), 4)))
    info[lv] = {"rows_before": int(len(t)), "rows_after": int(len(n)), "rows_renamed": int(len(changed)), "rows_merged_into_existing": len(merged_into_existing),
                "column_sum_min": round(float(tot.min()), 5), "column_sum_max": round(float(tot.max()), 5)}
    for e in LOG["tables"]:
        if e["table"] == rel:
            e["n_features"] = int(len(n)); e["note"] += "; high-level names harmonised to Bracken/NCBI (Bacillota -> Firmicutes)"
    print(lv, info[lv])
mp = pd.DataFrame(maprows)
(OUT / "crosswalk").mkdir(exist_ok=True)
pd.DataFrame([dict(level=lv, metaphlan4_name=o.split("__", 1)[1], harmonised_name=nw.split("__", 1)[1], basis=b) for lv, o, nw, b in MAP]).to_csv(
    OUT / "crosswalk/metaphlan4_to_bracken_name_map.tsv", sep="\t", index=False)
mp.to_csv(OUT / "crosswalk/metaphlan4_name_harmonization_affected_rows.tsv", sep="\t", index=False)
LOG["metaphlan4_name_harmonization"] = {"utc": datetime.now(timezone.utc).isoformat(), "map": [m[:3] for m in MAP], "archive": str(ARCH.relative_to(OUT)),
                                        "by_level": info, "script": str(Path(__file__).resolve())}
(OUT / "MERGE_LOG.json").write_text(json.dumps(LOG, indent=1))
print(mp.to_string(index=False))

#!/usr/bin/env python3
"""Add MetaPhlAn 4 (mpa_vJun23_CHOCOPhlAnSGB_202307) taxonomic profiles to an existing cohort merge directory
(user 2026-11-16): second shotgun taxonomy set for sensitivity analyses.

Source: Results/<Study>/06_humann/merged/<Study>_metaphlan_merged.tsv (manifest data_type taxonomy_metaphlan4, sha256
checked). MetaPhlAn ran inside HUMAnN on the same 10M-read subsample of host-depleted reads (fewer reads kept unchanged).
Per stratum (gut_shotgun) and level (kingdom, phylum, class, order, family, genus, species, SGB): species and SGB rows
as reported; kingdom..genus rebuilt by summing species rows over the lineage prefix (vJun23 omits some intermediate
rows; check in MERGE_LOG.json), feature_id = full clade name (k__..|p__..|...), columns = roster sample_id (suffix
_metaphlan_bugs_list removed), values = MetaPhlAn relative abundance (%) as produced; TSS version renormalised to 1
per sample within the level. Samples: unified-route shotgun samples with HUMAnN output (MetaPhlAn is part of it).
Writes <merge>/gut_shotgun/metaphlan4/<level>_relab_percent.tsv (+ _TSS.tsv) and appends to MERGE_LOG.json.
Existing files are never overwritten.
Usage: metaphlan_merge.py MERGE_DIR
"""
import hashlib, json, sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(sys.argv[1]); MD = OUT / "metadata"
LEVELS = [("kingdom", "k"), ("phylum", "p"), ("class", "c"), ("order", "o"), ("family", "f"), ("genus", "g"), ("species", "s"), ("SGB", "t")]
meta = pd.read_csv(MD / "cohort_metadata_final.tsv", sep="\t", dtype=str).set_index("sample_id")
meta["stratum"] = meta.body + "_" + meta.assay
man = pd.read_csv(MD / "merge_input_manifest.tsv", sep="\t", dtype=str)
LOG = json.loads((OUT / "MERGE_LOG.json").read_text())
assert not any("metaphlan4" in t["table"] for t in LOG["tables"]), "MetaPhlAn tables already in MERGE_LOG.json"
sh = meta[(meta.route == "unified") & (meta.assay == "shotgun") & (meta.unified_function_available == "yes")]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


parts, version = [], set()
for study, g in sh.groupby("Study"):
    r = man[(man.dataset == study) & (man.data_type == "taxonomy_metaphlan4")].iloc[0]
    assert r.status == "ready"; p = Path(r.source_path)
    assert sha256(p) == r.sha256, f"sha256 mismatch {p}"
    LOG["sources"].append({"dataset": study, "data_type": "taxonomy_metaphlan4", "path": str(p), "sha256": r.sha256})
    with open(p) as f:
        first = f.readline().strip()
    version.add(first.lstrip("#"))
    t = pd.read_csv(p, sep="\t", comment=None, skiprows=1, index_col=0)
    t.columns = [c.removesuffix("_metaphlan_bugs_list") for c in t.columns]
    assert not t.columns.duplicated().any() and not t.index.duplicated().any(), p
    miss = set(g.index) - set(t.columns); assert not miss, (study, sorted(miss)[:3])
    parts.append(t[sorted(g.index)])
assert version == {"mpa_vJun23_CHOCOPhlAnSGB_202307"}, version
allt = pd.concat(parts, axis=1).fillna(0)
last = allt.index.map(lambda c: c.split("|")[-1].split("__", 1)[0])
# mpa_vJun23 output omits some intermediate-rank rows (e.g. k__Bacteria|p__Firmicutes|c__Clostridia absent while its
# species sum to 91%), so kingdom..genus are rebuilt by summing the species rows (s__, which sum to 100% per sample)
# over the lineage prefix; species and SGB rows are used as reported. Rows reported by MetaPhlAn are compared with the
# rebuilt values (MERGE_LOG.json: metaphlan4_rebuild_check).
spp = allt.loc[last == "s"]
chk = {}


def level_table(lv, pre, i):
    if pre in ("s", "t"):
        return allt.loc[last == pre]
    d = spp.groupby(spp.index.map(lambda c: "|".join(c.split("|")[:i + 1]))).sum()
    rep = allt.loc[last == pre]; both = d.index.intersection(rep.index)
    diff = (d.loc[both] - rep.loc[both]).abs()
    chk[lv] = {"rebuilt_rows": int(len(d)), "reported_rows": int(len(rep)), "rows_in_both": int(len(both)),
               "reported_rows_missing_from_rebuild_with_nonzero": int(((rep.loc[rep.index.difference(d.index)]) > 0).any(axis=1).sum()),
               "max_abs_diff_percent_in_both": round(float(diff.values.max()), 5) if len(both) else None,
               "cells_diff_gt_0.01_percent": int((diff.values > 0.01).sum()),
               "sample_level_cells_where_reported_row_missing_but_rebuilt_gt0": int(((d.loc[d.index.difference(rep.index)] > 0).values.sum()
                                                                                   + ((d.loc[both] > 0) & (rep.loc[both] == 0)).values.sum()))}
    return d


for st in sorted(sh.stratum.unique()):
    for i, (lv, pre) in enumerate(LEVELS):
        lt = level_table(lv, pre, i)
        df = lt[[c for c in lt.columns if meta.loc[c, "stratum"] == st]]
        df = df.loc[(df != 0).any(axis=1)].sort_index(); df = df[sorted(df.columns)]; df.index.name = "feature_id"
        rel = f"{st}/metaphlan4/{lv}_relab_percent.tsv"; p = OUT / rel; p.parent.mkdir(parents=True, exist_ok=True)
        assert not p.exists(), p
        df.to_csv(p, sep="\t")
        tot = df.sum(); tss = (df / tot.replace(0, np.nan)).fillna(0)   # samples without any clade at this level: all 0
        tss.to_csv(p.with_name(p.name.replace(".tsv", "_TSS.tsv")), sep="\t", float_format="%.10g")
        LOG["tables"].append({"table": rel, "tss_table": rel.replace(".tsv", "_TSS.tsv"), "kind": "metaphlan4_relab_percent", "n_features": df.shape[0],
                              "n_samples": df.shape[1], "integer_counts": False, "zero_total_samples": list(tot.index[tot == 0]),
                              "note": "MetaPhlAn 4 mpa_vJun23 relative abundance (%) on the 10M-read subsample; " + ("as reported" if pre in ("s", "t") else "rebuilt as the sum of species rows (vJun23 omits some intermediate rows)") + "; TSS renormalised within the level"})
        print(f"{rel}: {df.shape[0]} features x {df.shape[1]} samples; zero-total samples {int((tot == 0).sum())}; column sums {tot[tot > 0].min():.2f}-{tot.max():.2f}")
LOG["metaphlan4_rebuild_check"] = chk
print(json.dumps(chk, indent=1))
LOG["metaphlan4_added_utc"] = datetime.now(timezone.utc).isoformat()
LOG["metaphlan4_script"] = str(Path(__file__).resolve()); LOG["metaphlan4_script_sha256"] = sha256(Path(__file__).resolve())
(OUT / "MERGE_LOG.json").write_text(json.dumps(LOG, indent=1))

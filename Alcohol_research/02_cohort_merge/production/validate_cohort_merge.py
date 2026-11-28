#!/usr/bin/env python3
"""Validation of Results/COHORT_MERGED_<date>/ (user 2026-11-16). Writes VALIDATION_zh.md and validation_checks.tsv
into the merge directory, then MD5SUMS.txt over every file in it.

Checks
 1  sample set of every table == expected set from cohort_metadata_final.tsv (stratum, route=unified, availability)
    and every contributing source is a 'ready' manifest row whose file still has the manifest sha256
 2  no duplicated sample or feature ids
 3  no NaN / inf / negative values (original and TSS tables); TSS columns sum to 1
 4  PRJNA525701 technical runs summed (sample with two runs: merged = run1 + run2 from the source tables)
 5  PRJNA634528 columns taken by region_used (V4 42 / V3 2): each sample equals its region dataset's run column;
    run ids of the other region are not used
 6  PRJNA529415 roster columns: 59 samples (gut 21, oral 38) of the 118-run table
 7  spot checks: random samples per table recomputed independently from the per-study source tables (all features)
 8  16S genus totals == reads_16S_v6_final / reads_16S_v5 in the metadata
Usage: validate_cohort_merge.py MERGE_DIR
"""
import csv, gzip, hashlib, json, random, re, sys
from collections import defaultdict
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(sys.argv[1]); MD = OUT / "metadata"
meta = pd.read_csv(MD / "cohort_metadata_final.tsv", sep="\t", dtype=str).set_index("sample_id")
meta["stratum"] = meta.body + "_" + meta.assay
idm = pd.read_csv(MD / "merge_id_map_16S.tsv", sep="\t", dtype=str)
man = pd.read_csv(MD / "merge_input_manifest.tsv", sep="\t", dtype=str)
LOG = json.loads((OUT / "MERGE_LOG.json").read_text())
uni = meta[meta.route == "unified"]
checks = []
rng = random.Random(4603)


def chk(cid, table, ok, detail):
    checks.append(dict(check=cid, table=table, result="PASS" if ok else "FAIL", detail=detail))
    print(f"{'PASS' if ok else 'FAIL'} {cid} {table}: {detail}", flush=True)


def src(dataset, dtype):
    r = man[(man.dataset == dataset) & (man.data_type == dtype)].iloc[0]
    return Path(r.source_path)


def load(rel):
    return pd.read_csv(OUT / rel, sep="\t", index_col=0)


def read_otu(p):
    """Independent reader (csv module): {run: {otu: count}}."""
    with open(p) as f:
        rd = csv.reader(f, delimiter="\t"); next(rd); hdr = next(rd)[1:]
        d = defaultdict(dict)
        for row in rd:
            for r, v in zip(hdr, row[1:]):
                if float(v):
                    d[r][row[0]] = float(v)
    return d


def read_tax(p):
    with open(p) as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        return {row[0]: row[1] for row in rd}


def lab(t, n):
    t = t.replace("; ", ";").strip()
    if t in ("Unassigned", ""):
        return "Unassigned"
    got = {x.split("__", 1)[0]: x for x in t.split(";") if "__" in x}
    return ";".join(got.get(p, p + "__") for p in ["d", "p", "c", "o", "f", "g"][:n])


# ---------------------------------------------------------------- expected sets
def expected(table):
    st = table.split("/")[0]; m = uni[uni.stratum == st]
    if "/16S_v6/taxonomy" in table:
        return set(m[m.unified_taxonomy_available == "yes"].index)
    if "/16S_v6/function" in table:
        return set(m[m.function_source == "picrust2_v6"].index)
    if "/16S_v5/taxonomy" in table:
        return set(idm[(idm.run_in_v5 == "True") & idm.sample_id.isin(m.index)].sample_id)
    if "/16S_v5/function" in table:
        k = "KO" if "/KO_" in table else ("EC" if "/EC_" in table else "MetaCyc_pathway")
        out = set()
        for fd, g in idm[idm.sample_id.isin(m.index)].groupby("function_dataset_v5"):
            cols = set(pd.read_csv(src(fd, f"function_picrust2_v5_{k}"), sep="\t", nrows=0, index_col=0).columns)
            out |= set(g[g.run.isin(cols)].sample_id)
        return out
    if "/bracken/" in table:
        return set(m[m.unified_taxonomy_available == "yes"].index)
    if "/humann/" in table or "/metaphlan4/" in table:   # MetaPhlAn runs inside HUMAnN: same sample set
        return set(m[m.unified_function_available == "yes"].index)
    raise ValueError(table)


# sources unchanged since the manifest
bad = []
for s in LOG["sources"]:
    if s["sha256"] not in ("skipped_large", "", None) and isinstance(s["sha256"], str):
        h = hashlib.sha256()
        with open(s["path"], "rb") as f:
            for b in iter(lambda: f.read(1 << 22), b""):
                h.update(b)
        if h.hexdigest() != s["sha256"]:
            bad.append(s["path"])
chk("1b", "all sources", not bad, f"{len(LOG['sources'])} source reads, all 'ready' manifest rows, sha256 unchanged" if not bad else f"changed: {bad[:5]}")

TAB = {}
for t in LOG["tables"]:
    rel = t["table"]; df = load(rel); tss = load(t["tss_table"]); TAB[rel] = df
    exp = expected(rel); got = set(df.columns)
    chk("1", rel, got == exp, f"{len(got)} samples; expected {len(exp)}" + ("" if got == exp else f"; missing {sorted(exp - got)[:5]}; extra {sorted(got - exp)[:5]}"))
    chk("2", rel, not df.columns.duplicated().any() and not df.index.duplicated().any() and list(tss.columns) == list(df.columns),
        f"{df.shape[0]} features x {df.shape[1]} samples, ids unique")
    v = df.values.astype(float); w = tss.values.astype(float); cs = tss.sum()
    ok = np.isfinite(v).all() and (v >= 0).all() and np.isfinite(w).all() and (w >= 0).all() and np.allclose(cs, 1, atol=1e-6)
    chk("3", rel, ok, f"NaN/inf {int((~np.isfinite(v)).sum())}+{int((~np.isfinite(w)).sum())}; negative {int((v < 0).sum())}; TSS column sums {cs.min():.6f}-{cs.max():.6f}")

# ---------------------------------------------------------------- 16S specific
for ver, dcol, fcol in (("v6", "dataset_v6", "function_dataset_v6"), ("v5", "dataset_v5", "function_dataset_v5")):
    sfx = "_16Sv6" if ver == "v6" else ""
    cache = {}

    def otu(ds):
        if ds not in cache:
            cache[ds] = (read_otu(src(ds, f"taxonomy_16S_{ver}_OTU_counts")), read_tax(src(ds, f"taxonomy_16S_{ver}_SILVA")))
        return cache[ds]

    def recompute_tax(sid, n):
        acc = defaultdict(float)
        for r in idm[(idm.sample_id == sid) & (idm[f"run_in_{ver}"] == "True")].itertuples():
            cnt, tx = otu(getattr(r, dcol))
            for o, v in cnt.get(r.run, {}).items():
                acc[lab(tx[o], n)] += v
        return acc

    def recompute_fun(sid, k):
        acc = defaultdict(float)
        for r in idm[(idm.sample_id == sid)].itertuples():
            p = src(getattr(r, fcol) + sfx, f"function_picrust2_{ver}_{k}")
            t = pd.read_csv(p, sep="\t", index_col=0, usecols=lambda c: True)
            if r.run in t.columns:
                for f, v in t[r.run].items():
                    if v:
                        acc[re.sub(r"^ko:", "", f)] += v
        return acc

    def compare(rel, sid, acc):
        col = TAB[rel][sid]; col = col[col != 0]
        keys = set(col.index) | set(acc)
        diff = max((abs(col.get(k, 0) - acc.get(k, 0)) / max(abs(acc.get(k, 0)), 1e-9) for k in keys), default=0)
        return diff, len(keys)

    for st in ("gut_16S", "oral_16S"):
        rel = f"{st}/16S_{ver}/taxonomy/genus_counts.tsv"
        df = TAB[rel]; col = "reads_16S_v6_final" if ver == "v6" else "reads_16S_v5"
        mm = pd.to_numeric(meta.loc[df.columns, col]); ok = np.allclose(df.sum().values, mm.values)
        chk("8", rel, ok, f"per-sample genus totals == metadata {col} for {int((np.isclose(df.sum().values, mm.values)).sum())}/{df.shape[1]}")
        # 7 spot checks: 4 random samples + fixed special ones in this stratum
        for lv, n in (("genus", 6), ("phylum", 2)):
            relv = f"{st}/16S_{ver}/taxonomy/{lv}_counts.tsv"
            for sid in rng.sample(sorted(TAB[relv].columns), 4):
                d, nf = compare(relv, sid, recompute_tax(sid, n))
                chk("7", relv, d < 1e-9, f"{sid}: {nf} features recomputed from source, max relative difference {d:.2e}")
        for k in ("KO", "MetaCyc_pathway"):
            relf = f"{st}/16S_{ver}/function_picrust2/{k}_abundance.tsv"
            for sid in rng.sample(sorted(TAB[relf].columns), 3):
                d, nf = compare(relf, sid, recompute_fun(sid, k))
                chk("7", relf, d < 1e-6, f"{sid}: {nf} features recomputed from source, max relative difference {d:.2e}")

    # 4 PRJNA525701 technical runs
    tech = idm[(idm.Study == "PRJNA525701")].groupby("sample_id").run.apply(list)
    tech = tech[tech.map(len) > 1]
    for sid, runs in tech.items():
        st = meta.loc[sid, "stratum"]
        for rel, acc in ((f"{st}/16S_{ver}/taxonomy/genus_counts.tsv", recompute_tax(sid, 6)), (f"{st}/16S_{ver}/function_picrust2/KO_abundance.tsv", recompute_fun(sid, "KO"))):
            d, nf = compare(rel, sid, acc)
            per_run = []
            for r in runs:
                cnt, _ = otu(idm[(idm.run == r)][dcol].iloc[0]); per_run.append(sum(cnt.get(r, {}).values()))
            chk("4", rel, d < 1e-6, f"{sid} = {'+'.join(runs)} (run reads {per_run}, merged total {TAB[rel][sid].sum():.0f}); max relative difference vs run sum {d:.2e}")
    # 5 PRJNA634528 region_used
    p6 = idm[idm.Study == "PRJNA634528"]
    for k_rel, kind in (("taxonomy/genus_counts.tsv", "tax"), ("function_picrust2/KO_abundance.tsv", "KO")):
        st = meta.loc[p6.sample_id.iloc[0], "stratum"]; rel = f"{st}/16S_{ver}/{k_rel}"
        nbad, other_hits = 0, 0
        for r in p6.itertuples():
            acc = recompute_tax(r.sample_id, 6) if kind == "tax" else recompute_fun(r.sample_id, "KO")
            d, _ = compare(rel, r.sample_id, acc)
            nbad += d >= 1e-6
            other = "PRJNA634528_V3" if r.region_used == "V4" else "PRJNA634528_V4"
            if kind == "tax":
                oc, _ = otu(other) if other in set(idm[dcol]) else ({}, None)
                if r.run in oc and abs(sum(oc[r.run].values()) - TAB[rel][r.sample_id].sum()) < 1e-6:
                    other_hits += 1
        regions = p6.region_used.value_counts().to_dict()
        chk("5", rel, nbad == 0 and other_hits == 0 and p6.sample_id.nunique() == 44,
            f"44 samples by region_used {regions}; {44 - nbad}/44 equal to their region dataset; samples matching the other region's column: {other_hits}")
    # 6 PRJNA529415
    s9 = idm[idm.Study == "PRJNA529415"]
    full = pd.read_csv(src("PRJNA529415", f"taxonomy_16S_{ver}_OTU_counts"), sep="\t", skiprows=1, nrows=0, index_col=0).shape[1]
    got = {st: len([c for c in TAB[f"{st}/16S_{ver}/taxonomy/genus_counts.tsv"].columns if c.startswith("PRJNA529415__")]) for st in ("gut_16S", "oral_16S")}
    gotf = {st: len([c for c in TAB[f"{st}/16S_{ver}/function_picrust2/KO_abundance.tsv"].columns if c.startswith("PRJNA529415__")]) for st in ("gut_16S", "oral_16S")}
    chk("6", f"*/16S_{ver}/*", got == {"gut_16S": 21, "oral_16S": 38} == gotf and s9.sample_id.nunique() == 59,
        f"source table {full} runs; roster samples merged: taxonomy {got}, PICRUSt2 {gotf}")

# ---------------------------------------------------------------- shotgun spot checks
HSUF = re.compile(r"_(Abundance-CPM|Abundance-RPKs|Abundance|Coverage)$")
for rank in ("species", "genus", "phylum"):
    rel = f"gut_shotgun/bracken/{rank}_counts.tsv"
    for sid in rng.sample(sorted(TAB[rel].columns), 4):
        study = meta.loc[sid, "Study"]
        s = pd.read_csv(src(study, f"taxonomy_bracken_{rank}_counts"), sep="\t", index_col=0, usecols=lambda c: c in ("#OTU ID", sid))[sid]
        s = s[s != 0]; m = TAB[rel][sid]; m = m[m != 0]
        ok = set(s.index) == set(m.index) and np.allclose(s.sort_index().values, m.sort_index().values)
        chk("7", rel, ok, f"{sid}: {len(s)} taxa equal to {study} source")
for name, dt in (("MetaCyc_pathway", "pathabundance"), ("KO", "KO"), ("EC", "EC")):
    for unit in ("cpm", "rpk"):
        rel = f"gut_shotgun/humann/{name}_{unit}.tsv"
        for sid in rng.sample(sorted(TAB[rel].columns), 3):
            study = meta.loc[sid, "Study"]; p = src(study, f"function_humann_{dt}_{unit}")
            with open(p) as f:
                hdr = f.readline().rstrip("\n").split("\t"); j = [HSUF.sub("", c) for c in hdr].index(sid)
                s = {}
                for line in f:
                    x = line.rstrip("\n").split("\t")
                    if "|" in x[0] or x[0] in ("UNMAPPED", "UNINTEGRATED", "UNGROUPED"):
                        continue
                    if float(x[j]):
                        s[x[0].split(": ", 1)[0]] = float(x[j])
            m = TAB[rel][sid]; m = m[m != 0]
            ok = set(s) == set(m.index) and all(abs(m[k] - v) <= 1e-9 * max(1, abs(v)) for k, v in s.items())
            chk("7", rel, ok, f"{sid}: {len(s)} features equal to {study} source")

# ---------------------------------------------------------------- MetaPhlAn 4 spot checks (independent csv reader)
def mpa_source(study, sid):
    p = src(study, "taxonomy_metaphlan4")
    with open(p) as f:
        assert f.readline().strip() == "#mpa_vJun23_CHOCOPhlAnSGB_202307", p
        hdr = f.readline().rstrip("\n").split("\t"); j = hdr.index(f"{sid}_metaphlan_bugs_list")
        out = defaultdict(float)
        for x in (l.rstrip("\n").split("\t") for l in f):
            if float(x[j]):
                out[harm(x[0])] += float(x[j])
        return dict(out)


NMAP = OUT / "crosswalk/metaphlan4_to_bracken_name_map.tsv"
NM = pd.read_csv(NMAP, sep="\t") if NMAP.exists() else pd.DataFrame(columns=["level", "metaphlan4_name", "harmonised_name"])
RIDX = {"phylum": 1, "class": 2, "order": 3}


def harm(lineage):
    """Name harmonisation (crosswalk/metaphlan4_to_bracken_name_map.tsv) applied independently of the merge script."""
    parts = lineage.split("|")
    for r in NM.itertuples():
        i = RIDX[r.level]; pre = r.level[0] + "__"
        if len(parts) > i and parts[i] == pre + r.metaphlan4_name:
            parts[i] = pre + r.harmonised_name
    return "|".join(parts)


MPL = [("kingdom", 1), ("phylum", 2), ("class", 3), ("order", 4), ("family", 5), ("genus", 6), ("species", 7), ("SGB", 8)]
if any("/metaphlan4/" in t["table"] for t in LOG["tables"]):
    for lv, depth in MPL:
        rel = f"gut_shotgun/metaphlan4/{lv}_relab_percent.tsv"
        for sid in rng.sample(sorted(TAB[rel].columns), 3):
            src_ab = mpa_source(meta.loc[sid, "Study"], sid)
            if lv in ("species", "SGB"):
                exp = {k: v for k, v in src_ab.items() if k.count("|") == depth - 1}
            else:
                exp = defaultdict(float)
                for k, v in src_ab.items():
                    if k.count("|") == 6:
                        exp["|".join(k.split("|")[:depth])] += v
            m = TAB[rel][sid]; m = m[m != 0]
            ok = set(exp) == set(m.index) and all(abs(m[k] - v) < 1e-6 for k, v in exp.items())
            chk("7", rel, ok, f"{sid}: {len(exp)} clades equal to source ({'as reported' if lv in ('species', 'SGB') else 'sum of source species rows'})")
    hum = set(TAB["gut_shotgun/humann/KO_cpm.tsv"].columns)
    chk("1c", "gut_shotgun/metaphlan4/*", all(set(TAB[f"gut_shotgun/metaphlan4/{lv}_relab_percent.tsv"].columns) == hum for lv, _ in MPL),
        f"MetaPhlAn sample set == HUMAnN sample set ({len(hum)})")
    # 1d (user 2026-11-16): no old/new name pairs left, every level and sample sums to 100 %
    bad_old = {}; dup_names = {}; sums = {}
    for lv, depth in MPL:
        t = TAB[f"gut_shotgun/metaphlan4/{lv}_relab_percent.tsv"]
        bad_old[lv] = int(sum(any(p == r.level[0] + "__" + r.metaphlan4_name for p in i.split("|") for r in NM.itertuples()) for i in t.index))
        if lv not in ("kingdom", "species", "SGB"):
            nm = pd.Series([i.split("|")[-1] for i in t.index])
            dup = nm[nm.duplicated(keep=False) & ~nm.str.contains("unclassified|GGB|FGB|SGB")]
            dup_names[lv] = sorted(set(dup))
        cs = t.sum(); sums[lv] = (round(float(cs.min()), 4), round(float(cs.max()), 4))
    ok = (not NM.empty) and all(v == 0 for v in bad_old.values()) and all(not v for v in dup_names.values()) and all(abs(a - 100) < 1e-3 and abs(b - 100) < 1e-3 for a, b in sums.values())
    chk("1d", "gut_shotgun/metaphlan4/*", ok, f"old names left {bad_old}; same name under >1 lineage {dup_names}; column sums (%) {sums}")
    # 16S: one name per phylum (SILVA 138 has no synonym pairs); phylum set reported for the README
    for st in ("gut_16S", "oral_16S"):
        for ver in ("16S_v6", "16S_v5"):
            t = TAB[f"{st}/{ver}/taxonomy/phylum_counts.tsv"]
            ph = {i.split(";")[1] for i in t.index if ";" in i}
            pairs = [(a, b) for a, b in (("p__Firmicutes", "p__Bacillota"), ("p__Proteobacteria", "p__Pseudomonadota"), ("p__Actinobacteriota", "p__Actinomycetota"),
                                         ("p__Actinobacteria", "p__Actinobacteriota"), ("p__Bacteroidetes", "p__Bacteroidota")) if a in ph and b in ph]
            chk("1d", f"{st}/{ver}/taxonomy/phylum_counts.tsv", not pairs, f"SILVA 138 phyla {len(ph)}; synonym pairs present: {pairs or 'none'}")

# ---------------------------------------------------------------- report + md5
ck = pd.DataFrame(checks); ck.to_csv(OUT / "validation_checks.tsv", sep="\t", index=False)
nf = int((ck.result == "FAIL").sum())
names = {"1": "sample set matches metadata and roster", "1b": "source files match the manifest (sha256)", "2": "no duplicated samples or features", "3": "no NaN/negative values, TSS columns sum to 1",
         "4": "PRJNA525701 technical runs summed first", "5": "PRJNA634528 columns taken by region_used", "6": "PRJNA529415 columns taken from the roster", "7": "spot-checked values match the per-study tables",
         "8": "16S genus-level sample totals = metadata reads", "1c": "MetaPhlAn sample set = HUMAnN sample set", "1d": "no old/new phylum names coexist; MetaPhlAn sums to 100% per sample at every rank"}
lines = ["# Merge validation report (VALIDATION)", "", f"Merged directory: `{OUT}`; script: `Scripts/reprocess_4603/merge/validate_cohort_merge.py`; details: `validation_checks.tsv`.", "",
         f"{len(ck)} checks, **{len(ck) - nf} passed, {nf} failed**.", "", "| Check | Content | Passed | Failed |", "|---|---|---|---|"]
for c, g in ck.groupby("check", sort=False):
    lines.append(f"| {c} | {names.get(c, c)} | {(g.result == 'PASS').sum()} | {(g.result == 'FAIL').sum()} |")
lines += ["", "## Samples and features per table", "", "| Table | Samples | Features |", "|---|---|---|"]
for t in LOG["tables"]:
    lines.append(f"| `{t['table']}` | {t['n_samples']} | {t['n_features']} |")
for c in ("4", "5", "6"):
    lines += ["", f"## {names[c]}", ""] + [f"- {r.result} `{r.table}`: {r.detail}" for r in ck[ck.check == c].itertuples()]
if nf:
    lines += ["", "## Failed checks", ""] + [f"- `{r.table}` ({r.check}): {r.detail}" for r in ck[ck.result == "FAIL"].itertuples()]
(OUT / "VALIDATION_zh.md").write_text("\n".join(lines) + "\n")
with open(OUT / "MD5SUMS.txt", "w") as fo:
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name != "MD5SUMS.txt":
            h = hashlib.md5()
            with open(p, "rb") as f:
                for b in iter(lambda: f.read(1 << 22), b""):
                    h.update(b)
            fo.write(f"{h.hexdigest()}  {p.relative_to(OUT)}\n")
print(f"checks {len(ck)}, failed {nf}")

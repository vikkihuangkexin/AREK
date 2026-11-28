"""Memory-bounded HUMAnN merge (2026-11-15, user request after humann_merge:AsnicarF_2021 was OOM-killed three times in
humann_renorm_table on the joined 21 GB stratified genefamilies table).

Method: renormalise (and, for KO/EC, regroup) every specimen on its own, then join the per-specimen tables with
humann_join_tables, then split stratified/unstratified. Renormalisation and regrouping are per-column operations, so the
result equals "join first, then renorm/regroup" (validated on PRJNA531203: audit/humann_merge_method_20261115/).
Peak memory is one joined table held as strings by humann_join_tables (same as the RPK join), never a parsed float
table of all specimens.

Output file names in <out>/ are unchanged from the previous stage version:
  <study>_{genefamilies,pathabundance,pathcoverage}.tsv            joined RPK / coverage
  <study>_{genefamilies,pathabundance}_{cpm,relab}.tsv              per-specimen renorm, then joined
  <study>_{KO,EC}.tsv, <study>_{KO,EC}_cpm.tsv, <study>_{KO,EC}_cpm_named.tsv
  <*_cpm|*_relab|pathcoverage>_{stratified,unstratified}.tsv
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HB = "${CONDA_ROOT}/envs/humann39/bin"
ENV = dict(os.environ, PYTHONNOUSERSITE="1")
GROUPS = (("uniref90_ko", "KO", "kegg-orthology", "ko"), ("uniref90_level4ec", "EC", "ec", "level4ec"))


def run(cmd, logf=print, quiet=False):
    """Run a HUMAnN tool (list argv, env bin dir); raise RuntimeError on failure."""
    if not quiet:
        logf(" ".join(map(str, cmd)))
    r = subprocess.run([str(c) for c in cmd], env=ENV, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed (rc={r.returncode}): {' '.join(map(str, cmd))[:300]}\n{r.stderr[-1500:]}")
    return r


def header_samples(f):
    with open(f) as h:
        return h.readline().rstrip("\n").split("\t")[1:]


def check_samples(f, samples, suffix=None):
    """Header has len(samples) columns, no duplicates, and every column starts with a specimen id."""
    cols = header_samples(f)
    if len(cols) != len(samples) or len(set(cols)) != len(cols):
        raise RuntimeError(f"{f.name}: {len(cols)} columns ({len(cols) - len(set(cols))} duplicated), expected {len(samples)}")
    ids = sorted(c.rsplit("_Abundance", 1)[0].rsplit("_Coverage", 1)[0] for c in cols)
    if ids != sorted(samples):
        raise RuntimeError(f"{f.name}: column specimen ids differ from the expected set")
    return len(cols)


def merge(study, samples, per, regroup_dir, out, work, threads=16, logf=print, reuse_rpk_from=None):
    """Merge HUMAnN outputs of `samples` (specimen ids) from `per` into `out`. `work` is a scratch directory (removed
    on success). `regroup_dir` may hold <sid>_genefamilies_{ko,level4ec}.tsv made earlier by humann_regroup_table
    (defaults) from the same per-specimen genefamilies; missing ones are regrouped here. `reuse_rpk_from`: a directory
    with previously joined RPK tables; they are hard-linked when their header covers exactly `samples`."""
    out, work, per = Path(out), Path(work), Path(per)
    out.mkdir(parents=True, exist_ok=True)
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    pool = ThreadPoolExecutor(threads)

    # 1. joined RPK / coverage tables (reuse when complete)
    for k in ("genefamilies", "pathabundance", "pathcoverage"):
        dst = out / f"{study}_{k}.tsv"
        src = Path(reuse_rpk_from) / f"{study}_{k}.tsv" if reuse_rpk_from else None
        if src and src.exists():
            try:
                check_samples(src, samples)
                os.link(src, dst)
                logf(f"reused joined {k} table from {src} (hard link; {len(samples)} specimens)")
                continue
            except RuntimeError as e:
                logf(f"not reusing {src}: {e}")
        d = work / f"in_{k}"; d.mkdir()
        for s in samples:
            (d / f"{s}_{k}.tsv").symlink_to(per / f"{s}_{k}.tsv")
        run([f"{HB}/humann_join_tables", "-i", d, "-o", dst, "--file_name", k], logf)

    # 2. per-specimen regroup (KO, level-4 EC) of the RPK gene families
    rg = work / "regroup"; rg.mkdir()

    def regroup_one(s, g, tag, suf):
        dst = rg / tag / f"{s}_genefamilies_{suf}.tsv"
        pre = Path(regroup_dir) / f"{s}_genefamilies_{suf}.tsv" if regroup_dir else None
        if pre and pre.exists() and pre.stat().st_size > 0:
            dst.symlink_to(pre)
        else:
            run([f"{HB}/humann_regroup_table", "-i", per / f"{s}_genefamilies.tsv", "-g", g, "-o", dst], logf, quiet=True)
    for g, tag, nm, suf in GROUPS:
        (rg / tag).mkdir()
    list(pool.map(lambda a: regroup_one(*a), [(s, g, tag, suf) for s in samples for g, tag, nm, suf in GROUPS]))
    n_pre = sum(1 for p in rg.rglob("*.tsv") if p.is_symlink())
    logf(f"regroup: {n_pre} per-specimen tables reused from {regroup_dir}, {2 * len(samples) - n_pre} regrouped here")

    # 3. per-specimen renormalisation
    jobs = []
    for k in ("genefamilies", "pathabundance"):
        for u in ("cpm", "relab"):
            d = work / f"{k}_{u}"; d.mkdir()
            jobs += [(per / f"{s}_{k}.tsv", d / f"{s}_{k}.tsv", u) for s in samples]
    for g, tag, nm, suf in GROUPS:
        d = work / f"{tag}_cpm"; d.mkdir()
        jobs += [(rg / tag / f"{s}_genefamilies_{suf}.tsv", d / f"{s}_{tag}.tsv", "cpm") for s in samples]
    logf(f"renorm: {len(jobs)} per-specimen tables with {threads} workers")
    list(pool.map(lambda j: run([f"{HB}/humann_renorm_table", "-i", j[0], "-o", j[1], "--units", j[2], "--update-snames"],
                                logf, quiet=True), jobs))

    # 4. joins of the per-specimen tables
    for k in ("genefamilies", "pathabundance"):
        for u in ("cpm", "relab"):
            run([f"{HB}/humann_join_tables", "-i", work / f"{k}_{u}", "-o", out / f"{study}_{k}_{u}.tsv"], logf)
    for g, tag, nm, suf in GROUPS:
        run([f"{HB}/humann_join_tables", "-i", rg / tag, "-o", out / f"{study}_{tag}.tsv"], logf)
        run([f"{HB}/humann_join_tables", "-i", work / f"{tag}_cpm", "-o", out / f"{study}_{tag}_cpm.tsv"], logf)
        run([f"{HB}/humann_rename_table", "-i", out / f"{study}_{tag}_cpm.tsv", "-o", out / f"{study}_{tag}_cpm_named.tsv",
             "-n", nm], logf)

    # 5. stratified / unstratified splits (streaming)
    for f in sorted(out.glob(f"{study}_*_cpm.tsv")) + sorted(out.glob(f"{study}_*_relab.tsv")) + [out / f"{study}_pathcoverage.tsv"]:
        run([f"{HB}/humann_split_stratified_table", "-i", f, "-o", out], logf)

    # 6. checks: every table has exactly the specimen set, no duplicated columns
    n = {}
    for f in sorted(out.glob(f"{study}_*.tsv")):
        if f.name.endswith(("_metaphlan_merged.tsv", "_humann_specimen_status.tsv")):
            continue
        n[f.name] = check_samples(f, samples)
    logf(f"checked {len(n)} tables: all have {len(samples)} specimen columns, no duplicates")
    pool.shutdown()
    shutil.rmtree(work)
    return n

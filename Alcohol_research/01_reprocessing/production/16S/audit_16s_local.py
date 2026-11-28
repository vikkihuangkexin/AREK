#!/usr/bin/env python3
"""Per-specimen audit of existing local 16S (QIIME2/vsearch OTU97) outputs.

For each specimen in a queue file, checks under Results/<Study>/:
  * sequence-level feature table (04_export/feature-table.tsv) contains the run column(s)
  * representative FASTA IDs cover every feature in the table
  * taxonomy (05_taxonomy/taxonomy.tsv) covers every feature
  * per-run read count in the table
  * historical PICRUSt2 outputs under Analysis_v3/01_results/<Study>/Functional contain the run
    column in KO/EC/pathway tables, plus NSTI availability
  * protocol evidence from the pipeline log (classifier, identity, route)
Writes a per-specimen TSV and a per-study summary. Missing evidence is NA, never 0.
"""
import argparse, gzip, hashlib, json, re
from pathlib import Path
import pandas as pd

RES = Path("${ALCOHOL_ROOT}/Results")
ANA = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")

def sha256(p, limit=None):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def read_ft(p):
    df = pd.read_csv(p, sep="\t", skiprows=1, index_col=0)
    df.index = df.index.astype(str)
    return df

def fasta_ids(p):
    ids = set()
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids

def table_cols(p):
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as f:
        return set(f.readline().rstrip("\n").split("\t")[1:])

def study_evidence(study):
    d = RES / study
    ev = {"study_dir": str(d)}
    ft, fa, tx = d / "04_export/feature-table.tsv", d / "04_export/rep-seqs.fasta", d / "05_taxonomy/taxonomy.tsv"
    ev["feature_table"] = str(ft) if ft.exists() else "NA"
    ev["rep_fasta"] = str(fa) if fa.exists() else "NA"
    ev["taxonomy"] = str(tx) if tx.exists() else "NA"
    ev["route_dir_vsearch_otu97"] = (d / "03_vsearch_otu97").is_dir()
    ev["route_dir_dada2_nonempty"] = (d / "03_dada2").is_dir() and any((d / "03_dada2").iterdir())
    logtxt = ""
    for lg in sorted((d / "logs").glob("*.log")) if (d / "logs").is_dir() else []:
        logtxt += lg.read_text(errors="ignore")
    m = re.findall(r"(silva[^\s'\"]*\.qza)", logtxt)
    ev["classifier_in_log"] = m[-1] if m else "NA"
    m = re.findall(r"PERC_IDENTITY\W+([0-9.]+)", logtxt)
    ev["perc_identity_in_log"] = m[-1] if m else "NA"
    lay = re.findall(r"(?i)(paired|single|merge-pairs|forward[- ]only|R1[- ]only)", logtxt)
    ev["layout_hints_in_log"] = ",".join(sorted(set(x.lower() for x in lay))) or "NA"
    for k in ("feature_table", "rep_fasta", "taxonomy"):
        ev[k + "_sha256"] = sha256(ev[k]) if ev[k] != "NA" else "NA"
    pic = ANA / study / "Functional/external_tools/picrust2_out"
    ev["picrust2_dir"] = str(pic) if pic.is_dir() else "NA"
    ev["picrust2_done_flag"] = (pic / "PICRUST2_RUN_DONE.flag").exists()
    files = {"KO": pic / "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
             "EC": pic / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz",
             "PW": pic / "pathways_out/path_abun_unstrat.tsv.gz"}
    ev["picrust2_cols"] = {k: (table_cols(v) if v.exists() else None) for k, v in files.items()}
    ev["picrust2_nsti"] = (pic / "KO_metagenome_out/weighted_nsti.tsv.gz").exists()
    ev["picrust2_strat"] = (pic / "KO_metagenome_out/pred_metagenome_contrib.tsv.gz").exists() or \
                           (pic / "KO_metagenome_out/pred_metagenome_strat.tsv.gz").exists()
    return ev

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue", required=True, nargs="+")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    q = pd.concat([pd.read_csv(x, sep="\t", dtype=str) for x in a.queue], ignore_index=True)
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    rows, studies = [], {}
    for study, g in q.groupby("Study"):
        ev = study_evidence(study)
        ft = read_ft(ev["feature_table"]) if ev["feature_table"] != "NA" else None
        fa = fasta_ids(ev["rep_fasta"]) if ev["rep_fasta"] != "NA" else set()
        tx = set(pd.read_csv(ev["taxonomy"], sep="\t", dtype=str).iloc[:, 0]) if ev["taxonomy"] != "NA" else set()
        feat = set(ft.index) if ft is not None else set()
        fasta_ok = bool(feat) and feat <= fa
        tax_ok = bool(feat) and feat <= tx
        s_info = {k: v for k, v in ev.items() if k != "picrust2_cols"}
        s_info.update(study=study, n_specimens=len(g), n_features=len(feat) if feat else "NA",
                      fasta_covers_table=fasta_ok, taxonomy_covers_table=tax_ok)
        studies[study] = s_info
        for _, r in g.iterrows():
            runs = [x for x in str(r.run_accessions).split(";") if x and x != "nan"]
            present = [x for x in runs if ft is not None and x in ft.columns]
            reads = int(ft[present].sum().sum()) if present else None
            pic = {k: (None if v is None else all(x in v for x in runs) and bool(runs)) for k, v in ev["picrust2_cols"].items()}
            seq_ok = bool(present) and len(present) == len(runs) and fasta_ok and tax_ok and reads and reads > 0
            pic_ok = all(v is True for v in pic.values()) and ev["picrust2_done_flag"]
            rows.append(dict(sample_id=r.sample_id, Study=study, body=r.body, group=r.group, queue_id=r.queue_id,
                run_accessions=";".join(runs), runs_in_feature_table=";".join(present) or "NA",
                feature_table_reads=reads if reads is not None else "NA",
                seq_level_table_ok=seq_ok, rep_fasta_ok=fasta_ok, taxonomy_ok=tax_ok,
                picrust2_KO_has_sample=pic["KO"], picrust2_EC_has_sample=pic["EC"], picrust2_PW_has_sample=pic["PW"],
                picrust2_nsti_file=ev["picrust2_nsti"], picrust2_stratified=ev["picrust2_strat"],
                picrust2_sample_support=pic_ok,
                preprocessing_route="QIIME2_vsearch_OTU97" if ev["route_dir_vsearch_otu97"] else "NA",
                classifier=ev["classifier_in_log"],
                taxonomy_stage_status="reusable_pending_protocol_lock" if seq_ok else ("missing_in_table" if ft is not None else "no_sequence_level_table"),
                picrust2_stage_status="old_output_has_sample" if pic_ok else "missing_or_incomplete"))
    df = pd.DataFrame(rows)
    df.to_csv(out / "audit_16s_per_specimen.tsv", sep="\t", index=False)
    pd.DataFrame(studies.values()).to_csv(out / "audit_16s_per_study.tsv", sep="\t", index=False)
    print(df.groupby("Study")[["seq_level_table_ok", "picrust2_sample_support"]].agg(["sum", "size"]).to_string())

if __name__ == "__main__":
    main()

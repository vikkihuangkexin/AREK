#!/usr/bin/env python3
"""Fetch NCBI BioSample attributes for the planned specimens of each study.

Only submitted repository attributes are recorded (no imputation). A small
whitelist of covariate-like attributes is harmonised to Age, Sex, BMI,
Country, Disease, Subject; every raw attribute is kept in a long table.
Output: <run_dir>/audit/biosample_attributes/<Study>.tsv (+ _long.tsv)
"""
import argparse, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

KEYS = {"Age": r"^(host_)?age(_years)?$|^age at|^host age", "Sex": r"^(host_)?sex$|^gender$|^host_sex",
        "BMI": r"^(host_)?(bmi|body_mass_index|host_body_mass_index)$", "Country": r"^geo_loc_name$|^country$",
        "Disease": r"^(host_)?disease(_stat)?$|^disease_status$", "Subject": r"^(host_)?subject_id$|^subject$|^host_subject_id$|^individual$|^submitted_subject_id$",
        "Timepoint": r"^time$|^timepoint$|^visit$"}


def efetch(ids):
    # ENA browser XML (handles SAMEA/SAMN/ERS); NCBI efetch was rejected because
    # SAMEA accessions can resolve to an unrelated SAMN record by numeric UID.
    url = "https://www.ebi.ac.uk/ena/browser/api/xml/" + ",".join(ids)
    for att in range(5):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception as e:
            print(f"[WARN] retry {att + 1}: {e}")
            time.sleep(5 * (att + 1))
    raise RuntimeError("efetch failed")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--plan", required=True); ap.add_argument("--ena", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    plan = pd.read_csv(a.plan, sep="\t", dtype=str)
    plan = plan[(plan.planned_owner == "Server") & (plan.assay == "shotgun")]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ena = pd.read_csv(a.ena, sep="\t", dtype=str)
    man = pd.read_csv(Path(a.plan).parent / "current_run_manifest.tsv", sep="\t", dtype=str).merge(ena, on="run_accession")
    first = man.drop_duplicates("sample_id").set_index("sample_id").sample_accession
    sid2acc = lambda s: first.get(s)
    for study, g in plan.groupby("Study"):
        if (out / f"{study}.tsv").exists():
            continue
        ids = sorted(set(g.BioSample.dropna()) | set(g.loc[g.BioSample.isna(), "sample_id"].map(sid2acc).dropna()))
        long = []
        for i in range(0, len(ids), 150):
            root = ET.fromstring(efetch(ids[i:i + 150]))
            req = set(ids[i:i + 150])
            for smp in root.findall("SAMPLE"):
                accs = {smp.get("accession")} | {e.text for e in smp.findall("./IDENTIFIERS/EXTERNAL_ID") if e.text}
                hit = sorted(accs & req)
                if not hit:
                    continue  # never attach attributes to an accession that was not requested
                for at in smp.findall("./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
                    long.append({"BioSample": hit[0], "attribute": (at.findtext("TAG") or "").strip(),
                                 "harmonized": (at.findtext("TAG") or "").strip().lower().replace(" ", "_"), "value": at.findtext("VALUE")})
            time.sleep(0.5)
        L = pd.DataFrame(long)
        L.to_csv(out / f"{study}_long.tsv", sep="\t", index=False)
        wide = pd.DataFrame({"BioSample": ids})
        if len(L):
            for k, pat in KEYS.items():
                m = L[L.harmonized.fillna("").str.match(pat)]
                m = m[~m.value.fillna("").str.lower().isin(["missing", "not applicable", "not collected", "na", "n/a", "unknown", ""])]
                wide = wide.merge(m.drop_duplicates("BioSample")[["BioSample", "value"]].rename(columns={"value": k}), on="BioSample", how="left")
        for k in ("Age", "BMI"):
            if k in wide:
                wide[k] = pd.to_numeric(wide[k].astype(str).str.extract(r"([-+]?\d*\.?\d+)")[0], errors="coerce")
        wide.to_csv(out / f"{study}.tsv", sep="\t", index=False)
        print(study, len(ids), {k: int(wide[k].notna().sum()) for k in KEYS if k in wide})


if __name__ == "__main__":
    main()

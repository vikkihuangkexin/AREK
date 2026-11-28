#!/usr/bin/env python3
"""Read-only: ENA sample attributes of the 16S samples on the roster (shotgun studies already have audit/biosample_attributes).
Serial requests in chunks of 100, generic client name. Output: audit/label_review/sources/ena_attributes_16s_long.tsv"""
import time, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
p = pd.read_csv(R / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str); ids = sorted(p[(p.assay == "16S") & p.BioSample.notna()].BioSample.unique())
out = []
for i in range(0, len(ids), 100):
    chunk = ids[i:i + 100]; url = "https://www.ebi.ac.uk/ena/browser/api/xml/" + ",".join(chunk)
    req = urllib.request.Request(url, headers={"User-Agent": "alcohol-reprocess-curl"})
    for att in range(4):
        try:
            data = urllib.request.urlopen(req, timeout=180).read(); break
        except Exception as e:
            print("retry", i, e, flush=True); time.sleep(10 * (att + 1))
    else:
        raise SystemExit(f"failed at chunk {i}")
    for s in ET.fromstring(data).findall("SAMPLE"):
        acc = s.findtext("IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']") or s.get("accession"); title = s.findtext("TITLE") or ""; desc = s.findtext("DESCRIPTION") or ""
        out += [dict(BioSample=acc, attribute="_title", value=title), dict(BioSample=acc, attribute="_description", value=desc)]
        for a in s.findall("SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
            out.append(dict(BioSample=acc, attribute=a.findtext("TAG"), value=a.findtext("VALUE")))
    print(i + len(chunk), "of", len(ids), flush=True); time.sleep(1)
pd.DataFrame(out).to_csv(R / "audit/label_review/sources/ena_attributes_16s_long.tsv", sep="\t", index=False)

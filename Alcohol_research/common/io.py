"""Small I/O helpers: locate the example data, write deterministic TSV / JSON outputs."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

PKG = Path(__file__).resolve().parents[1]
EXAMPLES = PKG / "examples" / "data"


def read_tsv(name, data_dir=None, **kw):
    p = Path(data_dir or EXAMPLES) / name
    return pd.read_csv(p, sep="\t", **kw)


def metadata(data_dir=None):
    """Example metadata with the model columns used everywhere: Study, Case, unit_id (one sample per unit here)."""
    m = read_tsv("metadata.tsv", data_dir, index_col=0)
    m["Study"] = m.study; m["Case"] = m.case.astype(int); m["unit_id"] = m.index
    return m


def write_tsv(df, path, index=True):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=index, float_format="%.6g")


def write_json(obj, path):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return None if np.isnan(o) else round(float(o), 6)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=conv, sort_keys=True) + "\n")


def out_dir(module, base=None):
    d = Path(base) if base else PKG / "outputs" / module
    d.mkdir(parents=True, exist_ok=True)
    return d

"""Stream GMN yearly trajectory summaries and keep only the columns this study needs.

Raw files total ~3 GB; D: is nearly full, so nothing raw is written to disk.
Usage: python src/fetch.py 2019 2020 ...   (default: all years)
"""
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

BASE = "https://globalmeteornetwork.org/data/traj_summary_data/traj_summary_yearly_{}.txt"
OUT = Path(__file__).resolve().parent.parent / "data"

# position in the semicolon-separated row -> name (positions checked against the 2019 header)
COLS = {
    0: "id", 1: "jd", 4: "shower", 5: "sollon", 15: "vgeo", 16: "vgeo_sd",
    23: "a", 25: "e", 27: "incl", 37: "q", 49: "tj",
    57: "elev", 59: "vinit", 60: "vinit_sd",
    63: "lat_beg", 65: "lon_beg", 67: "ht_beg", 68: "ht_beg_sd",
    69: "lat_end", 71: "lon_end", 73: "ht_end",
    75: "duration", 76: "peak_mag", 77: "peak_ht", 78: "F", 79: "mass",
    80: "qc", 81: "fit_err", 82: "beg_in", 83: "end_in", 84: "n_stat",
}
NCOL = 86
TEXT = {"id", "shower", "beg_in", "end_in"}


def to_float(s):
    s = s.strip()
    if s in ("None", "", "nan", "..."):
        return float("nan")
    return float(s)


def fetch_year(year):
    out = OUT / f"gmn_{year}.parquet"
    if out.exists():
        print(year, "exists, skip", flush=True)
        return
    req = urllib.request.Request(BASE.format(year), headers={"User-Agent": "meteor-strength-study"})
    tmp = out.with_suffix(".part")
    rows, bad, total, writer = [], 0, 0, None

    def flush():
        nonlocal rows, writer
        if not rows:
            return
        df = pd.DataFrame(rows)
        df["beg_in"] = df["beg_in"] == "True"
        df["end_in"] = df["end_in"] == "True"
        for c in df.columns:
            if df[c].dtype == "float64" and c != "jd":  # jd keeps float64 precision
                df[c] = df[c].astype("float32")
        t = pa.Table.from_pandas(df, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(tmp, t.schema)
        writer.write_table(t)
        rows = []

    with urllib.request.urlopen(req, timeout=120) as r:
        for raw in r:
            line = raw.decode("utf-8", "replace")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split(";")
            if len(parts) != NCOL:
                bad += 1
                continue
            try:
                rows.append({k: (parts[i].strip() if k in TEXT else to_float(parts[i]))
                             for i, k in COLS.items()})
                total += 1
            except ValueError:
                bad += 1
            if len(rows) >= 200_000:
                flush()
    flush()
    writer.close()
    tmp.replace(out)
    print(year, total, "rows,", bad, "bad", flush=True)


if __name__ == "__main__":
    years = [int(y) for y in sys.argv[1:]] or list(range(2018, 2027))
    for y in years:
        fetch_year(y)

"""Fetch public run/sample metadata for every TX run accession from the ENA portal API.

ENA mirrors NCBI SRA. Only public run accessions are sent.
Usage: python data/bin/fetch_tx_sra_metadata.py
Writes data/raw/sra_metadata/ena_runs.tsv (one row per run).
"""

from __future__ import annotations

import csv
import io
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIELDS = ["run_accession", "sample_accession", "sample_title", "sample_alias", "experiment_accession",
          "study_accession", "collection_date", "country", "lat", "lon", "library_strategy",
          "library_source", "instrument_model", "read_count", "first_public"]
URL = "https://www.ebi.ac.uk/ena/portal/api/search"
HEADERS = {"User-Agent": "generic-metadata-client/1.0", "Content-Type": "application/x-www-form-urlencoded"}


def query(runs: list[str]) -> list[dict]:
    q = " OR ".join(f'run_accession="{r}"' for r in runs)
    body = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": ",".join(FIELDS),
                                   "format": "tsv", "limit": 0}).encode()
    for attempt in range(4):
        try:
            req = urllib.request.Request(URL, data=body, headers=HEADERS, method="POST")
            with urllib.request.urlopen(req, timeout=120) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode()), delimiter="\t"))
        except Exception as e:  # transient network errors: back off and retry
            print("retry", attempt + 1, e)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("ENA query failed after retries")


def main() -> None:
    with open(ROOT / "data/processed/tx_samples.csv") as f:
        runs = [row["Sample"] for row in csv.DictReader(f)]
    out_rows = []
    for i in range(0, len(runs), 50):
        out_rows += query(runs[i:i + 50])
        print(f"{min(i + 50, len(runs))}/{len(runs)} queried, {len(out_rows)} rows", flush=True)
        time.sleep(1)
    out = ROOT / "data/raw/sra_metadata"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "ena_runs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    missing = set(runs) - {r["run_accession"] for r in out_rows}
    print("missing runs:", len(missing), sorted(missing)[:10])


if __name__ == "__main__":
    main()

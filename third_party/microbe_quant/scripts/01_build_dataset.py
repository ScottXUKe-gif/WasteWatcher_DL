"""Stage 1: raw h5ad -> frozen New Haven reference series (outputs/dataset/)."""

import json
import logging

from microbe_quant.cli import parse
from microbe_quant.data.dataset import build_site_series
from microbe_quant.data.io import count_nesting, read_raw_counts

log = logging.getLogger("build_dataset")


def main() -> None:
    _, cfg = parse(__doc__)
    raw = read_raw_counts(cfg.paths.raw_h5ad)
    series = build_site_series(raw, cfg.dataset)
    out = cfg.paths.outputs / "dataset"
    series.save(out)
    summary = {
        "raw_taxa_deduplicated": int(raw.counts.shape[0]),
        "samples_total": int(raw.counts.shape[1]),
        "site_samples": len(series.dates),
        "reference_units": int(series.z.shape[1]),
        "pseudocount": series.pseudocount,
        "first_date": str(series.dates[0].date()),
        "last_date": str(series.dates[-1].date()),
        "zero_fraction": float((series.counts == 0).mean()),
        "rank_counts": series.taxa["deepest_rank"].value_counts().to_dict(),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    (out / "count_nesting.json").write_text(json.dumps(count_nesting(raw), indent=2))
    log.info("saved %s: %d samples x %d units", out, *series.z.shape)


if __name__ == "__main__":
    main()

"""Shared command-line plumbing for scripts/: config argument and logging."""

from __future__ import annotations

import argparse
import logging

from microbe_quant.config import DEFAULT_CONFIG, Config, load_config


def parse(description: str, extra: list[tuple[tuple, dict]] | None = None) -> tuple[argparse.Namespace, Config]:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="YAML configuration file")
    for args, kwargs in extra or []:
        parser.add_argument(*args, **kwargs)
    ns = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    return ns, load_config(ns.config)

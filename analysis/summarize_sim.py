#!/usr/bin/env python3
"""Summarize simulation accuracy TSV into clean Markdown tables (mean +/- SD across replicates)."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tsv", type=Path)
    args = parser.parse_args()

    buckets: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    groups_order: list[str] = []
    with open(args.tsv, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g = row["group"]
            if g not in groups_order:
                groups_order.append(g)
            buckets[(g, row["dist_metric"], row["method"])].append(row)

    for g in groups_order:
        print(f"\n### Group: `{g}`\n")
        print("| Dist Metric | Method | Reps | Wall Time (s) | nRF vs. True (mean ± SD) | ΔL vs. True (%) |")
        print("|---|---|---:|---:|---:|---:|")
        keys = [k for k in buckets if k[0] == g]
        keys.sort(key=lambda k: (k[1], np.mean([float(r["nrf_true"]) for r in buckets[k]])))
        for _, dm, m in keys:
            rs = buckets[(g, dm, m)]
            t_arr = np.array([float(r["wall_sec"]) for r in rs])
            nrf_arr = np.array([float(r["nrf_true"]) for r in rs])
            dl_arr = np.array([float(r["dL_vs_true_pct"]) for r in rs])
            dd = 1 if len(rs) > 1 else 0
            print(
                f"| `{dm}` | `{m}` | {len(rs)} | "
                f"{t_arr.mean():.3f} ± {t_arr.std(ddof=dd):.3f} | "
                f"**{nrf_arr.mean():.4f}** ± {nrf_arr.std(ddof=dd):.4f} | "
                f"{dl_arr.mean():+.3f}% |"
            )


if __name__ == "__main__":
    main()

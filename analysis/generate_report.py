#!/usr/bin/env python3
"""Generate results/SUMMARY.md directly from all benchmark TSVs in results/.

Ensures every table reported in the manuscript and README is 100% reproducible
directly from raw TSV records.
"""

from __future__ import annotations

import csv
import statistics
from collections import defaultdict
from pathlib import Path


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _mean_sd(vals: list[float]) -> tuple[float, float]:
    m = statistics.mean(vals)
    sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return m, sd


def _fmt_sec(s: float) -> str:
    if s < 1.0:
        return f"{s:.3f} s"
    if s < 60.0:
        return f"{s:.2f} s"
    return f"{s / 60.0:.2f} min"


def _fmt_rss(mb: float) -> str:
    if mb < 1024.0:
        return f"{mb:.1f} MiB"
    return f"{mb / 1024.0:.2f} GiB"


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    res = root / "results"

    lines: list[str] = [
        "# `bmel` Benchmark Summary (Simulated DNA Suite)",
        "",
        "All benchmarks below were executed on a single Linux workstation (1x AMD Ryzen 9 9950X Zen 5, 16 physical cores, 123 GiB DDR5, `taskset -c 0-15`, `OMP_PROC_BIND=close`, `OMP_PLACES=cores`) using:",
        "- **`bmel` v0.4.0** (`c6e7dae`, built natively with Zen 5 AVX-512)",
        "- **`scikit-bio` `main`** (`bf6c552`, `0.7.5-dev`, including PR #2780 `bme`/`nni` and PR #2784 `spr`)",
        "- **FastME 2.1.6.3** & **VeryFastTree 4.0.5**",
        "",
        "Raw TSVs and hardware manifests live alongside this summary in `results/`.",
        "",
    ]

    # 1. Extreme scaling table (sim_scale.tsv)
    scale_rows = _read_tsv(res / "sim_scale.tsv")
    if scale_rows:
        lines += [
            "---",
            "",
            "## 1. Extreme Scalability, Peak RSS, and Ground-Truth Accuracy (`1k` – `10,000,000` Taxa)",
            "",
            "Process-isolated under `/usr/bin/time -v` (`2,000 bp` JC DNA, Yule-Harding, mean branch length `0.05`, `T = 16`).",
            "",
            "| Scale ($n$) | Method | Reps | Load | Compute | Total Wall | Peak RSS | `nRF vs. True` |",
            "|---:|---|---:|---:|---:|---:|---:|---:|",
        ]
        grp: dict[tuple[int, str], list[dict[str, str]]] = defaultdict(list)
        for r in scale_rows:
            grp[(int(r["n_taxa"]), r["method"])].append(r)
        for (n, m), rs in sorted(grp.items(), key=lambda kv: (kv[0][0], statistics.mean(float(x["nrf_true"]) for x in kv[1]))):
            load_m, _ = _mean_sd([float(x["load_sec"]) for x in rs])
            comp_m, _ = _mean_sd([float(x["compute_sec"]) for x in rs])
            tot_m, _ = _mean_sd([float(x["total_sec"]) for x in rs])
            rss_m, _ = _mean_sd([float(x["peak_rss_mb"]) for x in rs])
            nrf_m, nrf_sd = _mean_sd([float(x["nrf_true"]) for x in rs])
            nrf_str = f"{nrf_m:.4f} ± {nrf_sd:.4f}" if len(rs) > 1 else f"{nrf_m:.4f}"
            lines.append(
                f"| {n:,} | `{m}` | {len(rs)} | {_fmt_sec(load_m)} | {_fmt_sec(comp_m)} | "
                f"{_fmt_sec(tot_m)} | {_fmt_rss(rss_m)} | **{nrf_str}** |"
            )
        lines.append("")

    # 2. Reconstruction comparison (compare_recon.tsv)
    recon_rows = _read_tsv(res / "compare_recon.tsv")
    if recon_rows:
        lines += [
            "---",
            "",
            "## 2. Tool Comparison: `FastME` vs. `scikit-bio` (`main`) vs. `bmel` (Tree Construction)",
            "",
            "| $n$ | Mode | Method | IO/Load | Compute | Total | Peak RSS | Exact $L(T)$ | `nRF vs. skbio` |",
            "|---:|---|---|---:|---:|---:|---:|---:|---:|",
        ]
        for r in recon_rows:
            nrf_raw = r["nrf_vs_skbio"].strip()
            nrf_s = "—" if nrf_raw in ("", "NaN", "nan") else f"{float(nrf_raw):.4f}"
            lines.append(
                f"| {int(r['n_taxa']):,} | `{r['mode']}` | `{r['method']}` | "
                f"{_fmt_sec(float(r['io_load_sec']))} | {_fmt_sec(float(r['compute_sec']))} | "
                f"{_fmt_sec(float(r['total_sec']))} | {_fmt_rss(float(r['peak_rss_mb']))} | "
                f"{float(r['L_global']):.4f} | {nrf_s} |"
            )
        lines.append("")

    # 3. Refinement comparison (compare_refine.tsv)
    ref_rows = _read_tsv(res / "compare_refine.tsv")
    if ref_rows:
        lines += [
            "---",
            "",
            "## 3. Isolated `BNNI` & `BSPR` Refinement from a Shared `skbio.tree.nj` Starting Tree",
            "",
            "| $n$ | Task | Mode | Method | IO/Load | Compute | Total | Peak RSS | $\\Delta L$ vs. Start |",
            "|---:|---|---|---|---:|---:|---:|---:|---:|",
        ]
        for r in ref_rows:
            lines.append(
                f"| {int(r['n_taxa']):,} | `{r['task']}` | `{r['mode']}` | `{r['method']}` | "
                f"{_fmt_sec(float(r['io_load_sec']))} | {_fmt_sec(float(r['compute_sec']))} | "
                f"{_fmt_sec(float(r['total_sec']))} | {_fmt_rss(float(r['peak_rss_mb']))} | "
                f"{float(r['dL_vs_start_pct']):+.3f}% |"
            )
        lines.append("")

    # 4. Accuracy across 100, 1k, 10k regimes
    for label, fname in [
        ("4A. Accuracy & Sensitivity Sweep (`n = 100` & `n = 1,000`, 5 Replicates)", "sim_accuracy_n100_n1k.tsv"),
        ("4B. Accuracy & Sensitivity Sweep (`n = 10,000`, 5 Replicates)", "sim_accuracy_n10k.tsv"),
    ]:
        rows = _read_tsv(res / fname)
        if not rows:
            continue
        lines += ["---", "", f"## {label}", ""]
        by_g: dict[str, dict[tuple[str, str], list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
        for r in rows:
            by_g[r["group"]][(r["dist_metric"], r["method"])].append(r)
        for g, mdict in by_g.items():
            lines += [
                f"### `{g}`",
                "",
                "| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\\Delta L$ vs. True |",
                "|---|---|---:|---:|---:|---:|",
            ]
            ordered = sorted(
                mdict.items(),
                key=lambda kv: (kv[0][0], statistics.mean(float(x["nrf_true"]) for x in kv[1])),
            )
            for (dm_m, meth), rs in ordered:
                wt_m, wt_sd = _mean_sd([float(x["wall_sec"]) for x in rs])
                rf_m, rf_sd = _mean_sd([float(x["nrf_true"]) for x in rs])
                dl_m, _ = _mean_sd([float(x["dL_vs_true_pct"]) for x in rs])
                lines.append(
                    f"| `{dm_m}` | `{meth}` | {len(rs)} | {wt_m:.3f} ± {wt_sd:.3f} s | "
                    f"**{rf_m:.4f}** ± {rf_sd:.4f} | {dl_m:+.3f}% |"
                )
            lines.append("")

    # 5. Thread scaling
    thr_rows = _read_tsv(res / "thread_scaling.tsv")
    if thr_rows:
        lines += [
            "---",
            "",
            "## 5. Multi-Core Strong Scaling (`T = 1, 2, 4, 8, 16` Physical Zen 5 Cores)",
            "",
            "| Dataset | Method | $T=1$ | $T=2$ | $T=4$ | $T=8$ | $T=16$ | Max Speedup |",
            "|---|---|---:|---:|---:|---:|---:|---:|",
        ]
        tmap: dict[tuple[str, str], dict[int, float]] = defaultdict(dict)
        for r in thr_rows:
            tmap[(r["dataset"], r["method"])][int(r["threads"])] = float(r["compute_sec"])
        for (ds, m), vals in tmap.items():
            t1 = vals.get(1)
            best = min(vals.values()) if vals else 1.0
            sp = f"{t1 / best:.2f}×" if t1 else "—"
            cols = [f"{vals[t]:.2f} s" if t in vals else "—" for t in (1, 2, 4, 8, 16)]
            lines.append(f"| `{ds}` | `{m}` | " + " | ".join(cols) + f" | **{sp}** |")
        lines.append("")

    out_md = res / "SUMMARY.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_md} ({len(lines)} lines)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate publication-quality vector PDF and PNG figures for the bmel benchmarks.

Reads the reproducible TSV outputs in ``results/`` and writes figures to ``figures/``:
  1. ``fig1_scalability_time_memory.{pdf,png}`` (manuscript Fig. 3):
     (A) Wall-clock compute time vs. taxon count (1k .. 10M, log-log)
     (B) Peak RSS memory vs. taxon count (1k .. 10M, log-log) with shared legend
  2. ``fig2_accuracy_bme_vs_nj.{pdf,png}`` (manuscript Fig. 4):
     (A) Accuracy scaling (nRF vs. true tree, mean +/- SD) with separate B=2k and B=5k DnC curves
     (B) Sensitivity sweep across evolutionary regimes at n = 10,000 (including VeryFastTree ML)
  3. ``fig3_refinement_and_threads.{pdf,png}`` (manuscript Fig. 5):
     (A) Isolated BNNI & BSPR compute time (both exact steepest-descent and batched bmel curves)
     (B) Multi-core strong scaling (1..16 physical Zen 5 cores) at n = 100,000
"""

from __future__ import annotations

import csv
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def make_fig1_scalability(res: Path, fig_dir: Path) -> None:
    recon = _read_tsv(res / "compare_recon.tsv")
    scale = _read_tsv(res / "sim_scale.tsv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0))

    time_pts: dict[str, dict[int, float]] = defaultdict(dict)
    mem_pts: dict[str, dict[int, float]] = defaultdict(dict)

    map_recon = {
        "fastme_bme_phy": "FastME 2.0 BME (PHYLIP, total)",
        "skbio_nj_f64": "scikit-bio NJ (canonical)",
        "skbio_bme_f64": "scikit-bio BME (fp64)",
        "bmel_bme_dense_f64": "Matrix-free exact BME (dense D)",
        "bmel_bme_lazy_msa": "Matrix-free exact BME (on-the-fly)",
        "bmel_radius10_lazy_msa": "Bounded-radius sparse BME (r=10)",
        "bmel_dnc_B2k_nni_lazy_msa": "Virtual-anchor DnC (B=2k)",
    }
    for r in recon:
        m = map_recon.get(r["method"])
        if not m:
            continue
        n = int(r["n_taxa"])
        time_pts[m][n] = float(r["compute_sec"])
        mem_pts[m][n] = float(r["peak_rss_mb"]) / 1024.0

    sc_t: dict[tuple[str, int], list[float]] = defaultdict(list)
    sc_m: dict[tuple[str, int], list[float]] = defaultdict(list)
    map_scale = {
        "bmel_bme": "Matrix-free exact BME (on-the-fly)",
        "bmel_radius10": "Bounded-radius sparse BME (r=10)",
        "bmel_dnc_B2k_nni": "Virtual-anchor DnC (B=2k)",
        "bmel_dnc_B5k_nni": "Virtual-anchor DnC (B=5k)",
        "veryfasttree_jc": "VeryFastTree (ML)",
    }
    for r in scale:
        m = map_scale.get(r["method"])
        if not m:
            continue
        n = int(r["n_taxa"])
        sc_t[(m, n)].append(float(r["compute_sec"]))
        sc_m[(m, n)].append(float(r["peak_rss_mb"]) / 1024.0)
    for (m, n), vals in sc_t.items():
        time_pts[m][n] = statistics.mean(vals)
        mem_pts[m][n] = statistics.mean(sc_m[(m, n)])

    styles = [
        ("FastME 2.0 BME (PHYLIP, total)", "#d62728", "s", "-"),
        ("scikit-bio NJ (canonical)", "#e377c2", "X", "--"),
        ("scikit-bio BME (fp64)", "#ff7f0e", "D", "-"),
        ("VeryFastTree (ML)", "#555555", "v", "-."),
        ("Matrix-free exact BME (dense D)", "#8c564b", "p", "--"),
        ("Matrix-free exact BME (on-the-fly)", "#1f77b4", "o", "-"),
        ("Bounded-radius sparse BME (r=10)", "#17becf", "o", "-"),
        ("Virtual-anchor DnC (B=2k)", "#9467bd", "^", "-"),
        ("Virtual-anchor DnC (B=5k)", "#2ca02c", "^", "--"),
    ]
    handles, labels = [], []
    for lbl, col, mk, ls in styles:
        if lbl in time_pts:
            xs = sorted(time_pts[lbl].keys())
            (h,) = ax1.plot(
                xs, [time_pts[lbl][x] for x in xs],
                label=lbl, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5,
            )
            ax2.plot(
                xs, [mem_pts[lbl][x] for x in xs],
                label=lbl, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5,
            )
            handles.append(h)
            labels.append(lbl)

    for ax in (ax1, ax2):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Number of Taxa ($n$, log scale)")
        ax.grid(True, which="both", linestyle="--", alpha=0.25)

    ax1.set_ylabel("Compute Wall Time (seconds, log scale)")
    ax1.set_title("A. Runtime Scaling (16 Zen 5 Cores)")

    ax2.set_ylabel("Peak Process RSS Memory (GiB, log scale)")
    ax2.set_title("B. Memory Scaling: Quadratic $O(n^2)$ Wall vs. Linear $O(n)$ bmel")
    ax2.axhline(123.0, color="#d62728", linestyle=":", linewidth=1.2, alpha=0.7)
    ax2.text(1200, 145.0, "Workstation RAM limit (123 GiB)", color="#d62728", fontsize=8.2)
    ax2.set_ylim(0.02, 260.0)

    # Shared bottom legend across both panels -> zero overlap with any curve
    fig.legend(
        handles, labels,
        loc="lower center", ncol=3, frameon=True, framealpha=0.95,
        fontsize=8.2, bbox_to_anchor=(0.5, 0.01),
    )
    fig.tight_layout(rect=(0.0, 0.16, 1.0, 1.0))
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig1_scalability_time_memory.{ext}")
    plt.close(fig)


def make_fig2_accuracy(res: Path, fig_dir: Path) -> None:
    acc1 = _read_tsv(res / "sim_accuracy_n100_n1k.tsv")
    acc10 = _read_tsv(res / "sim_accuracy_n10k.tsv")
    scale = _read_tsv(res / "sim_scale.tsv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={"width_ratios": [1.05, 1.3]})

    # --- Panel A: nRF vs. True Tree across scale n = 100 .. 10,000,000 ---
    # Keep Virtual-anchor DnC backbone sizes strictly separate (no cross-B stitching!)
    series_pts: dict[str, dict[int, list[float]]] = defaultdict(lambda: defaultdict(list))
    for r in acc1 + acc10:
        if r["group"] not in ("main_n100", "main_n1k", "main_n10k"):
            continue
        n = int(r["n_taxa"])
        m = r["method"]
        if m in ("fastme_nj", "skbio_nj"):
            if m == "fastme_nj" and n == 10000:
                continue
            series_pts["NJ (canonical)"][n].append(float(r["nrf_true"]))
        elif m == "bmel_bme":
            series_pts["Matrix-free exact BME"][n].append(float(r["nrf_true"]))
        elif m == "bmel_bme_nni":
            series_pts["Exact BME + BNNI"][n].append(float(r["nrf_true"]))
        elif m == "bmel_radius10":
            series_pts["Bounded-radius BME (r=10)"][n].append(float(r["nrf_true"]))
        elif m == "bmel_dnc_nni" and n == 10000:
            series_pts["Virtual-anchor DnC + BNNI (B=2k)"][n].append(float(r["nrf_true"]))
        elif m == "veryfasttree_jc":
            series_pts["VeryFastTree (ML)"][n].append(float(r["nrf_true"]))

    for r in scale:
        n = int(r["n_taxa"])
        m = r["method"]
        if m == "bmel_bme":
            series_pts["Matrix-free exact BME"][n].append(float(r["nrf_true"]))
        elif m == "bmel_bme_nni":
            series_pts["Exact BME + BNNI"][n].append(float(r["nrf_true"]))
        elif m == "bmel_radius10":
            series_pts["Bounded-radius BME (r=10)"][n].append(float(r["nrf_true"]))
        elif m == "bmel_dnc_B2k_nni" and n >= 100_000:
            series_pts["Virtual-anchor DnC + BNNI (B=2k)"][n].append(float(r["nrf_true"]))
        elif m == "bmel_dnc_B5k_nni" and n >= 100_000:
            series_pts["Virtual-anchor DnC + BNNI (B=5k)"][n].append(float(r["nrf_true"]))
        elif m == "veryfasttree_jc" and n == 100_000:
            series_pts["VeryFastTree (ML)"][n].append(float(r["nrf_true"]))

    styles = [
        ("NJ (canonical)", "#d62728", "s", "-"),
        ("Virtual-anchor DnC + BNNI (B=2k)", "#9467bd", "^", "--"),
        ("Virtual-anchor DnC + BNNI (B=5k)", "#e377c2", "P", "-."),
        ("Matrix-free exact BME", "#1f77b4", "o", "-"),
        ("Bounded-radius BME (r=10)", "#17becf", "D", ":"),
        ("Exact BME + BNNI", "#2ca02c", "o", "-"),
        ("VeryFastTree (ML)", "#555555", "v", "-."),
    ]
    for label, col, mk, ls in styles:
        pts = series_pts.get(label, {})
        if not pts:
            continue
        xs = sorted(pts.keys())
        ys = [statistics.mean(pts[x]) for x in xs]
        yerrs = [statistics.stdev(pts[x]) if len(pts[x]) >= 3 else 0.0 for x in xs]
        if any(e > 0 for e in yerrs):
            ax1.errorbar(
                xs, ys, yerr=yerrs, capsize=2.5, elinewidth=1.0,
                label=label, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5.2,
            )
        else:
            ax1.plot(
                xs, ys, label=label, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5.2,
            )

    ax1.set_xscale("log")
    ax1.set_xlabel("Number of Taxa ($n$, log scale)")
    ax1.set_ylabel("Normalized RF Error vs. True Tree (lower is better)")
    ax1.set_title("A. Topological Accuracy Scaling (2,000 bp JC DNA)")
    ax1.set_ylim(0, 0.45)
    ax1.grid(True, linestyle="--", alpha=0.3)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)

    # --- Panel B: 1-factor sensitivity sweep at n = 10,000 (including VeryFastTree ML) ---
    regimes = [
        ("main_n10k", "jc69", "veryfasttree_jc", "Main\n(JC, 2kb)"),
        ("tree_bd_n10k", "jc69", "veryfasttree_jc", "Birth-Death\n(Unbalanced)"),
        ("len_500_n10k", "jc69", "veryfasttree_jc", "Short MSA\n(500 bp)"),
        ("model_gtrg4_n10k", "jc69", "veryfasttree_gtr", "GTR+G4\n(JC69 dist)"),
        ("model_gtrg4_n10k", "k2p_g1", "veryfasttree_gtr", "GTR+G4\n(K2P+$\\Gamma$)"),
        ("blen_0.15_n10k", "jc69", "veryfasttree_jc", "High Div.\n(blen 0.15)"),
    ]
    lookup: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for r in acc10:
        lookup[(r["group"], r["dist_metric"], r["method"])].append(float(r["nrf_true"]))

    bar_specs = [
        ("skbio_nj", "NJ (canonical)", "#d62728"),
        ("bmel_dnc_nni", "Virtual-anchor DnC + BNNI (B=2k)", "#9467bd"),
        ("bmel_bme", "Matrix-free exact BME", "#1f77b4"),
        ("bmel_bme_nni_spr8", "Exact BME + BNNI + BSPR ($r_{\\max}=8$)", "#2ca02c"),
        ("__vft__", "VeryFastTree (ML)", "#555555"),
    ]

    x = np.arange(len(regimes))
    width = 0.16
    for idx, (m_key, m_lbl, col) in enumerate(bar_specs):
        means = []
        sds = []
        for g, dm, vft_m, _ in regimes:
            vals = lookup[(g, "aln_ml", vft_m)] if m_key == "__vft__" else lookup[(g, dm, m_key)]
            means.append(statistics.mean(vals))
            sds.append(statistics.stdev(vals) if len(vals) > 1 else 0.0)
        ax2.bar(x + (idx - 2.0) * width, means, width, yerr=sds, capsize=2.0, label=m_lbl, color=col, alpha=0.9)

    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, _, _, lbl in regimes])
    ax2.set_ylabel("Normalized RF Error vs. True Tree")
    ax2.set_title("B. Accuracy Across Evolutionary Regimes ($n = 10{,}000$, 5 reps)")
    ax2.set_ylim(0, 0.36)
    ax2.grid(True, axis="y", linestyle="--", alpha=0.3)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig2_accuracy_bme_vs_nj.{ext}")
    plt.close(fig)


def make_fig3_refinement_threads(res: Path, fig_dir: Path) -> None:
    ref = _read_tsv(res / "compare_refine.tsv")
    thr = _read_tsv(res / "thread_scaling.tsv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1))

    ref_pts: dict[str, dict[int, float]] = defaultdict(dict)
    for r in ref:
        ref_pts[r["method"]][int(r["n_taxa"])] = float(r["compute_sec"])

    ref_styles = [
        ("fastme_bspr", "FastME 2.0 BSPR (PHYLIP, exact)", "#d62728", "s", "-"),
        ("skbio_bspr", "scikit-bio BSPR (exact)", "#ff7f0e", "D", "-"),
        ("bmel_bspr_exact_unb_dense", "Heavy-light BSPR (dense D, exact)", "#8c564b", "p", "-"),
        ("bmel_bspr_batch_unb_dense", "Heavy-light BSPR (dense D, batched)", "#2ca02c", "o", "-"),
        ("bmel_bspr_batch_r8_lazy", "Bounded BSPR ($r_{\\max}=8$, on-the-fly, batched)", "#17becf", "^", "--"),
        ("fastme_bnni", "FastME 2.0 BNNI (PHYLIP, exact)", "#d62728", "s", ":"),
        ("skbio_bnni", "scikit-bio BNNI (exact)", "#ff7f0e", "D", ":"),
        ("bmel_bnni_exact_dense", "Matrix-free BNNI (dense D, exact)", "#8c564b", "p", ":"),
        ("bmel_bnni_batch_dense", "Matrix-free BNNI (dense D, batched)", "#1f77b4", "o", ":"),
        ("bmel_bnni_batch_lazy", "Matrix-free BNNI (on-the-fly, batched)", "#9467bd", "^", ":"),
    ]
    for key, lbl, col, mk, ls in ref_styles:
        if key in ref_pts:
            xs = sorted(ref_pts[key].keys())
            ax1.plot(
                xs, [ref_pts[key][x] for x in xs],
                label=lbl, color=col, marker=mk, linestyle=ls, linewidth=1.65, markersize=4.8,
            )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Number of Taxa ($n$, common NJ starting tree)")
    ax1.set_ylabel("Refinement Compute Time (seconds, log scale)")
    ax1.set_title("A. Isolated BNNI & BSPR Speedup ($T = 16$)")
    ax1.grid(True, which="both", linestyle="--", alpha=0.25)
    # Place legend cleanly below Panel A so ZERO curves or points are covered
    ax1.legend(
        loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2,
        frameon=True, framealpha=0.95, fontsize=7.2,
    )

    tmap: dict[str, dict[int, float]] = defaultdict(dict)
    for r in thr:
        if r["dataset"] == "main_n100k.rep0":
            tmap[r["method"]][int(r["threads"])] = float(r["compute_sec"])

    thr_styles = [
        ("bmel_bme_lazy", "Matrix-free exact BME", "#1f77b4", "o", "-"),
        ("bmel_radius10_lazy", "Bounded-radius sparse BME (r=10)", "#17becf", "D", "-"),
        ("bmel_dnc_B5k_nni_lazy", "Virtual-anchor DnC (B=5k)", "#2ca02c", "^", "-"),
        ("bmel_dnc_B2k_nni_lazy", "Virtual-anchor DnC (B=2k)", "#9467bd", "s", "--"),
    ]
    ax2.plot([1, 2, 4, 8, 16], [1, 2, 4, 8, 16], color="#888888", linestyle=":", linewidth=1.2, label="Ideal linear")
    for key, lbl, col, mk, ls in thr_styles:
        if key in tmap and 1 in tmap[key]:
            xs = sorted(tmap[key].keys())
            t1 = tmap[key][1]
            ys = [t1 / tmap[key][x] for x in xs]
            ax2.plot(xs, ys, label=lbl, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=5.5)

    ax2.set_xticks([1, 2, 4, 8, 16])
    ax2.set_xlabel("Physical Zen 5 Cores (1 to 16)")
    ax2.set_ylabel("Parallel Speedup ($T_1 / T_p$)")
    ax2.set_title("B. Multi-Core Strong Scaling ($n = 100{,}000$, matrix-free)")
    ax2.grid(True, linestyle="--", alpha=0.3)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=8.0)

    fig.tight_layout(rect=(0.0, 0.16, 1.0, 1.0))
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig3_refinement_and_threads.{ext}", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _setup_style()
    root = Path(__file__).resolve().parents[1]
    res = root / "results"
    fig_dir = root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    make_fig1_scalability(res, fig_dir)
    make_fig2_accuracy(res, fig_dir)
    make_fig3_refinement_threads(res, fig_dir)
    print(f"Generated figures in {fig_dir}")


if __name__ == "__main__":
    main()

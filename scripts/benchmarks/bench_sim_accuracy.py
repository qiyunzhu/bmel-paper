#!/usr/bin/env python3
"""Accuracy, BME objective, and runtime benchmark on AliSim simulated DNA datasets.

Compares bmel workflows (Exact BME, Radius-10/12, BNNI, BSPR r=8 & unbounded,
multi-start + fuse, Virtual-Anchor dnc) against classical NJ / BioNJ / FastME
and ML (VeryFastTree) on identical simulated datasets with known ground-truth trees.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

import bmel
from bench_utils import (
    exact_pauplin_length,
    hardware_manifest,
    nrf_vs_newick,
    write_tree_gz,
)

FIELDNAMES = [
    "dataset",
    "group",
    "rep",
    "n_taxa",
    "tree_model",
    "sim_model",
    "length_bp",
    "blen_mean",
    "dist_metric",
    "method",
    "wall_sec",
    "nrf_true",
    "L_global",
    "L_true",
    "dL_vs_true_pct",
    "tree_file",
]


def _run_fastme(
    dm_mat: np.ndarray,
    ids: tuple[str, ...],
    fastme_bin: str,
    method_flag: str,
    nni: bool = False,
    spr: bool = False,
    threads: int = 16,
) -> tuple[str, float]:
    """Run FastME on an exact precomputed distance matrix (apples-to-apples with bmel)."""
    with tempfile.TemporaryDirectory(prefix="bmel_fme_") as td:
        td_p = Path(td)
        phy = td_p / "dm.phy"
        out_nwk = td_p / "out.nwk"
        bmel.write_phylip_dm(dm_mat, ids, path=phy, layout="square", precision=12)
        cmd = ["taskset", "-c", f"0-{threads - 1}", fastme_bin, "-i", str(phy), "-o", str(out_nwk), "-m", method_flag, "-T", str(threads)]
        if nni:
            cmd.append("-n")
        if spr:
            cmd.append("-s")
        t0 = time.perf_counter()
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        dt = time.perf_counter() - t0
        nwk = out_nwk.read_text(encoding="utf-8").strip()
    return nwk, dt


def _run_veryfasttree(
    fa_gz: Path,
    vft_bin: str,
    gtr: bool = False,
    threads: int = 16,
) -> tuple[str, float]:
    """Run VeryFastTree directly on the gzipped DNA alignment."""
    with tempfile.TemporaryDirectory(prefix="bmel_vft_") as td:
        out_nwk = Path(td) / "vft.nwk"
        cmd = ["taskset", "-c", f"0-{threads - 1}", vft_bin, "-nt", "-threads", str(threads), "-quiet", "-out", str(out_nwk)]
        if gtr:
            cmd.append("-gtr")
        cmd.append(str(fa_gz))
        t0 = time.perf_counter()
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        dt = time.perf_counter() - t0
        nwk = out_nwk.read_text(encoding="utf-8").strip()
    return nwk, dt


def _eval_and_record(
    rows_out: list[dict],
    base_meta: dict,
    dist_metric: str,
    method: str,
    tree_or_nwk: bmel.Tree | str,
    wall_sec: float,
    dm_eval,
    ids: tuple[str, ...],
    true_tree_gz: Path,
    L_true: float,
    tree_dir: Path,
    threads: int,
) -> dict:
    if isinstance(tree_or_nwk, bmel.Tree):
        tr_obj = tree_or_nwk
    else:
        tr_obj = bmel.Tree.from_newick(tree_or_nwk, ids=ids)

    nrf = nrf_vs_newick(tr_obj, true_tree_gz, ids)
    L_glob = exact_pauplin_length(tr_obj, dm_eval, threads=threads)
    dL_pct = 100.0 * (L_glob - L_true) / L_true if L_true > 0 else 0.0

    rel_tree = f"{base_meta['group']}/{base_meta['dataset']}.{dist_metric}.{method}.nwk.gz"
    write_tree_gz(tr_obj, tree_dir / rel_tree)

    row = {
        **base_meta,
        "dist_metric": dist_metric,
        "method": method,
        "wall_sec": round(wall_sec, 4),
        "nrf_true": round(nrf, 6),
        "L_global": round(L_glob, 6),
        "L_true": round(L_true, 6),
        "dL_vs_true_pct": round(dL_pct, 4),
        "tree_file": rel_tree,
    }
    rows_out.append(row)
    print(
        f"    {dist_metric:9s} | {method:22s} | {wall_sec:7.3f}s | "
        f"nRF={nrf:.4f} | L={L_glob:9.4f} ({dL_pct:+.3f}% vs true)",
        flush=True,
    )
    return row


def run_dataset(
    rec: dict,
    sim_root: Path,
    tree_dir: Path,
    threads: int,
    fastme_bin: str | None,
    vft_bin: str | None,
    done_keys: set[tuple[str, str, str]],
) -> list[dict]:
    ds_id = rec["id"]
    n = int(rec["n_taxa"])
    fa_gz = sim_root / rec["fa_gz"]
    true_gz = sim_root / rec["tree_gz"]
    is_gtr = rec["model"].startswith("GTR")

    base_meta = {
        "dataset": ds_id,
        "group": rec["group"],
        "rep": rec["rep"],
        "n_taxa": n,
        "tree_model": rec["tree_model"],
        "sim_model": "GTR+G4" if is_gtr else "JC",
        "length_bp": rec["length"],
        "blen_mean": rec["rlen"][1],
    }

    # Distance models to evaluate on this dataset
    dist_configs: list[tuple[str, dict]] = [("jc69", dict(metric="jc69", max_dist=5.0))]
    if is_gtr:
        dist_configs.append(("k2p_g1", dict(metric="k2p", gamma=1.0, max_dist=5.0)))

    rows: list[dict] = []
    print(f"\n--- Dataset {ds_id} (n={n:,}, {base_meta['sim_model']}, L={rec['length']}, blen={base_meta['blen_mean']}) ---", flush=True)

    # Pre-check VeryFastTree once per dataset (alignment-based ML baseline)
    vft_cache: tuple[str, float] | None = None
    if vft_bin is not None:
        vft_method = "veryfasttree_gtr" if is_gtr else "veryfasttree_jc"
        if (ds_id, "aln_ml", vft_method) not in done_keys:
            vft_cache = _run_veryfasttree(fa_gz, vft_bin, gtr=is_gtr, threads=threads)

    for dm_label, dm_kw in dist_configs:
        ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, seqtype="dna", threads=threads, **dm_kw)
        ids = ldm.ids
        dm_dense = ldm.to_dense(threads=threads)
        dm_pair = (dm_dense, ids)

        # Ground-truth tree exact Pauplin length on this empirical distance matrix
        with gzip.open(true_gz, "rt", encoding="utf-8") as fh:
            true_nwk = fh.read().strip()
        tr_true = bmel.Tree.from_newick(true_nwk, ids=ids)
        L_true = exact_pauplin_length(tr_true, dm_dense, threads=threads)

        # Record VeryFastTree against the primary distance matrix's Pauplin L(T)
        if dm_label == "jc69" and vft_cache is not None:
            vft_nwk, vft_dt = vft_cache
            vft_method = "veryfasttree_gtr" if is_gtr else "veryfasttree_jc"
            _eval_and_record(
                rows, base_meta, "aln_ml", vft_method, vft_nwk, vft_dt,
                dm_dense, ids, true_gz, L_true, tree_dir, threads,
            )

        def _skip(m: str) -> bool:
            return (ds_id, dm_label, m) in done_keys

        # 1. Exact Delta-Free BME
        t_bme = None
        if not _skip("bmel_bme") or not _skip("bmel_bme_nni") or not _skip("bmel_bme_nni_spr8"):
            t0 = time.perf_counter()
            t_bme = bmel.bme(dm_pair, neg_as_zero=False, threads=threads)
            dt_bme = time.perf_counter() - t0
            if not _skip("bmel_bme"):
                _eval_and_record(rows, base_meta, dm_label, "bmel_bme", t_bme, dt_bme, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 2. BME + BNNI (batch=True)
        t_nni = None
        if t_bme is not None and (not _skip("bmel_bme_nni") or not _skip("bmel_bme_nni_spr8") or not _skip("bmel_bme_nni_spr_unb")):
            t0 = time.perf_counter()
            t_nni = bmel.nni(t_bme, dm_pair, batch=True, neg_as_zero=False, threads=threads)
            dt_nni = time.perf_counter() - t0
            if not _skip("bmel_bme_nni"):
                _eval_and_record(rows, base_meta, dm_label, "bmel_bme_nni", t_nni, dt_bme + dt_nni, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 3. BME + BNNI + BSPR(r=8, batch=True)
        if t_nni is not None and not _skip("bmel_bme_nni_spr8"):
            t0 = time.perf_counter()
            t_spr8 = bmel.spr(t_nni, dm_pair, max_dist=8, batch=True, neg_as_zero=False, threads=threads)
            dt_spr8 = time.perf_counter() - t0
            _eval_and_record(rows, base_meta, dm_label, "bmel_bme_nni_spr8", t_spr8, dt_bme + dt_nni + dt_spr8, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 4. BME + BNNI + BSPR(unbounded, batch=True)
        if t_nni is not None and (n <= 1000 or rec["group"] == "main_n10k") and not _skip("bmel_bme_nni_spr_unb"):
            t0 = time.perf_counter()
            t_spru = bmel.spr(t_nni, dm_pair, max_dist=None, batch=True, neg_as_zero=False, threads=threads)
            dt_spru = time.perf_counter() - t0
            _eval_and_record(rows, base_meta, dm_label, "bmel_bme_nni_spr_unb", t_spru, dt_bme + dt_nni + dt_spru, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 5. Radius-10 & Radius-12 (+ NNI + SPR8) for n >= 1,000
        if n >= 1000:
            for R in (10, 12):
                m_raw = f"bmel_radius{R}"
                m_pol = f"bmel_radius{R}_nni_spr8"
                if not _skip(m_raw) or not _skip(m_pol):
                    t0 = time.perf_counter()
                    t_r = bmel.bme(dm_pair, radius=R, neg_as_zero=False, threads=threads)
                    dt_r = time.perf_counter() - t0
                    if not _skip(m_raw):
                        _eval_and_record(rows, base_meta, dm_label, m_raw, t_r, dt_r, dm_dense, ids, true_gz, L_true, tree_dir, threads)
                    if not _skip(m_pol):
                        t0 = time.perf_counter()
                        t_rn = bmel.nni(t_r, dm_pair, batch=True, neg_as_zero=False, threads=threads)
                        t_rs = bmel.spr(t_rn, dm_pair, max_dist=8, batch=True, neg_as_zero=False, threads=threads)
                        dt_pol = time.perf_counter() - t0
                        _eval_and_record(rows, base_meta, dm_label, m_pol, t_rs, dt_r + dt_pol, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 6. Multi-start (starts=5) + fuse (at n <= 1,000 and main_n10k)
        if (n <= 1000 or rec["group"] == "main_n10k") and not _skip("bmel_starts5_fuse"):
            t0 = time.perf_counter()
            t_ms = bmel.bme(dm_pair, starts=5, fuse=True, seed=42, neg_as_zero=False, threads=threads)
            dt_ms = time.perf_counter() - t0
            _eval_and_record(rows, base_meta, dm_label, "bmel_starts5_fuse", t_ms, dt_ms, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 7. Virtual-Anchor dnc (at n >= 1,000)
        if n >= 1000:
            B = 250 if n == 1000 else 2000
            for tag, kw in [
                ("bmel_dnc_raw", dict(max_size=B, nni=False, spr=False)),
                ("bmel_dnc_nni", dict(max_size=B, nni=True, spr=False, batch=True)),
                ("bmel_dnc_nni_spr8", dict(max_size=B, nni=True, spr=True, spr_radius=8, batch=True)),
            ]:
                if not _skip(tag):
                    t0 = time.perf_counter()
                    t_d = bmel.dnc(dm_pair, neg_as_zero=False, threads=threads, **kw)
                    dt_d = time.perf_counter() - t0
                    _eval_and_record(rows, base_meta, dm_label, tag, t_d, dt_d, dm_dense, ids, true_gz, L_true, tree_dir, threads)

        # 8. FastME & scikit-bio NJ baselines
        # At n <= 1,000, run full FastME suite (NJ, BioNJ, NJ+NNI+SPR, BME+NNI+SPR).
        # At n == 10,000, FastME's single-threaded O(n^3) NJ/BioNJ takes ~10 min each,
        # so run parallel skbio.tree.nj across all replicates and cross-check FastME NJ/BioNJ on rep0.
        if n >= 10_000 and not _skip("skbio_nj"):
            from skbio import DistanceMatrix as SkDM
            from skbio.tree import nj as sk_nj

            sk_dm = SkDM(dm_dense, ids=ids, validate=False)
            t0 = time.perf_counter()
            tr_nj_sk = sk_nj(sk_dm)
            dt_nj = time.perf_counter() - t0
            tr_nj_bmel = bmel.Tree.from_skbio(tr_nj_sk, ids=ids)
            _eval_and_record(
                rows, base_meta, dm_label, "skbio_nj", tr_nj_bmel, dt_nj,
                dm_dense, ids, true_gz, L_true, tree_dir, threads,
            )

        if fastme_bin is not None:
            fme_jobs = []
            if n <= 1000:
                fme_jobs = [
                    ("fastme_nj", "N", False, False),
                    ("fastme_bionj", "I", False, False),
                    ("fastme_nj_nni_spr", "N", True, True),
                    ("fastme_bme_nni_spr", "B", True, True),
                ]
            elif rec["group"] == "main_n10k" and int(rec["rep"]) == 0:
                fme_jobs = [
                    ("fastme_nj", "N", False, False),
                    ("fastme_bionj", "I", False, False),
                ]
            for m_name, m_flag, do_n, do_s in fme_jobs:
                if not _skip(m_name):
                    nwk, dt_f = _run_fastme(dm_dense, ids, fastme_bin, m_flag, nni=do_n, spr=do_s, threads=threads)
                    _eval_and_record(rows, base_meta, dm_label, m_name, nwk, dt_f, dm_dense, ids, true_gz, L_true, tree_dir, threads)

    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sim-dir", type=Path, required=True)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--tree-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--groups", nargs="*", default=None)
    parser.add_argument("--fastme", type=str, default="fastme")
    parser.add_argument("--veryfasttree", type=str, default="VeryFastTree")
    args = parser.parse_args()

    manifest = json.loads((args.sim_dir / "sim_manifest.json").read_text(encoding="utf-8"))
    datasets = manifest["datasets"]
    if args.groups:
        wanted = set(args.groups)
        datasets = [d for d in datasets if d["group"] in wanted]
    else:
        datasets = [d for d in datasets if int(d["n_taxa"]) <= 10_000]

    fastme_bin = args.fastme if (args.fastme and Path(args.fastme).exists()) else shutil.which("fastme")
    vft_bin = args.veryfasttree if (args.veryfasttree and Path(args.veryfasttree).exists()) else shutil.which("VeryFastTree")

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.tree_dir.mkdir(parents=True, exist_ok=True)

    # Save hardware/tool manifest alongside TSV
    meta_out = args.out_tsv.with_suffix(".manifest.json")
    hw = hardware_manifest()
    hw["threads"] = args.threads
    hw["fastme"] = Path(fastme_bin).name if fastme_bin else None
    hw["veryfasttree"] = Path(vft_bin).name if vft_bin else None
    meta_out.write_text(json.dumps(hw, indent=2) + "\n", encoding="utf-8")

    # Resumable TSV append
    done_keys: set[tuple[str, str, str]] = set()
    write_header = not args.out_tsv.exists() or args.out_tsv.stat().st_size == 0
    if not write_header:
        with open(args.out_tsv, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done_keys.add((r["dataset"], r["dist_metric"], r["method"]))

    t_all = time.perf_counter()
    with open(args.out_tsv, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter="\t")
        if write_header:
            writer.writeheader()
            fh.flush()
        for rec in datasets:
            new_rows = run_dataset(
                rec, args.sim_dir, args.tree_dir, args.threads, fastme_bin, vft_bin, done_keys
            )
            for row in new_rows:
                writer.writerow(row)
                done_keys.add((row["dataset"], row["dist_metric"], row["method"]))
            fh.flush()

    print(f"\nBenchmark complete in {time.perf_counter() - t_all:.1f}s -> {args.out_tsv}", flush=True)


if __name__ == "__main__":
    main()

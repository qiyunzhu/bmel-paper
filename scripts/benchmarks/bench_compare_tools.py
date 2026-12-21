#!/usr/bin/env python3
"""Process-isolated comparison of FastME, scikit-bio (main), and bmel.

Implements two clean, de-confounded experiments:
  1. ``recon``: Tree construction (BME / Radius-10 / DnC) across n = 1k..50k
     comparing:
       - In-memory API (bypassing text I/O): skbio dense vs. bmel dense vs. bmel lazy MSA
       - End-to-end PHYLIP file I/O (n <= 10k): FastME vs. skbio vs. bmel
  2. ``refine``: Isolated BNNI and BSPR refinement from a *shared* starting tree
     (precomputed via skbio.tree.nj at n = 1k, 2k, 5k, 10k) across FastME,
     scikit-bio, and bmel (dense exact/batch + lazy matrix-free).

Every run executes in a fresh child process under ``/usr/bin/time -v`` for
strictly isolated peak RSS, total wall time, and compute-only wall time.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

import bmel
from bench_utils import exact_pauplin_length, hardware_manifest, nrf_between_newicks, run_timed_cmd

RECON_FIELDS = [
    "n_taxa",
    "mode",
    "method",
    "threads",
    "dist_precomp_sec",
    "io_load_sec",
    "compute_sec",
    "total_sec",
    "peak_rss_mb",
    "L_global",
    "nrf_vs_skbio",
]

REFINE_FIELDS = [
    "n_taxa",
    "task",
    "mode",
    "method",
    "threads",
    "io_load_sec",
    "compute_sec",
    "total_sec",
    "peak_rss_mb",
    "L_start",
    "L_final",
    "dL_vs_start_pct",
]


def _slice_fasta_gz(src_gz: Path, dst_gz: Path, n_keep: int) -> None:
    """Write the first ``n_keep`` records of a gzipped FASTA alignment."""
    dst_gz.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with gzip.open(src_gz, "rb") as fin, gzip.open(dst_gz, "wb", compresslevel=3) as fout:
        for line in fin:
            if line.startswith(b">"):
                kept += 1
                if kept > n_keep:
                    break
            fout.write(line)


_RECON_WORKER = r"""
import gzip, json, sys, time
from pathlib import Path
import numpy as np

method = sys.argv[1]
dm_npy = Path(sys.argv[2])
ids_json = Path(sys.argv[3])
phy_path = Path(sys.argv[4])
fa_gz = Path(sys.argv[5])
threads = int(sys.argv[6])
out_nwk = Path(sys.argv[7])
out_json = Path(sys.argv[8])

ids = tuple(json.loads(ids_json.read_text(encoding="utf-8")))

t0 = time.perf_counter()
if method in ("skbio_bme_f64", "skbio_bme_f32", "skbio_nj_f64"):
    from skbio import DistanceMatrix
    from skbio.tree import bme as sk_bme, nj as sk_nj
    mat = np.load(dm_npy)
    if method == "skbio_bme_f32":
        mat = mat.astype(np.float32, copy=False)
    dm = DistanceMatrix(mat, ids=ids, validate=False)
    t1 = time.perf_counter()
    if method == "skbio_nj_f64":
        tr = sk_nj(dm)
    else:
        tr = sk_bme(dm, neg_as_zero=False)
    t2 = time.perf_counter()
    nwk = str(tr).strip()
elif method == "skbio_bme_phy":
    from skbio import DistanceMatrix
    from skbio.tree import bme as sk_bme
    dm = DistanceMatrix.read(str(phy_path), format="phylip_dm", verify=False, layout="square", strict=False)
    t1 = time.perf_counter()
    tr = sk_bme(dm, neg_as_zero=False)
    t2 = time.perf_counter()
    nwk = str(tr).strip()
elif method == "bmel_bme_dense_f64":
    import bmel
    mat = np.load(dm_npy)
    t1 = time.perf_counter()
    tr = bmel.bme((mat, ids), neg_as_zero=False, threads=threads)
    t2 = time.perf_counter()
    nwk = tr.to_newick()
elif method == "bmel_bme_phy":
    import bmel
    mat, phy_ids = bmel.read_phylip_dm(phy_path)
    t1 = time.perf_counter()
    tr = bmel.bme((mat, phy_ids), neg_as_zero=False, threads=threads)
    t2 = time.perf_counter()
    nwk = tr.to_newick()
elif method in ("bmel_bme_lazy_msa", "bmel_radius10_lazy_msa", "bmel_dnc_B2k_nni_lazy_msa"):
    import bmel
    ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=threads)
    t1 = time.perf_counter()
    if method == "bmel_bme_lazy_msa":
        tr = bmel.bme(ldm, neg_as_zero=False, threads=threads)
    elif method == "bmel_radius10_lazy_msa":
        tr = bmel.bme(ldm, radius=10, neg_as_zero=False, threads=threads)
    else:
        tr = bmel.dnc(ldm, max_size=2000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
    t2 = time.perf_counter()
    nwk = tr.to_newick()
else:
    raise ValueError(f"Unknown recon method: {method}")

out_nwk.write_text(nwk + "\n", encoding="utf-8")
out_json.write_text(json.dumps({
    "io_load_sec": round(t1 - t0, 4),
    "compute_sec": round(t2 - t1, 4),
}), encoding="utf-8")
"""


_REFINE_WORKER = r"""
import json, sys, time
from pathlib import Path
import numpy as np

method = sys.argv[1]
start_nwk = Path(sys.argv[2])
dm_npy = Path(sys.argv[3])
ids_json = Path(sys.argv[4])
fa_gz = Path(sys.argv[5])
threads = int(sys.argv[6])
out_nwk = Path(sys.argv[7])
out_json = Path(sys.argv[8])

ids = tuple(json.loads(ids_json.read_text(encoding="utf-8")))

t0 = time.perf_counter()
if method in ("skbio_bnni", "skbio_bspr"):
    from io import StringIO
    from skbio import DistanceMatrix, TreeNode
    from skbio.tree import nni as sk_nni, spr as sk_spr
    mat = np.load(dm_npy)
    dm = DistanceMatrix(mat, ids=ids, validate=False)
    tr0 = TreeNode.read(StringIO(start_nwk.read_text(encoding="utf-8")))
    t1 = time.perf_counter()
    if method == "skbio_bnni":
        tr = sk_nni(tr0, dm, balanced=True, neg_as_zero=False)
    else:
        tr = sk_spr(tr0, dm, balanced=True, neg_as_zero=False)
    t2 = time.perf_counter()
    nwk = str(tr).strip()
elif method.endswith("_lazy"):
    import bmel
    ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=threads)
    tr0 = bmel.Tree.from_newick(start_nwk, ids=ldm.ids)
    t1 = time.perf_counter()
    if method == "bmel_bnni_batch_lazy":
        tr = bmel.nni(tr0, ldm, batch=True, neg_as_zero=False, threads=threads)
    elif method == "bmel_bspr_batch_r8_lazy":
        tr = bmel.spr(tr0, ldm, max_dist=8, batch=True, neg_as_zero=False, threads=threads)
    else:
        raise ValueError(method)
    t2 = time.perf_counter()
    nwk = tr.to_newick()
else:
    import bmel
    mat = np.load(dm_npy)
    tr0 = bmel.Tree.from_newick(start_nwk, ids=ids)
    t1 = time.perf_counter()
    if method == "bmel_bnni_exact_dense":
        tr = bmel.nni(tr0, (mat, ids), batch=False, neg_as_zero=False, threads=threads)
    elif method == "bmel_bnni_batch_dense":
        tr = bmel.nni(tr0, (mat, ids), batch=True, neg_as_zero=False, threads=threads)
    elif method == "bmel_bspr_exact_unb_dense":
        tr = bmel.spr(tr0, (mat, ids), max_dist=None, batch=False, neg_as_zero=False, threads=threads)
    elif method == "bmel_bspr_batch_unb_dense":
        tr = bmel.spr(tr0, (mat, ids), max_dist=None, batch=True, neg_as_zero=False, threads=threads)
    elif method == "bmel_bspr_batch_r8_dense":
        tr = bmel.spr(tr0, (mat, ids), max_dist=8, batch=True, neg_as_zero=False, threads=threads)
    else:
        raise ValueError(method)
    t2 = time.perf_counter()
    nwk = tr.to_newick()

out_nwk.write_text(nwk + "\n", encoding="utf-8")
out_json.write_text(json.dumps({
    "io_load_sec": round(t1 - t0, 4),
    "compute_sec": round(t2 - t1, 4),
}), encoding="utf-8")
"""


def _dataset_for_size(sim_dir: Path, work_dir: Path, n: int) -> Path:
    if n == 1_000:
        return sim_dir / "main_n1k" / "main_n1k.rep0.fa.gz"
    if n == 10_000:
        return sim_dir / "main_n10k" / "main_n10k.rep0.fa.gz"
    if n == 100_000:
        return sim_dir / "main_n100k" / "main_n100k.rep0.fa.gz"
    dst = work_dir / f"slice_n{n}.fa.gz"
    if not dst.exists():
        src = sim_dir / ("main_n10k/main_n10k.rep0.fa.gz" if n < 10_000 else "main_n100k/main_n100k.rep0.fa.gz")
        _slice_fasta_gz(src, dst, n)
    return dst


def run_recon(args, env: dict[str, str], work_dir: Path, fastme_bin: str | None) -> None:
    out_tsv = args.out_dir / "compare_recon.tsv"
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.with_suffix(".manifest.json").write_text(
        json.dumps({**hardware_manifest(), "threads": args.threads, "fastme": Path(fastme_bin).name if fastme_bin else None}, indent=2) + "\n",
        encoding="utf-8",
    )

    done: set[tuple[int, str]] = set()
    write_hdr = not out_tsv.exists() or out_tsv.stat().st_size == 0
    if not write_hdr:
        with open(out_tsv, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done.add((int(r["n_taxa"]), r["method"]))

    sizes = [1_000, 5_000, 10_000, 20_000, 50_000]
    with open(out_tsv, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=RECON_FIELDS, delimiter="\t")
        if write_hdr:
            writer.writeheader()
            fh.flush()

        for n in sizes:
            jobs: list[tuple[str, str]] = [
                ("in_memory", "skbio_bme_f64"),
                ("in_memory", "bmel_bme_dense_f64"),
                ("lazy_msa", "bmel_bme_lazy_msa"),
                ("lazy_msa", "bmel_radius10_lazy_msa"),
            ]
            if n >= 10_000:
                jobs.append(("in_memory", "skbio_bme_f32"))
                jobs.append(("lazy_msa", "bmel_dnc_B2k_nni_lazy_msa"))
            if n <= 10_000:
                jobs.append(("in_memory", "skbio_nj_f64"))
                if fastme_bin:
                    jobs.append(("phylip", "fastme_bme_phy"))
                jobs.append(("phylip", "skbio_bme_phy"))
                jobs.append(("phylip", "bmel_bme_phy"))

            if all((n, m) in done for _, m in jobs):
                print(f"\n=== RECON Comparison n={n:,} [ALL DONE] ===", flush=True)
                continue

            fa_gz = _dataset_for_size(args.sim_dir, work_dir, n)
            print(f"\n=== RECON Comparison n={n:,} (T={args.threads}) ===", flush=True)
            t0 = time.perf_counter()
            ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=args.threads)
            dm_mat = ldm.to_dense(threads=args.threads)
            dt_pre = time.perf_counter() - t0
            ids = ldm.ids

            sub_dir = work_dir / f"recon_n{n}"
            sub_dir.mkdir(parents=True, exist_ok=True)
            dm_npy = sub_dir / "dm.npy"
            ids_json = sub_dir / "ids.json"
            phy_path = sub_dir / "dm.phy"
            np.save(dm_npy, dm_mat)
            ids_json.write_text(json.dumps(list(ids)), encoding="utf-8")
            if n <= 10_000 and any((n, m) not in done for mode, m in jobs if mode == "phylip"):
                bmel.write_phylip_dm(dm_mat, ids, path=phy_path, layout="square", precision=12)

            ref_dir = args.out_dir / "ref_trees"
            ref_dir.mkdir(parents=True, exist_ok=True)
            skbio_ref_nwk = ref_dir / f"recon_n{n}_skbio_bme_f64.nwk"

            for mode, m in jobs:
                if (n, m) in done:
                    print(f"  [SKIP] n={n} {m}", flush=True)
                    continue
                out_nwk = skbio_ref_nwk if m == "skbio_bme_f64" else (sub_dir / f"{m}.nwk")
                out_json = sub_dir / f"{m}.json"
                if m == "fastme_bme_phy":
                    wall, peak_mb, _ = run_timed_cmd(
                        [fastme_bin, "-i", str(phy_path), "-o", str(out_nwk), "-m", "B", "-T", str(args.threads)],
                        env=env,
                    )
                    io_s, comp_s = 0.0, round(wall, 4)
                else:
                    wall, peak_mb, _ = run_timed_cmd(
                        [
                            sys.executable, "-c", _RECON_WORKER,
                            m, str(dm_npy), str(ids_json), str(phy_path), str(fa_gz),
                            str(args.threads), str(out_nwk), str(out_json),
                        ],
                        env=env,
                    )
                    w = json.loads(out_json.read_text(encoding="utf-8"))
                    io_s, comp_s = w["io_load_sec"], w["compute_sec"]

                tr_eval = bmel.Tree.from_newick(out_nwk, ids=ids)
                L_glob = exact_pauplin_length(tr_eval, dm_mat, threads=args.threads)
                if m == "skbio_bme_f64":
                    nrf_sk_val = "0.0"
                    nrf_disp = "0.0000"
                elif skbio_ref_nwk.exists():
                    nrf_sk = nrf_between_newicks(out_nwk, skbio_ref_nwk)
                    nrf_sk_val = str(round(nrf_sk, 6))
                    nrf_disp = f"{nrf_sk:.4f}"
                else:
                    nrf_sk_val = "NaN"
                    nrf_disp = "NaN"

                row = {
                    "n_taxa": n,
                    "mode": mode,
                    "method": m,
                    "threads": args.threads,
                    "dist_precomp_sec": round(dt_pre, 4),
                    "io_load_sec": io_s,
                    "compute_sec": comp_s,
                    "total_sec": round(wall, 4),
                    "peak_rss_mb": round(peak_mb, 1),
                    "L_global": round(L_glob, 6),
                    "nrf_vs_skbio": nrf_sk_val,
                }
                writer.writerow(row)
                fh.flush()
                done.add((n, m))
                print(
                    f"  {mode:9s} | {m:25s} | io={io_s:6.2f}s comp={comp_s:7.2f}s tot={wall:7.2f}s | "
                    f"RSS={peak_mb:8.1f} MiB | L={L_glob:9.4f} | nRF_sk={nrf_disp}",
                    flush=True,
                )

            # Free large scratch matrices before moving to next size
            shutil.rmtree(sub_dir, ignore_errors=True)
            del dm_mat


def run_refine(args, env: dict[str, str], work_dir: Path, fastme_bin: str | None) -> None:
    from skbio import DistanceMatrix as SkDM
    from skbio.tree import nj as sk_nj

    out_tsv = args.out_dir / "compare_refine.tsv"
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.with_suffix(".manifest.json").write_text(
        json.dumps({**hardware_manifest(), "threads": args.threads, "fastme": Path(fastme_bin).name if fastme_bin else None}, indent=2) + "\n",
        encoding="utf-8",
    )

    done: set[tuple[int, str, str]] = set()
    write_hdr = not out_tsv.exists() or out_tsv.stat().st_size == 0
    if not write_hdr:
        with open(out_tsv, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done.add((int(r["n_taxa"]), r["task"], r["method"]))

    sizes = [1_000, 2_000, 5_000, 10_000]
    with open(out_tsv, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=REFINE_FIELDS, delimiter="\t")
        if write_hdr:
            writer.writeheader()
            fh.flush()

        for n in sizes:
            fa_gz = _dataset_for_size(args.sim_dir, work_dir, n)
            print(f"\n=== REFINE (Common NJ Start) n={n:,} (T={args.threads}) ===", flush=True)
            ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=args.threads)
            dm_mat = ldm.to_dense(threads=args.threads)
            ids = ldm.ids

            sub_dir = work_dir / f"refine_n{n}"
            sub_dir.mkdir(parents=True, exist_ok=True)
            dm_npy = sub_dir / "dm.npy"
            ids_json = sub_dir / "ids.json"
            phy_path = sub_dir / "dm.phy"
            start_nwk = sub_dir / "start_nj.nwk"

            np.save(dm_npy, dm_mat)
            ids_json.write_text(json.dumps(list(ids)), encoding="utf-8")
            if n <= 5_000:
                bmel.write_phylip_dm(dm_mat, ids, path=phy_path, layout="square", precision=12)

            # Common starting tree via parallel skbio.tree.nj
            t0 = time.perf_counter()
            tr_nj = sk_nj(SkDM(dm_mat, ids=ids, validate=False))
            start_nwk.write_text(str(tr_nj).strip() + "\n", encoding="utf-8")
            tr_start_bmel = bmel.Tree.from_newick(start_nwk, ids=ids)
            L_start = exact_pauplin_length(tr_start_bmel, dm_mat, threads=args.threads)
            print(f"  Common NJ start tree computed in {time.perf_counter() - t0:.2f}s (L_start={L_start:.6f})", flush=True)

            # BNNI & BSPR jobs
            jobs: list[tuple[str, str, str]] = [
                ("bnni", "in_memory", "skbio_bnni"),
                ("bnni", "in_memory", "bmel_bnni_exact_dense"),
                ("bnni", "in_memory", "bmel_bnni_batch_dense"),
                ("bnni", "lazy_msa", "bmel_bnni_batch_lazy"),
                ("bspr", "in_memory", "bmel_bspr_batch_unb_dense"),
                ("bspr", "in_memory", "bmel_bspr_batch_r8_dense"),
                ("bspr", "lazy_msa", "bmel_bspr_batch_r8_lazy"),
            ]
            if fastme_bin and n <= 5_000:
                jobs.insert(0, ("bnni", "phylip", "fastme_bnni"))
            if fastme_bin and n <= 2_000:
                jobs.append(("bspr", "phylip", "fastme_bspr"))
            if n <= 5_000:
                jobs.append(("bspr", "in_memory", "skbio_bspr"))
            if n <= 2_000:
                jobs.append(("bspr", "in_memory", "bmel_bspr_exact_unb_dense"))

            for task, mode, m in jobs:
                if (n, task, m) in done:
                    print(f"  [SKIP] n={n} {task} {m}", flush=True)
                    continue
                out_nwk = sub_dir / f"{task}_{m}.nwk"
                out_json = sub_dir / f"{task}_{m}.json"
                if m in ("fastme_bnni", "fastme_bspr"):
                    flag = "-n" if m == "fastme_bnni" else "-s"
                    wall, peak_mb, _ = run_timed_cmd(
                        [fastme_bin, "-i", str(phy_path), "-u", str(start_nwk), "-o", str(out_nwk), flag, "-T", str(args.threads)],
                        env=env,
                    )
                    io_s, comp_s = 0.0, round(wall, 4)
                else:
                    wall, peak_mb, _ = run_timed_cmd(
                        [
                            sys.executable, "-c", _REFINE_WORKER,
                            m, str(start_nwk), str(dm_npy), str(ids_json), str(fa_gz),
                            str(args.threads), str(out_nwk), str(out_json),
                        ],
                        env=env,
                    )
                    w = json.loads(out_json.read_text(encoding="utf-8"))
                    io_s, comp_s = w["io_load_sec"], w["compute_sec"]

                tr_fin = bmel.Tree.from_newick(out_nwk, ids=ids)
                L_fin = exact_pauplin_length(tr_fin, dm_mat, threads=args.threads)
                dL_pct = 100.0 * (L_fin - L_start) / L_start

                row = {
                    "n_taxa": n,
                    "task": task,
                    "mode": mode,
                    "method": m,
                    "threads": args.threads,
                    "io_load_sec": io_s,
                    "compute_sec": comp_s,
                    "total_sec": round(wall, 4),
                    "peak_rss_mb": round(peak_mb, 1),
                    "L_start": round(L_start, 6),
                    "L_final": round(L_fin, 6),
                    "dL_vs_start_pct": round(dL_pct, 4),
                }
                writer.writerow(row)
                fh.flush()
                done.add((n, task, m))
                print(
                    f"  {task:4s} | {m:26s} | io={io_s:5.2f}s comp={comp_s:7.2f}s tot={wall:7.2f}s | "
                    f"RSS={peak_mb:7.1f} MiB | dL={dL_pct:+.3f}%",
                    flush=True,
                )

            shutil.rmtree(sub_dir, ignore_errors=True)
            del dm_mat


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sim-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--parts", nargs="+", choices=["recon", "refine"], default=["recon", "refine"])
    parser.add_argument("--fastme", type=str, default="fastme")
    args = parser.parse_args()

    fastme_bin = args.fastme if (args.fastme and Path(args.fastme).exists()) else shutil.which("fastme")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"

    args.work_dir.mkdir(parents=True, exist_ok=True)
    if "recon" in args.parts:
        run_recon(args, env, args.work_dir, fastme_bin)
    if "refine" in args.parts:
        run_refine(args, env, args.work_dir, fastme_bin)


if __name__ == "__main__":
    main()

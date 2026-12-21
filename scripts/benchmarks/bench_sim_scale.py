#!/usr/bin/env python3
"""Process-isolated scalability, peak-RSS, and accuracy benchmark for large AliSim datasets (100k - 10M).

Launches each (dataset, method) pair in a fresh child process under
``/usr/bin/time -v`` so maximum resident set size (peak RSS) is strictly
isolated and accurate.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from bench_utils import hardware_manifest, nrf_between_newicks, run_timed_cmd

FIELDNAMES = [
    "dataset",
    "group",
    "rep",
    "n_taxa",
    "method",
    "threads",
    "load_sec",
    "compute_sec",
    "total_sec",
    "peak_rss_mb",
    "nrf_true",
    "tree_file",
]

# Worker snippet executed in an isolated child process
_WORKER_CODE = r"""
import gzip, json, sys, time
from pathlib import Path
import bmel

fa_gz = Path(sys.argv[1])
method = sys.argv[2]
threads = int(sys.argv[3])
out_tree_gz = Path(sys.argv[4])
out_json = Path(sys.argv[5])

t0 = time.perf_counter()
ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=threads)
dt_load = time.perf_counter() - t0

t1 = time.perf_counter()
if method == "bmel_bme":
    tr = bmel.bme(ldm, neg_as_zero=False, threads=threads)
elif method == "bmel_bme_nni":
    tr = bmel.bme(ldm, neg_as_zero=False, threads=threads)
    tr = bmel.nni(tr, ldm, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_radius10":
    tr = bmel.bme(ldm, radius=10, neg_as_zero=False, threads=threads)
elif method == "bmel_radius10_nni":
    tr = bmel.bme(ldm, radius=10, neg_as_zero=False, threads=threads)
    tr = bmel.nni(tr, ldm, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_radius12":
    tr = bmel.bme(ldm, radius=12, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B2k_raw":
    tr = bmel.dnc(ldm, max_size=2000, nni=False, spr=False, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B2k_nni":
    tr = bmel.dnc(ldm, max_size=2000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B5k_nni":
    tr = bmel.dnc(ldm, max_size=5000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B5k_nni_spr8":
    tr = bmel.dnc(ldm, max_size=5000, nni=True, spr=True, spr_radius=8, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B10k_nni":
    tr = bmel.dnc(ldm, max_size=10000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
else:
    raise ValueError(f"Unknown method: {method}")
dt_comp = time.perf_counter() - t1

out_tree_gz.parent.mkdir(parents=True, exist_ok=True)
with gzip.open(out_tree_gz, "wt", encoding="utf-8", compresslevel=3) as fh:
    fh.write(tr.to_newick())
    fh.write("\n")

out_json.write_text(json.dumps({
    "n_taxa": tr.n_taxa,
    "load_sec": round(dt_load, 3),
    "compute_sec": round(dt_comp, 3),
    "total_sec": round(dt_load + dt_comp, 3),
    "total_length": round(float(tr.total_length), 4),
}), encoding="utf-8")
"""


def _read_ids_from_fa_gz(fa_gz: Path) -> tuple[str, ...]:
    import gzip
    ids: list[str] = []
    with gzip.open(fa_gz, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                ids.append(line[1:].strip().split()[0].decode("ascii"))
    return tuple(ids)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sim-dir", type=Path, required=True)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--tree-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--groups", nargs="*", default=["main_n100k", "main_n1m"])
    parser.add_argument("--reps", nargs="*", type=int, default=None)
    parser.add_argument("--methods", nargs="*", default=None)
    parser.add_argument("--veryfasttree", type=str, default="VeryFastTree")
    args = parser.parse_args()

    manifest = json.loads((args.sim_dir / "sim_manifest.json").read_text(encoding="utf-8"))
    datasets = [d for d in manifest["datasets"] if d["group"] in set(args.groups)]
    if args.reps is not None:
        wanted_reps = set(args.reps)
        datasets = [d for d in datasets if int(d["rep"]) in wanted_reps]

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.tree_dir.mkdir(parents=True, exist_ok=True)

    meta_out = args.out_tsv.with_suffix(".manifest.json")
    hw = hardware_manifest()
    hw["threads"] = args.threads
    meta_out.write_text(json.dumps(hw, indent=2) + "\n", encoding="utf-8")

    done: set[tuple[str, str, int]] = set()
    write_header = not args.out_tsv.exists() or args.out_tsv.stat().st_size == 0
    if not write_header:
        with open(args.out_tsv, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done.add((r["dataset"], r["method"], int(r["threads"])))

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"

    with open(args.out_tsv, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter="\t")
        if write_header:
            writer.writeheader()
            fh.flush()

        for rec in datasets:
            ds_id = rec["id"]
            n = int(rec["n_taxa"])
            fa_gz = args.sim_dir / rec["fa_gz"]
            true_gz = args.sim_dir / rec["tree_gz"]

            if args.methods:
                methods = list(args.methods)
            elif n <= 100_000:
                if int(rec["rep"]) == 0:
                    methods = [
                        "bmel_bme",
                        "bmel_bme_nni",
                        "bmel_radius10",
                        "bmel_radius12",
                        "bmel_dnc_B2k_raw",
                        "bmel_dnc_B2k_nni",
                        "bmel_dnc_B5k_nni",
                        "bmel_dnc_B5k_nni_spr8",
                    ]
                else:
                    methods = [
                        "bmel_radius10",
                        "bmel_dnc_B2k_raw",
                        "bmel_dnc_B2k_nni",
                        "bmel_dnc_B5k_nni",
                        "bmel_dnc_B5k_nni_spr8",
                    ]
            elif n <= 1_000_000:
                methods = [
                    "bmel_dnc_B2k_raw",
                    "bmel_dnc_B2k_nni",
                    "bmel_dnc_B5k_nni",
                    "bmel_dnc_B10k_nni",
                ]
            else:
                methods = ["bmel_dnc_B2k_nni", "bmel_dnc_B5k_nni"]

            print(f"\n=== Scale Dataset {ds_id} (n={n:,}, T={args.threads}) ===", flush=True)

            for m in methods:
                if (ds_id, m, args.threads) in done:
                    print(f"  [SKIP] {ds_id} / {m}", flush=True)
                    continue
                rel_tree = f"{rec['group']}/{ds_id}.jc69.{m}.T{args.threads}.nwk.gz"
                out_tree = args.tree_dir / rel_tree
                tmp_json = args.out_tsv.parent / f"._tmp_{ds_id}_{m}.json"
                tmp_json.unlink(missing_ok=True)

                if m == "veryfasttree_jc":
                    import gzip, tempfile
                    with tempfile.TemporaryDirectory(prefix="bmel_vft_") as td:
                        tmp_nwk = Path(td) / "vft.nwk"
                        wall, peak_mb, _ = run_timed_cmd(
                            [args.veryfasttree, "-nt", "-threads", str(args.threads), "-quiet", "-out", str(tmp_nwk), str(fa_gz)],
                            env=env,
                        )
                        out_tree.parent.mkdir(parents=True, exist_ok=True)
                        with open(tmp_nwk, "rt", encoding="utf-8") as src_fh, gzip.open(out_tree, "wt", encoding="utf-8", compresslevel=3) as dst_fh:
                            dst_fh.write(src_fh.read())
                    w = {"load_sec": 0.0, "compute_sec": round(wall, 3)}
                else:
                    wall, peak_mb, _ = run_timed_cmd(
                        [sys.executable, "-c", _WORKER_CODE, str(fa_gz), m, str(args.threads), str(out_tree), str(tmp_json)],
                        env=env,
                    )
                    w = json.loads(tmp_json.read_text(encoding="utf-8"))
                    tmp_json.unlink(missing_ok=True)

                nrf = nrf_between_newicks(out_tree, true_gz)
                row = {
                    "dataset": ds_id,
                    "group": rec["group"],
                    "rep": rec["rep"],
                    "n_taxa": n,
                    "method": m,
                    "threads": args.threads,
                    "load_sec": w["load_sec"],
                    "compute_sec": w["compute_sec"],
                    "total_sec": round(wall, 3),
                    "peak_rss_mb": round(peak_mb, 1),
                    "nrf_true": round(nrf, 6),
                    "tree_file": rel_tree,
                }
                writer.writerow(row)
                fh.flush()
                done.add((ds_id, m, args.threads))
                print(
                    f"  {m:22s} | load={w['load_sec']:6.2f}s comp={w['compute_sec']:7.2f}s "
                    f"total={wall:7.2f}s | RSS={peak_mb:7.1f} MiB | nRF={nrf:.4f}",
                    flush=True,
                )


if __name__ == "__main__":
    main()

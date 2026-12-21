#!/usr/bin/env python3
"""Multi-core strong-scaling benchmark across thread counts T = 1, 2, 4, 8, 16.

Each (dataset, method, T) runs in a fresh child process pinned to cores
``0..(T-1)`` via ``taskset`` under ``/usr/bin/time -v``.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

from bench_utils import hardware_manifest, run_timed_cmd

FIELDNAMES = [
    "dataset",
    "n_taxa",
    "method",
    "threads",
    "load_sec",
    "compute_sec",
    "total_sec",
    "peak_rss_mb",
]

_WORKER = r"""
import json, sys, time
from pathlib import Path
import bmel

fa_gz = Path(sys.argv[1])
method = sys.argv[2]
threads = int(sys.argv[3])
out_json = Path(sys.argv[4])

t0 = time.perf_counter()
ldm = bmel.LazyDistanceMatrix.from_msa(fa_gz, metric="jc69", seqtype="dna", max_dist=5.0, threads=threads)
if method.endswith("_dense"):
    dm = (ldm.to_dense(threads=threads), ldm.ids)
else:
    dm = ldm
dt_load = time.perf_counter() - t0

t1 = time.perf_counter()
if method in ("bmel_bme_dense", "bmel_bme_lazy"):
    tr = bmel.bme(dm, neg_as_zero=False, threads=threads)
elif method == "bmel_radius10_lazy":
    tr = bmel.bme(dm, radius=10, neg_as_zero=False, threads=threads)
elif method in ("bmel_bme_nni_dense", "bmel_bme_nni_lazy"):
    tr = bmel.bme(dm, neg_as_zero=False, threads=threads)
    tr = bmel.nni(tr, dm, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_bme_nni_spr8_dense":
    tr = bmel.bme(dm, neg_as_zero=False, threads=threads)
    tr = bmel.nni(tr, dm, batch=True, neg_as_zero=False, threads=threads)
    tr = bmel.spr(tr, dm, max_dist=8, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B2k_nni_lazy":
    tr = bmel.dnc(dm, max_size=2000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
elif method == "bmel_dnc_B5k_nni_lazy":
    tr = bmel.dnc(dm, max_size=5000, nni=True, spr=False, batch=True, neg_as_zero=False, threads=threads)
else:
    raise ValueError(f"Unknown method: {method}")
dt_comp = time.perf_counter() - t1

out_json.write_text(json.dumps({
    "load_sec": round(dt_load, 4),
    "compute_sec": round(dt_comp, 4),
    "total_length": round(float(tr.total_length), 4),
}), encoding="utf-8")
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sim-dir", type=Path, required=True)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--threads-list", nargs="+", type=int, default=[1, 2, 4, 8, 16])
    args = parser.parse_args()

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.out_tsv.with_suffix(".manifest.json").write_text(
        json.dumps({**hardware_manifest(), "threads_list": args.threads_list}, indent=2) + "\n",
        encoding="utf-8",
    )

    done: set[tuple[str, str, int]] = set()
    write_hdr = not args.out_tsv.exists() or args.out_tsv.stat().st_size == 0
    if not write_hdr:
        with open(args.out_tsv, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done.add((r["dataset"], r["method"], int(r["threads"])))

    plan = [
        (
            "main_n10k.rep0",
            10_000,
            args.sim_dir / "main_n10k" / "main_n10k.rep0.fa.gz",
            [
                "bmel_bme_dense",
                "bmel_bme_lazy",
                "bmel_radius10_lazy",
                "bmel_bme_nni_dense",
                "bmel_bme_nni_spr8_dense",
            ],
        ),
        (
            "main_n100k.rep0",
            100_000,
            args.sim_dir / "main_n100k" / "main_n100k.rep0.fa.gz",
            [
                "bmel_bme_lazy",
                "bmel_radius10_lazy",
                "bmel_dnc_B2k_nni_lazy",
                "bmel_dnc_B5k_nni_lazy",
            ],
        ),
    ]

    with open(args.out_tsv, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter="\t")
        if write_hdr:
            writer.writeheader()
            fh.flush()

        for ds_id, n, fa_gz, methods in plan:
            print(f"\n=== Strong Scaling {ds_id} (n={n:,}) ===", flush=True)
            for m in methods:
                for T in args.threads_list:
                    if (ds_id, m, T) in done:
                        print(f"  [SKIP] {ds_id} {m} T={T}", flush=True)
                        continue
                    env = os.environ.copy()
                    env["OMP_NUM_THREADS"] = str(T)
                    env["OMP_PROC_BIND"] = "close"
                    env["OMP_PLACES"] = "cores"
                    tmp_json = args.out_tsv.parent / f"._tmp_thr_{ds_id}_{m}_T{T}.json"
                    tmp_json.unlink(missing_ok=True)
                    cmd = [
                        "taskset", "-c", f"0-{T - 1}",
                        sys.executable, "-c", _WORKER,
                        str(fa_gz), m, str(T), str(tmp_json),
                    ]
                    wall, peak_mb, _ = run_timed_cmd(cmd, env=env)
                    w = json.loads(tmp_json.read_text(encoding="utf-8"))
                    tmp_json.unlink(missing_ok=True)
                    row = {
                        "dataset": ds_id,
                        "n_taxa": n,
                        "method": m,
                        "threads": T,
                        "load_sec": w["load_sec"],
                        "compute_sec": w["compute_sec"],
                        "total_sec": round(wall, 4),
                        "peak_rss_mb": round(peak_mb, 1),
                    }
                    writer.writerow(row)
                    fh.flush()
                    done.add((ds_id, m, T))
                    print(
                        f"  {m:24s} | T={T:2d} | load={w['load_sec']:6.2f}s comp={w['compute_sec']:7.2f}s "
                        f"tot={wall:7.2f}s | RSS={peak_mb:7.1f} MiB",
                        flush=True,
                    )


if __name__ == "__main__":
    main()

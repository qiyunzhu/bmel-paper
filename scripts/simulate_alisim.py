#!/usr/bin/env python3
"""Deterministic AliSim (IQ-TREE 3) simulation driver for bmel benchmarks.

Generates all simulated DNA alignments and ground-truth Newick trees specified
in ``data/README.md``, pre-shuffles FASTA record order once per replicate with a
fixed deterministic seed, compresses outputs (``.fa.gz`` and ``.tree.gz``),
computes empirical p-distance / JC69 saturation diagnostics, and writes a
machine-readable ``sim_manifest.json``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class SimSpec:
    group: str
    n_taxa: int
    n_reps: int
    tree_model: str       # AliSim RANDOM{...} spec without /n
    model: str            # AliSim -m model string
    length: int           # sequence length in bp
    rlen: tuple[float, float, float]  # (min, mean, max) for AliSim -rlen
    base_seed: int
    gz_level: int = 6


GTR_G4 = "GTR{1.0/4.0/1.0/1.0/4.0/1.0}+F{0.3/0.2/0.2/0.3}+G4{1.0}"
BD_UNBAL = "bd{0.526/0.474}"

SPECS: list[SimSpec] = [
    # 1. Main n-scaling sweep (yh, JC, L=2000, mean blen=0.05)
    SimSpec("main_n100",       100,       5, "yh",     "JC",    2000, (0.001, 0.05, 1.0), 1000),
    SimSpec("main_n1k",        1_000,     5, "yh",     "JC",    2000, (0.001, 0.05, 1.0), 1100),
    SimSpec("main_n10k",       10_000,    5, "yh",     "JC",    2000, (0.001, 0.05, 1.0), 1200),
    SimSpec("main_n100k",      100_000,   3, "yh",     "JC",    2000, (0.001, 0.05, 1.0), 1300, gz_level=5),
    SimSpec("main_n1m",        1_000_000, 1, "yh",     "JC",    2000, (0.001, 0.05, 1.0), 1400, gz_level=3),
    SimSpec("main_n10m",       10_000_000, 1, "yh",    "JC",    2000, (0.001, 0.05, 1.0), 1500, gz_level=3),
    # 2. 1-factor sensitivity sweeps at n=1,000 (5 replicates each)
    SimSpec("model_gtrg4_n1k", 1_000,     5, "yh",     GTR_G4,  2000, (0.001, 0.05, 1.0), 2100),
    SimSpec("len_500_n1k",     1_000,     5, "yh",     "JC",    500,  (0.001, 0.05, 1.0), 2200),
    SimSpec("len_10000_n1k",   1_000,     5, "yh",     "JC",    10000, (0.001, 0.05, 1.0), 2300),
    SimSpec("blen_0.01_n1k",   1_000,     5, "yh",     "JC",    2000, (0.001, 0.01, 0.5), 2400),
    SimSpec("blen_0.15_n1k",   1_000,     5, "yh",     "JC",    2000, (0.001, 0.15, 2.0), 2500),
    SimSpec("tree_bd_n1k",     1_000,     5, BD_UNBAL, "JC",    2000, (0.001, 0.05, 1.0), 2600),
    # 3. Secondary 1-factor sensitivity sweeps at n=10,000 (5 replicates each)
    SimSpec("model_gtrg4_n10k", 10_000,   5, "yh",     GTR_G4,  2000, (0.001, 0.05, 1.0), 3100),
    SimSpec("len_500_n10k",     10_000,   5, "yh",     "JC",    500,  (0.001, 0.05, 1.0), 3200),
    SimSpec("blen_0.15_n10k",   10_000,   5, "yh",     "JC",    2000, (0.001, 0.15, 2.0), 3300),
    SimSpec("tree_bd_n10k",     10_000,   5, BD_UNBAL, "JC",    2000, (0.001, 0.05, 1.0), 3400),
]


def _compress_file(src: Path, dst_gz: Path, level: int, threads: int) -> None:
    """Compress ``src`` to ``dst_gz`` using ``pigz`` when available, else Python gzip."""
    pigz = shutil.which("pigz")
    tmp = dst_gz.with_suffix(dst_gz.suffix + ".tmp")
    if pigz is not None:
        with open(tmp, "wb") as out_fh:
            subprocess.run(
                [pigz, f"-{level}", "-p", str(min(threads, 32)), "-c", str(src)],
                stdout=out_fh,
                check=True,
            )
    else:
        with open(src, "rb") as in_fh, gzip.open(tmp, "wb", compresslevel=level) as out_fh:
            shutil.copyfileobj(in_fh, out_fh, length=4 * 1024 * 1024)
    os.replace(tmp, dst_gz)


def _shuffle_and_sample_fasta(
    raw_fa: Path,
    shuf_fa: Path,
    expected_n: int,
    expected_len: int,
    shuffle_seed: int,
) -> dict:
    """Linearize & pre-shuffle FASTA records with fixed seed; compute sampled p-distance stats."""
    headers: list[bytes] = []
    seqs: list[bytes] = []

    with open(raw_fa, "rb") as fh:
        cur_hdr: bytes | None = None
        chunks: list[bytes] = []
        for line in fh:
            if line.startswith(b">"):
                if cur_hdr is not None:
                    s = b"".join(chunks)
                    if len(s) != expected_len:
                        raise ValueError(f"Expected len {expected_len}, got {len(s)} for {cur_hdr!r}")
                    headers.append(cur_hdr)
                    seqs.append(s)
                cur_hdr = line.strip()
                chunks = []
            else:
                chunks.append(line.strip())
        if cur_hdr is not None:
            s = b"".join(chunks)
            if len(s) != expected_len:
                raise ValueError(f"Expected len {expected_len}, got {len(s)} for {cur_hdr!r}")
            headers.append(cur_hdr)
            seqs.append(s)

    n = len(seqs)
    if n != expected_n:
        raise ValueError(f"Expected {expected_n} sequences in {raw_fa}, found {n}")

    perm = np.random.default_rng(shuffle_seed).permutation(n)

    # Sample up to 400 sequences from shuffled order to measure empirical p-distance & JC69 saturation
    n_samp = min(400, n)
    arr = np.empty((n_samp, expected_len), dtype=np.uint8)
    for i in range(n_samp):
        arr[i] = np.frombuffer(seqs[int(perm[i])], dtype=np.uint8)
    # Pairwise p-distance on sample
    iu, ju = np.triu_indices(n_samp, 1)
    pvals = np.empty(iu.shape[0], dtype=np.float64)
    blk = 2000
    for k0 in range(0, iu.shape[0], blk):
        k1 = min(k0 + blk, iu.shape[0])
        pvals[k0:k1] = np.mean(arr[iu[k0:k1]] != arr[ju[k0:k1]], axis=1)
    del arr

    # Write shuffled linearized FASTA in large buffered blocks
    with open(shuf_fa, "wb", buffering=16 * 1024 * 1024) as out_fh:
        buf: list[bytes] = []
        for idx, p in enumerate(perm):
            pos = int(p)
            buf.append(headers[pos] + b"\n" + seqs[pos] + b"\n")
            if len(buf) >= 4096:
                out_fh.write(b"".join(buf))
                buf.clear()
        if buf:
            out_fh.write(b"".join(buf))

    return {
        "sample_n": int(n_samp),
        "p_mean": round(float(pvals.mean()), 4),
        "p_median": round(float(np.median(pvals)), 4),
        "p_95": round(float(np.percentile(pvals, 95)), 4),
        "p_max": round(float(pvals.max()), 4),
        "frac_jc_sat": round(float((pvals >= 0.75).mean()), 5),
    }


def run_one(
    spec: SimSpec,
    rep: int,
    out_root: Path,
    iqtree_bin: str,
    threads: int,
    force: bool = False,
) -> dict:
    group_dir = out_root / spec.group
    group_dir.mkdir(parents=True, exist_ok=True)

    stem = f"{spec.group}.rep{rep}"
    fa_gz = group_dir / f"{stem}.fa.gz"
    tree_gz = group_dir / f"{stem}.tree.gz"
    meta_json = group_dir / f"{stem}.meta.json"

    if not force and fa_gz.exists() and tree_gz.exists() and meta_json.exists():
        print(f"  [SKIP] {stem} (already exists)", flush=True)
        return json.loads(meta_json.read_text(encoding="utf-8"))

    seed = spec.base_seed + rep
    shuf_seed = seed + 100_000
    tmp_prefix = group_dir / f"_tmp_{stem}"
    raw_fa = group_dir / f"_tmp_{stem}.fa"
    raw_tree = group_dir / f"_tmp_{stem}.treefile"
    raw_log = group_dir / f"_tmp_{stem}.treefile.log"
    shuf_fa = group_dir / f"_tmp_{stem}.shuf.fa"

    for p in (raw_fa, raw_tree, raw_log, shuf_fa):
        p.unlink(missing_ok=True)

    t0 = time.perf_counter()
    nt_sim = min(threads, 4 if spec.n_taxa <= 1_000 else (16 if spec.n_taxa <= 10_000 else threads))
    cmd = [
        iqtree_bin,
        "--alisim", str(tmp_prefix),
        "-m", spec.model,
        "-t", f"RANDOM{{{spec.tree_model}/{spec.n_taxa}}}",
        "-rlen", str(spec.rlen[0]), str(spec.rlen[1]), str(spec.rlen[2]),
        "--length", str(spec.length),
        "--seed", str(seed),
        "-af", "fasta",
        "-nt", str(nt_sim),
        "-redo",
        "-quiet",
    ]
    subprocess.run(cmd, check=True)
    dt_sim = time.perf_counter() - t0

    t1 = time.perf_counter()
    dist_stats = _shuffle_and_sample_fasta(raw_fa, shuf_fa, spec.n_taxa, spec.length, shuf_seed)
    raw_fa.unlink()
    dt_shuf = time.perf_counter() - t1

    t2 = time.perf_counter()
    _compress_file(shuf_fa, fa_gz, level=spec.gz_level, threads=threads)
    shuf_fa.unlink()
    _compress_file(raw_tree, tree_gz, level=6, threads=min(threads, 8))
    raw_tree.unlink()
    raw_log.unlink(missing_ok=True)
    dt_gz = time.perf_counter() - t2

    rec = {
        "id": stem,
        "group": spec.group,
        "rep": rep,
        "n_taxa": spec.n_taxa,
        "length": spec.length,
        "tree_model": spec.tree_model,
        "model": spec.model,
        "rlen": list(spec.rlen),
        "alisim_seed": seed,
        "shuffle_seed": shuf_seed,
        "fa_gz": f"{spec.group}/{fa_gz.name}",
        "tree_gz": f"{spec.group}/{tree_gz.name}",
        "fa_gz_bytes": fa_gz.stat().st_size,
        "tree_gz_bytes": tree_gz.stat().st_size,
        "sim_sec": round(dt_sim, 2),
        "shuffle_sec": round(dt_shuf, 2),
        "compress_sec": round(dt_gz, 2),
        "dist_stats": dist_stats,
    }
    meta_json.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print(
        f"  [DONE] {stem:22s} | sim={dt_sim:6.1f}s shuf={dt_shuf:5.1f}s gz={dt_gz:5.1f}s | "
        f"fa.gz={rec['fa_gz_bytes']/1e6:7.2f} MB | p_mean={dist_stats['p_mean']:.3f} "
        f"sat={dist_stats['frac_jc_sat']*100:4.1f}%",
        flush=True,
    )
    return rec


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--iqtree", type=str, default="iqtree3")
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--groups", nargs="*", default=None, help="Optional subset of group names")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ver_out = subprocess.check_output([args.iqtree, "--version"], text=True).splitlines()[0]
    print(f"AliSim binary: {args.iqtree} ({ver_out})", flush=True)

    selected = SPECS if not args.groups else [s for s in SPECS if s.group in set(args.groups)]
    records: list[dict] = []
    t_start = time.perf_counter()

    for spec in selected:
        print(f"\n=== Group: {spec.group} (n={spec.n_taxa:,}, reps={spec.n_reps}, {spec.tree_model}, {spec.model}, L={spec.length}, blen={spec.rlen[1]}) ===", flush=True)
        for rep in range(spec.n_reps):
            rec = run_one(spec, rep, args.out_dir, args.iqtree, args.threads, force=args.force)
            records.append(rec)

    manifest = {
        "generator": "scripts/simulate_alisim.py",
        "iqtree_version": ver_out,
        "total_datasets": len(records),
        "total_bytes": sum(r["fa_gz_bytes"] + r["tree_gz_bytes"] for r in records),
        "total_sec": round(time.perf_counter() - t_start, 1),
        "specs": [asdict(s) for s in selected],
        "datasets": records,
    }
    manifest_path = args.out_dir / "sim_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"\nALL DONE: {len(records)} datasets ({manifest['total_bytes']/1e9:.2f} GB) in "
        f"{manifest['total_sec']:.1f}s -> {manifest_path}",
        flush=True,
    )


if __name__ == "__main__":
    main()

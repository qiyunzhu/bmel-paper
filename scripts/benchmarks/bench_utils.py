"""Shared benchmark utilities for bmel-paper (exact O(n) RF, Pauplin L(T), hardware manifest)."""

from __future__ import annotations

import gzip
import hashlib
import os
import platform
import re
import resource
import subprocess
import sys
from pathlib import Path

import numpy as np

import bmel
from bmel._bme_dfree import _compute_tree_ad2


def _git_head(path: Path) -> str | None:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out or None
    except Exception:
        return None


def _cmd_version(cmd: list[str]) -> str | None:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=5)
        txt = (proc.stdout + "\n" + proc.stderr).strip()
        return txt.splitlines()[0].strip() if txt else None
    except Exception:
        return None


def hardware_manifest() -> dict:
    """Capture host CPU, RAM, OS, git commits, compiler, and tool versions for reproducibility."""
    cpu_model = "unknown"
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("model name"):
                    cpu_model = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    mem_gb = 0.0
    try:
        with open("/proc/meminfo", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    mem_gb = round(int(line.split()[1]) / (1024.0 * 1024.0), 2)
                    break
    except OSError:
        pass
    bmel_dir = Path(bmel.__file__).resolve().parent
    version_file = Path(__file__).resolve().parents[2] / "VERSION"
    archive_version = version_file.read_text(encoding="utf-8").strip() if version_file.exists() else "dev"
    info = {
        "archive_version": archive_version,
        "os": platform.platform(),
        "cpu_model": cpu_model,
        "logical_cpus": os.cpu_count(),
        "mem_gib": mem_gb,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "compiler": _cmd_version(["gcc", "--version"]),
        "bmel": getattr(bmel, "__version__", "dev"),
        "bmel_git": _git_head(bmel_dir),
    }
    try:
        import skbio
        info["skbio"] = skbio.__version__
        info["skbio_git"] = _git_head(Path(skbio.__file__).resolve().parent)
    except ImportError:
        info["skbio"] = None
        info["skbio_git"] = None
    return info


def rss_mb() -> float:
    """Process peak RSS in MiB."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def exact_pauplin_length(tree: bmel.Tree, dm, threads: int = 16) -> float:
    """Compute exact global Pauplin BME tree length L(T) in float64."""
    topo = np.ascontiguousarray(tree.topology, dtype=np.intp)
    _, _, total_L, _, _, _ = _compute_tree_ad2(dm, topo, threads=threads)
    return float(total_L)


def _tree_split_hashes(tree: bmel.Tree, k1: np.ndarray, k2: np.ndarray) -> set[tuple[int, int]]:
    """Canonical 128-bit XOR split hashes for all n-3 non-trivial splits of a bmel.Tree."""
    topo = tree.topology
    n_nodes = topo.shape[0]
    h1 = np.zeros(n_nodes, dtype=np.uint64)
    h2 = np.zeros(n_nodes, dtype=np.uint64)
    full1 = int(np.bitwise_xor.reduce(k1))
    full2 = int(np.bitwise_xor.reduce(k2))

    order = np.empty(n_nodes, dtype=np.intp)
    stk = [0]
    pos = 0
    while stk:
        u = stk.pop()
        order[pos] = u
        pos += 1
        c1 = int(topo[u, 0])
        if c1 != 0:
            stk.append(c1)
            stk.append(int(topo[u, 1]))

    splits: set[tuple[int, int]] = set()
    for idx in range(pos - 1, 0, -1):
        u = int(order[idx])
        c1 = int(topo[u, 0])
        if c1 == 0:
            t = int(topo[u, 1])
            h1[u] = k1[t]
            h2[u] = k2[t]
        else:
            c2 = int(topo[u, 1])
            x1 = int(h1[c1] ^ h1[c2])
            x2 = int(h2[c1] ^ h2[c2])
            h1[u] = x1
            h2[u] = x2
            cx1, cx2 = x1 ^ full1, x2 ^ full2
            splits.add((x1, x2) if (x1, x2) < (cx1, cx2) else (cx1, cx2))
    return splits


def _read_text_auto(path: Path) -> str:
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return fh.read().strip()
    return path.read_text(encoding="utf-8").strip()


def newick_split_hashes(
    nwk_source: Path | str,
    id_to_idx: dict[str, int],
    k1: np.ndarray,
    k2: np.ndarray,
) -> set[tuple[int, int]]:
    """Fast iterative Newick parser returning canonical 128-bit split hashes (supports .gz and multifurcations)."""
    text = _read_text_auto(nwk_source) if isinstance(nwk_source, Path) else nwk_source.strip()
    n_total = len(id_to_idx)
    full1 = int(np.bitwise_xor.reduce(k1))
    full2 = int(np.bitwise_xor.reduce(k2))

    stk: list[list[int]] = [[0, 0, 0]]
    splits: set[tuple[int, int]] = set()
    i = 0
    L = len(text)
    while i < L:
        ch = text[i]
        if ch in " \t\r\n;":
            i += 1
        elif ch == "(":
            stk.append([0, 0, 0])
            i += 1
        elif ch == ",":
            i += 1
        elif ch == ")":
            frame = stk.pop()
            i += 1
            in_q = False
            while i < L:
                c = text[i]
                if c == "'":
                    in_q = not in_q
                    i += 1
                elif not in_q and c in ",);":
                    break
                else:
                    i += 1
            cnt = frame[2]
            if 2 <= cnt <= n_total - 2:
                a, b = frame[0], frame[1]
                ca, cb = a ^ full1, b ^ full2
                splits.add((a, b) if (a, b) < (ca, cb) else (ca, cb))
            if stk:
                stk[-1][0] ^= frame[0]
                stk[-1][1] ^= frame[1]
                stk[-1][2] += cnt
        else:
            if ch == "'":
                i += 1
                start = i
                while i < L and text[i] != "'":
                    i += 1
                label = text[start:i]
                i += 1
            else:
                start = i
                while i < L and text[i] not in ":,); \t\r\n":
                    i += 1
                label = text[start:i]
            while i < L and text[i] not in ",);":
                i += 1
            idx = id_to_idx.get(label)
            if idx is not None:
                stk[-1][0] ^= int(k1[idx])
                stk[-1][1] ^= int(k2[idx])
                stk[-1][2] += 1
    return splits


_NWK_TOK_RE = re.compile(
    r"(\()|\)(?:'[^']*'|[^(),:;\s]*)(?::[^(),;\s]*)?|(?:'([^']*)'|([^(),:;\s]+))(?::[^(),;\s]*)?"
)


def _newick_splits_fast(nwk_source: Path | str) -> set[int]:
    """Fast C-regex Newick split extractor using deterministic 128-bit blake2b tip hashes."""
    text = _read_text_auto(nwk_source) if isinstance(nwk_source, Path) else nwk_source.strip()
    blake = hashlib.blake2b
    from_bytes = int.from_bytes
    stk: list[list[int]] = [[0, 0]]
    raw_splits: list[tuple[int, int]] = []
    for m in _NWK_TOK_RE.finditer(text):
        if m.group(1) is not None:
            stk.append([0, 0])
        else:
            lbl = m.group(2) if m.group(2) is not None else m.group(3)
            if lbl is None:
                # Closing ')' (with optional internal label & branch length consumed)
                frame = stk.pop()
                cnt = frame[1]
                if cnt >= 2:
                    raw_splits.append((frame[0], cnt))
                if stk:
                    stk[-1][0] ^= frame[0]
                    stk[-1][1] += cnt
            else:
                h = from_bytes(blake(lbl.encode("utf-8"), digest_size=16).digest(), "little")
                stk[-1][0] ^= h
                stk[-1][1] += 1
    full_hash, n_total = stk[0]
    max_cnt = n_total - 2
    splits: set[int] = set()
    for h, cnt in raw_splits:
        if cnt <= max_cnt:
            ch = h ^ full_hash
            splits.add(h if h < ch else ch)
    return splits


def nrf_between_newicks(path_a: Path | str, path_b: Path | str) -> float:
    """Exact O(n) normalized RF between two Newick files/strings without needing an ID list."""
    s_a = _newick_splits_fast(path_a)
    s_b = _newick_splits_fast(path_b)
    denom = len(s_a) + len(s_b)
    if denom == 0:
        return 0.0
    shared = len(s_a & s_b)
    return float(denom - 2 * shared) / float(denom)


def nrf_vs_newick(est: bmel.Tree | Path | str, ref_path: Path, ids: tuple[str, ...]) -> float:
    """Exact O(n) normalized Robinson-Foulds distance between ``est`` and reference Newick file."""
    n = len(ids)
    id_to_idx = {tid: i for i, tid in enumerate(ids)}
    rng = np.random.default_rng(20261220)
    k1 = rng.integers(0, np.uint64(1 << 63), size=n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    k2 = rng.integers(0, np.uint64(1 << 63), size=n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)

    if isinstance(est, bmel.Tree):
        if est.ids == ids:
            s_est = _tree_split_hashes(est, k1, k2)
        else:
            perm = np.array([id_to_idx[tid] for tid in est.ids], dtype=np.intp)
            s_est = _tree_split_hashes(est, k1[perm], k2[perm])
    else:
        s_est = newick_split_hashes(est, id_to_idx, k1, k2)

    s_ref = newick_split_hashes(ref_path, id_to_idx, k1, k2)
    denom = len(s_est) + len(s_ref)
    if denom == 0:
        return 0.0
    shared = len(s_est & s_ref)
    return float(denom - 2 * shared) / float(denom)


def write_tree_gz(tree_or_nwk: bmel.Tree | str, out_gz: Path) -> None:
    """Write a bmel.Tree or Newick string as gzip-compressed Newick."""
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    nwk = tree_or_nwk.to_newick() if isinstance(tree_or_nwk, bmel.Tree) else tree_or_nwk
    with gzip.open(out_gz, "wt", encoding="utf-8", compresslevel=6) as fh:
        fh.write(nwk)
        if not nwk.endswith("\n"):
            fh.write("\n")


def run_timed_cmd(
    cmd: list[str],
    env: dict[str, str] | None = None,
    cpu_list: str | None = None,
) -> tuple[float, float, str]:
    """Run external binary under ``/usr/bin/time -v`` and return ``(wall_sec, max_rss_mb, stderr)``.

    Explicitly resets CPU affinity via ``taskset -c`` when ``cpu_list`` is given
    (or inferred from ``env['OMP_NUM_THREADS']``) so child processes never inherit
    a single-core ``libgomp`` affinity mask from a parent that set ``OMP_PROC_BIND``.
    """
    if cpu_list is None and cmd and cmd[0] != "taskset" and env and "OMP_NUM_THREADS" in env:
        t = int(env["OMP_NUM_THREADS"])
        cpu_list = f"0-{t - 1}"
    prefix = ["taskset", "-c", cpu_list] if (cpu_list and cmd and cmd[0] != "taskset") else []
    full_cmd = ["/usr/bin/time", "-v", *prefix, *cmd]
    proc = subprocess.run(full_cmd, capture_output=True, text=True, env=env)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    wall = 0.0
    rss_kb = 0
    for line in proc.stderr.splitlines():
        s = line.strip()
        if s.startswith("Maximum resident set size"):
            rss_kb = int(s.split(":")[-1].strip())
        elif s.startswith("Elapsed (wall clock) time"):
            tstr = s.split(": ", 1)[-1].strip()
            parts = tstr.split(":")
            if len(parts) == 2:
                wall = int(parts[0]) * 60.0 + float(parts[1])
            elif len(parts) == 3:
                wall = int(parts[0]) * 3600.0 + int(parts[1]) * 60.0 + float(parts[2])
    return wall, rss_kb / 1024.0, proc.stderr

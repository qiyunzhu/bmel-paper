# `bmel-paper` — Benchmark Suite & Reproducibility Archive

> **Archive version:** `0.1.0` (see [`VERSION`](VERSION)) &nbsp;|&nbsp; **Target software:** [`bmel`](https://github.com/qiyunzhu/bmel) `v0.4.0` (`c6e7dae`)

Reproducibility repository for the manuscript *"Linear-Space, Asymptotically Faster Balanced Minimum Evolution for Million-Taxon Phylogenetics"*, evaluating [`bmel`](https://github.com/qiyunzhu/bmel) (`v0.4.0`, commit `c6e7dae`) against `scikit-bio` (`main`, commit `bf6c552`), FastME 2.1.6.3, and VeryFastTree 4.0.5 on simulated DNA datasets spanning $100$ to $10{,}000{,}000$ taxa.

All simulation drivers, benchmark runners, dataset manifests, hardware/software manifests, compact benchmark result tables (`.tsv`/`.json`), summary reports, and figure-generation scripts live in this repository. Large generated alignments (`.fa.gz`) and output Newick trees (`.nwk.gz`) can be regenerated deterministically using the exact seeds in `data/sim_manifest.json`.

---

## Directory Layout

```text
bmel-paper/
├── VERSION                   # Benchmark archive version (0.1.0)
├── README.md                 # Overview, tool commands, and reproducibility guide
├── manuscript/
│   ├── main.pdf              # Compiled manuscript (draft)
│   └── supplement.pdf        # Compiled supplementary material (draft)
├── data/
│   ├── README.md             # AliSim simulation parameters & branch-length justification
│   └── sim_manifest.json     # Deterministic seeds, dataset dimensions, and distance stats
├── scripts/
│   ├── simulate_alisim.py    # Deterministic AliSim simulation & pre-shuffling driver
│   └── benchmarks/
│       ├── bench_utils.py         # Shared O(n) nRF, Pauplin L(T), /usr/bin/time -v wrapper
│       ├── bench_sim_accuracy.py  # Ground-truth accuracy sweeps (100, 1k, 10k)
│       ├── bench_sim_scale.py     # Process-isolated scaling & peak RSS (1k - 10M)
│       ├── bench_compare_tools.py # FastME vs. scikit-bio vs. bmel (recon + NJ-start refine)
│       └── bench_threads.py       # Multi-core strong scaling (1 - 16 physical cores)
├── results/
│   ├── SUMMARY.md                 # Auto-generated summary tables from raw TSVs
│   ├── sim_accuracy_n100_n1k.tsv  # Ground-truth accuracy across n=100 & 7 n=1k regimes
│   ├── sim_accuracy_n10k.tsv      # Ground-truth accuracy across 5 n=10k regimes
│   ├── sim_scale.tsv              # Extreme scaling & peak RSS (1k - 10M, incl. VeryFastTree)
│   ├── compare_recon.tsv          # Tool comparison: tree construction (1k - 50k)
│   ├── compare_refine.tsv         # Tool comparison: isolated BNNI & BSPR (1k - 10k)
│   ├── thread_scaling.tsv         # Multi-core strong scaling (T = 1, 2, 4, 8, 16)
│   └── *.manifest.json            # Hardware & software metadata for each benchmark table
├── analysis/
│   ├── generate_report.py         # Regenerates results/SUMMARY.md from raw TSVs
│   ├── summarize_sim.py           # Prints per-group mean +/- sample SD accuracy tables
│   └── make_paper_figures.py      # Regenerates all vector PDF & 300-DPI PNG figures
└── figures/                       # Publication figures (PDF + PNG)
```

---

## Reference Compute Environment & Software Versions

All timings and process-isolated peak memory measurements (`results/*.tsv`) were collected on a single Linux workstation:

- **CPU:** 1× AMD Ryzen 9 9950X (Zen 5, 16 physical cores / 32 threads across two 8-core CCDs, 64 MB L3, AVX-512 with `avx512_vpopcntdq`)
- **Memory & Storage:** 123 GiB DDR5 RAM (2 channels), NVMe SSD scratch
- **Process Isolation & Thread Pinning:** Every scalability, tool-comparison, refinement, and strong-scaling measurement ran in a fresh child process under `/usr/bin/time -v` with explicit per-child core pinning:
  ```bash
  OMP_NUM_THREADS=16 OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-15 <command>
  ```
- **Software Versions:**
  - **`bmel`:** v0.4.0 (commit `c6e7dae`, built natively with `BMEL_NATIVE=1`, GCC 13.3.0)
  - **`scikit-bio`:** `main` (0.7.5-dev, commit `bf6c552`, including PR #2780 `bme`/`nni` and PR #2784 `spr`, plus parallel canonical `nj`; accuracy sweeps in `sim_accuracy_n10k.tsv` evaluated canonical `nj` under 0.7.3-dev, which produces identical topologies)
  - **FastME:** 2.1.6.3 (Bioconda)
  - **VeryFastTree:** 4.0.5 (Bioconda)
  - **IQ-TREE 3 / AliSim:** 3.1.4 (for simulation generation)

---

## Tool Invocation Commands

For transparency, the representative command lines and Python API calls executed by our benchmark wrappers are listed below (using placeholder paths `alignment.fasta`, `distances.phy`, `start.nwk`, and `tree.nwk`).

### 1. Sequence Simulation (AliSim via IQ-TREE 3.1.4)

```bash
# Main setting (Yule-Harding tree, JC, 2,000 bp, exponential branch lengths mean 0.05)
iqtree3 --alisim out_prefix -m JC -t RANDOM{yh/10000} -rlen 0.001 0.05 1.0 \
    --length 2000 --seed 12345 -af fasta -nt 16 -redo -quiet

# GTR+G4 substitution model sweep
iqtree3 --alisim out_prefix -m "GTR{1/4/1/1/4/1}+F{0.3/0.2/0.2/0.3}+G4{1.0}" \
    -t RANDOM{yh/10000} -rlen 0.001 0.05 1.0 --length 2000 --seed 12345 \
    -af fasta -nt 16 -redo -quiet

# Unbalanced birth-death tree sweep (normalized birth/death rates 0.526/0.474)
iqtree3 --alisim out_prefix -m JC -t "RANDOM{bd{0.526/0.474}/10000}" \
    -rlen 0.001 0.05 1.0 --length 2000 --seed 12345 -af fasta -nt 16 -redo -quiet
```

*(After simulation, `scripts/simulate_alisim.py` deterministically shuffles the FASTA sequence order once per replicate using `numpy.random.default_rng(seed + 100000).permutation(n)` so all tools receive unbiased taxon order.)*

### 2. FastME 2.1.6.3

```bash
# Taxon-addition BME (from precomputed square PHYLIP distance matrix)
fastme -i distances.phy -o tree.nwk -m B -T 16

# BME + BNNI + BSPR
fastme -i distances.phy -o tree.nwk -m B -n -s -T 16

# Neighbor Joining (-m N) or BioNJ (-m I)
fastme -i distances.phy -o tree.nwk -m N -T 16
fastme -i distances.phy -o tree.nwk -m I -T 16

# Isolated BNNI (-n) or BSPR (-s) from a shared starting tree
fastme -i distances.phy -u start.nwk -o tree.nwk -n -T 16
fastme -i distances.phy -u start.nwk -o tree.nwk -s -T 16
```

### 3. VeryFastTree 4.0.5

```bash
# Jukes-Cantor DNA maximum likelihood (default SH-like local branch supports)
VeryFastTree -nt -threads 16 -quiet -out tree.nwk alignment.fasta

# GTR DNA maximum likelihood (for GTR+G4 simulated alignments)
VeryFastTree -nt -gtr -threads 16 -quiet -out tree.nwk alignment.fasta
```

### 4. `bmel` (Python API & Equivalent CLI)

```bash
# Matrix-free exact BME directly from compressed FASTA
bmel -i alignment.fasta --metric jc69 --max-dist 5.0 --keep-neg --threads 16 -o tree.nwk

# Bounded-radius sparse BME (r = 10)
bmel -i alignment.fasta --metric jc69 --max-dist 5.0 --radius 10 --keep-neg \
    --threads 16 -o tree.nwk

# Matrix-free exact BME + batched BNNI + bounded-radius BSPR (r_max = 8)
bmel -i alignment.fasta --metric jc69 --max-dist 5.0 --nni --spr --spr-radius 8 \
    --batch --keep-neg --threads 16 -o tree.nwk

# Virtual-anchor divide-and-conquer BME (B = 5,000) with batched BNNI
bmel -i alignment.fasta --metric jc69 --max-dist 5.0 --divide 5000 --nni \
    --batch --keep-neg --threads 16 -o tree.nwk

# Isolated BNNI or BSPR refinement from a shared starting tree
bmel -i distances.phy --init-tree start.nwk --nni --batch --keep-neg --threads 16 -o tree.nwk
bmel -i distances.phy --init-tree start.nwk --spr --batch --keep-neg --threads 16 -o tree.nwk
```

*(For GTR+G4 datasets evaluated under K2P+$\Gamma_1$, `--metric k2p --gamma 1.0` was passed alongside `--max-dist 5.0`.)*

### 5. `scikit-bio` (`main`, Python API)

```python
from skbio import DistanceMatrix, TreeNode
from skbio.tree import bme, nj, nni, spr

dm = DistanceMatrix(mat, ids=ids, validate=False)   # or DistanceMatrix.read("distances.phy", format="phylip_dm", verify=False, layout="square", strict=False)
tree_bme = bme(dm, neg_as_zero=False)
tree_nj  = nj(dm)
tree_nni = nni(start_tree, dm, balanced=True, neg_as_zero=False)
tree_spr = spr(start_tree, dm, balanced=True, neg_as_zero=False)
```

---

## Reproducing Summary Tables and Figures

```bash
# Regenerate results/SUMMARY.md from raw TSV files
python3 analysis/generate_report.py

# Regenerate all vector PDF and 300-DPI PNG figures in figures/
python3 analysis/make_paper_figures.py
```

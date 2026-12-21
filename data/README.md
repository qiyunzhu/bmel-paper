# Simulated Benchmark Datasets & Provenance

This document specifies how the simulated DNA datasets used in the `bmel`
benchmarks are generated deterministically via AliSim inside IQ-TREE 3 (v3.1.4).

---

## Simulated DNA Suite (`scripts/simulate_alisim.py`)

Simulated datasets provide exact **ground-truth phylogenies** for evaluating
topological accuracy (normalized Robinson-Foulds distance, `nRF`, vs. the true
tree) alongside exact Pauplin BME length $L(T)$, wall-clock runtime, and peak
memory. All 70 alignments and ground-truth trees are generated deterministically
with [`scripts/simulate_alisim.py`](../scripts/simulate_alisim.py) wrapping
`iqtree3 --alisim` (v3.1.4).

### Branch-Length Parameterization & Saturation Justification
In a Yule-Harding (`yh`) tree of $n$ leaves, expected root-to-tip depth grows as
$2 H_n - 2 \approx 2 \ln n - 0.85$ (giving average cross-root path lengths of
$\approx 17$ edges at $n = 100$, $\approx 26$ edges at $n = 1\text{k}$,
$\approx 35$ edges at $n = 10\text{k}$, and $\approx 54\text{–}63$ edges at
$n = 1\text{M}\text{–}10\text{M}$). Under DNA JC69 ($p = \frac{3}{4}(1 - e^{-4d/3})$,
saturation boundary $p = 0.75$):

- A large mean branch length such as `0.50` produces cross-root distances
  $d \approx 13$ even at $n = 1\text{k}$ ($p = 0.74999998$), rendering deep pairs
  indistinguishable from random sequences and saturating nearly all JC69
  distances.
- Choosing **`mean = 0.05`** (`-rlen 0.001 0.05 1.0`) as the **main** setting
  produces biologically realistic bacterial-scale divergence at $n = 1\text{k}$
  (empirical mean $p \approx 0.55$, 95th percentile $p \approx 0.66$, `0%`
  saturated pairs) while remaining tractable and non-degenerate even up to
  $n = 1\text{M}\text{–}10\text{M}$.
- Sweeping **`mean = 0.01`** (`-rlen 0.001 0.01 0.5`, low divergence, $p_{\text{mean}} \approx 0.18$, testing finite-site short-branch resolution) and
  **`mean = 0.15`** (`-rlen 0.001 0.15 2.0`, high divergence, $p_{\text{mean}} \approx 0.72$, ~17% saturated JC69 pairs at $n = 1\text{k}$ and ~37% at $n = 10\text{k}$, stress-testing distance variance & saturation handling) brackets the biologically informative regime without collapsing into pure noise.

### Full Simulation Grid

| Group | Taxa ($n$) | Replicates | Tree Model | Substitution Model | Length (bp) | Mean Branch Length (`-rlen`) | Purpose |
|---|---:|---:|---|---|---:|---|---|
| `main_n100` | 100 | 5 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Main $n$-scaling sweep |
| `main_n1k` | 1,000 | 5 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Main $n$-scaling & 1-factor baseline |
| `main_n10k` | 10,000 | 5 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Main $n$-scaling & large-$n$ sensitivity baseline |
| `main_n100k` | 100,000 | 3 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Large-scale exact / bounded-radius / DnC sweep |
| `main_n1m` | 1,000,000 | 1 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Million-taxon scaling benchmark |
| `main_n10m` | 10,000,000 | 1 | `yh` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | 10M-taxon extreme scalability benchmark |
| `model_gtrg4_n1k` | 1,000 | 5 | `yh` | `GTR{1/4/1/1/4/1}+F{0.3/0.2/0.2/0.3}+G4{1.0}` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Model misspecification & rate heterogeneity |
| `len_500_n1k` | 1,000 | 5 | `yh` | `JC` | 500 | `0.05` (`0.001 0.05 1.0`) | Short alignment (high distance variance) |
| `len_10000_n1k` | 1,000 | 5 | `yh` | `JC` | 10,000 | `0.05` (`0.001 0.05 1.0`) | Long alignment (low distance variance) |
| `blen_0.01_n1k` | 1,000 | 5 | `yh` | `JC` | 2,000 | `0.01` (`0.001 0.01 0.5`) | Low divergence / short internal branches |
| `blen_0.15_n1k` | 1,000 | 5 | `yh` | `JC` | 2,000 | `0.15` (`0.001 0.15 2.0`) | High divergence / saturation stress test |
| `tree_bd_n1k` | 1,000 | 5 | `bd{0.526/0.474}` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Unbalanced birth-death tree shape |
| `model_gtrg4_n10k` | 10,000 | 5 | `yh` | `GTR{1/4/1/1/4/1}+F{0.3/0.2/0.2/0.3}+G4{1.0}` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Large-$n$ model misspecification |
| `len_500_n10k` | 10,000 | 5 | `yh` | `JC` | 500 | `0.05` (`0.001 0.05 1.0`) | Large-$n$ short alignment |
| `blen_0.15_n10k` | 10,000 | 5 | `yh` | `JC` | 2,000 | `0.15` (`0.001 0.15 2.0`) | Large-$n$ saturation stress test |
| `tree_bd_n10k` | 10,000 | 5 | `bd{0.526/0.474}` | `JC` | 2,000 | `0.05` (`0.001 0.05 1.0`) | Large-$n$ unbalanced birth-death tree |

### Representative AliSim Command

```bash
iqtree3 --alisim out_prefix -t RANDOM{yh/10000} -m JC --length 2000 \
    -rlen 0.001 0.05 1.0 --out-format fasta -nt 16 -seed 12345 -redo
```

### Pre-Shuffling Hygiene
Because `iqtree3 --alisim` emits tips (`T1..Tn`) in simulated tree order,
[`scripts/simulate_alisim.py`](../scripts/simulate_alisim.py) deterministically
shuffles the FASTA sequence order once per replicate using
`numpy.random.default_rng(seed + 100000).permutation(n)` while leaving the
ground-truth `.tree.gz` untouched. Exact seeds, file sizes, empirical $p$-distance
summaries, and saturation rates are recorded in `data/sim_manifest.json`.

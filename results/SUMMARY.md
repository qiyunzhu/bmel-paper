# `bmel` Benchmark Summary (Simulated DNA Suite)

All benchmarks below were executed on a single Linux workstation (1x AMD Ryzen 9 9950X Zen 5, 16 physical cores, 123 GiB DDR5, `taskset -c 0-15`, `OMP_PROC_BIND=close`, `OMP_PLACES=cores`) using:
- **`bmel` v0.4.0** (`c6e7dae`, built natively with Zen 5 AVX-512)
- **`scikit-bio` `main`** (`bf6c552`, `0.7.5-dev`, including PR #2780 `bme`/`nni` and PR #2784 `spr`)
- **FastME 2.1.6.3** & **VeryFastTree 4.0.5**

Raw TSVs and hardware manifests live alongside this summary in `results/`.

---

## 1. Extreme Scalability, Peak RSS, and Ground-Truth Accuracy (`1k` – `10,000,000` Taxa)

Process-isolated under `/usr/bin/time -v` (`2,000 bp` JC DNA, Yule-Harding, mean branch length `0.05`, `T = 16`).

| Scale ($n$) | Method | Reps | Load | Compute | Total Wall | Peak RSS | `nRF vs. True` |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1,000 | `veryfasttree_jc` | 1 | 0.000 s | 7.33 s | 7.33 s | 74.2 MiB | **0.0140** |
| 10,000 | `veryfasttree_jc` | 1 | 0.000 s | 1.28 min | 1.28 min | 430.9 MiB | **0.0168** |
| 100,000 | `veryfasttree_jc` | 1 | 0.000 s | 18.62 min | 18.62 min | 4.24 GiB | **0.0189** |
| 100,000 | `bmel_bme_nni` | 1 | 1.50 s | 4.82 min | 4.85 min | 408.2 MiB | **0.0324** |
| 100,000 | `bmel_bme` | 1 | 1.51 s | 1.88 min | 1.91 min | 149.4 MiB | **0.0492** |
| 100,000 | `bmel_radius12` | 1 | 1.51 s | 1.02 min | 1.05 min | 1.63 GiB | **0.0493** |
| 100,000 | `bmel_radius10` | 3 | 1.52 s | 57.11 s | 58.89 s | 894.8 MiB | **0.0500 ± 0.0001** |
| 100,000 | `bmel_dnc_B5k_nni_spr8` | 3 | 1.50 s | 2.29 s | 4.06 s | 403.6 MiB | **0.1199 ± 0.0034** |
| 100,000 | `bmel_dnc_B5k_nni` | 3 | 1.50 s | 1.87 s | 3.64 s | 403.6 MiB | **0.1202 ± 0.0034** |
| 100,000 | `bmel_dnc_B2k_nni` | 3 | 1.52 s | 1.17 s | 2.95 s | 169.0 MiB | **0.1491 ± 0.0033** |
| 100,000 | `bmel_dnc_B2k_raw` | 3 | 1.50 s | 1.08 s | 2.84 s | 168.2 MiB | **0.1602 ± 0.0034** |
| 1,000,000 | `bmel_dnc_B10k_nni` | 1 | 14.67 s | 25.23 s | 42.16 s | 1.94 GiB | **0.1756** |
| 1,000,000 | `bmel_dnc_B5k_nni` | 1 | 14.62 s | 16.99 s | 33.94 s | 1.72 GiB | **0.2030** |
| 1,000,000 | `bmel_dnc_B2k_nni` | 1 | 14.63 s | 16.90 s | 33.85 s | 4.61 GiB | **0.2482** |
| 1,000,000 | `bmel_dnc_B2k_raw` | 1 | 14.77 s | 15.38 s | 32.48 s | 4.67 GiB | **0.2625** |
| 10,000,000 | `bmel_dnc_B5k_nni` | 1 | 2.44 min | 7.98 min | 10.81 min | 47.81 GiB | **0.3298** |
| 10,000,000 | `bmel_dnc_B2k_nni` | 1 | 2.45 min | 5.66 min | 8.50 min | 24.37 GiB | **0.4127** |

---

## 2. Tool Comparison: `FastME` vs. `scikit-bio` (`main`) vs. `bmel` (Tree Construction)

| $n$ | Mode | Method | IO/Load | Compute | Total | Peak RSS | Exact $L(T)$ | `nRF vs. skbio` |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,000 | `in_memory` | `skbio_bme_f64` | 0.325 s | 0.034 s | 0.480 s | 170.3 MiB | 95.3993 | 0.0000 |
| 1,000 | `in_memory` | `bmel_bme_dense_f64` | 0.022 s | 0.011 s | 0.080 s | 40.9 MiB | 95.3993 | 0.0000 |
| 1,000 | `lazy_msa` | `bmel_bme_lazy_msa` | 0.023 s | 0.035 s | 0.100 s | 34.5 MiB | 95.3993 | 0.0000 |
| 1,000 | `lazy_msa` | `bmel_radius10_lazy_msa` | 0.031 s | 0.025 s | 0.100 s | 40.0 MiB | 95.3946 | 0.0050 |
| 1,000 | `phylip` | `fastme_bme_phy` | 0.000 s | 0.230 s | 0.230 s | 62.5 MiB | 95.3993 | 0.0000 |
| 1,000 | `phylip` | `skbio_bme_phy` | 0.404 s | 0.034 s | 0.570 s | 175.4 MiB | 95.3993 | 0.0000 |
| 1,000 | `phylip` | `bmel_bme_phy` | 0.066 s | 0.009 s | 0.120 s | 40.9 MiB | 95.3993 | 0.0000 |
| 5,000 | `in_memory` | `skbio_bme_f64` | 0.345 s | 0.776 s | 1.25 s | 720.4 MiB | 696.6519 | 0.0000 |
| 5,000 | `in_memory` | `bmel_bme_dense_f64` | 0.037 s | 0.271 s | 0.360 s | 225.6 MiB | 696.6519 | 0.0000 |
| 5,000 | `lazy_msa` | `bmel_bme_lazy_msa` | 0.102 s | 0.352 s | 0.500 s | 38.2 MiB | 696.6519 | 0.0000 |
| 5,000 | `lazy_msa` | `bmel_radius10_lazy_msa` | 0.089 s | 0.241 s | 0.380 s | 62.2 MiB | 696.6170 | 0.0058 |
| 5,000 | `phylip` | `fastme_bme_phy` | 0.000 s | 12.20 s | 12.20 s | 1.45 GiB | 696.6519 | 0.0000 |
| 5,000 | `phylip` | `skbio_bme_phy` | 1.73 s | 0.796 s | 2.69 s | 726.7 MiB | 696.6519 | 0.0000 |
| 5,000 | `phylip` | `bmel_bme_phy` | 1.40 s | 0.271 s | 1.74 s | 225.6 MiB | 696.6519 | 0.0000 |
| 10,000 | `in_memory` | `skbio_bme_f64` | 0.446 s | 3.14 s | 3.75 s | 2.38 GiB | 998.7537 | 0.0000 |
| 10,000 | `in_memory` | `bmel_bme_dense_f64` | 0.128 s | 0.781 s | 0.990 s | 798.8 MiB | 998.7537 | 0.0000 |
| 10,000 | `lazy_msa` | `bmel_bme_lazy_msa` | 0.153 s | 1.01 s | 1.22 s | 44.1 MiB | 998.7537 | 0.0000 |
| 10,000 | `lazy_msa` | `bmel_radius10_lazy_msa` | 0.153 s | 0.649 s | 0.860 s | 90.9 MiB | 998.7473 | 0.0071 |
| 10,000 | `in_memory` | `skbio_bme_f32` | 0.473 s | 2.82 s | 3.44 s | 1.26 GiB | 998.7544 | 0.0002 |
| 10,000 | `lazy_msa` | `bmel_dnc_B2k_nni_lazy_msa` | 0.171 s | 0.198 s | 0.420 s | 89.1 MiB | 1013.1079 | 0.0762 |
| 10,000 | `phylip` | `fastme_bme_phy` | 0.000 s | 1.14 min | 1.14 min | 5.78 GiB | 998.7537 | 0.0000 |
| 10,000 | `phylip` | `skbio_bme_phy` | 5.80 s | 3.09 s | 9.07 s | 2.39 GiB | 998.7537 | 0.0000 |
| 10,000 | `phylip` | `bmel_bme_phy` | 5.52 s | 0.780 s | 6.38 s | 799.7 MiB | 998.7537 | 0.0000 |
| 20,000 | `in_memory` | `skbio_bme_f64` | 0.740 s | 13.58 s | 14.53 s | 9.09 GiB | 4059.2109 | 0.0000 |
| 20,000 | `in_memory` | `bmel_bme_dense_f64` | 0.447 s | 2.42 s | 2.94 s | 3.02 GiB | 4059.2109 | 0.0000 |
| 20,000 | `lazy_msa` | `bmel_bme_lazy_msa` | 0.301 s | 3.13 s | 3.51 s | 58.9 MiB | 4059.2109 | 0.0000 |
| 20,000 | `lazy_msa` | `bmel_radius10_lazy_msa` | 0.309 s | 1.99 s | 2.37 s | 147.8 MiB | 4059.1604 | 0.0113 |
| 20,000 | `in_memory` | `skbio_bme_f32` | 0.925 s | 11.58 s | 12.72 s | 4.62 GiB | 4059.2109 | 0.0000 |
| 20,000 | `lazy_msa` | `bmel_dnc_B2k_nni_lazy_msa` | 0.301 s | 0.323 s | 0.690 s | 97.9 MiB | 4210.6437 | 0.1653 |
| 50,000 | `in_memory` | `skbio_bme_f64` | 2.46 s | 3.23 min | 3.27 min | 56.04 GiB | 6947.9306 | 0.0000 |
| 50,000 | `in_memory` | `bmel_bme_dense_f64` | 11.83 s | 12.62 s | 24.59 s | 18.67 GiB | 6947.9306 | 0.0000 |
| 50,000 | `lazy_msa` | `bmel_bme_lazy_msa` | 0.744 s | 16.56 s | 17.42 s | 98.5 MiB | 6947.9306 | 0.0000 |
| 50,000 | `lazy_msa` | `bmel_radius10_lazy_msa` | 0.758 s | 9.91 s | 10.78 s | 465.6 MiB | 6948.0160 | 0.0080 |
| 50,000 | `in_memory` | `skbio_bme_f32` | 3.58 s | 1.72 min | 1.78 min | 28.10 GiB | 6947.9306 | 0.0000 |
| 50,000 | `lazy_msa` | `bmel_dnc_B2k_nni_lazy_msa` | 0.741 s | 0.625 s | 1.49 s | 123.1 MiB | 7387.5418 | 0.1623 |
| 1,000 | `in_memory` | `skbio_nj_f64` | 0.329 s | 0.024 s | 0.480 s | 162.2 MiB | 95.4361 | — |
| 5,000 | `in_memory` | `skbio_nj_f64` | 0.360 s | 1.36 s | 1.89 s | 528.9 MiB | 697.5553 | — |
| 10,000 | `in_memory` | `skbio_nj_f64` | 0.448 s | 23.36 s | 23.99 s | 1.63 GiB | 1001.5546 | — |

---

## 3. Isolated `BNNI` & `BSPR` Refinement from a Shared `skbio.tree.nj` Starting Tree

| $n$ | Task | Mode | Method | IO/Load | Compute | Total | Peak RSS | $\Delta L$ vs. Start |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 1,000 | `bnni` | `phylip` | `fastme_bnni` | 0.000 s | 0.150 s | 0.150 s | 62.8 MiB | -0.103% |
| 1,000 | `bnni` | `in_memory` | `skbio_bnni` | 0.352 s | 0.010 s | 0.490 s | 176.8 MiB | -0.103% |
| 1,000 | `bnni` | `in_memory` | `bmel_bnni_exact_dense` | 0.013 s | 0.002 s | 0.060 s | 42.6 MiB | -0.103% |
| 1,000 | `bnni` | `in_memory` | `bmel_bnni_batch_dense` | 0.027 s | 0.002 s | 0.080 s | 43.0 MiB | -0.103% |
| 1,000 | `bnni` | `lazy_msa` | `bmel_bnni_batch_lazy` | 0.047 s | 0.004 s | 0.090 s | 36.7 MiB | -0.103% |
| 1,000 | `bspr` | `in_memory` | `bmel_bspr_batch_unb_dense` | 0.021 s | 0.023 s | 0.090 s | 43.2 MiB | -0.103% |
| 1,000 | `bspr` | `in_memory` | `bmel_bspr_batch_r8_dense` | 0.024 s | 0.005 s | 0.090 s | 43.2 MiB | -0.103% |
| 1,000 | `bspr` | `lazy_msa` | `bmel_bspr_batch_r8_lazy` | 0.047 s | 0.061 s | 0.150 s | 37.3 MiB | -0.103% |
| 1,000 | `bspr` | `phylip` | `fastme_bspr` | 0.000 s | 2.53 s | 2.53 s | 116.5 MiB | -0.103% |
| 1,000 | `bspr` | `in_memory` | `skbio_bspr` | 0.366 s | 0.093 s | 0.590 s | 176.5 MiB | -0.103% |
| 1,000 | `bspr` | `in_memory` | `bmel_bspr_exact_unb_dense` | 0.028 s | 0.096 s | 0.170 s | 43.5 MiB | -0.103% |
| 2,000 | `bnni` | `phylip` | `fastme_bnni` | 0.000 s | 0.710 s | 0.710 s | 240.2 MiB | -0.199% |
| 2,000 | `bnni` | `in_memory` | `skbio_bnni` | 0.361 s | 0.031 s | 0.530 s | 246.6 MiB | -0.199% |
| 2,000 | `bnni` | `in_memory` | `bmel_bnni_exact_dense` | 0.040 s | 0.007 s | 0.090 s | 68.1 MiB | -0.199% |
| 2,000 | `bnni` | `in_memory` | `bmel_bnni_batch_dense` | 0.021 s | 0.019 s | 0.090 s | 68.7 MiB | -0.199% |
| 2,000 | `bnni` | `lazy_msa` | `bmel_bnni_batch_lazy` | 0.049 s | 0.015 s | 0.110 s | 40.5 MiB | -0.199% |
| 2,000 | `bspr` | `in_memory` | `bmel_bspr_batch_unb_dense` | 0.036 s | 0.037 s | 0.120 s | 74.7 MiB | -0.199% |
| 2,000 | `bspr` | `in_memory` | `bmel_bspr_batch_r8_dense` | 0.039 s | 0.020 s | 0.110 s | 74.5 MiB | -0.199% |
| 2,000 | `bspr` | `lazy_msa` | `bmel_bspr_batch_r8_lazy` | 0.053 s | 0.230 s | 0.330 s | 42.4 MiB | -0.199% |
| 2,000 | `bspr` | `phylip` | `fastme_bspr` | 0.000 s | 35.18 s | 35.18 s | 454.5 MiB | -0.199% |
| 2,000 | `bspr` | `in_memory` | `skbio_bspr` | 0.357 s | 0.999 s | 1.50 s | 247.5 MiB | -0.199% |
| 2,000 | `bspr` | `in_memory` | `bmel_bspr_exact_unb_dense` | 0.036 s | 0.837 s | 0.920 s | 74.9 MiB | -0.199% |
| 5,000 | `bnni` | `phylip` | `fastme_bnni` | 0.000 s | 5.24 s | 5.24 s | 1.45 GiB | -0.263% |
| 5,000 | `bnni` | `in_memory` | `skbio_bnni` | 0.384 s | 0.166 s | 0.710 s | 733.4 MiB | -0.263% |
| 5,000 | `bnni` | `in_memory` | `bmel_bnni_exact_dense` | 0.056 s | 0.039 s | 0.150 s | 236.0 MiB | -0.263% |
| 5,000 | `bnni` | `in_memory` | `bmel_bnni_batch_dense` | 0.054 s | 0.028 s | 0.140 s | 237.0 MiB | -0.263% |
| 5,000 | `bnni` | `lazy_msa` | `bmel_bnni_batch_lazy` | 0.100 s | 0.078 s | 0.230 s | 51.8 MiB | -0.263% |
| 5,000 | `bspr` | `in_memory` | `bmel_bspr_batch_unb_dense` | 0.055 s | 0.276 s | 0.380 s | 258.2 MiB | -0.263% |
| 5,000 | `bspr` | `in_memory` | `bmel_bspr_batch_r8_dense` | 0.061 s | 0.180 s | 0.290 s | 257.6 MiB | -0.263% |
| 5,000 | `bspr` | `lazy_msa` | `bmel_bspr_batch_r8_lazy` | 0.100 s | 1.00 s | 1.15 s | 54.8 MiB | -0.263% |
| 5,000 | `bspr` | `in_memory` | `skbio_bspr` | 0.386 s | 18.72 s | 19.28 s | 735.3 MiB | -0.263% |
| 10,000 | `bnni` | `in_memory` | `skbio_bnni` | 0.496 s | 0.674 s | 1.37 s | 2.40 GiB | -0.384% |
| 10,000 | `bnni` | `in_memory` | `bmel_bnni_exact_dense` | 0.158 s | 0.248 s | 0.470 s | 819.9 MiB | -0.384% |
| 10,000 | `bnni` | `in_memory` | `bmel_bnni_batch_dense` | 0.150 s | 0.112 s | 0.320 s | 822.7 MiB | -0.384% |
| 10,000 | `bnni` | `lazy_msa` | `bmel_bnni_batch_lazy` | 0.197 s | 0.366 s | 0.630 s | 73.4 MiB | -0.384% |
| 10,000 | `bspr` | `in_memory` | `bmel_bspr_batch_unb_dense` | 0.152 s | 1.59 s | 1.81 s | 867.6 MiB | -0.384% |
| 10,000 | `bspr` | `in_memory` | `bmel_bspr_batch_r8_dense` | 0.192 s | 0.880 s | 1.16 s | 867.5 MiB | -0.384% |
| 10,000 | `bspr` | `lazy_msa` | `bmel_bspr_batch_r8_lazy` | 0.199 s | 4.05 s | 4.32 s | 76.7 MiB | -0.384% |

---

## 4A. Accuracy & Sensitivity Sweep (`n = 100` & `n = 1,000`, 5 Replicates)

### `main_n100`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 1.258 ± 0.009 s | **0.0268** ± 0.0214 | -0.019% |
| `jc69` | `bmel_bme_nni` | 5 | 0.001 ± 0.000 s | **0.0330** ± 0.0198 | -0.054% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.001 ± 0.000 s | **0.0330** ± 0.0198 | -0.054% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.001 ± 0.000 s | **0.0330** ± 0.0198 | -0.054% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 0.004 ± 0.000 s | **0.0330** ± 0.0198 | -0.054% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 0.003 ± 0.000 s | **0.0330** ± 0.0198 | -0.054% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.008 ± 0.002 s | **0.0371** ± 0.0156 | -0.052% |
| `jc69` | `fastme_bionj` | 5 | 0.002 ± 0.000 s | **0.0454** ± 0.0138 | -0.016% |
| `jc69` | `bmel_bme` | 5 | 0.001 ± 0.000 s | **0.0474** ± 0.0173 | -0.022% |
| `jc69` | `fastme_nj` | 5 | 0.003 ± 0.000 s | **0.0474** ± 0.0138 | -0.025% |

### `main_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 13.914 ± 0.181 s | **0.0164** ± 0.0022 | -0.008% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.011 ± 0.000 s | **0.0295** ± 0.0030 | -0.030% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.012 ± 0.001 s | **0.0295** ± 0.0030 | -0.030% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.015 ± 0.001 s | **0.0295** ± 0.0030 | -0.030% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.024 ± 0.001 s | **0.0295** ± 0.0030 | -0.030% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 1.832 ± 0.314 s | **0.0295** ± 0.0030 | -0.030% |
| `jc69` | `bmel_bme_nni` | 5 | 0.010 ± 0.000 s | **0.0299** ± 0.0023 | -0.030% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 2.909 ± 0.306 s | **0.0299** ± 0.0035 | -0.030% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.120 ± 0.021 s | **0.0393** ± 0.0064 | +0.006% |
| `jc69` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.0413** ± 0.0032 | +0.053% |
| `jc69` | `bmel_radius12` | 5 | 0.022 ± 0.000 s | **0.0415** ± 0.0039 | +0.053% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.0415** ± 0.0040 | +0.053% |
| `jc69` | `fastme_bionj` | 5 | 0.640 ± 0.004 s | **0.0578** ± 0.0042 | +0.057% |
| `jc69` | `fastme_nj` | 5 | 0.637 ± 0.004 s | **0.0634** ± 0.0056 | +0.066% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.018 ± 0.001 s | **0.0648** ± 0.0112 | +0.915% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.0652** ± 0.0111 | +0.916% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.0774** ± 0.0129 | +1.165% |

### `model_gtrg4_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_gtr` | 5 | 20.504 ± 0.180 s | **0.0255** ± 0.0055 | -0.015% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 6.266 ± 0.414 s | **0.1021** ± 0.0182 | -0.309% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.014 ± 0.003 s | **0.1025** ± 0.0169 | -0.308% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.012 ± 0.001 s | **0.1029** ± 0.0176 | -0.309% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.017 ± 0.001 s | **0.1029** ± 0.0176 | -0.309% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.026 ± 0.001 s | **0.1029** ± 0.0176 | -0.309% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 4.353 ± 0.467 s | **0.1029** ± 0.0176 | -0.309% |
| `jc69` | `bmel_bme_nni` | 5 | 0.011 ± 0.000 s | **0.1039** ± 0.0190 | -0.304% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.135 ± 0.013 s | **0.1342** ± 0.0176 | -0.113% |
| `jc69` | `bmel_radius10` | 5 | 0.014 ± 0.000 s | **0.1478** ± 0.0201 | -0.009% |
| `jc69` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.1482** ± 0.0205 | -0.008% |
| `jc69` | `bmel_radius12` | 5 | 0.022 ± 0.001 s | **0.1482** ± 0.0205 | -0.008% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.1848** ± 0.0268 | +1.376% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.018 ± 0.000 s | **0.1854** ± 0.0269 | +1.380% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.001 s | **0.2022** ± 0.0186 | +1.587% |
| `jc69` | `fastme_bionj` | 5 | 0.640 ± 0.007 s | **0.2351** ± 0.0142 | +0.452% |
| `jc69` | `fastme_nj` | 5 | 0.634 ± 0.005 s | **0.2371** ± 0.0160 | +0.436% |
| `k2p_g1` | `bmel_bme_nni_spr8` | 5 | 0.011 ± 0.000 s | **0.0542** ± 0.0117 | -0.091% |
| `k2p_g1` | `bmel_bme_nni_spr_unb` | 5 | 0.012 ± 0.001 s | **0.0542** ± 0.0117 | -0.091% |
| `k2p_g1` | `bmel_radius10_nni_spr8` | 5 | 0.015 ± 0.001 s | **0.0542** ± 0.0117 | -0.091% |
| `k2p_g1` | `bmel_radius12_nni_spr8` | 5 | 0.023 ± 0.000 s | **0.0542** ± 0.0117 | -0.091% |
| `k2p_g1` | `fastme_nj_nni_spr` | 5 | 3.642 ± 0.482 s | **0.0542** ± 0.0118 | -0.091% |
| `k2p_g1` | `bmel_bme_nni` | 5 | 0.010 ± 0.000 s | **0.0544** ± 0.0116 | -0.091% |
| `k2p_g1` | `fastme_bme_nni_spr` | 5 | 3.292 ± 0.435 s | **0.0544** ± 0.0116 | -0.091% |
| `k2p_g1` | `bmel_starts5_fuse` | 5 | 0.121 ± 0.021 s | **0.0728** ± 0.0095 | +0.024% |
| `k2p_g1` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.0800** ± 0.0116 | +0.091% |
| `k2p_g1` | `bmel_radius12` | 5 | 0.020 ± 0.000 s | **0.0802** ± 0.0115 | +0.091% |
| `k2p_g1` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.0812** ± 0.0111 | +0.094% |
| `k2p_g1` | `fastme_bionj` | 5 | 0.647 ± 0.007 s | **0.0917** ± 0.0136 | +0.121% |
| `k2p_g1` | `fastme_nj` | 5 | 0.641 ± 0.006 s | **0.0959** ± 0.0127 | +0.115% |
| `k2p_g1` | `bmel_dnc_nni_spr8` | 5 | 0.019 ± 0.001 s | **0.1176** ± 0.0178 | +1.922% |
| `k2p_g1` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.1202** ± 0.0190 | +1.977% |
| `k2p_g1` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.1318** ± 0.0175 | +2.025% |

### `len_500_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 3.867 ± 0.039 s | **0.0602** ± 0.0056 | -0.078% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 5.253 ± 0.573 s | **0.0837** ± 0.0077 | -0.208% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.013 ± 0.002 s | **0.0839** ± 0.0075 | -0.208% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.015 ± 0.003 s | **0.0839** ± 0.0075 | -0.208% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.017 ± 0.002 s | **0.0839** ± 0.0075 | -0.208% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.025 ± 0.002 s | **0.0839** ± 0.0075 | -0.208% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 4.346 ± 0.503 s | **0.0841** ± 0.0079 | -0.207% |
| `jc69` | `bmel_bme_nni` | 5 | 0.010 ± 0.000 s | **0.0843** ± 0.0057 | -0.205% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.163 ± 0.063 s | **0.1031** ± 0.0098 | -0.025% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.1176** ± 0.0062 | +0.103% |
| `jc69` | `bmel_radius12` | 5 | 0.021 ± 0.001 s | **0.1176** ± 0.0056 | +0.098% |
| `jc69` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.1186** ± 0.0056 | +0.095% |
| `jc69` | `fastme_bionj` | 5 | 0.641 ± 0.005 s | **0.1400** ± 0.0173 | +0.251% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.019 ± 0.002 s | **0.1436** ± 0.0146 | +1.761% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.1440** ± 0.0152 | +1.751% |
| `jc69` | `fastme_nj` | 5 | 0.643 ± 0.007 s | **0.1466** ± 0.0163 | +0.260% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.1653** ± 0.0172 | +2.103% |

### `len_10000_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 73.576 ± 1.069 s | **0.0046** ± 0.0009 | -0.002% |
| `jc69` | `bmel_bme_nni` | 5 | 0.009 ± 0.000 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.010 ± 0.000 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.011 ± 0.000 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.015 ± 0.000 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.024 ± 0.000 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 1.746 ± 0.291 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 1.197 ± 0.219 s | **0.0096** ± 0.0029 | -0.006% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.119 ± 0.016 s | **0.0136** ± 0.0048 | +0.001% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.0185** ± 0.0062 | +0.010% |
| `jc69` | `bmel_radius12` | 5 | 0.022 ± 0.000 s | **0.0187** ± 0.0059 | +0.010% |
| `jc69` | `bmel_bme` | 5 | 0.008 ± 0.000 s | **0.0191** ± 0.0056 | +0.010% |
| `jc69` | `fastme_bionj` | 5 | 0.646 ± 0.008 s | **0.0267** ± 0.0066 | +0.017% |
| `jc69` | `fastme_nj` | 5 | 0.644 ± 0.010 s | **0.0281** ± 0.0079 | +0.017% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.012 ± 0.000 s | **0.0299** ± 0.0097 | +0.525% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.018 ± 0.001 s | **0.0299** ± 0.0097 | +0.525% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.0349** ± 0.0120 | +0.551% |

### `blen_0.01_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 11.082 ± 0.077 s | **0.0118** ± 0.0058 | -0.005% |
| `jc69` | `bmel_bme_nni` | 5 | 0.010 ± 0.001 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.011 ± 0.001 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.012 ± 0.001 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.015 ± 0.000 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.025 ± 0.003 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 1.983 ± 0.178 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 1.500 ± 0.119 s | **0.0191** ± 0.0032 | -0.018% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.111 ± 0.016 s | **0.0257** ± 0.0022 | -0.001% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.0297** ± 0.0030 | +0.016% |
| `jc69` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.0303** ± 0.0026 | +0.016% |
| `jc69` | `bmel_radius12` | 5 | 0.022 ± 0.000 s | **0.0303** ± 0.0029 | +0.015% |
| `jc69` | `fastme_nj` | 5 | 0.637 ± 0.006 s | **0.0365** ± 0.0057 | +0.021% |
| `jc69` | `fastme_bionj` | 5 | 0.638 ± 0.005 s | **0.0369** ± 0.0040 | +0.029% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.0479** ± 0.0107 | +1.047% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.018 ± 0.000 s | **0.0479** ± 0.0107 | +1.047% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.0534** ± 0.0113 | +1.083% |

### `blen_0.15_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 15.290 ± 0.207 s | **0.0463** ± 0.0236 | +0.554% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 6.245 ± 0.360 s | **0.0582** ± 0.0061 | -0.110% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 7.457 ± 0.791 s | **0.0590** ± 0.0062 | -0.110% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.019 ± 0.006 s | **0.0592** ± 0.0068 | -0.109% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.021 ± 0.003 s | **0.0646** ± 0.0180 | +0.102% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.017 ± 0.003 s | **0.0650** ± 0.0178 | +0.101% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.029 ± 0.003 s | **0.0650** ± 0.0178 | +0.101% |
| `jc69` | `bmel_bme_nni` | 5 | 0.014 ± 0.001 s | **0.0678** ± 0.0239 | +0.126% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.157 ± 0.016 s | **0.1186** ± 0.0137 | +1.671% |
| `jc69` | `bmel_radius12` | 5 | 0.021 ± 0.001 s | **0.1498** ± 0.0158 | +2.481% |
| `jc69` | `bmel_bme` | 5 | 0.008 ± 0.000 s | **0.1500** ± 0.0150 | +2.482% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.1511** ± 0.0176 | +2.487% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.014 ± 0.000 s | **0.1896** ± 0.0229 | +4.967% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.021 ± 0.003 s | **0.1914** ± 0.0255 | +5.078% |
| `jc69` | `fastme_bionj` | 5 | 0.629 ± 0.005 s | **0.1960** ± 0.0212 | +1.798% |
| `jc69` | `fastme_nj` | 5 | 0.629 ± 0.003 s | **0.2030** ± 0.0261 | +1.720% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.2429** ± 0.0181 | +7.560% |

### `tree_bd_n1k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 13.940 ± 0.222 s | **0.0197** ± 0.0068 | -0.009% |
| `jc69` | `bmel_bme_nni` | 5 | 0.010 ± 0.000 s | **0.0303** ± 0.0071 | -0.032% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 0.011 ± 0.000 s | **0.0303** ± 0.0071 | -0.032% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 0.011 ± 0.000 s | **0.0303** ± 0.0071 | -0.032% |
| `jc69` | `fastme_bme_nni_spr` | 5 | 2.258 ± 0.289 s | **0.0303** ± 0.0071 | -0.032% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.015 ± 0.000 s | **0.0307** ± 0.0065 | -0.032% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 0.024 ± 0.001 s | **0.0307** ± 0.0065 | -0.032% |
| `jc69` | `fastme_nj_nni_spr` | 5 | 2.860 ± 0.146 s | **0.0311** ± 0.0063 | -0.032% |
| `jc69` | `bmel_starts5_fuse` | 5 | 0.122 ± 0.034 s | **0.0423** ± 0.0090 | +0.017% |
| `jc69` | `bmel_radius12` | 5 | 0.022 ± 0.000 s | **0.0467** ± 0.0107 | +0.041% |
| `jc69` | `bmel_radius10` | 5 | 0.013 ± 0.000 s | **0.0469** ± 0.0110 | +0.041% |
| `jc69` | `bmel_bme` | 5 | 0.009 ± 0.000 s | **0.0471** ± 0.0102 | +0.041% |
| `jc69` | `fastme_bionj` | 5 | 0.644 ± 0.003 s | **0.0608** ± 0.0068 | +0.077% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.013 ± 0.000 s | **0.0630** ± 0.0112 | +1.063% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.018 ± 0.000 s | **0.0630** ± 0.0112 | +1.063% |
| `jc69` | `fastme_nj` | 5 | 0.642 ± 0.003 s | **0.0640** ± 0.0064 | +0.075% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.010 ± 0.000 s | **0.0694** ± 0.0099 | +1.045% |

---

## 4B. Accuracy & Sensitivity Sweep (`n = 10,000`, 5 Replicates)

### `main_n10k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 221.825 ± 5.100 s | **0.0188** ± 0.0016 | -0.012% |
| `jc69` | `bmel_bme_nni` | 5 | 0.986 ± 0.065 s | **0.0338** ± 0.0021 | -0.035% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 1.214 ± 0.133 s | **0.0338** ± 0.0020 | -0.035% |
| `jc69` | `bmel_bme_nni_spr_unb` | 5 | 1.372 ± 0.197 s | **0.0338** ± 0.0020 | -0.035% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 0.988 ± 0.118 s | **0.0338** ± 0.0020 | -0.035% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 1.207 ± 0.120 s | **0.0338** ± 0.0020 | -0.035% |
| `jc69` | `bmel_starts5_fuse` | 5 | 10.170 ± 0.715 s | **0.0465** ± 0.0030 | +0.036% |
| `jc69` | `bmel_radius12` | 5 | 0.767 ± 0.010 s | **0.0498** ± 0.0023 | +0.059% |
| `jc69` | `bmel_bme` | 5 | 0.779 ± 0.014 s | **0.0499** ± 0.0025 | +0.060% |
| `jc69` | `bmel_radius10` | 5 | 0.585 ± 0.012 s | **0.0506** ± 0.0019 | +0.059% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.271 ± 0.008 s | **0.0761** ± 0.0074 | +1.323% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.218 ± 0.006 s | **0.0761** ± 0.0078 | +1.326% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.188 ± 0.005 s | **0.0843** ± 0.0067 | +1.438% |
| `jc69` | `skbio_nj` | 5 | 63.148 ± 0.897 s | **0.0994** ± 0.0082 | +0.291% |
| `jc69` | `fastme_bionj` | 1 | 2191.117 ± 0.000 s | **0.1019** ± 0.0000 | +0.323% |
| `jc69` | `fastme_nj` | 1 | 2095.009 ± 0.000 s | **0.1069** ± 0.0000 | +0.354% |

### `model_gtrg4_n10k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_gtr` | 5 | 280.688 ± 2.352 s | **0.0295** ± 0.0022 | +0.022% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 1.653 ± 0.394 s | **0.1042** ± 0.0056 | -0.341% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 1.705 ± 0.381 s | **0.1042** ± 0.0056 | -0.341% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 1.488 ± 0.400 s | **0.1043** ± 0.0056 | -0.341% |
| `jc69` | `bmel_bme_nni` | 5 | 1.030 ± 0.046 s | **0.1047** ± 0.0053 | -0.339% |
| `jc69` | `bmel_bme` | 5 | 0.750 ± 0.009 s | **0.1441** ± 0.0053 | -0.063% |
| `jc69` | `bmel_radius12` | 5 | 0.794 ± 0.011 s | **0.1443** ± 0.0054 | -0.063% |
| `jc69` | `bmel_radius10` | 5 | 0.615 ± 0.011 s | **0.1446** ± 0.0052 | -0.059% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.281 ± 0.004 s | **0.1979** ± 0.0086 | +2.233% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.221 ± 0.005 s | **0.1983** ± 0.0088 | +2.255% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.188 ± 0.004 s | **0.2157** ± 0.0092 | +2.377% |
| `jc69` | `skbio_nj` | 5 | 62.823 ± 0.213 s | **0.3049** ± 0.0144 | +1.204% |
| `k2p_g1` | `bmel_bme_nni` | 5 | 1.053 ± 0.098 s | **0.0515** ± 0.0036 | -0.087% |
| `k2p_g1` | `bmel_bme_nni_spr8` | 5 | 1.438 ± 0.053 s | **0.0516** ± 0.0037 | -0.088% |
| `k2p_g1` | `bmel_radius12_nni_spr8` | 5 | 1.425 ± 0.049 s | **0.0516** ± 0.0037 | -0.088% |
| `k2p_g1` | `bmel_radius10_nni_spr8` | 5 | 1.277 ± 0.052 s | **0.0516** ± 0.0037 | -0.088% |
| `k2p_g1` | `bmel_radius12` | 5 | 0.761 ± 0.016 s | **0.0788** ± 0.0032 | +0.125% |
| `k2p_g1` | `bmel_bme` | 5 | 0.768 ± 0.005 s | **0.0790** ± 0.0031 | +0.126% |
| `k2p_g1` | `bmel_radius10` | 5 | 0.600 ± 0.012 s | **0.0791** ± 0.0033 | +0.124% |
| `k2p_g1` | `bmel_dnc_nni` | 5 | 0.230 ± 0.003 s | **0.1232** ± 0.0044 | +2.577% |
| `k2p_g1` | `bmel_dnc_nni_spr8` | 5 | 0.275 ± 0.004 s | **0.1233** ± 0.0047 | +2.584% |
| `k2p_g1` | `skbio_nj` | 5 | 62.985 ± 0.265 s | **0.1297** ± 0.0067 | +0.403% |
| `k2p_g1` | `bmel_dnc_raw` | 5 | 0.193 ± 0.007 s | **0.1362** ± 0.0051 | +2.684% |

### `len_500_n10k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 57.698 ± 2.005 s | **0.0515** ± 0.0012 | -0.072% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 1.595 ± 0.216 s | **0.0765** ± 0.0021 | -0.171% |
| `jc69` | `bmel_bme_nni` | 5 | 1.316 ± 0.343 s | **0.0766** ± 0.0023 | -0.170% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 1.953 ± 0.242 s | **0.0766** ± 0.0023 | -0.171% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 1.908 ± 0.121 s | **0.0767** ± 0.0022 | -0.171% |
| `jc69` | `bmel_radius10` | 5 | 0.598 ± 0.020 s | **0.1114** ± 0.0031 | +0.349% |
| `jc69` | `bmel_radius12` | 5 | 0.759 ± 0.012 s | **0.1118** ± 0.0028 | +0.360% |
| `jc69` | `bmel_bme` | 5 | 0.763 ± 0.008 s | **0.1119** ± 0.0027 | +0.372% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.287 ± 0.019 s | **0.1553** ± 0.0041 | +2.573% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.231 ± 0.015 s | **0.1555** ± 0.0041 | +2.581% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.192 ± 0.009 s | **0.1729** ± 0.0053 | +2.940% |
| `jc69` | `skbio_nj` | 5 | 62.923 ± 0.104 s | **0.2097** ± 0.0301 | +1.347% |

### `blen_0.15_n10k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 217.239 ± 3.392 s | **0.0699** ± 0.0055 | +1.070% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 8.912 ± 1.658 s | **0.1052** ± 0.0093 | +1.159% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 9.785 ± 1.980 s | **0.1064** ± 0.0075 | +1.266% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 8.021 ± 1.025 s | **0.1119** ± 0.0076 | +1.525% |
| `jc69` | `bmel_bme_nni` | 5 | 3.800 ± 0.757 s | **0.1193** ± 0.0090 | +1.937% |
| `jc69` | `bmel_radius12` | 5 | 0.753 ± 0.004 s | **0.1858** ± 0.0033 | +5.226% |
| `jc69` | `bmel_bme` | 5 | 0.757 ± 0.009 s | **0.1863** ± 0.0040 | +5.156% |
| `jc69` | `bmel_radius10` | 5 | 0.578 ± 0.002 s | **0.1886** ± 0.0048 | +5.398% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.445 ± 0.060 s | **0.2493** ± 0.0089 | +8.986% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.283 ± 0.006 s | **0.2606** ± 0.0107 | +10.083% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.189 ± 0.005 s | **0.2941** ± 0.0099 | +12.945% |
| `jc69` | `skbio_nj` | 5 | 62.917 ± 0.108 s | **0.3147** ± 0.0293 | +4.763% |

### `tree_bd_n10k`

| Dist Metric | Method | Reps | Wall Time | `nRF vs. True` (mean ± SD) | $\Delta L$ vs. True |
|---|---|---:|---:|---:|---:|
| `aln_ml` | `veryfasttree_jc` | 5 | 223.702 ± 8.398 s | **0.0191** ± 0.0016 | -0.010% |
| `jc69` | `bmel_bme_nni` | 5 | 0.937 ± 0.024 s | **0.0322** ± 0.0015 | -0.034% |
| `jc69` | `bmel_bme_nni_spr8` | 5 | 1.212 ± 0.113 s | **0.0322** ± 0.0016 | -0.034% |
| `jc69` | `bmel_radius10_nni_spr8` | 5 | 1.074 ± 0.147 s | **0.0322** ± 0.0016 | -0.034% |
| `jc69` | `bmel_radius12_nni_spr8` | 5 | 1.243 ± 0.133 s | **0.0322** ± 0.0016 | -0.034% |
| `jc69` | `bmel_bme` | 5 | 0.764 ± 0.005 s | **0.0494** ± 0.0006 | +0.060% |
| `jc69` | `bmel_radius12` | 5 | 0.769 ± 0.016 s | **0.0494** ± 0.0005 | +0.061% |
| `jc69` | `bmel_radius10` | 5 | 0.589 ± 0.010 s | **0.0498** ± 0.0006 | +0.061% |
| `jc69` | `bmel_dnc_nni` | 5 | 0.222 ± 0.003 s | **0.0753** ± 0.0030 | +1.428% |
| `jc69` | `bmel_dnc_nni_spr8` | 5 | 0.268 ± 0.006 s | **0.0755** ± 0.0030 | +1.436% |
| `jc69` | `bmel_dnc_raw` | 5 | 0.187 ± 0.003 s | **0.0837** ± 0.0034 | +1.445% |
| `jc69` | `skbio_nj` | 5 | 62.965 ± 0.085 s | **0.0981** ± 0.0058 | +0.281% |

---

## 5. Multi-Core Strong Scaling (`T = 1, 2, 4, 8, 16` Physical Zen 5 Cores)

| Dataset | Method | $T=1$ | $T=2$ | $T=4$ | $T=8$ | $T=16$ | Max Speedup |
|---|---|---:|---:|---:|---:|---:|---:|
| `main_n10k.rep0` | `bmel_bme_dense` | 0.71 s | 0.55 s | 0.38 s | 0.29 s | 0.78 s | **2.48×** |
| `main_n10k.rep0` | `bmel_bme_lazy` | 2.51 s | 1.50 s | 0.89 s | 0.63 s | 1.01 s | **3.97×** |
| `main_n10k.rep0` | `bmel_radius10_lazy` | 1.09 s | 0.73 s | 0.50 s | 0.37 s | 0.65 s | **2.92×** |
| `main_n10k.rep0` | `bmel_bme_nni_dense` | 2.60 s | 1.53 s | 0.90 s | 0.58 s | 0.99 s | **4.52×** |
| `main_n10k.rep0` | `bmel_bme_nni_spr8_dense` | 3.24 s | 2.04 s | 1.31 s | 0.72 s | 1.10 s | **4.49×** |
| `main_n100k.rep0` | `bmel_radius10_lazy` | 224.67 s | 129.96 s | 84.77 s | 69.51 s | 56.99 s | **3.94×** |
| `main_n100k.rep0` | `bmel_dnc_B2k_nni_lazy` | 4.06 s | 2.48 s | 1.67 s | 1.27 s | 1.14 s | **3.57×** |
| `main_n100k.rep0` | `bmel_dnc_B5k_nni_lazy` | 9.62 s | 5.43 s | 3.26 s | 2.13 s | 1.86 s | **5.18×** |
| `main_n100k.rep0` | `bmel_bme_lazy` | 532.20 s | 298.84 s | 192.99 s | 156.16 s | 112.79 s | **4.72×** |


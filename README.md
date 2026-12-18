# Spherical Codes — Chiral & Hopf-Fibration World-Record Improvements

A collection of **579 strictly certified improvements** to the [Table of Spherical Codes](https://spherical-codes.org/) across dimensions **$D = 3, 4, 5, 6$** (`N <= 1,024`), discovered using custom Zen-5 AVX-512 C++ and NVIDIA CUDA (Blackwell `sm_120` & Ada `sm_89`) symmetry-constrained solvers paired with exact symmetry-reduced Sequential Linear Programming (`SymSLP-SOC`).

> **Verification Standard:** Every coordinate file in [`records/`](records/) is independently verified from disk bytes in **55-digit `Decimal`** arithmetic, rounded **up** at 12 decimal places (`ROUND_CEILING`), and confirmed strictly less than the effective ceiling $\min_{N' \ge N} \cos_{\text{table}}(D, N')$ from `https://spherical-codes.org/plain` (exact acceptance rule of `spherical-codes.org/upload-code`).

---

## Scoreboard Summary (Audited 2026-12-18)

| Dimension | Certified Improvements | Primary Method | Biggest Single Gain |
|---:|---:|---|---:|
| **$D = 3$** | **183** | Mirror-free chiral point groups (`D3, D5, S6, S10, T, C5`) + subgroup symmetry breaking (`D3→C3`, `D5→C5`, `S6→C3`, `T→D2`) + `N+1 → N` cascades | **`+2.100e-05`** (`N = 857`) |
| **$D = 4$** | **90** | Hopf fibration `L(m, 1)` ($S^1 \hookrightarrow S^3 \to S^2$), binary quaternion `Q8`, and downward cascades | **`+5.553e-04`** (`N = 510`) |
| **$D = 5$** | **118** | Suspended Hopf rotoreflection $S_{2k}(1,1)$ with antipodal flip $x_5 \to -x_5$ and downward cascades | **`+8.858e-04`** (`N = 840`) |
| **$D = 6$** | **188** | Complex Hopf fibration `L(m; 1, 1, 1)` ($S^1 \hookrightarrow S^5 \to \mathbb{C}P^2$) at resonant fiber order $m < 2\pi / \arccos(\mu)$ and downward cascades | **`+3.310e-03`** (`N = 750`) |
| **Total** | **579** | **~3.39%** of the 17,083-entry `spherical-codes.org` table | — |

### Breakdown by Previous Record Holder

| Previous Record Holder (`spherical-codes.org`) | Records Improved |
|---|---:|
| Chance Kremer | 453 |
| Vadim Borisov | 81 |
| Junsik Back | 13 |
| Henry Cohn | 11 |
| (omitted/dominated) | 9 |
| Ilmari Vahteristo | 8 |
| Antoine Jay | 2 |
| Gabriel Söderhäll | 2 |

### Top Improvements per Dimension

- **$D = 3$:** `N=857` (`+2.100e-05`, `D5_0`), `N=842` (`+1.686e-05`, `subv5_D5_to_C5`), `N=416` (`+1.642e-05`, `r3_D3_0`), `N=856` (`+1.613e-05`, `C5_0`), `N=657` (`+1.423e-05`, `subv5_D3_to_C3`)
- **$D = 4$:** `N=510` (`+5.553e-04`, `gpu_ext_L_17_1`), `N=722` (`+5.050e-04`, `gpu_ext_L_19_1`), `N=509` (`+4.741e-04`, `gpu_hcasc_prev_f510`), `N=721` (`+4.581e-04`, `gpu_hcasc_prev_f722`), `N=360` (`+4.346e-04`, `gpu_hopf_m15`)
- **$D = 5$:** `N=840` (`+8.858e-04`, `colab_hopf_m12`), `N=839` (`+8.656e-04`, `colab_hc_hopf_m12_f840`), `N=816` (`+8.141e-04`, `colab_hopf_m12`), `N=828` (`+7.952e-04`, `colab_hopf_m12`), `N=815` (`+7.823e-04`, `colab_hc_hopf_m12_f816`)
- **$D = 6$:** `N=750` (`+3.310e-03`, `gpu_hopf_m5`), `N=720` (`+3.230e-03`, `gpu_hopf_m10`), `N=749` (`+3.185e-03`, `gpu_hcasc_hopf_m5_f750`), `N=719` (`+3.072e-03`, `gpu_hcasc_hopf_m10_f720`), `N=748` (`+3.055e-03`, `gpu_hcasc_hopf_m5_f750`)

---

## Key Mathematical & Algorithmic Methods

1. **Mirror-Free Chiral Symmetry & Subgroup Escalation ($D = 3$):**
   Mirror planes enforce $90^\circ$ grain boundaries and high-order polar disclinations on $S^2$. Restricting to crystallographically compatible mirror-free groups (`D3, D5, S6, S10, T, C5`) cuts search DOFs by 6–12×. Escalating winners and tight near-misses into index-2 chiral subgroups (`D3 → C3`, `D5/S10 → C5`, `S6 → C3`, `T → D2`) preserves optimal grain structure while unlocking extra local packing margin.
2. **Complex & Suspended Hopf Fibrations ($D = 4, 5, 6$):**
   - In even dimensions $D = 2n$, the cyclic Hopf action $L(m; 1, \dots, 1)$ places $m$ equally spaced points along each isometric great-circle fiber of $S^1 \hookrightarrow S^{2n-1} \to \mathbb{C}P^{n-1}$. Selecting resonant fiber orders $m$ just below the geometric ceiling $m_{\text{opt}} = 2\pi / \arccos(\mu)$ (strictly $\cos(2\pi/m) < \mu$) packs the fiber direction near-optimally and collapses the problem to packing $K = N/m$ fibers on $\mathbb{C}P^{n-1}$.
   - In odd dimension $D = 5$, the suspended Hopf rotoreflection $S_{2k}(1, 1)$ combining $e^{2\pi i/(2k)}$ on both complex planes with the antipodal flip $x_5 \mapsto -x_5$ acts freely on $S^4$ and produced 118 certified 5D records (whereas non-flip $C_m$ yielded 0).
3. **Hardware-Tailored Solvers (`src/`):**
   - **Zen-5 AVX-512 C++ (`src/tammes_v5.cpp`, `src/tammes_hopf_cpu.cpp`):** 8-wide FP64 AVX-512 Verlet-list Hertzian soft-sphere inflation + shifted Log-Sum-Exp L-BFGS + 16-island L3-resident memetic crossover + C++ Hertzian minimax bisection endgame, paired with persistent 16-worker `ProcessPoolExecutor` HiGHS dual-simplex (`highs-ds`) `SymSLP-SOC`.
   - **Blackwell `sm_120` & Ada `sm_89` CUDA (`src/tammes_blackwell.cu`, `src/tammes_gpu_v2.cu`, `src/tammes_hopf_colab.cu`):** Fused shared-memory FIRE 2.0 smooth-to-sharp LSE continuation + bracketed Hertzian minimax bisection across 768–2,048 parallel trajectories per launch.

---

## Repository Structure

```text
├── README.md                  # Overview, methodology, summary scoreboard, attributions
├── RESULTS.md                 # Full 579-row table of certified records
├── certified_audit.json       # Machine-readable audit manifest
├── verify_all.py              # Standalone 55-digit Decimal verifier for all records
├── baselines/plain.txt        # Live spherical-codes.org/plain snapshot (2026-12-18)
├── records/                   # Best certified double-precision unit-vector CSVs
│   ├── d3/                    # 183 certified D=3 codes
│   ├── d4/                    # 90 certified D=4 codes
│   ├── d5/                    # 118 certified D=5 codes
│   └── d6/                    # 188 certified D=6 codes
├── src/                       # C++ (Zen-5 AVX-512) and CUDA (sm_120 / sm_89) kernels
└── scripts/                   # Python search drivers, SymSLP-SOC polisher, verifier
```

## Independent Verification

Requires Python 3.10+ with `numpy` (`scipy` only needed to run new searches, not to verify):

```bash
# Verify all 579 CSVs to 55-digit Decimal against the included 2026-12-18 snapshot:
python verify_all.py

# Or re-sync live spherical-codes.org/plain and verify against the current live table:
python verify_all.py --live
```

---

## Attributions & Acknowledgments

- **Author & Compute:** Joseph Ryan Crawford (local AMD Ryzen 7 9800X3D + NVIDIA RTX 5070 Ti; Google Colab NVIDIA L4), developed with AI-assisted optimization and engineering.
- **Benchmark Table:** [Table of Spherical Codes](https://spherical-codes.org/) maintained by **Henry Cohn** and collaborators. All baseline values, table conventions, and the exact 12-decimal upward-rounding verification protocol follow `spherical-codes.org`.
- **Prior Record Holders & 2026 Literature:** We gratefully acknowledge the researchers whose 2026 constructions and benchmarks on `spherical-codes.org` made this comparison possible, including **Chance Kremer**, **Vadim Borisov (Numaro)**, **Henry Cohn**, **Junsik Back**, **Ilmari Vahteristo** (`arXiv:2610.19988`), **Antoine Jay et al.**, **Gabriel Söderhäll**, and **Arhan Canli** (`quantavane-spherical-codes`). Every entry in [`RESULTS.md`](RESULTS.md) and [`certified_audit.json`](certified_audit.json) explicitly credits the prior record holder.
- **Open-Source Libraries:** NumPy, SciPy / HiGHS dual-simplex LP solver, MinGW-W64 GCC (OpenMP / AVX-512), and NVIDIA CUDA / NVRTC.

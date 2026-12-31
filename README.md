# Glitch-Free Dual-Polarity XOR-Free Approximate 4-2 Compressors (DPBC-AM, v2)

**Paper Title:** *Glitch-Free Dual-Polarity XOR-Free Approximate 4-2 Compressors With Optimal Pin Ordering and Correlation-Aware Bias Cancellation for Unsigned and Signed MAC Systems*  
**Author:** Zhuoran Chen (`leochen041005@outlook.com`)

---

## Overview

This repository provides the open-source **structural Verilog-2001 RTL and testbenches**, **Nangate 45nm NLDM STA/power & Yosys synthesis scripts**, **ngspice-44.2 45nm BSIM4 simulation decks**, **verified JSON/NPZ benchmark datasets**, and **publication figures** for the version-2 DPBC approximate multiplier family:

- **Pair-symmetric XOR-free pair:** `DPAC-NH` (28T, 5 gates, 5.054 µm²) and carry-sum decoupled glitch-free `DPAC-PH` (34T, 6 gates, 6.118 µm²).
- **Asymmetric ultra-low-error pair:** carry-sum decoupled glitch-free `DPAC-PA` (36T, 6 gates, 6.384 µm², eliminating the 0.403 V static-1 hazard of coupled `MinAC-10` [ISCAS 2022]) and its glitch-free negative-polarity mirror `DPAC-NA` (40T, 7 gates, 7.182 µm²).
- **Closed-form pin-ordering laws (Theorems 1 & 2) + correlation-aware `SAPAA-PP`** spanning both **unsigned** and **signed two's-complement Baugh–Wooley** Dadda reduction trees (8×8 and 16×16) without external error-recovery circuitry.

![Gate-Level Schematics](figures_v2/fig1_compressor_schematics_v2.png)

![45nm BSIM4 Static-1 Glitch Waveforms](figures_v2/fig2_spice_glitch_waveforms.png)

---

## Repository Structure

```text
.
├── README.md                        # v2 overview, results summary, and reproduction guide
├── .gitignore
├── rtl_v2/                          # 68 Verilog-2001 behavioral/structural 8x8 nets, cell libs & TBs (22 exhaustive checks)
├── spice_decks_v2/                  # 25 ngspice-44.2 45nm BSIM4 decks (12 glitch tests + 13 200-cycle power sweeps)
├── scripts/                         # Core models, Nangate 45nm NLDM STA/power, EDA, SPICE, MNIST & plotting scripts
│   ├── core_models.py
│   ├── v2_models.py
│   ├── nangate45_sta_power.py
│   ├── run_eda_flow.py
│   ├── run_ngspice_sims.py
│   ├── run_experiments_v2.py
│   └── generate_figures_v2.py
├── results_v2/                      # Verified raw outputs (eda_results.json, experiments_v2.json, spice_*.json, app_vis_arrays.npz)
├── figures_v2/                      # Generated 300-DPI PNG and vector PDF figures (fig1–fig6)
└── legacy_v1/                       # Archived v1 files (dpbc_compressors.v, run_experiments_and_figures.py, results_summary.json, figures/)
```

> Third-party open PDK files (`NangateOpenCellLibrary_typical.lib`, `NangateOpenCellLibrary.cdl`, ASU PTM `45nm_LP.pm`), EDA tool binaries, and MNIST dataset downloads are intentionally excluded from this repository.

---

## Key Verified Results (Nangate 45nm, 45nm BSIM4, and Real Workloads)

### Single-Cell Glitch Suppression (`ngspice-44.2`, 45nm BSIM4 PTM, 1.1 V, 27 °C, FO4 Load)

| Cell Comparison | Static-1 Dip | Transition Energy | Nangate 45nm Delay | Cell PDP |
| :--- | :---: | :---: | :---: | :---: |
| Naive `DPAC-PH-30T` → **`DPAC-PH` (34T)** | 0.295 V → **0.005 V** | 17.971 → **14.067 fJ (−21.7%)** | 195.10 → **155.01 ps (−20.5%)** | **−9.6%** |
| `MinAC-10` (32T) → **`DPAC-PA` (36T)** | 0.403 V → **0.002 V** | 20.475 → **16.087 fJ (−21.4%)** | 265.95 → **214.74 ps (−19.3%)** | **−10.5%** |

### Exhaustive 8×8 Unsigned Multipliers ($k_{\mathrm{approx}} = 8$, 65,536 Pairs) & Real Applications

| Architecture | U-Area (µm²) | U-Delay (ns) | U-$P_{\mathrm{tot}}$ (µW) | U-PDP (fJ) | U-MED | U-Bias | 4-Img Gauss PSNR (dB) | 64-Tap FIR SNR (dB) | INT8 MNIST Top-1 / SNR |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Exact Dadda | 300.05 | 1.302 | 371.1 | 483.2 | 0.00 | 0.00 | ∞ | ∞ | 95.35% / ∞ |
| VK17 (TVLSI'17) | 297.12 | 1.106 | 353.2 | 390.8 | 154.27 | −154.27 | 42.57 | 41.20 | 91.65% / 5.47 dB |
| Yang1 (DFTS'15) | 335.16 | 1.152 | 417.5 | 481.0 | 8.80 | −8.80 | 74.48 | 62.71 | 95.15% / 20.72 dB |
| MinAC-10 (ISCAS'22) | 262.01 | 1.264 | 372.0 | 470.2 | 35.48 | +21.04 | 59.09 | 53.29 | 94.90% / 12.21 dB |
| **DPBC-M (Prop.)** | **253.76** | **1.107** | **347.9** | **384.9** | **72.39** | **+0.03** | **54.74** | **55.84** | **95.10% / 18.46 dB** |
| **DPBC-H (Prop.)** | **263.61** | **1.107** | 373.6 | 413.4 | **67.09** | **+0.01** | **55.66** | **55.73** | **94.85% / 18.60 dB** |
| **DPBC-HA (Prop.)** | 268.13 | 1.161 | 380.4 | 441.6 | **32.60** | **−0.10** | **64.74** | **57.06** | **94.85% / 18.58 dB** |
| **DPBC-A (Prop.)** | **273.18** | **1.207** | 390.4 | 471.2 | **27.58** | **+0.06** | **67.47** | **57.82** | **94.75% / 20.08 dB** |

*(For comparison on real 784-term INT8 MNIST inference: single-polarity `All-DPAC-NH` collapses to 36.00% [−0.34 dB], `Esposito-4G` to 55.05% [1.23 dB], and `Park-NC` to 74.40% [−2.14 dB].)*

![Nangate 45nm Pareto Frontiers](figures_v2/fig3_nangate45_pareto.png)

![Real Applications and Quantized INT8 MNIST](figures_v2/fig5_real_apps_mnist.png)

---

## Reproduction Guide

### Requirements
- **Python 3.10+**: `numpy`, `scipy`, `matplotlib`, `pillow`, `scikit-image`, `torch`, `torchvision`
- **EDA & SPICE (optional for re-running RTL/PPA/SPICE):** `iverilog`/`vvp`, `yosys` (0.72+), `ngspice` (44.2+)
- **Open PDK / Model files (obtain directly from their upstream sites):**
  - `NangateOpenCellLibrary_typical.lib` (Nangate 45nm Open Cell Library)
  - `45nm_LP.pm` (ASU Predictive Technology Model, 45nm Low-Power High-K/Metal-Gate BSIM4)

### Path Configuration
The scripts in `scripts/` and `.include` directives in `spice_decks_v2/*.sp` reference the original local workspace root `F:\SCI_Q2_IC_Paper`. Update those path constants at the top of each script (and `.include` path in `.sp` files) to match your local directory before executing:

1. **Exhaustive RTL & Nangate 45nm PPA (22 Icarus Verilog checks, 1,441,792 vectors):**
   ```bash
   python scripts/run_eda_flow.py
   ```
2. **45nm BSIM4 glitch waveforms & 200-cycle power sweep:**
   ```bash
   python scripts/run_ngspice_sims.py
   ```
3. **Exhaustive 8×8/16×16 error metrics, 4-image Gaussian, 64-tap FIR & INT8 MNIST (auto-downloads MNIST via `torchvision`):**
   ```bash
   python scripts/run_experiments_v2.py
   ```
4. **Regenerate all v2 figures (`figures_v2/fig1..fig6`):**
   ```bash
   python scripts/generate_figures_v2.py
   ```

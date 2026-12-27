# Dual-Polarity XOR-Free Approximate 4-2 Compressors (DPBC-AM)

**Paper Title:** *Dual-Polarity XOR-Free Approximate 4-2 Compressors With Stage-Aware Bias Cancellation for Hardware-Efficient Multiply-Accumulate VLSI Systems*  
**Author:** Zhuoran Chen (`leochen041005@outlook.com`)

---

## Overview

This repository provides the **synthesizable gate-level Verilog-2001 RTL** and **exhaustive Python verification & plotting framework** for a dual-polarity, XOR-free static CMOS approximate 4-2 compressor family (`DPAC-NH`, glitch-free `DPAC-PH`, `DPAC-NL`, and `DPAC-PL`) paired via the closed-form **Stage-Aware Polarity Assignment Algorithm (SAPAA)**.

Unlike single-polarity approximate compressors that stall at a systematic bias error floor in multi-term multiply-accumulate (MAC) pipelines, pairing complementary negative- and positive-polarity cells across Dadda tree stages and bit columns suppresses net signed error bias by **98.6%** ($8 \times 8$) and **4,804×** ($16 \times 16$) without any auxiliary error-recovery hardware.

![Gate-Level Schematics](figures/fig1_compressor_schematics.png)

![8x8 Dadda Tree with SAPAA Dual-Polarity Allocation](figures/fig2_dadda_tree_sapaa.png)

---

## Repository Structure

```text
.
├── README.md                        # Project overview & reproduction guide
├── dpbc_compressors.v               # Synthesizable gate-level Verilog-2001 RTL (cells + 8x8 DPBC-H)
├── run_experiments_and_figures.py   # Exhaustive 8x8, 16x16, MAC scaling & application benchmarks
├── results_summary.json             # Verified numerical benchmark outputs
└── figures/                         # Generated 300-DPI IEEE-style figures
```

---

## Key Exhaustive $8 \times 8$ & MAC Benchmark Highlights ($k_{\mathrm{approx}} = 8$)

| Architecture | Transistors ($N_{\mathrm{tr}}$) | Compressor $E_{\mathrm{sw}}$ ($C_{\mathrm{inv}}$) | Single-Product NMED | Signed Mean Bias ($\mu_e$) | MAC-64 RMSE | 5×5 Gaussian PSNR | 64-Tap FIR SNR |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Exact Dadda | 1,846 | 338.5 | 0.00000 | 0.00 | 0.0 | $\infty$ | $\infty$ |
| Momeni-D2 (TC'15) | 1,670 | 300.1 | 0.00309 | +18.30 | 2,356.1 | 42.35 dB | 54.07 dB |
| VK17 (TVLSI'17) | 1,758 | 308.6 | 0.00237 | -154.27 | 9,991.3 | 50.12 dB | 39.84 dB |
| Esposito-4G (TCAS-I'18) | 1,406 | 222.5 | 0.00285 | +17.59 | 2,367.7 | 49.40 dB | 51.37 dB |
| **DPBC-H (Proposed)** | **1,574** | **288.5** | **0.00126** | **+2.16** | **1,060.3** | **56.06 dB** | **60.19 dB** |
| **DPBC-M (Proposed)** | **1,502** | **249.5** | **0.00144** | **+4.59** | **1,131.8** | **55.76 dB** | **59.54 dB** |
| **DPBC-L (Proposed)** | **1,430** | **217.1** | **0.00235** | **-3.85** | **1,697.3** | **51.26 dB** | **55.93 dB** |

![Multi-Term MAC Scaling and 16x16 Scalability](figures/fig4_mac_scaling_16bit.png)

---

## Quick Reproduction

Install `numpy` and `matplotlib`, then execute the self-contained verification script (works on Windows, Linux, and macOS):

```bash
pip install numpy matplotlib
python run_experiments_and_figures.py
```

This deterministically reproduces `results_summary.json` and regenerates all five publication figures under `./figures/`.

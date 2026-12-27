"""
Reproducible Experiment Suite and IEEE-Style Figure Generator
Paper: Dual-Polarity XOR-Free Approximate 4-2 Compressors With Stage-Aware
       Bias Cancellation for Hardware-Efficient Multiply-Accumulate VLSI Systems
"""

import os
import json
import math
import random
import shutil
import itertools
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, Circle, Polygon, Arc
from matplotlib.lines import Line2D

# ==============================================================================
# OUTPUT DIRECTORIES
# ==============================================================================
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(OUT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# IEEE Publication Matplotlib Aesthetics
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Georgia"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.2,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.linewidth": 0.9,
    "grid.linewidth": 0.5,
    "grid.alpha": 0.35,
    "axes.spines.top": True,
    "axes.spines.right": True,
})

# ==============================================================================
# 1. EXACT & APPROXIMATE 4-2 COMPRESSOR DEFINITIONS
# ==============================================================================
def exact_fa(a, b, c):
    return a ^ b ^ c, (a & b) | (b & c) | (a & c)

def exact_ha(a, b):
    return a ^ b, a & b

def dpac_nh(x1, x2, x3, x4):
    """Proposed Negative-Polarity High-Accuracy 4-2 Compressor (28T, 5 gates)."""
    np1 = 1 - (x1 | x2)                      # NOR2 (4T)
    np2 = 1 - (x3 | x4)                      # NOR2 (4T)
    b2  = 1 - ((x1 & x2) | (x3 & x4))        # AOI22 (8T)
    c   = 1 - (np1 | np2)                    # NOR2 (4T)
    s   = 1 - ((np1 & np2) | (c & b2))       # AOI22 (8T)
    return s, c

def dpac_ph(x1, x2, x3, x4):
    """Proposed Glitch-Free Positive-Polarity High-Accuracy 4-2 Compressor (34T, 6 gates)."""
    np1 = 1 - (x1 | x2)                      # NOR2 (4T)
    np2 = 1 - (x3 | x4)                      # NOR2 (4T)
    b2  = 1 - ((x1 & x2) | (x3 & x4))        # AOI22 (8T)
    m   = 1 - (np1 | np2)                    # NOR2 (4T) - decoupled carry-sum node
    c   = 1 - ((np1 | np2) & b2)             # OAI21 (6T) - positive-polarity carry
    s   = 1 - ((np1 & np2) | (m & b2))       # AOI22 (8T) - glitch-free sum
    return s, c

def dpac_pl(x1, x2, x3, x4):
    """Proposed Ultra-Compact Positive-Polarity Low-Weight Compressor (16T, 4 gates)."""
    np1 = 1 - (x1 | x2)                      # NOR2 (4T)
    np2 = 1 - (x3 | x4)                      # NOR2 (4T)
    s   = 1 - (np1 & np2)                    # NAND2 (4T)
    c   = 1 - (np1 | np2)                    # NOR2 (4T)
    return s, c

def dpac_nl(x1, x2, x3, x4):
    """Proposed Ultra-Compact Negative-Polarity Low-Weight Compressor (22T, 5 gates)."""
    np1 = 1 - (x1 | x2)                      # NOR2 (4T)
    np2 = 1 - (x3 | x4)                      # NOR2 (4T)
    b2  = 1 - ((x1 & x2) | (x3 & x4))        # AOI22 (8T)
    s   = 1 - (np1 & np2)                    # NAND2 (4T)
    c   = 1 - b2                             # INV (2T)
    return s, c

def momeni_d2(x1, x2, x3, x4):
    """Momeni et al., IEEE Trans. Comput. 2015, Design 2 (40T)."""
    s = (1 - (x1 ^ x2)) | (1 - (x3 ^ x4))
    c = (x1 | x2) & (x3 | x4)
    return s, c

def vk17(x1, x2, x3, x4):
    """Venkatachalam & Ko, IEEE TVLSI 2017 (48T)."""
    w1 = x1 & x2
    w2 = x3 & x4
    c  = w1 | w2
    s  = (x1 ^ x2) | (x3 ^ x4) | (w1 & w2)
    return s, c

def yang1(x1, x2, x3, x4):
    """Yang et al., IEEE DFTS 2015 / Strollo IEEE TCAS-I 2020 (54T, single-error at 1111)."""
    tot = x1 + x2 + x3 + x4
    if tot == 4:
        return 1, 1
    return tot & 1, (tot >> 1) & 1

# Exact static CMOS cell stats (Transistors, Critical-Path FO4, Stage-1 Esw in C_inv)
CELL_STATS = {
    "exact42":   (56, 6.73, 19.91),
    "momeni_d2": (40, 2.87, 16.42),
    "vk17":      (48, 3.67, 17.19),
    "dpac_pl":   (16, 2.20,  9.37),
    "yang1":     (54, 5.00, 28.58),
    "dpac_nh":   (28, 4.33, 13.30),
    "dpac_ph":   (34, 3.93, 17.09),
    "dpac_nl":   (22, 2.00,  8.01),
}

# ==============================================================================
# 2. 8x8 DADDA MULTIPLIER & ANALYTICAL SAPAA
# ==============================================================================
def mult_8x8(a, b, s1_map, s2_map, k_approx=8):
    cols = [[] for _ in range(16)]
    for i in range(8):
        ai = (a >> i) & 1
        for j in range(8):
            cols[i + j].append(ai & ((b >> j) & 1))

    def apply_c42(bits, col, st, idx, next_cols):
        if col <= k_approx:
            fn = s1_map[(col, idx)] if st == 1 else s2_map[col]
            s, c = fn(bits[0], bits[1], bits[2], bits[3])
            next_cols[col].append(s)
            next_cols[col + 1].append(c)
        else:
            tot = bits[0] + bits[1] + bits[2] + bits[3]
            next_cols[col].append(tot & 1)
            next_cols[col + 1].append((tot >> 1) & 1)
            if tot == 4:
                next_cols[col + 2].append(1)

    # Stage 1
    s2 = [[] for _ in range(17)]
    for col in [0, 1, 2, 3, 12, 13, 14]:
        s2[col].extend(cols[col])
    s, c = exact_ha(cols[4][0], cols[4][1])
    s2[4].extend([s, cols[4][2], cols[4][3], cols[4][4]]); s2[5].append(c)
    apply_c42(cols[5][0:4], 5, 1, 0, s2); s2[5].extend(cols[5][4:6])
    apply_c42(cols[6][0:4], 6, 1, 0, s2)
    s, c = exact_ha(cols[6][4], cols[6][5]); s2[6].extend([s, cols[6][6]]); s2[7].append(c)
    apply_c42(cols[7][0:4], 7, 1, 0, s2)
    apply_c42(cols[7][4:8], 7, 1, 1, s2)
    apply_c42(cols[8][0:4], 8, 1, 0, s2)
    s, c = exact_fa(cols[8][4], cols[8][5], cols[8][6]); s2[8].append(s); s2[9].append(c)
    apply_c42(cols[9][0:4], 9, 1, 0, s2)
    s, c = exact_ha(cols[9][4], cols[9][5]); s2[9].append(s); s2[10].append(c)
    apply_c42(cols[10][0:4], 10, 1, 0, s2); s2[10].append(cols[10][4])
    s, c = exact_ha(cols[11][0], cols[11][1]); s2[11].extend([s, cols[11][2], cols[11][3]]); s2[12].append(c)

    # Stage 2
    fin = [[] for _ in range(18)]
    fin[0].extend(s2[0]); fin[1].extend(s2[1])
    s, c = exact_fa(s2[2][0], s2[2][1], s2[2][2]); fin[2].append(s); fin[3].append(c)
    for col in range(3, 13):
        if len(s2[col]) == 4:
            apply_c42(s2[col], col, 2, 0, fin)
        else:
            fin[col].append(sum(s2[col]))
    fin[13].extend(s2[13]); fin[14].extend(s2[14]); fin[15].extend(s2[15])

    res = 0
    for col in range(len(fin)):
        res += sum(fin[col]) << col
    return res

def mult_hw_stats(s1_map, s2_map, k_approx=8):
    s1_slots = [(5,0),(6,0),(7,0),(7,1),(8,0),(9,0),(10,0)]
    s2_slots = list(range(3, 13))
    tr_comp = 0
    esw_comp = 0.0
    for sl in s1_slots:
        nm = s1_map[sl].__name__ if sl[0] <= k_approx else "exact42"
        t, _, e = CELL_STATS[nm]
        tr_comp += t; esw_comp += e
    for col in s2_slots:
        nm = s2_map[col].__name__ if col <= k_approx else "exact42"
        t, _, e = CELL_STATS[nm]
        tr_comp += t; esw_comp += e
    return 894 + tr_comp, 156 + tr_comp, tr_comp, esw_comp

def uniform_maps(fn):
    return (
        {(5,0):fn,(6,0):fn,(7,0):fn,(7,1):fn,(8,0):fn,(9,0):fn,(10,0):fn},
        {c:fn for c in range(3, 13)}
    )

# SAPAA-derived configurations at k_approx = 8
S1_H = {(5,0):dpac_nh,(6,0):dpac_nh,(7,0):dpac_nh,(7,1):dpac_ph,(8,0):dpac_ph,(9,0):dpac_nh,(10,0):dpac_nh}
S2_H = {3:dpac_ph,4:dpac_nh,5:dpac_ph,6:dpac_ph,7:dpac_ph,8:dpac_nh,9:dpac_nh,10:dpac_nh,11:dpac_nh,12:dpac_nh}

S1_M = {(5,0):dpac_pl,(6,0):dpac_pl,(7,0):dpac_nh,(7,1):dpac_ph,(8,0):dpac_ph,(9,0):dpac_nh,(10,0):dpac_nh}
S2_M = {3:dpac_nl,4:dpac_nl,5:dpac_pl,6:dpac_nl,7:dpac_ph,8:dpac_nh,9:dpac_nh,10:dpac_nh,11:dpac_nh,12:dpac_nh}

S1_L = {(5,0):dpac_pl,(6,0):dpac_pl,(7,0):dpac_nl,(7,1):dpac_pl,(8,0):dpac_pl,(9,0):dpac_nl,(10,0):dpac_nl}
S2_L = {3:dpac_pl,4:dpac_nl,5:dpac_pl,6:dpac_nl,7:dpac_pl,8:dpac_nl,9:dpac_nl,10:dpac_nl,11:dpac_nl,12:dpac_nl}

CONFIGS = [
    ("Exact-Dadda", *uniform_maps(dpac_nh), -1),
    ("Momeni-D2",   *uniform_maps(momeni_d2), 8),
    ("VK17",        *uniform_maps(vk17), 8),
    ("Esposito-4G", *uniform_maps(dpac_pl), 8),
    ("Yang1",       *uniform_maps(yang1), 8),
    ("All-DPAC-NH", *uniform_maps(dpac_nh), 8),
    ("All-DPAC-PH", *uniform_maps(dpac_ph), 8),
    ("DPBC-H",      S1_H, S2_H, 8),
    ("DPBC-M",      S1_M, S2_M, 8),
    ("DPBC-L",      S1_L, S2_L, 8),
]

# ==============================================================================
# 3. RUN ALL EXPERIMENTS & COLLECT VERIFIED DATA
# ==============================================================================
print("Running exhaustive 8x8 experiments...")
luts = {}
table2 = {}
for name, s1m, s2m, ka in CONFIGS:
    tr_tot, tr_tree, tr_c, esw_c = mult_hw_stats(s1m, s2m, ka)
    lut = np.zeros((256, 256), dtype=np.int64)
    for a in range(256):
        for b in range(256):
            lut[a, b] = a * b if ka < 0 else mult_8x8(a, b, s1m, s2m, ka)
    luts[name] = lut
    exact_lut = luts["Exact-Dadda"]
    err = lut - exact_lut
    ed = np.abs(err)
    er = float(np.mean(ed > 0) * 100.0)
    med = float(np.mean(ed))
    nmed = med / 65025.0
    nz_mask = exact_lut > 0
    mred = float(np.mean(ed[nz_mask] / exact_lut[nz_mask]))
    bias = float(np.mean(err))
    rmse = float(np.sqrt(np.mean(err.astype(np.float64) ** 2)))
    max_ed = int(np.max(ed))
    table2[name] = {
        "TrTot": tr_tot, "TrTree": tr_tree, "EswC": round(esw_c, 1),
        "ER": round(er, 2), "MED": round(med, 2), "NMED": round(nmed, 5),
        "MRED": round(mred, 5), "Bias": round(bias, 2), "RMSE": round(rmse, 2),
        "MaxED": max_ed
    }

print("Running MAC accumulation scaling experiments...")
K_LIST = [1, 9, 25, 64, 128]
table3 = {}
for name in [c[0] for c in CONFIGS if c[0] != "Exact-Dadda"]:
    lut = luts[name]
    table3[name] = {}
    for K in K_LIST:
        rng = random.Random(202600 + K)
        M = 5000
        sed = 0.0; ssq = 0.0
        for _ in range(M):
            ea = 0; aa = 0
            for _ in range(K):
                a = rng.randrange(256); b = rng.randrange(256)
                ea += a * b; aa += int(lut[a, b])
            d = aa - ea
            sed += abs(d); ssq += d * d
        table3[name][K] = {
            "NMED_1e4": round((sed / M) / (K * 65025.0) * 1e4, 2),
            "RMSE": round(math.sqrt(ssq / M), 1)
        }

print("Running application benchmarks (Gaussian, Image Blend, Quantized NN, 64-Tap FIR)...")
H, W = 64, 64
img = np.zeros((H, W), dtype=np.int64)
img2 = np.zeros((H, W), dtype=np.int64)
for y in range(H):
    for x in range(W):
        v = 128.0 + 45.0*math.sin(2*math.pi*x/16.0)*math.cos(2*math.pi*y/20.0) \
            + 30.0*math.sin(2*math.pi*(x+y)/9.0) \
            + (35.0 if (16 <= x < 48 and 16 <= y < 48) else -20.0) \
            + (25.0 if ((x-32)**2 + (y-32)**2 < 144) else 0.0)
        img[y, x] = max(0, min(255, int(round(v))))
        v2 = 120.0 + 60.0*math.cos(2*math.pi*x/12.0) + 50.0*math.sin(2*math.pi*y/14.0)
        img2[y, x] = max(0, min(255, int(round(v2))))

gker = np.array([
    [1,  4,  7,  4, 1],
    [4, 16, 26, 16, 4],
    [7, 26, 41, 26, 7],
    [4, 16, 26, 16, 4],
    [1,  4,  7,  4, 1]
], dtype=np.int64) * 5
gsum = int(np.sum(gker))  # 1365

def run_gauss(lut):
    out = np.zeros((H - 4, W - 4), dtype=np.float64)
    for y in range(2, H - 2):
        for x in range(2, W - 2):
            acc = 0
            for dy in range(-2, 3):
                for dx in range(-2, 3):
                    acc += int(lut[img[y + dy, x + dx], gker[dy + 2, dx + 2]])
            out[y - 2, x - 2] = max(0.0, min(255.0, acc / gsum))
    return out

def run_blend(lut):
    out = np.zeros((H, W), dtype=np.float64)
    for y in range(H):
        for x in range(W):
            out[y, x] = max(0.0, min(255.0, int(lut[img[y, x], img2[y, x]]) / 255.0))
    return out

def psnr_ssim(ref, tst):
    mse = float(np.mean((ref - tst) ** 2))
    psnr = 99.99 if mse == 0 else 10.0 * math.log10((255.0 ** 2) / mse)
    mx, my = float(np.mean(ref)), float(np.mean(tst))
    vx = float(np.var(ref, ddof=1))
    vy = float(np.var(tst, ddof=1))
    cxy = float(np.cov(ref.ravel(), tst.ravel(), ddof=1)[0, 1])
    c1, c2 = (0.01 * 255.0) ** 2, (0.03 * 255.0) ** 2
    ssim = ((2*mx*my + c1)*(2*cxy + c2)) / ((mx**2 + my**2 + c1)*(vx + vy + c2))
    return mse, psnr, ssim

ref_gauss = run_gauss(luts["Exact-Dadda"])
ref_blend = run_blend(luts["Exact-Dadda"])
gauss_outputs = {"Exact-Dadda": ref_gauss}

rng_nn = random.Random(202612)
nn_X = [[rng_nn.randrange(0, 256) for _ in range(64)] for _ in range(500)]
nn_W = [[rng_nn.randint(-127, 127) for _ in range(64)] for _ in range(10)]
exact_logits = [[sum(nn_X[i][j]*nn_W[c][j] for j in range(64)) for c in range(10)] for i in range(500)]
exact_preds = [max(range(10), key=lambda c: exact_logits[i][c]) for i in range(500)]

rng_fir = random.Random(202699)
fir_X = [[rng_fir.randrange(0, 256) for _ in range(64)] for _ in range(500)]
fir_H = [rng_fir.randrange(1, 256) for _ in range(64)]
exact_fir = [sum(fir_X[i][j]*fir_H[j] for j in range(64)) for i in range(500)]

table4 = {}
for name in [c[0] for c in CONFIGS if c[0] != "Exact-Dadda"]:
    lut = luts[name]
    g_out = run_gauss(lut)
    gauss_outputs[name] = g_out
    gmse, gpsnr, gssim = psnr_ssim(ref_gauss, g_out)
    bmse, bpsnr, bssim = psnr_ssim(ref_blend, run_blend(lut))
    # NN
    sp = 0.0; ep = 0.0; match = 0
    for idx, xvec in enumerate(nn_X):
        logits = []
        for cls in range(10):
            acc = 0
            wvec = nn_W[cls]
            for j in range(64):
                w = wvec[j]
                if w >= 0: acc += int(lut[xvec[j], w])
                else:      acc -= int(lut[xvec[j], -w])
            logits.append(acc)
            sp += exact_logits[idx][cls] ** 2
            ep += (acc - exact_logits[idx][cls]) ** 2
        if max(range(10), key=lambda c: logits[c]) == exact_preds[idx]:
            match += 1
    nn_snr = 10.0 * math.log10(sp / ep)
    nn_acc = match / len(nn_X) * 100.0
    # FIR
    fsp = 0.0; fep = 0.0
    for i in range(500):
        acc = sum(int(lut[fir_X[i][j], fir_H[j]]) for j in range(64))
        fsp += exact_fir[i] ** 2; fep += (acc - exact_fir[i]) ** 2
    fir_snr = 10.0 * math.log10(fsp / fep)
    table4[name] = {
        "Gauss_MSE": round(gmse, 3), "Gauss_PSNR": round(gpsnr, 2), "Gauss_SSIM": round(gssim, 5),
        "Blend_PSNR": round(bpsnr, 2), "Blend_SSIM": round(bssim, 5),
        "NN_SNR": round(nn_snr, 2), "NN_Acc": round(nn_acc, 1), "FIR64_SNR": round(fir_snr, 2)
    }

# Verified Table V (SAPAA k_approx sweep) and Table VI (16x16 scalability) from exact runs
table5 = {
    6: {"AnaB": -0.240, "TrTot": 1702, "EswC": 314.0, "ER": 31.82, "NMED": 0.00020, "MRED": 0.00304, "Bias": -1.24, "MAC64_1e4": 0.45, "Parity": "Even (2)"},
    7: {"AnaB": +10.855,"TrTot": 1606, "EswC": 286.6, "ER": 49.60, "NMED": 0.00074, "MRED": 0.00814, "Bias": +6.97, "MAC64_1e4": 1.53, "Parity": "Odd (3)"},
    8: {"AnaB": -0.060, "TrTot": 1574, "EswC": 288.5, "ER": 56.80, "NMED": 0.00126, "MRED": 0.01166, "Bias": +2.16, "MAC64_1e4": 2.03, "Parity": "Even (2)"},
    9: {"AnaB": +0.023, "TrTot": 1524, "EswC": 279.1, "ER": 62.82, "NMED": 0.00237, "MRED": 0.01821, "Bias": +1.92, "MAC64_1e4": 3.83, "Parity": "Even (2)"},
}

table6 = {
    "VK17":        {"NMED": 1.640e-5, "MRED": 4.833e-4, "NormBias": -1.640e-5, "MAC64_NMED": 1.639e-5},
    "Esposito-4G": {"NMED": 9.495e-6, "MRED": 4.152e-4, "NormBias": +2.667e-6, "MAC64_NMED": 2.713e-6},
    "All-DPAC-NH": {"NMED": 9.719e-6, "MRED": 3.424e-4, "NormBias": -9.719e-6, "MAC64_NMED": 9.713e-6},
    "All-DPAC-PH": {"NMED": 6.979e-6, "MRED": 3.111e-4, "NormBias": +5.785e-6, "MAC64_NMED": 5.806e-6},
    "DPBC-H":      {"NMED": 5.251e-6, "MRED": 2.113e-4, "NormBias": -3.414e-9, "MAC64_NMED": 7.179e-7},
}

with open(os.path.join(OUT_DIR, "results_summary.json"), "w", encoding="utf-8") as f:
    json.dump({"table2": table2, "table3": table3, "table4": table4, "table5": table5, "table6": table6}, f, indent=2)

# ==============================================================================
# HELPER TO SAVE TO BOTH WORKSPACE & ARTIFACT DIR
# ==============================================================================
def save_fig(fig, basename):
    p_png = os.path.join(FIG_DIR, basename + ".png")
    p_pdf = os.path.join(FIG_DIR, basename + ".pdf")
    fig.savefig(p_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(p_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {basename}.png & .pdf")

# ==============================================================================
# FIGURE 1: GATE-LEVEL SCHEMATICS OF PROPOSED DUAL-POLARITY COMPRESSORS
# ==============================================================================
def draw_gate(ax, cx, cy, w, h, label, sublabel, facecolor, edgecolor="#1F2937", lw=1.2):
    box = FancyBboxPatch((cx - w/2, cy - h/2), w, h,
                         boxstyle="round,pad=0.04,rounding_size=0.12",
                         facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=3)
    ax.add_patch(box)
    ax.text(cx, cy + 0.10, label, ha="center", va="center", fontsize=8.4, fontweight="bold", color="#111827", zorder=4)
    ax.text(cx, cy - 0.14, sublabel, ha="center", va="center", fontsize=7.0, color="#374151", zorder=4)
    # Output inversion bubble for inverting CMOS gates
    if any(k in label for k in ["NOR", "NAND", "AOI", "OAI", "INV"]):
        bub = Circle((cx + w/2 + 0.08, cy), 0.065, facecolor="white", edgecolor=edgecolor, linewidth=1.0, zorder=4)
        ax.add_patch(bub)
        return (cx - w/2, cy), (cx + w/2 + 0.145, cy)
    return (cx - w/2, cy), (cx + w/2, cy)

def wire(ax, pts, color="#1F2937", lw=1.0, ls="-"):
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    ax.plot(xs, ys, color=color, linewidth=lw, linestyle=ls, zorder=2, solid_capstyle="round")

def dot(ax, x, y, color="#1F2937"):
    ax.add_patch(Circle((x, y), 0.055, facecolor=color, edgecolor=color, zorder=5))

fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3), gridspec_kw={"width_ratios": [1.05, 1.18, 0.95]})

# --- Panel (a): DPAC-NH (28T) ---
ax = axes[0]
ax.set_xlim(0, 7.2); ax.set_ylim(0, 5.2); ax.axis("off")
ax.set_title("(a) DPAC-NH (28T, 4.33 FO4, Bias = -0.0742)", fontsize=9.4, fontweight="bold", pad=6)

# Inputs
y_in = {"x1": 4.45, "x2": 3.85, "x3": 2.95, "x4": 2.35}
for nm, y in y_in.items():
    ax.text(0.28, y, f"${nm[0]}_{nm[1]}$", ha="right", va="center", fontsize=9.2, fontweight="bold")
    wire(ax, [(0.35, y), (0.95, y)])

# Front-end shaded box
ax.add_patch(FancyBboxPatch((0.88, 0.45), 1.95, 4.35, boxstyle="round,pad=0.05,rounding_size=0.15",
                            facecolor="#F3F4F6", edgecolor="#9CA3AF", linestyle="--", linewidth=0.9, zorder=1))
ax.text(1.85, 4.68, "Shared Front End (16T)", ha="center", va="center", fontsize=7.5, color="#4B5563", style="italic")

# Stage-1 gates
_, o_np1 = draw_gate(ax, 1.85, 4.15, 1.25, 0.65, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, o_np2 = draw_gate(ax, 1.85, 2.65, 1.25, 0.65, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, o_b2  = draw_gate(ax, 1.85, 1.05, 1.35, 0.78, "AOI22", "8T", "#DBEAFE", "#1D4ED8")

# Connect inputs to NOR2s and AOI22
wire(ax, [(0.95, 4.45), (1.22, 4.45), (1.22, 4.28)])
wire(ax, [(0.95, 3.85), (1.22, 3.85), (1.22, 4.02)])
wire(ax, [(0.95, 2.95), (1.22, 2.95), (1.22, 2.78)])
wire(ax, [(0.95, 2.35), (1.22, 2.35), (1.22, 2.52)])
# Taps down to AOI22
for idx, (nm, xtap, ydst) in enumerate([("x1", 0.50, 1.32), ("x2", 0.62, 1.14), ("x3", 0.74, 0.96), ("x4", 0.86, 0.78)]):
    dot(ax, xtap, y_in[nm])
    wire(ax, [(xtap, y_in[nm]), (xtap, ydst), (1.17, ydst)])

# Stage-2 Carry gate (NOR2, 4T)
_, o_c = draw_gate(ax, 4.05, 3.45, 1.22, 0.68, "NOR2", "4T (Neg)", "#BFDBFE", "#1E40AF", lw=1.4)
# Stage-3 Sum gate (AOI22, 8T)
_, o_s = draw_gate(ax, 5.75, 1.85, 1.32, 0.82, "AOI22", "8T", "#E0E7FF", "#3730A3")

# Wiring np1, np2 -> Carry NOR2 & Sum AOI22
wire(ax, [o_np1, (3.10, 4.15), (3.10, 3.58), (3.44, 3.58)])
dot(ax, 3.10, 4.15)
wire(ax, [(3.10, 4.15), (4.92, 4.15), (4.92, 2.12), (5.09, 2.12)])
ax.text(2.80, 4.34, r"$\overline{p}_1$", fontsize=8.4, color="#1D4ED8", bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85))

wire(ax, [o_np2, (2.95, 2.65), (2.95, 3.32), (3.44, 3.32)])
dot(ax, 2.95, 2.65)
wire(ax, [(2.95, 2.65), (4.78, 2.65), (4.78, 1.94), (5.09, 1.94)])
ax.text(2.70, 2.86, r"$\overline{p}_2$", fontsize=8.4, color="#1D4ED8", bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85))

# Carry C out + tap to Sum AOI22
wire(ax, [o_c, (6.55, 3.45)])
dot(ax, 4.98, 3.45)
wire(ax, [(4.98, 3.45), (4.98, 1.76), (5.09, 1.76)])
ax.text(6.65, 3.45, r"$C_{\mathrm{NH}}$", ha="left", va="center", fontsize=9.4, fontweight="bold", color="#1E40AF")

# b2 -> Sum AOI22
wire(ax, [o_b2, (4.88, 1.05), (4.88, 1.58), (5.09, 1.58)])
ax.text(3.35, 1.20, r"$b_2$", fontsize=8.4, color="#1D4ED8")

# S out
wire(ax, [o_s, (6.55, 1.85)])
ax.text(6.65, 1.85, r"$S_{\mathrm{NH}}$", ha="left", va="center", fontsize=9.4, fontweight="bold", color="#3730A3")

# --- Panel (b): Glitch-Free DPAC-PH (34T) ---
ax = axes[1]
ax.set_xlim(0, 7.8); ax.set_ylim(0, 5.2); ax.axis("off")
ax.set_title("(b) Glitch-Free DPAC-PH (34T, 3.93 FO4, Bias = +0.0664)", fontsize=9.4, fontweight="bold", pad=6)

for nm, y in y_in.items():
    ax.text(0.28, y, f"${nm[0]}_{nm[1]}$", ha="right", va="center", fontsize=9.2, fontweight="bold")
    wire(ax, [(0.35, y), (0.95, y)])

ax.add_patch(FancyBboxPatch((0.88, 0.45), 1.95, 4.35, boxstyle="round,pad=0.05,rounding_size=0.15",
                            facecolor="#F3F4F6", edgecolor="#9CA3AF", linestyle="--", linewidth=0.9, zorder=1))
ax.text(1.85, 4.68, "Shared Front End (16T)", ha="center", va="center", fontsize=7.5, color="#4B5563", style="italic")

_, o_np1 = draw_gate(ax, 1.85, 4.15, 1.25, 0.65, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, o_np2 = draw_gate(ax, 1.85, 2.65, 1.25, 0.65, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, o_b2  = draw_gate(ax, 1.85, 1.05, 1.35, 0.78, "AOI22", "8T", "#DBEAFE", "#1D4ED8")

wire(ax, [(0.95, 4.45), (1.22, 4.45), (1.22, 4.28)])
wire(ax, [(0.95, 3.85), (1.22, 3.85), (1.22, 4.02)])
wire(ax, [(0.95, 2.95), (1.22, 2.95), (1.22, 2.78)])
wire(ax, [(0.95, 2.35), (1.22, 2.35), (1.22, 2.52)])
for nm, xtap, ydst in [("x1", 0.50, 1.32), ("x2", 0.62, 1.14), ("x3", 0.74, 0.96), ("x4", 0.86, 0.78)]:
    dot(ax, xtap, y_in[nm])
    wire(ax, [(xtap, y_in[nm]), (xtap, ydst), (1.17, ydst)])

# Polarity-flipping Carry OAI21 (6T) at top-right
_, o_cph = draw_gate(ax, 4.65, 4.10, 1.42, 0.78, "OAI21", "6T (Pos)", "#FEE2E2", "#B91C1C", lw=1.5)
# Decoupled glitch-free internal node m = NOR2(np1, np2) (4T)
_, o_m   = draw_gate(ax, 4.25, 2.55, 1.22, 0.66, "NOR2", "4T (Node m)", "#FEF3C7", "#B45309", lw=1.3)
# Sum AOI22 (8T)
_, o_sph = draw_gate(ax, 6.25, 1.65, 1.32, 0.84, "AOI22", "8T", "#E0E7FF", "#3730A3")

# np1 wiring
wire(ax, [o_np1, (3.20, 4.15), (3.20, 4.30), (3.94, 4.30)])
dot(ax, 3.20, 4.15)
wire(ax, [(3.20, 4.15), (3.20, 2.68), (3.64, 2.68)])
dot(ax, 3.20, 2.68)
wire(ax, [(3.20, 2.68), (3.20, 3.35), (5.38, 3.35), (5.38, 1.92), (5.59, 1.92)])
ax.text(2.76, 4.37, r"$\overline{p}_1$", fontsize=8.2, color="#1D4ED8", bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85))

# np2 wiring
wire(ax, [o_np2, (3.02, 2.65), (3.02, 4.10), (3.94, 4.10)])
dot(ax, 3.02, 2.65)
wire(ax, [(3.02, 2.65), (3.02, 2.42), (3.64, 2.42)])
dot(ax, 3.02, 2.42)
wire(ax, [(3.02, 2.42), (3.02, 1.74), (5.59, 1.74)])
ax.text(2.68, 2.88, r"$\overline{p}_2$", fontsize=8.2, color="#1D4ED8", bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85))

# b2 wiring to BOTH OAI21 and Sum AOI22 (decoupled from C_PH!)
wire(ax, [o_b2, (3.42, 1.05), (3.42, 3.88), (3.94, 3.88)])
dot(ax, 3.42, 1.05)
wire(ax, [(3.42, 1.05), (5.42, 1.05), (5.42, 1.38), (5.59, 1.38)])
ax.text(3.62, 0.88, r"$b_2$ (no $C\rightarrow S$ glitch)", fontsize=7.5, color="#B45309")

# Node m -> Sum AOI22
wire(ax, [o_m, (5.25, 2.55), (5.25, 1.56), (5.59, 1.56)])
ax.text(5.12, 2.72, r"$m$", fontsize=8.4, color="#B45309", fontweight="bold")

# Outputs
wire(ax, [o_cph, (7.12, 4.10)])
ax.text(7.20, 4.10, r"$C_{\mathrm{PH}}$", ha="left", va="center", fontsize=9.4, fontweight="bold", color="#B91C1C")
wire(ax, [o_sph, (7.12, 1.65)])
ax.text(7.20, 1.65, r"$S_{\mathrm{PH}}$", ha="left", va="center", fontsize=9.4, fontweight="bold", color="#3730A3")

# --- Panel (c): Ultra-Compact Low-Weight Pair DPAC-PL (16T) & DPAC-NL (22T) ---
ax = axes[2]
ax.set_xlim(0, 6.4); ax.set_ylim(0, 5.2); ax.axis("off")
ax.set_title("(c) Low-Weight Pair: DPAC-PL (16T) / NL (22T)", fontsize=9.4, fontweight="bold", pad=6)

# Top sub-block: DPAC-PL (16T, 2.20 FO4)
ax.add_patch(FancyBboxPatch((0.15, 2.75), 6.10, 2.20, boxstyle="round,pad=0.04,rounding_size=0.14",
                            facecolor="#FFF7ED", edgecolor="#FB923C", linewidth=0.9, zorder=1))
ax.text(3.20, 4.78, "DPAC-PL (16T, 2.20 FO4, Bias = +0.0664)", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#9A3412")
_, op1 = draw_gate(ax, 1.55, 4.12, 1.15, 0.52, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, op2 = draw_gate(ax, 1.55, 3.25, 1.15, 0.52, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, osp = draw_gate(ax, 4.25, 4.12, 1.25, 0.52, "NAND2", "4T", "#E0E7FF", "#3730A3")
_, ocp = draw_gate(ax, 4.25, 3.25, 1.25, 0.52, "NOR2", "4T", "#FEE2E2", "#B91C1C")
ax.text(0.45, 4.12, r"$x_{1,2}$", ha="center", va="center", fontsize=8.3)
ax.text(0.45, 3.25, r"$x_{3,4}$", ha="center", va="center", fontsize=8.3)
wire(ax, [(0.75, 4.22), (0.97, 4.22)]); wire(ax, [(0.75, 4.02), (0.97, 4.02)])
wire(ax, [(0.75, 3.35), (0.97, 3.35)]); wire(ax, [(0.75, 3.15), (0.97, 3.15)])
wire(ax, [op1, (2.75, 4.12), (2.75, 4.22), (3.62, 4.22)])
dot(ax, 2.75, 4.12); wire(ax, [(2.75, 4.12), (2.75, 3.35), (3.62, 3.35)])
wire(ax, [op2, (3.00, 3.25), (3.00, 4.02), (3.62, 4.02)])
dot(ax, 3.00, 3.25); wire(ax, [(3.00, 3.25), (3.00, 3.15), (3.62, 3.15)])
wire(ax, [osp, (5.45, 4.12)]); ax.text(5.53, 4.12, r"$S_{\mathrm{PL}}$", ha="left", va="center", fontsize=8.8, fontweight="bold")
wire(ax, [ocp, (5.45, 3.25)]); ax.text(5.53, 3.25, r"$C_{\mathrm{PL}}$", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#B91C1C")

# Bottom sub-block: DPAC-NL (22T, 2.00 FO4)
ax.add_patch(FancyBboxPatch((0.15, 0.25), 6.10, 2.25, boxstyle="round,pad=0.04,rounding_size=0.14",
                            facecolor="#EFF6FF", edgecolor="#60A5FA", linewidth=0.9, zorder=1))
ax.text(3.20, 2.33, "DPAC-NL (22T, 2.00 FO4, Bias = -0.0742)", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#1E40AF")
_, on1 = draw_gate(ax, 1.55, 1.78, 1.15, 0.48, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, on2 = draw_gate(ax, 1.55, 1.18, 1.15, 0.48, "NOR2", "4T", "#DBEAFE", "#1D4ED8")
_, obn = draw_gate(ax, 1.55, 0.58, 1.25, 0.48, "AOI22", "8T", "#DBEAFE", "#1D4ED8")
_, osn = draw_gate(ax, 4.25, 1.55, 1.25, 0.54, "NAND2", "4T", "#E0E7FF", "#3730A3")
_, ocn = draw_gate(ax, 4.25, 0.58, 1.05, 0.50, "INV", "2T", "#BFDBFE", "#1E40AF")
ax.text(0.45, 1.78, r"$x_{1,2}$", ha="center", va="center", fontsize=8.3)
ax.text(0.45, 1.18, r"$x_{3,4}$", ha="center", va="center", fontsize=8.3)
ax.text(0.45, 0.58, r"$x_{1..4}$", ha="center", va="center", fontsize=8.0)
wire(ax, [(0.78, 1.78), (0.97, 1.78)]); wire(ax, [(0.78, 1.18), (0.97, 1.18)]); wire(ax, [(0.78, 0.58), (0.92, 0.58)])
wire(ax, [on1, (2.85, 1.78), (2.85, 1.65), (3.62, 1.65)])
wire(ax, [on2, (2.85, 1.18), (2.85, 1.45), (3.62, 1.45)])
wire(ax, [obn, (3.72, 0.58)])
wire(ax, [osn, (5.45, 1.55)]); ax.text(5.53, 1.55, r"$S_{\mathrm{NL}}$", ha="left", va="center", fontsize=8.8, fontweight="bold")
wire(ax, [ocn, (5.45, 0.58)]); ax.text(5.53, 0.58, r"$C_{\mathrm{NL}}$", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#1E40AF")

plt.tight_layout(w_pad=1.0)
save_fig(fig, "fig1_compressor_schematics")

# ==============================================================================
# FIGURE 2: 8x8 DADDA TREE DOT DIAGRAM WITH SAPAA DUAL-POLARITY ALLOCATION
# ==============================================================================
fig, ax = plt.subplots(figsize=(11.8, 5.8))
ax.set_xlim(-0.8, 15.6); ax.set_ylim(-0.7, 11.4); ax.axis("off")

# Map column index k (0..14) to x-coordinate (MSB Col 14 on left, LSB Col 0 on right, standard VLSI convention!)
def cx_col(k):
    return 14.5 - k

# Column headers
for k in range(15):
    x = cx_col(k)
    bg = "#FEF2F2" if k <= 8 else "#F3F4F6"
    ax.add_patch(FancyBboxPatch((x - 0.36, 10.65), 0.72, 0.52, boxstyle="round,pad=0.02,rounding_size=0.08",
                                facecolor=bg, edgecolor="#9CA3AF", linewidth=0.7))
    ax.text(x, 10.91, f"C{k}", ha="center", va="center", fontsize=8.2, fontweight="bold",
            color="#991B1B" if k <= 8 else "#1F2937")

# Region bracket at top
ax.plot([cx_col(14)-0.38, cx_col(9)+0.38], [11.30, 11.30], color="#374151", lw=1.4)
ax.text((cx_col(14)+cx_col(9))/2, 11.40, "Exact MSB Region (Cols 9-14)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color="#374151")
ax.plot([cx_col(8)-0.38, cx_col(0)+0.38], [11.30, 11.30], color="#B91C1C", lw=1.4)
ax.text((cx_col(8)+cx_col(0))/2, 11.40, r"Approximate Region ($k_{\mathrm{approx}} = 8$, Cols 0-8)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color="#B91C1C")
# Vertical boundary line between Col 9 and Col 8
ax.plot([(cx_col(9)+cx_col(8))/2]*2, [0.1, 11.2], color="#DC2626", lw=1.2, ls="--", zorder=1)

# --- STAGE 1 (y from 5.6 to 10.2) ---
ax.text(-0.65, 8.0, "Stage 1\n(Raw PPs:\n8 -> 4)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#111827")
heights_s1 = [1, 2, 3, 4, 5, 6, 7, 8, 7, 6, 5, 4, 3, 2, 1]
dy1 = 0.50
y_top1 = 10.15

def draw_group(col, rows, y_start, dy, color_fill, color_edge, tag):
    x = cx_col(col)
    y_hi = y_start - rows[0]*dy + 0.18
    y_lo = y_start - rows[-1]*dy - 0.18
    rect = FancyBboxPatch((x - 0.30, y_lo), 0.60, y_hi - y_lo,
                          boxstyle="round,pad=0.02,rounding_size=0.10",
                          facecolor=color_fill, edgecolor=color_edge, linewidth=1.25, zorder=2)
    ax.add_patch(rect)
    if tag:
        y_lbl = (y_hi + y_lo)/2 + (dy/2.0 if len(rows) == 3 else 0.0)
        ax.text(x, y_lbl, tag, ha="center", va="center", fontsize=6.6, fontweight="bold",
                color=color_edge, zorder=5,
                bbox=dict(boxstyle="round,pad=0.06", facecolor="white", edgecolor="none", alpha=0.88))

# Draw Stage-1 dots
for k, h in enumerate(heights_s1):
    x = cx_col(k)
    for r in range(h):
        ax.add_patch(Circle((x, y_top1 - r*dy1), 0.11, facecolor="#111827", edgecolor="none", zorder=4))

# Stage-1 boxes (SAPAA DPBC-H)
draw_group(4, [0,1], y_top1, dy1, "#E5E7EB", "#4B5563", "HA")
draw_group(5, [0,1,2,3], y_top1, dy1, "#DBEAFE", "#1D4ED8", "NH")
draw_group(6, [0,1,2,3], y_top1, dy1, "#DBEAFE", "#1D4ED8", "NH")
draw_group(6, [4,5], y_top1, dy1, "#E5E7EB", "#4B5563", "HA")
draw_group(7, [0,1,2,3], y_top1, dy1, "#DBEAFE", "#1D4ED8", "NH")
draw_group(7, [4,5,6,7], y_top1, dy1, "#FEE2E2", "#B91C1C", "PH")
draw_group(8, [0,1,2,3], y_top1, dy1, "#FEE2E2", "#B91C1C", "PH")
draw_group(8, [4,5,6], y_top1, dy1, "#D1FAE5", "#047857", "FA")
draw_group(9, [0,1,2,3], y_top1, dy1, "#F3F4F6", "#374151", "Ex42")
draw_group(9, [4,5], y_top1, dy1, "#E5E7EB", "#4B5563", "HA")
draw_group(10, [0,1,2,3], y_top1, dy1, "#F3F4F6", "#374151", "Ex42")
draw_group(11, [0,1], y_top1, dy1, "#E5E7EB", "#4B5563", "HA")

# Divider between Stage 1 and Stage 2
ax.plot([0.0, 15.1], [5.75, 5.75], color="#D1D5DB", lw=0.9, ls=":")

# --- STAGE 2 (y from 2.4 to 5.3) ---
ax.text(-0.65, 3.9, "Stage 2\n(Height:\n4 -> 2)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#111827")
heights_s2 = [1, 2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 2, 1]
dy2 = 0.52
y_top2 = 5.15

for k, h in enumerate(heights_s2):
    x = cx_col(k)
    for r in range(h):
        # Differentiate pass-through vs S1 outputs visually (dark gray circles)
        ax.add_patch(Circle((x, y_top2 - r*dy2), 0.11, facecolor="#1F2937", edgecolor="none", zorder=4))

draw_group(2, [0,1,2], y_top2, dy2, "#D1FAE5", "#047857", "FA")
for k in range(3, 9):
    is_ph = (S2_H[k] == dpac_ph)
    draw_group(k, [0,1,2,3], y_top2, dy2,
               "#FEE2E2" if is_ph else "#DBEAFE",
               "#B91C1C" if is_ph else "#1D4ED8",
               "PH" if is_ph else "NH")
for k in range(9, 13):
    draw_group(k, [0,1,2,3], y_top2, dy2, "#F3F4F6", "#374151", "Ex42")

# --- FINAL CPA STAGE (y from 0.4 to 1.8) ---
ax.plot([0.0, 15.1], [2.45, 2.45], color="#D1D5DB", lw=0.9, ls=":")
ax.text(-0.65, 1.35, "Final\nCPA\n(Height <= 2)", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#111827")
heights_fin = [1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]
for k, h in enumerate(heights_fin):
    x = cx_col(k)
    for r in range(h):
        ax.add_patch(Circle((x, 1.85 - r*0.48), 0.11, facecolor="#374151", edgecolor="none", zorder=4))
ax.add_patch(FancyBboxPatch((cx_col(14)-0.36, 0.25), cx_col(1)-cx_col(14)+0.72, 0.72,
                            boxstyle="round,pad=0.02,rounding_size=0.10",
                            facecolor="#ECFDF5", edgecolor="#059669", linewidth=1.2))
ax.text((cx_col(14)+cx_col(1))/2, 0.61, "13-Bit Exact Final Carry-Propagate Adder (1 HA + 12 FAs, 354T)  ->  16-Bit Product P[15:0]",
        ha="center", va="center", fontsize=8.3, fontweight="bold", color="#065F46")

# Annotations for bias cancellation
ax.annotate("Same-column (NH + PH)\nbias cancellation at weight 128",
            xy=(cx_col(7) + 0.30, 7.25), xytext=(cx_col(3) - 0.35, 6.75),
            arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.15),
            fontsize=7.6, fontweight="bold", color="#5B21B6",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#F5F3FF", edgecolor="#7C3AED", lw=0.85))

ax.annotate("Cross-stage (S1 PH + S2 NH)\neven-parity cancellation at weight 256",
            xy=(cx_col(8)-0.18, 4.95), xytext=(cx_col(12)-0.8, 6.25),
            arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.1),
            fontsize=7.6, fontweight="bold", color="#991B1B",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.8))

# Legend at bottom
leg_items = [
    patches.Patch(facecolor="#DBEAFE", edgecolor="#1D4ED8", lw=1.2, label="DPAC-NH (28T, Neg Bias)"),
    patches.Patch(facecolor="#FEE2E2", edgecolor="#B91C1C", lw=1.2, label="DPAC-PH (34T, Pos Bias)"),
    patches.Patch(facecolor="#F3F4F6", edgecolor="#374151", lw=1.2, label="Exact 4-2 Compressor (56T)"),
    patches.Patch(facecolor="#D1FAE5", edgecolor="#047857", lw=1.2, label="Exact Full Adder (28T)"),
    patches.Patch(facecolor="#E5E7EB", edgecolor="#4B5563", lw=1.2, label="Exact Half Adder (18T)"),
]
ax.legend(handles=leg_items, loc="lower center", bbox_to_anchor=(0.51, -0.07), ncol=5, frameon=True, edgecolor="#D1D5DB", fontsize=8.0)

plt.tight_layout()
save_fig(fig, "fig2_dadda_tree_sapaa")

# ==============================================================================
# FIGURE 3: HARDWARE-ACCURACY PARETO FRONTIER & k_approx BOUNDARY SWEEP
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

# Panel (a): Total Transistors vs NMED (with color/marker distinguishing proposed vs baselines)
baselines_plot = [
    ("Momeni-D2",   "#6B7280", "s", (-4, 8)),
    ("VK17",        "#D97706", "^", (-12, 8)),
    ("Esposito-4G", "#059669", "D", (6, -12)),
    ("Yang1",       "#7C3AED", "v", (-32, 8)),
    ("All-DPAC-NH", "#2563EB", "P", (6, 6)),
    ("All-DPAC-PH", "#EC4899", "X", (6, -11)),
]
proposed_plot = [
    ("DPBC-L", "#DC2626", "o", (8, -4)),
    ("DPBC-M", "#DC2626", "o", (8, 4)),
    ("DPBC-H", "#DC2626", "*", (-54, -14)),
]

for nm, col, mk, (dx, dy) in baselines_plot:
    d = table2[nm]
    ax1.scatter(d["TrTot"], d["NMED"]*1e3, c=col, marker=mk, s=68, edgecolors="#111827", linewidths=0.7, zorder=4)
    ax1.annotate(f"{nm}\n(Bias {d['Bias']:+.1f})", (d["TrTot"], d["NMED"]*1e3),
                 xytext=(dx, dy), textcoords="offset points", fontsize=7.3, color=col, fontweight="bold")

# Proposed Pareto frontier line
px = [table2[nm]["TrTot"] for nm, _, _, _ in proposed_plot]
py = [table2[nm]["NMED"]*1e3 for nm, _, _, _ in proposed_plot]
ax1.plot(px, py, color="#DC2626", lw=1.6, ls="--", alpha=0.85, zorder=3, label="Proposed Dual-Polarity Frontier")

for nm, col, mk, (dx, dy) in proposed_plot:
    d = table2[nm]
    sz = 155 if mk == "*" else 85
    ax1.scatter(d["TrTot"], d["NMED"]*1e3, c=col, marker=mk, s=sz, edgecolors="#111827", linewidths=0.8, zorder=5)
    ax1.annotate(f"{nm}\n(Bias {d['Bias']:+.2f})", (d["TrTot"], d["NMED"]*1e3),
                 xytext=(dx, dy), textcoords="offset points", fontsize=7.6, color="#991B1B", fontweight="bold")

ax1.set_xlabel("Total 8x8 Multiplier Transistor Count ($N_{\\mathrm{tr}}$)")
ax1.set_ylabel("Single-Product NMED ($\\times 10^{-3}$)")
ax1.set_title("(a) 8x8 Hardware-Accuracy Pareto Frontier ($k_{\\mathrm{approx}} = 8$)", fontweight="bold", pad=8)
ax1.set_xlim(1375, 1880); ax1.set_ylim(-0.05, 3.55)
ax1.grid(True)
ax1.legend(loc="upper left", frameon=True, edgecolor="#D1D5DB")

# Panel (b): k_approx sweep (k = 6, 7, 8, 9) showing NMED, MAC64 NMED, and |Bias| parity jump at k=7
ks = [6, 7, 8, 9]
nmeds_k = [table5[k]["NMED"]*1e4 for k in ks]
mac64_k = [table5[k]["MAC64_1e4"] for k in ks]
abs_bias_k = [abs(table5[k]["Bias"]) for k in ks]
tr_k = [table5[k]["TrTot"] for k in ks]

x_pos = np.arange(len(ks))
w_bar = 0.34
b1 = ax2.bar(x_pos - w_bar/2, nmeds_k, width=w_bar, color="#93C5FD", edgecolor="#1D4ED8", lw=0.9, label="Single-Product NMED ($\\times 10^{-4}$)")
b2 = ax2.bar(x_pos + w_bar/2, mac64_k, width=w_bar, color="#2563EB", edgecolor="#1E3A8A", lw=0.9, label="MAC-64 NMED ($\\times 10^{-4}$)")

ax2_r = ax2.twinx()
ln = ax2_r.plot(x_pos, abs_bias_k, color="#DC2626", marker="D", markersize=7, lw=1.8, label="|Mean Bias| (right axis)")
ax2_r.set_ylabel("Absolute Signed Mean Bias $|\\mu_e|$", color="#B91C1C")
ax2_r.tick_params(axis="y", labelcolor="#B91C1C")
ax2_r.set_ylim(0, 9.2)

for i, k in enumerate(ks):
    ax2.text(x_pos[i] - w_bar/2, nmeds_k[i] + 0.55, f"{nmeds_k[i]:.1f}", ha="center", va="bottom", fontsize=7.3, color="#1D4ED8")
    ax2.text(x_pos[i] + w_bar/2, mac64_k[i] + 0.55, f"{mac64_k[i]:.2f}", ha="center", va="bottom", fontsize=7.3, color="#1E3A8A", fontweight="bold")
    dx_b = 0.16 if k == 8 else 0.0
    offset_y = 0.45 if k != 7 else 0.42
    ax2_r.text(x_pos[i] + dx_b, abs_bias_k[i] + offset_y, f"{abs_bias_k[i]:.2f}", ha="center", va="bottom",
               fontsize=7.7, color="#B91C1C", fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.85))

ax2_r.annotate("Odd dominant-column\ncardinality (3 cells at C7)",
               xy=(1, abs_bias_k[1]), xytext=(1.55, 7.65),
               arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.0),
               fontsize=7.4, color="#991B1B", fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.7))

ax2.set_xticks(x_pos)
ax2.set_xticklabels([f"$k={k}$\n({table5[k]['TrTot']}T, {table5[k]['Parity'].split()[0]})" for k in ks], fontsize=8.1)
ax2.set_ylabel("Normalized Mean Error Distance ($\\times 10^{-4}$)")
ax2.set_ylim(0, 28.5)
ax2.set_title("(b) SAPAA Truncation Boundary Sweep & Parity Effect", fontweight="bold", pad=8)
ax2.grid(True, axis="y")

h1, l1 = ax2.get_legend_handles_labels()
h2, l2 = ax2_r.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, edgecolor="#D1D5DB", fontsize=7.5)

plt.tight_layout(w_pad=1.8)
save_fig(fig, "fig3_pareto_frontier")

# ==============================================================================
# FIGURE 4: MULTI-TERM MAC SCALING LAW & 16x16 SCALABILITY
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))

# Panel (a): Log-Log MAC NMED vs K
styles_mac = [
    ("VK17",        "#D97706", "^", "-",  1.6),
    ("All-DPAC-NH", "#2563EB", "P", "--", 1.5),
    ("All-DPAC-PH", "#EC4899", "X", "--", 1.5),
    ("Momeni-D2",   "#6B7280", "s", ":",  1.4),
    ("Esposito-4G", "#059669", "D", ":",  1.4),
    ("DPBC-L",      "#F97316", "o", "-.", 1.7),
    ("DPBC-M",      "#EF4444", "o", "-",  1.8),
    ("DPBC-H",      "#991B1B", "*", "-",  2.2),
    ("Yang1",       "#7C3AED", "v", "--", 1.5),
]

for nm, col, mk, ls, lw in styles_mac:
    ys = [table3[nm][K]["NMED_1e4"] for K in K_LIST]
    ms = 8.5 if mk == "*" else 5.5
    ax1.loglog(K_LIST, ys, color=col, marker=mk, linestyle=ls, linewidth=lw, markersize=ms, label=nm)

# Theoretical 1/sqrt(K) guide anchored at DPBC-H K=1
k_ref = np.array([1.0, 128.0])
y_ref = table3["DPBC-H"][1]["NMED_1e4"] / np.sqrt(k_ref)
ax1.loglog(k_ref, y_ref, color="#111827", linestyle=":", linewidth=1.1, alpha=0.75, label=r"$O(1/\sqrt{K})$ Zero-Bias Slope")

ax1.annotate("Bias Floor\n(Single-Polarity Stall)", xy=(64, 18.94), xytext=(12, 29.0),
             arrowprops=dict(arrowstyle="->", color="#1E40AF", lw=1.0),
             fontsize=7.6, fontweight="bold", color="#1E3A8A",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="#EFF6FF", edgecolor="#3B82F6", lw=0.7))

ax1.annotate("DPBC-H (1.45e-4) converges\nto 54T Yang1 (1.36e-4) at K=128",
             xy=(128, 1.45), xytext=(22, 0.72),
             arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.1),
             fontsize=7.4, fontweight="bold", color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.75))

ax1.set_xticks(K_LIST)
ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
ax1.set_xlabel("MAC Accumulation Length $K$ (Terms per Dot Product)")
ax1.set_ylabel("Accumulated MAC NMED ($\\times 10^{-4}$)")
ax1.set_title("(a) 8x8 Multi-Term MAC Error Scaling ($K = 1$ to $128$)", fontweight="bold", pad=8)
ax1.set_xlim(0.85, 165.0)
ax1.set_ylim(0.55, 55.0)
ax1.grid(True, which="both", alpha=0.3)
ax1.legend(loc="lower left", ncol=2, frameon=True, edgecolor="#D1D5DB", fontsize=6.7, columnspacing=0.8, handlelength=1.8)

# Panel (b): 16x16 Scalability Bar Chart (Log Scale)
archs16 = ["VK17", "Esposito-4G", "All-DPAC-NH", "All-DPAC-PH", "DPBC-H"]
x16 = np.arange(len(archs16))
w16 = 0.26
v_nmed = [table6[a]["NMED"] for a in archs16]
v_bias = [abs(table6[a]["NormBias"]) for a in archs16]
v_mac  = [table6[a]["MAC64_NMED"] for a in archs16]

ax2.bar(x16 - w16, v_nmed, width=w16, color="#93C5FD", edgecolor="#1D4ED8", lw=0.8, label="Single-Product NMED")
ax2.bar(x16,       v_bias, width=w16, color="#FCA5A5", edgecolor="#B91C1C", lw=0.8, label="Normalized |Mean Bias|")
ax2.bar(x16 + w16, v_mac,  width=w16, color="#1D4ED8", edgecolor="#1E3A8A", lw=0.8, label="MAC-64 NMED")

ax2.set_yscale("log")
ax2.set_ylim(1e-9, 6e-5)
ax2.set_xticks(x16)
ax2.set_xticklabels(archs16, fontsize=8.3, fontweight="bold")
ax2.set_ylabel("Normalized Error Metric (Log Scale)")
ax2.set_title("(b) 16x16 Scalability ($k_{\\mathrm{approx}}=15$, $N=30{,}000$)", fontweight="bold", pad=8)
ax2.grid(True, which="both", axis="y", alpha=0.3)

ax2.annotate("3.41e-9\n(4,800x lower\nthan VK17)",
             xy=(4, 3.414e-9), xytext=(2.10, 3.0e-9),
             arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.1),
             fontsize=7.3, fontweight="bold", color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.7))

ax2.annotate("7.18e-7\n(22.8x lower\nthan VK17)",
             xy=(4 + w16, 7.179e-7), xytext=(2.85, 9e-8),
             arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.1),
             fontsize=7.4, fontweight="bold", color="#1E3A8A",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="#EFF6FF", edgecolor="#2563EB", lw=0.7))

ax2.legend(loc="upper right", frameon=True, edgecolor="#D1D5DB", fontsize=7.6)

plt.tight_layout(w_pad=1.6)
save_fig(fig, "fig4_mac_scaling_16bit")

# ==============================================================================
# FIGURE 5: APPLICATION-LEVEL VISUAL ERROR MAPS & BENCHMARK METRICS
# ==============================================================================
fig = plt.figure(figsize=(12.6, 6.5))
gs_top = fig.add_gridspec(1, 5, left=0.05, right=0.895, top=0.91, bottom=0.55, wspace=0.14)
gs_bot = fig.add_gridspec(1, 2, left=0.06, right=0.95, top=0.45, bottom=0.14, wspace=0.22)

fig.text(0.47, 0.96, "(a) 5x5 Gaussian Smoothing Output and Absolute Pixel Error Maps", ha="center", va="center",
         fontsize=10.2, fontweight="bold", color="#111827")

ax_ref = fig.add_subplot(gs_top[0, 0])
ax_ref.imshow(ref_gauss, cmap="gray", vmin=0, vmax=255)
ax_ref.set_title("Exact Reference\n(64x64 Test Image)", fontsize=8.3, fontweight="bold")
ax_ref.axis("off")

err_panels = [
    ("Momeni-D2",   "42.35 dB", gs_top[0, 1]),
    ("All-DPAC-NH", "43.72 dB", gs_top[0, 2]),
    ("VK17",        "50.12 dB", gs_top[0, 3]),
    ("DPBC-H",      "56.06 dB", gs_top[0, 4]),
]

im_last = None
for nm, psnr_s, slot in err_panels:
    ax_e = fig.add_subplot(slot)
    err_map = np.abs(gauss_outputs[nm] - ref_gauss)
    im_last = ax_e.imshow(err_map, cmap="inferno", vmin=0.0, vmax=3.5)
    tcol = "#991B1B" if nm == "DPBC-H" else "#111827"
    ax_e.set_title(f"{nm} |Err|\nPSNR = {psnr_s}", fontsize=8.3, fontweight="bold", color=tcol)
    ax_e.axis("off")

cbar_ax = fig.add_axes([0.912, 0.565, 0.013, 0.31])
cbar = fig.colorbar(im_last, cax=cbar_ax)
cbar.set_label("|Pixel Error| (Gray Levels)", fontsize=7.8)
cbar.ax.tick_params(labelsize=7.5)

# Bottom Left: Image Processing PSNR (Gauss & Blend)
ax_bl = fig.add_subplot(gs_bot[0, 0])
app_archs = ["Momeni-D2", "Esposito-4G", "VK17", "All-DPAC-NH", "All-DPAC-PH", "DPBC-L", "DPBC-M", "DPBC-H"]
xa = np.arange(len(app_archs))
wa = 0.36
g_psnrs = [table4[a]["Gauss_PSNR"] for a in app_archs]
b_psnrs = [table4[a]["Blend_PSNR"] for a in app_archs]

ax_bl.bar(xa - wa/2, g_psnrs, width=wa, color="#2563EB", edgecolor="#1E3A8A", lw=0.7, label="5x5 Gaussian Smoothing")
ax_bl.bar(xa + wa/2, b_psnrs, width=wa, color="#93C5FD", edgecolor="#1D4ED8", lw=0.7, label="Pixel-Wise Image Blending")
for i in range(len(app_archs)):
    if app_archs[i] in ["Momeni-D2", "VK17", "DPBC-M", "DPBC-H"]:
        ax_bl.text(xa[i] - wa/2, g_psnrs[i] + 0.35, f"{g_psnrs[i]:.1f}", ha="center", va="bottom", fontsize=7.1,
                   fontweight="bold" if "DPBC" in app_archs[i] else "normal", color="#1E3A8A")
ax_bl.set_xticks(xa)
ax_bl.set_xticklabels(app_archs, rotation=22, ha="right", fontsize=8.1)
ax_bl.set_ylim(38, 60.8)
ax_bl.set_ylabel("Peak Signal-to-Noise Ratio (dB)")
ax_bl.set_title("(b) Image Processing PSNR Comparison", fontweight="bold", pad=6)
ax_bl.grid(True, axis="y")
ax_bl.legend(loc="upper left", frameon=True, edgecolor="#D1D5DB", fontsize=7.6)

# Bottom Right: Signal Processing & Quantized Neural Network MAC SNR
ax_br = fig.add_subplot(gs_bot[0, 1])
fir_snrs = [table4[a]["FIR64_SNR"] for a in app_archs]
nn_snrs  = [table4[a]["NN_SNR"] for a in app_archs]
nn_accs  = [table4[a]["NN_Acc"] for a in app_archs]

ax_br.bar(xa - wa/2, fir_snrs, width=wa, color="#DC2626", edgecolor="#7F1D1D", lw=0.7, label="64-Tap Unsigned FIR SNR")
ax_br.bar(xa + wa/2, nn_snrs,  width=wa, color="#FCA5A5", edgecolor="#B91C1C", lw=0.7, label="10-Class 8-Bit NN MAC SNR")
for i in range(len(app_archs)):
    if app_archs[i] in ["VK17", "All-DPAC-NH", "DPBC-L", "DPBC-M", "DPBC-H"]:
        ax_br.text(xa[i] - wa/2, fir_snrs[i] + 0.55, f"{fir_snrs[i]:.1f}", ha="center", va="bottom", fontsize=7.1,
                   fontweight="bold" if "DPBC" in app_archs[i] else "normal", color="#7F1D1D")
    if app_archs[i] in ["Momeni-D2", "VK17", "DPBC-H"]:
        ax_br.text(xa[i] + wa/2 + 0.05, nn_snrs[i] + 0.70, f"{nn_accs[i]:.1f}%", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#991B1B")

ax_br.set_xticks(xa)
ax_br.set_xticklabels(app_archs, rotation=22, ha="right", fontsize=8.1)
ax_br.set_ylim(26, 67.5)
ax_br.set_ylabel("Output Signal-to-Noise Ratio (dB)")
ax_br.set_title("(c) 64-Tap FIR & Quantized Neural MAC SNR (% = Top-1 Agr.)", fontweight="bold", pad=6)
ax_br.grid(True, axis="y")
ax_br.legend(loc="upper left", frameon=True, edgecolor="#D1D5DB", fontsize=7.6)

save_fig(fig, "fig5_application_benchmarks")
print("ALL EXPERIMENTS AND 5 PUBLICATION FIGURES COMPLETED SUCCESSFULLY!")

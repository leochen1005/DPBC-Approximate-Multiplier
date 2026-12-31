"""
generate_figures_v2.py — Generates 6 IEEE-publication-ready vector PDF + 300-dpi PNG figures
for the v2 manuscript directly from verified Nangate45 EDA, ngspice-44.2 45nm BSIM4,
exhaustive 65,536-pair evaluations, and real MNIST / skimage.data benchmarks.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch

RES_DIR = r"F:\SCI_Q2_IC_Paper\results_v2"
FIG_DIR = r"F:\SCI_Q2_IC_Paper\figures_v2"
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "legend.fontsize": 7.2,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "savefig.bbox": "tight",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})

COLORS = {
    "DPBC-A":          "#0B5394",
    "DPBC-HA":         "#3D85C6",
    "DPBC-H":          "#1B7837",
    "DPBC-M":          "#66BD63",
    "MinAC-10":        "#D95F02",
    "MinAC-10-OptPin": "#E6AB02",
    "VK17":            "#7570B3",
    "Momeni-D2":       "#E7298A",
    "Esposito-4G":     "#66A61E",
    "Park-NC":         "#A6761D",
    "Park-Dual-PP":    "#8C510A",
    "Yang1":           "#333333",
    "MinAC-1":         "#555555",
    "MinAC-37":        "#B2182B",
    "All-DPAC-NH":     "#C51B7D",
    "All-DPAC-PH":     "#DE77AE",
    "Sadeghi24":       "#999999",
    "Sabetzadeh19":    "#BBBBBB",
}

def save_fig(fig, stem):
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.pdf"))
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.png"), dpi=300)
    plt.close(fig)

def draw_gate(ax, x, y, w, h, label, sub="", fc="#EAF2FA", ec="#1F4E79"):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                         facecolor=fc, edgecolor=ec, linewidth=1.1, zorder=3)
    ax.add_patch(box)
    if sub:
        ax.text(x + w/2, y + h*0.60, label, ha="center", va="center", fontsize=6.6, fontweight="bold", color="#111111", zorder=4)
        ax.text(x + w/2, y + h*0.26, sub, ha="center", va="center", fontsize=5.6, color="#333333", zorder=4)
    else:
        ax.text(x + w/2, y + h/2, label, ha="center", va="center", fontsize=6.8, fontweight="bold", color="#111111", zorder=4)

def wire(ax, pts, color="#333333", lw=0.9, ls="-"):
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    ax.plot(xs, ys, color=color, linewidth=lw, linestyle=ls, zorder=2)

# ==============================================================================
# FIG 1: Gate-Level Schematics of Proposed XOR-Free Glitch-Free Dual-Polarity Cells
# ==============================================================================
def make_fig1():
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 5.8))
    fig.subplots_adjust(wspace=0.10, hspace=0.22)

    # (a) DPAC-NH (28T, 5 gates, 5.054 um^2)
    ax = axes[0, 0]; ax.set_xlim(0, 10); ax.set_ylim(-0.35, 4.4); ax.axis("off")
    ax.set_title("(a) DPAC-NH (28T, 5 gates, 5.054 $\\mu$m$^2$, Err: 0011/1100/1111 = $-$1)", fontsize=8.4)
    for lbl, y in [("x1", 3.55), ("x2", 3.10), ("x3", 2.15), ("x4", 1.70)]:
        ax.text(0.25, y, lbl, ha="right", va="center", fontsize=7.5, fontweight="bold")
        wire(ax, [(0.35, y), (1.35, y)])
    draw_gate(ax, 1.35, 2.90, 1.65, 0.85, "NOR2", "4T (np1)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.35, 1.50, 1.65, 0.85, "NOR2", "4T (np2)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.35, 0.25, 1.65, 0.90, "AOI22", "8T (b2)", "#E8F0FA", "#1565C0")
    # Feeds into b2
    wire(ax, [(0.9, 3.55), (0.9, 0.95), (1.35, 0.95)], "#666666", 0.7)
    wire(ax, [(0.75, 3.10), (0.75, 0.78), (1.35, 0.78)], "#666666", 0.7)
    wire(ax, [(0.6, 2.15), (0.6, 0.56), (1.35, 0.56)], "#666666", 0.7)
    wire(ax, [(0.45, 1.70), (0.45, 0.40), (1.35, 0.40)], "#666666", 0.7)
    draw_gate(ax, 4.75, 2.20, 1.70, 0.90, "NOR2", "4T (C_NH)", "#FFF3E0", "#E65100")
    draw_gate(ax, 7.10, 0.70, 1.85, 1.15, "AOI22", "8T (S_NH)", "#F3E5F5", "#6A1B9A")
    wire(ax, [(3.00, 3.32), (4.20, 3.32), (4.20, 2.80), (4.75, 2.80)], "#2E7D32")
    wire(ax, [(3.00, 1.92), (4.20, 1.92), (4.20, 2.48), (4.75, 2.48)], "#2E7D32")
    wire(ax, [(4.20, 3.32), (6.70, 3.32), (6.70, 1.65), (7.10, 1.65)], "#2E7D32", 0.75, "--")
    wire(ax, [(4.20, 1.92), (6.50, 1.92), (6.50, 1.40), (7.10, 1.40)], "#2E7D32", 0.75, "--")
    wire(ax, [(6.45, 2.65), (9.25, 2.65)], "#E65100", 1.1)
    wire(ax, [(6.85, 2.65), (6.85, 1.12), (7.10, 1.12)], "#E65100", 0.9)
    wire(ax, [(3.00, 0.70), (7.10, 0.70)], "#1565C0", 0.95)
    wire(ax, [(8.95, 1.25), (9.25, 1.25)], "#6A1B9A", 1.1)
    ax.text(9.35, 2.65, "C", va="center", fontsize=8.0, fontweight="bold", color="#E65100")
    ax.text(9.35, 1.25, "S", va="center", fontsize=8.0, fontweight="bold", color="#6A1B9A")
    ax.text(4.8, -0.14, "Shared 16T inverting front end (zero XOR, zero INV)", fontsize=6.5, style="italic", color="#444444", ha="center")

    # (b) DPAC-PH (34T, 6 gates, 6.118 um^2, glitch-free decoupled)
    ax = axes[0, 1]; ax.set_xlim(0, 10); ax.set_ylim(-0.35, 4.4); ax.axis("off")
    ax.set_title("(b) DPAC-PH (34T, 6 gates, 6.118 $\\mu$m$^2$, Glitch-Free Decoupled)", fontsize=8.4)
    for lbl, y in [("x1", 3.55), ("x2", 3.10), ("x3", 2.15), ("x4", 1.70)]:
        ax.text(0.25, y, lbl, ha="right", va="center", fontsize=7.5, fontweight="bold")
        wire(ax, [(0.35, y), (1.35, y)])
    draw_gate(ax, 1.35, 2.90, 1.65, 0.85, "NOR2", "4T (np1)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.35, 1.50, 1.65, 0.85, "NOR2", "4T (np2)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.35, 0.25, 1.65, 0.90, "AOI22", "8T (b2)", "#E8F0FA", "#1565C0")
    wire(ax, [(0.9, 3.55), (0.9, 0.95), (1.35, 0.95)], "#666666", 0.7)
    wire(ax, [(0.75, 3.10), (0.75, 0.78), (1.35, 0.78)], "#666666", 0.7)
    wire(ax, [(0.6, 2.15), (0.6, 0.56), (1.35, 0.56)], "#666666", 0.7)
    wire(ax, [(0.45, 1.70), (0.45, 0.40), (1.35, 0.40)], "#666666", 0.7)
    draw_gate(ax, 4.65, 2.75, 1.75, 0.95, "OAI21", "6T (C_PH)", "#FFF3E0", "#E65100")
    draw_gate(ax, 4.65, 1.35, 1.75, 0.85, "NOR2", "4T (m dec.)", "#E0F7FA", "#00838F")
    draw_gate(ax, 7.20, 0.65, 1.75, 1.15, "AOI22", "8T (S_PH)", "#F3E5F5", "#6A1B9A")
    wire(ax, [(3.00, 3.32), (4.20, 3.32), (4.20, 3.45), (4.65, 3.45)], "#2E7D32")
    wire(ax, [(3.00, 1.92), (4.20, 1.92), (4.20, 3.22), (4.65, 3.22)], "#2E7D32")
    wire(ax, [(4.20, 1.92), (4.65, 1.92)], "#2E7D32")
    wire(ax, [(4.20, 3.32), (4.00, 3.32), (4.00, 1.62), (4.65, 1.62)], "#2E7D32", 0.75)
    wire(ax, [(3.00, 0.70), (7.20, 0.70)], "#1565C0", 0.95)
    wire(ax, [(3.75, 0.70), (3.75, 2.95), (4.65, 2.95)], "#1565C0", 0.8, "--")
    wire(ax, [(6.40, 1.77), (6.80, 1.77), (6.80, 1.10), (7.20, 1.10)], "#00838F", 1.0)
    wire(ax, [(4.00, 3.32), (6.95, 3.32), (6.95, 1.60), (7.20, 1.60)], "#2E7D32", 0.7, "--")
    wire(ax, [(4.20, 1.92), (6.60, 1.92), (6.60, 1.38), (7.20, 1.38)], "#2E7D32", 0.7, "--")
    wire(ax, [(6.40, 3.22), (9.25, 3.22)], "#E65100", 1.1)
    wire(ax, [(8.95, 1.22), (9.25, 1.22)], "#6A1B9A", 1.1)
    ax.text(9.35, 3.22, "C", va="center", fontsize=8.0, fontweight="bold", color="#E65100")
    ax.text(9.35, 1.22, "S", va="center", fontsize=8.0, fontweight="bold", color="#6A1B9A")
    ax.text(5.35, -0.14, "Decoupled m cuts b2→C→S hazard (0.295V → 0.005V)", fontsize=6.5, style="italic", color="#00695C", ha="center")

    # (c) DPAC-PA (36T, 6 gates, 6.384 um^2, glitch-free decoupled 1100:+1, 1111:-1)
    ax = axes[1, 0]; ax.set_xlim(0, 10); ax.set_ylim(-0.35, 4.4); ax.axis("off")
    ax.set_title("(c) DPAC-PA (36T, 6 gates, 6.384 $\\mu$m$^2$, Err: 1100 = $+$1, 1111 = $-$1)", fontsize=8.4)
    for lbl, y in [("x1", 3.55), ("x2", 3.10), ("x3", 2.15), ("x4", 1.70)]:
        ax.text(0.25, y, lbl, ha="right", va="center", fontsize=7.5, fontweight="bold")
        wire(ax, [(0.35, y), (1.35, y)])
    draw_gate(ax, 1.35, 2.90, 1.65, 0.85, "NOR2", "4T (np1)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.35, 0.35, 1.65, 0.90, "AOI22", "8T (b2)", "#E8F0FA", "#1565C0")
    draw_gate(ax, 3.30, 1.45, 1.60, 0.90, "OAI21", "6T (n6)", "#FCE4EC", "#AD1457")
    wire(ax, [(0.9, 3.55), (0.9, 1.05), (1.35, 1.05)], "#666666", 0.7)
    wire(ax, [(0.75, 3.10), (0.75, 0.85), (1.35, 0.85)], "#666666", 0.7)
    wire(ax, [(1.35, 2.15), (3.30, 2.15)], "#444444", 0.8)
    wire(ax, [(1.35, 1.70), (3.30, 1.70)], "#444444", 0.8)
    wire(ax, [(0.6, 2.15), (0.6, 0.65), (1.35, 0.65)], "#666666", 0.7)
    wire(ax, [(0.45, 1.70), (0.45, 0.48), (1.35, 0.48)], "#666666", 0.7)
    wire(ax, [(3.00, 0.80), (3.15, 0.80), (3.15, 1.56), (3.30, 1.56)], "#1565C0", 0.8)
    draw_gate(ax, 5.40, 2.75, 1.55, 0.90, "OAI21", "6T (C_PA)", "#FFF3E0", "#E65100")
    draw_gate(ax, 5.40, 1.35, 1.55, 0.85, "NOR2", "4T (m dec.)", "#E0F7FA", "#00838F")
    draw_gate(ax, 7.45, 0.65, 1.55, 1.15, "AOI22", "8T (S_PA)", "#F3E5F5", "#6A1B9A")
    wire(ax, [(3.00, 3.32), (5.40, 3.32)], "#2E7D32")
    wire(ax, [(4.90, 1.90), (5.15, 1.90), (5.15, 3.08), (5.40, 3.08)], "#AD1457")
    wire(ax, [(5.15, 1.90), (5.40, 1.90)], "#AD1457")
    wire(ax, [(4.30, 3.32), (4.30, 1.58), (5.40, 1.58)], "#2E7D32", 0.75)
    wire(ax, [(3.00, 0.80), (7.45, 0.80)], "#1565C0", 0.95)
    wire(ax, [(4.95, 0.80), (4.95, 2.86), (5.40, 2.86)], "#1565C0", 0.75, "--")
    wire(ax, [(6.95, 1.77), (7.20, 1.77), (7.20, 1.10), (7.45, 1.10)], "#00838F", 1.0)
    wire(ax, [(4.30, 3.32), (7.28, 3.32), (7.28, 1.60), (7.45, 1.60)], "#2E7D32", 0.65, "--")
    wire(ax, [(5.15, 1.90), (7.10, 1.90), (7.10, 1.38), (7.45, 1.38)], "#AD1457", 0.65, "--")
    wire(ax, [(6.95, 3.20), (9.25, 3.20)], "#E65100", 1.1)
    wire(ax, [(9.00, 1.22), (9.25, 1.22)], "#6A1B9A", 1.1)
    ax.text(9.35, 3.20, "C", va="center", fontsize=8.0, fontweight="bold", color="#E65100")
    ax.text(9.35, 1.22, "S", va="center", fontsize=8.0, fontweight="bold", color="#6A1B9A")
    ax.text(5.1, -0.14, "Decouples MinAC-10 glitch (0.403V → 0.002V, −19.3% delay)", fontsize=6.5, style="italic", color="#00695C", ha="center")

    # (d) DPAC-NA (40T, 7 gates, 7.182 um^2, negative mirror 1100:-1, 1111:-1)
    ax = axes[1, 1]; ax.set_xlim(0, 10); ax.set_ylim(-0.35, 4.4); ax.axis("off")
    ax.set_title("(d) DPAC-NA (40T, 7 gates, 7.182 $\\mu$m$^2$, Err: 1100/1111 = $-$1)", fontsize=8.4)
    for lbl, y in [("x1", 3.60), ("x2", 3.18), ("x3", 2.25), ("x4", 1.83)]:
        ax.text(0.25, y, lbl, ha="right", va="center", fontsize=7.5, fontweight="bold")
        wire(ax, [(0.35, y), (1.30, y)])
    draw_gate(ax, 1.30, 3.00, 1.45, 0.78, "NOR2", "4T (np1)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.30, 1.98, 1.45, 0.72, "NOR2", "4T (np2)", "#E8F4E8", "#2E7D32")
    draw_gate(ax, 1.30, 0.35, 1.45, 0.85, "AOI22", "8T (b2)", "#E8F0FA", "#1565C0")
    draw_gate(ax, 3.25, 1.15, 1.50, 0.78, "OAI21", "6T (n6)", "#FCE4EC", "#AD1457")
    wire(ax, [(0.85, 3.60), (0.85, 1.00), (1.30, 1.00)], "#666666", 0.7)
    wire(ax, [(0.70, 3.18), (0.70, 0.82), (1.30, 0.82)], "#666666", 0.7)
    wire(ax, [(0.55, 2.25), (0.55, 0.62), (1.30, 0.62)], "#666666", 0.7)
    wire(ax, [(0.42, 1.83), (0.42, 0.45), (1.30, 0.45)], "#666666", 0.7)
    wire(ax, [(2.75, 0.75), (3.00, 0.75), (3.00, 1.30), (3.25, 1.30)], "#1565C0", 0.8)
    wire(ax, [(1.05, 2.25), (1.05, 1.72), (3.25, 1.72)], "#666666", 0.7, "--")
    wire(ax, [(1.15, 1.83), (1.15, 1.52), (3.25, 1.52)], "#666666", 0.7, "--")
    draw_gate(ax, 5.30, 2.82, 1.65, 0.88, "AOI21", "6T (C_NA)", "#FFF3E0", "#E65100")
    draw_gate(ax, 5.30, 1.75, 1.65, 0.76, "NOR2", "4T (m dec.)", "#E0F7FA", "#00838F")
    draw_gate(ax, 7.40, 0.65, 1.60, 1.15, "AOI22", "8T (S_NA)", "#F3E5F5", "#6A1B9A")
    wire(ax, [(2.75, 3.38), (5.30, 3.38)], "#2E7D32")
    wire(ax, [(2.75, 2.34), (4.95, 2.34), (4.95, 3.12), (5.30, 3.12)], "#2E7D32")
    wire(ax, [(4.95, 2.34), (5.30, 2.34)], "#2E7D32")
    wire(ax, [(4.60, 3.38), (4.60, 1.98), (5.30, 1.98)], "#2E7D32", 0.75)
    wire(ax, [(2.75, 0.75), (7.40, 0.75)], "#1565C0", 0.95)
    wire(ax, [(5.05, 0.75), (5.05, 2.94), (5.30, 2.94)], "#1565C0", 0.75, "--")
    wire(ax, [(6.95, 2.13), (7.20, 2.13), (7.20, 1.12), (7.40, 1.12)], "#00838F", 0.95)
    wire(ax, [(4.75, 1.54), (7.05, 1.54), (7.05, 1.40), (7.40, 1.40)], "#AD1457", 0.8)
    wire(ax, [(4.60, 3.38), (7.25, 3.38), (7.25, 1.62), (7.40, 1.62)], "#2E7D32", 0.65, "--")
    wire(ax, [(6.95, 3.26), (9.25, 3.26)], "#E65100", 1.1)
    wire(ax, [(9.00, 1.22), (9.25, 1.22)], "#6A1B9A", 1.1)
    ax.text(9.35, 3.26, "C", va="center", fontsize=8.0, fontweight="bold", color="#E65100")
    ax.text(9.35, 1.22, "S", va="center", fontsize=8.0, fontweight="bold", color="#6A1B9A")
    ax.text(5.1, -0.14, "Mirror-polarity negative cell, zero C→S glitch path", fontsize=6.5, style="italic", color="#00695C", ha="center")

    save_fig(fig, "fig1_compressor_schematics_v2")

# ==============================================================================
# FIG 2: Real ngspice-44.2 45nm BSIM4 Reconvergent Glitch Transient Waveforms
# ==============================================================================
def make_fig2():
    sp = json.load(open(os.path.join(RES_DIR, "spice_glitch_waveforms.json")))
    sc = json.load(open(os.path.join(RES_DIR, "spice_cell_results.json")))
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.65))
    fig.subplots_adjust(wspace=0.28)

    # (a) 0011 -> 0001
    ax = axes[0]
    wf = sp["waveforms"]["0011_to_0001"]
    ax.plot(wf["dpac_ph_30t"]["t_ps"], wf["dpac_ph_30t"]["v_s"], color="#D62728", lw=1.8, label="Naive 30T DPAC-PH (0.295 V dip)")
    ax.plot(wf["dpac_ph"]["t_ps"], wf["dpac_ph"]["v_s"], color="#1B7837", lw=1.8, ls="-", label="Proposed 34T DPAC-PH (0.005 V)")
    ax.plot(wf["dpac_nh"]["t_ps"], wf["dpac_nh"]["v_s"], color="#0B5394", lw=1.3, ls="--", label="Proposed 28T DPAC-NH (0.007 V)")
    ax.axvline(300, color="#777777", ls=":", lw=0.9)
    ax.annotate("Static-1 glitch\n−295 mV\n(17.97 vs 14.07 fJ)", xy=(412, 0.806), xytext=(475, 0.90),
                arrowprops=dict(arrowstyle="->", color="#D62728", lw=1.0), fontsize=6.5, color="#B71C1C",
                bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62728", lw=0.7))
    ax.set_xlim(250, 660); ax.set_ylim(0.55, 1.20)
    ax.set_xlabel("Time (ps)"); ax.set_ylabel("Sum Output $V(S)$ (V)")
    ax.set_title("(a) 0011 $\\rightarrow$ 0001 (45 nm BSIM4)")
    ax.legend(loc="lower center", frameon=True, framealpha=0.94, fontsize=6.4)

    # (b) 1100 -> 1000
    ax = axes[1]
    wf2 = sp["waveforms"]["1100_to_1000"]
    ax.plot(wf2["minac10"]["t_ps"], wf2["minac10"]["v_s"], color="#D95F02", lw=1.8, label="MinAC-10 [ISCAS'22] (0.403 V dip)")
    ax.plot(wf2["dpac_ph_30t"]["t_ps"], wf2["dpac_ph_30t"]["v_s"], color="#D62728", lw=1.4, ls="-.", label="Naive 30T DPAC-PH (0.243 V dip)")
    ax.plot(wf2["dpac_pa"]["t_ps"], wf2["dpac_pa"]["v_s"], color="#0B5394", lw=1.8, label="Proposed 36T DPAC-PA (0.002 V)")
    ax.plot(wf2["dpac_ph"]["t_ps"], wf2["dpac_ph"]["v_s"], color="#1B7837", lw=1.4, ls="--", label="Proposed 34T DPAC-PH (0.003 V)")
    ax.axvline(300, color="#777777", ls=":", lw=0.9)
    ax.annotate("Static-1 glitch\n−403 mV (36.6% $V_{DD}$)\n(20.48 vs 16.09 fJ)", xy=(434, 0.698), xytext=(482, 0.80),
                arrowprops=dict(arrowstyle="->", color="#D95F02", lw=1.0), fontsize=6.3, color="#9A3412",
                bbox=dict(boxstyle="round,pad=0.2", fc="#FFF8F0", ec="#D95F02", lw=0.7))
    ax.set_xlim(250, 660); ax.set_ylim(0.45, 1.20)
    ax.set_xlabel("Time (ps)"); ax.set_ylabel("Sum Output $V(S)$ (V)")
    ax.set_title("(b) 1100 $\\rightarrow$ 1000 (45 nm BSIM4)")
    ax.legend(loc="lower center", frameon=True, framealpha=0.94, fontsize=6.1)

    # (c) Single-cell 45nm BSIM4 average dynamic power (200 cycles, p=0.25, @1 GHz, incl. FO4 load)
    ax = axes[2]
    order = ["park_nc", "esposito_4g", "minac37", "dpac_nh", "minac1", "dpac_ph_30t", "minac10", "vk17", "dpac_pa", "dpac_ph", "dpac_na", "exact_42", "momeni_d2"]
    lbls = ["Park-NC", "Esp-4G", "MinAC-37", "DPAC-NH", "MinAC-1", "PH-30T", "MinAC-10", "VK17", "DPAC-PA", "DPAC-PH", "DPAC-NA", "Exact-42", "Mom-D2"]
    vals = [sc[k]["p_total_plus_fo4_uW"] for k in order]
    bar_cols = ["#1B7837" if k in ("dpac_nh", "dpac_ph") else ("#0B5394" if k in ("dpac_pa", "dpac_na") else ("#D62728" if k == "dpac_ph_30t" else ("#444444" if k == "exact_42" else "#9E9E9E"))) for k in order]
    y_pos = np.arange(len(order))
    ax.barh(y_pos, vals, color=bar_cols, edgecolor="#333333", linewidth=0.4)
    for yp, v in zip(y_pos, vals):
        ax.text(v + 0.25, yp, f"{v:.1f}", va="center", fontsize=6.4)
    ax.set_yticks(y_pos); ax.set_yticklabels(lbls, fontsize=6.8)
    ax.set_xlabel("Avg. Power incl. FO4 Load ($\\mu$W @ 1 GHz, 1.1 V)")
    ax.set_title("(c) 45 nm BSIM4 Cell Power (200 Cycles)")
    ax.set_xlim(0, 20.5)

    save_fig(fig, "fig2_spice_glitch_waveforms")

# ==============================================================================
# FIG 3: Nangate 45nm Area/PDP vs NMED Pareto Frontier & SAPAA-PP Ablation
# ==============================================================================
def make_fig3():
    eda = json.load(open(os.path.join(RES_DIR, "eda_results.json")))
    exp = json.load(open(os.path.join(RES_DIR, "experiments_v2.json")))
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.65))
    fig.subplots_adjust(wspace=0.30)

    show_list = ["Momeni-D2", "VK17", "Esposito-4G", "Park-NC", "Park-Dual-PP", "MinAC-37", "MinAC-10", "MinAC-10-OptPin", "Yang1", "MinAC-1", "All-DPAC-NH", "All-DPAC-PH", "DPBC-M", "DPBC-H", "DPBC-HA", "DPBC-A"]
    props = {"DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"}

    # (a) Unsigned 8x8: Nangate45 Area vs NMED
    ax = axes[0]
    for nm in show_list:
        x = eda["mult8x8"]["unsigned"][nm]["area_um2"]
        y = exp["table8"]["unsigned"][nm]["NMED"] * 1e3
        mk = "*" if nm in props else ("s" if "All-DPAC" in nm else "o")
        sz = 125 if nm in props else 42
        ax.scatter(x, y, s=sz, marker=mk, color=COLORS.get(nm, "#777"), edgecolor="#111111", linewidth=0.6, zorder=4 if nm in props else 3)
        ox, oy = (4, 4)
        if nm == "DPBC-A": ox, oy = (6, -3)
        elif nm == "DPBC-HA": ox, oy = (6, 8)
        elif nm == "DPBC-H": ox, oy = (6, 3)
        elif nm == "DPBC-M": ox, oy = (-42, -3)
        elif nm == "MinAC-10": ox, oy = (-40, 6)
        elif nm == "MinAC-10-OptPin": ox, oy = (-48, -11)
        elif nm == "Park-NC": ox, oy = (4, -9)
        elif nm == "Park-Dual-PP": ox, oy = (4, 3)
        elif nm == "Esposito-4G": ox, oy = (5, 4)
        elif nm == "VK17": ox, oy = (5, -3)
        elif nm == "Momeni-D2": ox, oy = (5, -2)
        elif nm == "Yang1": ox, oy = (-20, 7)
        elif nm == "MinAC-1": ox, oy = (6, -3)
        elif nm == "MinAC-37": ox, oy = (-24, 6)
        elif nm == "All-DPAC-NH": ox, oy = (-34, 6)
        elif nm == "All-DPAC-PH": ox, oy = (5, -3)
        ax.annotate(nm.replace("MinAC-10-OptPin", "M10+Pin").replace("Esposito-4G", "Esp-4G").replace("Park-Dual-PP", "Park-D").replace("All-DPAC-", "All-"),
                    (x, y), xytext=(ox, oy), textcoords="offset points", fontsize=5.9, fontweight="bold" if nm in props else "normal",
                    color=COLORS.get(nm, "#222") if nm in props else "#333333")
    ax.set_xlabel("Nangate 45nm Area ($\\mu$m$^2$)")
    ax.set_ylabel("Unsigned 8$\\times$8 NMED ($\\times 10^{-3}$)")
    ax.set_title("(a) Unsigned 8$\\times$8 Area vs. NMED")
    ax.set_xlim(226, 344); ax.set_ylim(-0.08, 3.40)

    # (b) Signed Baugh-Wooley 8x8: Nangate45 Area vs |Bias| (log)
    ax = axes[1]
    for nm in show_list:
        x = eda["mult8x8"]["signed"][nm]["area_um2"]
        y = max(abs(exp["table8"]["signed"][nm]["Bias"]), 0.08)
        mk = "*" if nm in props else ("s" if "All-DPAC" in nm else "o")
        sz = 125 if nm in props else 42
        ax.scatter(x, y, s=sz, marker=mk, color=COLORS.get(nm, "#777"), edgecolor="#111111", linewidth=0.6, zorder=4 if nm in props else 3)
        ox, oy = (4, 3)
        if nm == "DPBC-M": ox, oy = (-34, 8)
        elif nm == "DPBC-H": ox, oy = (6, -6)
        elif nm == "DPBC-A": ox, oy = (6, -2)
        elif nm == "DPBC-HA": ox, oy = (6, 4)
        elif nm == "Park-Dual-PP": ox, oy = (-32, -11)
        elif nm == "MinAC-10-OptPin": ox, oy = (-42, -10)
        elif nm == "MinAC-10": ox, oy = (-32, 6)
        elif nm == "Esposito-4G": ox, oy = (4, 6)
        elif nm == "Park-NC": ox, oy = (-10, -13)
        elif nm == "VK17": ox, oy = (-22, 6)
        elif nm == "Momeni-D2": ox, oy = (-38, -9)
        elif nm == "Yang1": ox, oy = (-26, 6)
        elif nm == "MinAC-1": ox, oy = (-12, 8)
        elif nm == "MinAC-37": ox, oy = (5, 3)
        elif nm == "All-DPAC-NH": ox, oy = (-18, -14)
        elif nm == "All-DPAC-PH": ox, oy = (-14, 7)
        ax.annotate(nm.replace("MinAC-10-OptPin", "M10+Pin").replace("Esposito-4G", "Esp-4G").replace("Park-Dual-PP", "Park-D").replace("All-DPAC-", "All-"),
                    (x, y), xytext=(ox, oy), textcoords="offset points", fontsize=5.9, fontweight="bold" if nm in props else "normal",
                    color=COLORS.get(nm, "#222") if nm in props else "#333333")
    ax.set_yscale("log")
    ax.set_xlabel("Nangate 45nm Area ($\\mu$m$^2$)")
    ax.set_ylabel("Signed 8$\\times$8 |Mean Bias| (LSB, log)")
    ax.set_title("(b) Signed BW Bias Suppression")
    ax.set_xlim(226, 344); ax.set_ylim(0.06, 560)

    # (c) SAPAA-PP Ablation (Unsigned 8x8 MED & |Bias|)
    ax = axes[2]
    ab_keys = [
        ("DPBC-H (no PP, indep)",   "H: NoPP\nIndep"),
        ("DPBC-H (PP, indep)",      "H: PP\nIndep"),
        ("DPBC-H (PP, corr-aware)", "H: PP\nCorr."),
        ("DPBC-A (no PP, indep)",   "A: NoPP\nIndep"),
        ("DPBC-A (PP, indep)",      "A: PP\nIndep"),
        ("DPBC-A (PP, corr-aware)", "A: PP\nCorr."),
    ]
    xs = np.arange(len(ab_keys))
    meds = [exp["ablation"][k]["MED"] for k, _ in ab_keys]
    biases = [abs(exp["ablation"][k]["Bias"]) for k, _ in ab_keys]
    w = 0.38
    b1 = ax.bar(xs - w/2, meds, w, color="#3D85C6", edgecolor="#111111", lw=0.4, label="MED (LSB)")
    b2 = ax.bar(xs + w/2, [b * 5.0 for b in biases], w, color="#D95F02", edgecolor="#111111", lw=0.4, label="5$\\times$|Bias| (LSB)")
    for i, (m, b) in enumerate(zip(meds, biases)):
        ax.text(i - w/2, m + 1.5, f"{m:.1f}", ha="center", va="bottom", fontsize=5.8)
        ax.text(i + w/2, b*5.0 + 1.5, f"{b:.2f}", ha="center", va="bottom", fontsize=5.8, color="#9A3412")
    ax.set_xticks(xs); ax.set_xticklabels([l for _, l in ab_keys], fontsize=6.5)
    ax.set_ylabel("Error Metric (MED / 5$\\times$|Bias|)")
    ax.set_title("(c) Theorem 1/2 & Corr.-Aware Ablation")
    ax.set_ylim(0, 98); ax.legend(loc="upper right", frameon=True)

    save_fig(fig, "fig3_nangate45_pareto")

# ==============================================================================
# FIG 4: Multi-Term MAC Scaling (K = 1..256) & 16x16 Unsigned/Signed Scalability
# ==============================================================================
def make_fig4():
    exp = json.load(open(os.path.join(RES_DIR, "experiments_v2.json")))
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.60))
    fig.subplots_adjust(wspace=0.28)

    Ks = [1, 9, 25, 64, 128, 256]
    # (a) Unsigned MAC scaling
    ax = axes[0]
    plot_items = [
        ("VK17", "VK17 [5]", "--", "o"),
        ("All-DPAC-NH", "All-DPAC-NH", "--", "v"),
        ("MinAC-10", "MinAC-10 [ISCAS'22]", "-.", "D"),
        ("Momeni-D2", "Momeni-D2 [4]", ":", "s"),
        ("Esposito-4G", "Esposito-4G [7]", ":", "^"),
        ("DPBC-H", "DPBC-H (Prop.)", "-", "*"),
        ("DPBC-M", "DPBC-M (Prop.)", "-", "P"),
        ("DPBC-A", "DPBC-A (Prop.)", "-", "h"),
    ]
    for nm, lbl, ls, mk in plot_items:
        ys = [exp["mac_scaling"]["unsigned"][nm][str(k)]["NMED_1e4"] for k in Ks]
        lw = 2.0 if "DPBC" in nm else 1.25
        ax.loglog(Ks, ys, linestyle=ls, marker=mk, markersize=4.8 if "DPBC" in nm else 3.8,
                  linewidth=lw, color=COLORS[nm], label=lbl)
    # Reference 1/sqrt(K) line
    ref = [12.0 / np.sqrt(k) for k in Ks]
    ax.loglog(Ks, ref, color="#666666", lw=0.9, ls="--", label="$\\propto 1/\\sqrt{K}$ slope")
    ax.set_xlabel("MAC Accumulation Depth $K$")
    ax.set_ylabel("MAC NMED ($\\times 10^{-4}$)")
    ax.set_title("(a) Unsigned 8$\\times$8 MAC Scaling ($K=1..256$)")
    ax.set_xticks(Ks); ax.set_xticklabels([str(k) for k in Ks])
    ax.set_ylim(0.28, 45); ax.legend(loc="lower left", fontsize=5.8, ncol=1, framealpha=0.92)

    # (b) Signed Baugh-Wooley MAC scaling
    ax = axes[1]
    for nm, lbl, ls, mk in plot_items:
        ys = [exp["mac_scaling"]["signed"][nm][str(k)]["NMED_1e4"] for k in Ks]
        lw = 2.0 if "DPBC" in nm else 1.25
        ax.loglog(Ks, ys, linestyle=ls, marker=mk, markersize=4.8 if "DPBC" in nm else 3.8,
                  linewidth=lw, color=COLORS[nm], label=lbl)
    ref_s = [40.0 / np.sqrt(k) for k in Ks]
    ax.loglog(Ks, ref_s, color="#666666", lw=0.9, ls="--", label="$\\propto 1/\\sqrt{K}$ slope")
    ax.set_xlabel("MAC Accumulation Depth $K$")
    ax.set_ylabel("Signed MAC NMED ($\\times 10^{-4}$)")
    ax.set_title("(b) Signed BW 8$\\times$8 MAC Scaling ($K=1..256$)")
    ax.set_xticks(Ks); ax.set_xticklabels([str(k) for k in Ks])
    ax.set_ylim(1.2, 220); ax.legend(loc="lower left", fontsize=5.8, ncol=1, framealpha=0.92)

    # (c) 16x16 MAC-128 NMED comparison (unsigned & signed)
    ax = axes[2]
    m16_names = ["VK17", "MinAC-37", "All-DPAC-NH", "Esposito-4G", "Park-NC", "MinAC-10-OptPin", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"]
    m16_lbls = ["VK17", "M37", "All-NH", "Esp-4G", "Park-NC", "M10+Pin", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"]
    u_v = [exp["table16"]["unsigned"][k]["MAC128_NMED"] * 1e6 for k in m16_names]
    s_v = [exp["table16"]["signed"][k]["MAC128_NMED"] * 1e6 for k in m16_names]
    xs = np.arange(len(m16_names)); w = 0.39
    ax.bar(xs - w/2, u_v, w, color="#1B7837", edgecolor="#111111", lw=0.4, label="Unsigned 16$\\times$16")
    ax.bar(xs + w/2, s_v, w, color="#0B5394", edgecolor="#111111", lw=0.4, label="Signed BW 16$\\times$16")
    ax.set_yscale("log")
    ax.set_xticks(xs); ax.set_xticklabels(m16_lbls, rotation=32, ha="right", fontsize=6.6)
    ax.set_ylabel("MAC-128 NMED ($\\times 10^{-6}$, log)")
    ax.set_title("(c) 16$\\times$16 Scalability ($k_{\\mathrm{approx}}=15$)")
    ax.set_ylim(0.2, 110); ax.legend(loc="upper right", frameon=True)

    save_fig(fig, "fig4_mac_scaling_16bit_v2")

# ==============================================================================
# FIG 5: Real Standard Images (camera 5x5 Gaussian) + 64-Tap FIR + Real MNIST INT8
# ==============================================================================
def make_fig5():
    exp = json.load(open(os.path.join(RES_DIR, "experiments_v2.json")))
    vis = np.load(os.path.join(RES_DIR, "app_vis_arrays.npz"))
    fig = plt.figure(figsize=(12.4, 5.45))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.05, 1.08], hspace=0.44, wspace=0.26)

    # Top row: camera original + 5 error maps (0..2.5 LSB scale, inferno)
    panels = [
        ("camera_orig", "(a) Original\ncamera (256$^2$)", True),
        ("err_Momeni-D2", "Momeni-D2\n40.8 dB mean", False),
        ("err_VK17", "VK17 [5]\n42.6 dB mean", False),
        ("err_Park-NC", "Park-NC [TCAS-I'21]\n49.4 dB mean", False),
        ("err_DPBC-H", "DPBC-H (Prop.)\n55.7 dB mean", False),
        ("err_DPBC-A", "DPBC-A (Prop.)\n67.5 dB mean", False),
    ]
    im_ref = None
    for idx, (key, title, is_orig) in enumerate(panels):
        ax = fig.add_subplot(gs[0, idx])
        if is_orig:
            ax.imshow(vis[key], cmap="gray", vmin=0, vmax=255)
        else:
            im_ref = ax.imshow(vis[key], cmap="inferno", vmin=0, vmax=2.5)
        ax.set_title(title, fontsize=7.6)
        ax.set_xticks([]); ax.set_yticks([])
    cax = fig.add_axes([0.915, 0.56, 0.012, 0.30])
    cb = fig.colorbar(im_ref, cax=cax)
    cb.set_label("|Error| (LSB)", fontsize=7.0)
    cb.ax.tick_params(labelsize=6.5)

    # Bottom row with explicit generous gap between (b) and (c)
    gs_bot = gs[1, :].subgridspec(1, 2, wspace=0.22)
    ax1 = fig.add_subplot(gs_bot[0, 0])
    names = ["Momeni-D2", "VK17", "Esposito-4G", "Park-NC", "MinAC-10", "MinAC-10-OptPin", "DPBC-M", "DPBC-H", "DPBC-HA", "DPBC-A"]
    lbls = ["Mom-D2", "VK17", "Esp-4G", "Park-NC", "MinAC-10", "M10+Pin", "DPBC-M", "DPBC-H", "DPBC-HA", "DPBC-A"]
    g_p = [exp["applications"][k]["Gauss4"]["PSNR_mean"] for k in names]
    f_p = [exp["applications"][k]["FIR64_SNR"] for k in names]
    xs = np.arange(len(names)); w = 0.39
    ax1.bar(xs - w/2, g_p, w, color="#3D85C6", edgecolor="#111111", lw=0.4, label="5$\\times$5 Gaussian PSNR (4-img mean)")
    ax1.bar(xs + w/2, f_p, w, color="#1B7837", edgecolor="#111111", lw=0.4, label="64-Tap FIR SNR (Hamming-sinc)")
    ax1.set_xticks(xs); ax1.set_xticklabels(lbls, rotation=24, ha="right", fontsize=6.9)
    ax1.set_ylabel("Quality Metric (dB)")
    ax1.set_title("(b) Real Image Smoothing & 64-Tap FIR Fidelity")
    ax1.set_ylim(10, 76); ax1.legend(loc="upper left", fontsize=6.8, framealpha=0.92)

    ax2 = fig.add_subplot(gs_bot[0, 1])
    mn_names = ["All-DPAC-NH", "Esposito-4G", "Park-Dual-PP", "Park-NC", "MinAC-37", "VK17", "Momeni-D2", "MinAC-10", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"]
    mn_lbls = ["All-NH", "Esp-4G", "Park-D", "Park-NC", "M37", "VK17", "Mom-D2", "MinAC-10", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"]
    acc_v = [exp["applications"][k]["MNIST_Acc"] for k in mn_names]
    snr_v = [exp["applications"][k]["MNIST_Logit_SNR"] for k in mn_names]
    xs2 = np.arange(len(mn_names))
    bcols = ["#0B5394" if k in ("DPBC-A", "DPBC-HA") else ("#1B7837" if k in ("DPBC-H", "DPBC-M") else "#BDBDBD") for k in mn_names]
    ax2.bar(xs2, acc_v, 0.56, color=bcols, edgecolor="#222222", lw=0.45, label="Top-1 Accuracy (%)")
    ax2.axhline(exp["mnist_meta"]["exact_int8_acc"], color="#111111", ls="--", lw=1.0, label=f"Exact INT8 ({exp['mnist_meta']['exact_int8_acc']:.2f}%)")
    ax2.set_xticks(xs2); ax2.set_xticklabels(mn_lbls, rotation=28, ha="right", fontsize=6.6)
    ax2.set_ylabel("MNIST Top-1 Accuracy (%)")
    ax2.set_ylim(25, 104)
    ax2r = ax2.twinx()
    ax2r.plot(xs2, snr_v, color="#D95F02", marker="o", ms=4.2, lw=1.5, label="Logit SNR (dB)")
    ax2r.set_ylabel("Output Logit SNR (dB)", color="#D95F02")
    ax2r.tick_params(axis="y", labelcolor="#D95F02")
    ax2r.set_ylim(-5, 25); ax2r.grid(False)
    ax2.set_title("(c) Real INT8 MNIST Inference (2,000 Test Images, Signed BW)")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=6.2, framealpha=0.92)

    save_fig(fig, "fig5_real_apps_mnist")

# ==============================================================================
# FIG 6: 8x8 Dadda Tree SAPAA-PP Dot Diagram & Boundary Sweep (k=5..9)
# ==============================================================================
def make_fig6():
    eda = json.load(open(os.path.join(RES_DIR, "eda_results.json")))
    exp = json.load(open(os.path.join(RES_DIR, "experiments_v2.json")))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.65), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # (a) Dadda 8x8 Dual-Polarity Slot Allocation Map (DPBC-H & DPBC-A unsigned k=8)
    ax1.set_xlim(-0.8, 15.0); ax1.set_ylim(-0.6, 3.8); ax1.axis("off")
    ax1.set_title("(a) 8$\\times$8 Dadda Reduction-Tree SAPAA-PP Allocation ($k_{\\mathrm{approx}}=8$)")
    for k in range(15):
        xc = 14 - k
        ax1.text(xc, -0.25, f"C{k}", ha="center", va="center", fontsize=6.6,
                 fontweight="bold" if k <= 8 else "normal", color="#0B5394" if k <= 8 else "#555555")
        ax1.axvline(xc + 0.5, ymin=0.10, ymax=0.92, color="#EEEEEE", lw=0.6)
    ax1.axvline(14 - 8.5, ymin=0.10, ymax=0.92, color="#D95F02", lw=1.3, ls="--")
    ax1.text(14 - 8.5, 3.55, "$k_{\\mathrm{approx}}=8$ boundary", ha="center", fontsize=6.5, color="#D95F02", fontweight="bold")
    ax1.text(10.5, 3.30, "Approximate Zone (XOR-Free, $C_{\\mathrm{in}}$/$C_{\\mathrm{out}}$ Broken)", ha="center", fontsize=6.4, color="#0B5394")
    ax1.text(2.5, 3.30, "Exact MSB Zone", ha="center", fontsize=6.4, color="#444444")

    row_labels = [("S1\nDPBC-H", 2.45), ("S2\nDPBC-H", 1.75), ("S1\nDPBC-A", 0.90), ("S2\nDPBC-A", 0.22)]
    for rl, ry in row_labels:
        ax1.text(-0.55, ry + 0.22, rl, ha="center", va="center", fontsize=6.1, fontweight="bold")

    def draw_slots(cells_dict, ry_s1, ry_s2, is_asym=False):
        s1_pos = [(5, "S1_C5_0", 0.0), (6, "S1_C6_0", 0.0), (7, "S1_C7_0", -0.22), (7, "S1_C7_1", 0.22), (8, "S1_C8_0", 0.0)]
        for col, sid, dy in s1_pos:
            cn = cells_dict[sid]
            lbl = {"dpac_nh": "NH", "dpac_ph": "PH", "dpac_na": "NA", "dpac_pa": "PA"}[cn]
            fc = "#C8E6C9" if lbl == "NH" else ("#BBDEFB" if lbl == "PH" else ("#FFE0B2" if lbl == "NA" else "#E1BEE7"))
            ec = "#1B5E20" if lbl == "NH" else ("#0D47A1" if lbl == "PH" else ("#E65100" if lbl == "NA" else "#6A1B9A"))
            box = FancyBboxPatch((14 - col - 0.36, ry_s1 + dy), 0.72, 0.36, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 fc=fc, ec=ec, lw=0.85)
            ax1.add_patch(box)
            ax1.text(14 - col, ry_s1 + dy + 0.18, lbl, ha="center", va="center", fontsize=5.8, fontweight="bold", color="#111")
        for col in range(3, 9):
            sid = f"S2_C{col}"
            cn = cells_dict[sid]
            lbl = {"dpac_nh": "NH", "dpac_ph": "PH", "dpac_na": "NA", "dpac_pa": "PA"}[cn]
            fc = "#C8E6C9" if lbl == "NH" else ("#BBDEFB" if lbl == "PH" else ("#FFE0B2" if lbl == "NA" else "#E1BEE7"))
            ec = "#1B5E20" if lbl == "NH" else ("#0D47A1" if lbl == "PH" else ("#E65100" if lbl == "NA" else "#6A1B9A"))
            box = FancyBboxPatch((14 - col - 0.36, ry_s2), 0.72, 0.38, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 fc=fc, ec=ec, lw=0.85)
            ax1.add_patch(box)
            ax1.text(14 - col, ry_s2 + 0.19, lbl, ha="center", va="center", fontsize=5.8, fontweight="bold", color="#111")
        # Exact MSB slots
        for col in (9, 10):
            box = FancyBboxPatch((14 - col - 0.34, ry_s1), 0.68, 0.36, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 fc="#EEEEEE", ec="#666666", lw=0.7)
            ax1.add_patch(box); ax1.text(14 - col, ry_s1 + 0.18, "EX", ha="center", va="center", fontsize=5.6, color="#444")
        for col in (9, 10, 11, 12):
            box = FancyBboxPatch((14 - col - 0.34, ry_s2), 0.68, 0.38, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 fc="#EEEEEE", ec="#666666", lw=0.7)
            ax1.add_patch(box); ax1.text(14 - col, ry_s2 + 0.19, "EX", ha="center", va="center", fontsize=5.6, color="#444")

    draw_slots(eda["mult8x8"]["unsigned"]["DPBC-H"]["slot_cells"], 2.38, 1.66)
    draw_slots(eda["mult8x8"]["unsigned"]["DPBC-A"]["slot_cells"], 0.85, 0.13, True)
    # Legend patches
    leg_p = [
        mpatches.Patch(fc="#C8E6C9", ec="#1B5E20", label="DPAC-NH (28T, −)"),
        mpatches.Patch(fc="#BBDEFB", ec="#0D47A1", label="DPAC-PH (34T, +)"),
        mpatches.Patch(fc="#FFE0B2", ec="#E65100", label="DPAC-NA (40T, −)"),
        mpatches.Patch(fc="#E1BEE7", ec="#6A1B9A", label="DPAC-PA (36T, +)"),
        mpatches.Patch(fc="#EEEEEE", ec="#666666", label="Exact 4-2 (56T)"),
    ]
    ax1.legend(handles=leg_p, loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=6.0, frameon=False)

    # (b) Truncation Boundary Sweep k_approx = 5..9 (unsigned MED & signed Bias)
    ks = [5, 6, 7, 8, 9]
    h_u = [exp["parity_sweep"]["unsigned"][f"dpbc_h_k{k}"]["MED"] for k in ks]
    a_u = [exp["parity_sweep"]["unsigned"][f"dpbc_a_k{k}"]["MED"] for k in ks]
    h_b = [abs(exp["parity_sweep"]["unsigned"][f"dpbc_h_k{k}"]["Bias"]) for k in ks]
    a_b = [abs(exp["parity_sweep"]["unsigned"][f"dpbc_a_k{k}"]["Bias"]) for k in ks]
    ax2.plot(ks, h_u, "-o", color="#1B7837", lw=1.8, ms=5.0, label="DPBC-H MED (unsigned)")
    ax2.plot(ks, a_u, "-s", color="#0B5394", lw=1.8, ms=5.0, label="DPBC-A MED (unsigned)")
    ax2.set_xlabel("Truncation Boundary $k_{\\mathrm{approx}}$")
    ax2.set_ylabel("Unsigned 8$\\times$8 MED (LSB)")
    ax2.set_xticks(ks)
    ax2.set_ylim(0, 130)
    ax2r = ax2.twinx()
    ax2r.bar(np.array(ks) - 0.14, h_b, 0.25, color="#66BD63", alpha=0.45, edgecolor="#1B7837", label="DPBC-H |Bias|")
    ax2r.bar(np.array(ks) + 0.14, a_b, 0.25, color="#3D85C6", alpha=0.45, edgecolor="#0B5394", label="DPBC-A |Bias|")
    ax2r.set_ylabel("Unsigned |Mean Bias| (LSB)", color="#555555")
    ax2r.set_ylim(0, 0.50); ax2r.grid(False)
    ax2.set_title("(b) Truncation Sweep ($k_{\\mathrm{approx}}=5..9$, |Bias| $\\leq 0.12$)")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.2, framealpha=0.92)

    save_fig(fig, "fig6_dadda_parity_ablation")

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("Generated all 6 publication-ready figures (PDF + 300-dpi PNG) in", FIG_DIR)

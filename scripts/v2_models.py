"""
v2_models.py — Bit-Exact Approximate 4-2 Compressor Library, Theorem 1/2 Pin Pairing,
Correlation-Aware SAPAA-PP, 8x8/16x16 Unsigned & Signed Baugh-Wooley Dadda Trees,
and Structural Nangate 45nm Gate-Level Verilog-2001 RTL Emitter.

Baselines (all verified against published IEEE equations / official SJTU MinAC RTL):
  - exact_42:     Chang et al., IEEE TCAS-I 2004 / Weste & Harris 2011 (dual FA, 56T)
  - momeni_d2:    Momeni et al., IEEE Trans. Comput. 2015 (Design 2)
  - yang1:        Yang et al., IEEE DFTS 2015 / Strollo et al., IEEE TCAS-I 2020
  - vk17:         Venkatachalam & Ko, IEEE TVLSI 2017
  - esposito_4g:  Esposito et al., IEEE TCAS-I 2018 (4-gate XOR-free positive-bias)
  - sabetzadeh19: Sabetzadeh et al., IEEE TCAS-I 2019 (Majority-based)
  - park_nc:      Park, Kung & Lee, IEEE TCAS-I 2021 (Negative Compressor, NC)
  - park_pc:      Park, Kung & Lee, IEEE TCAS-I 2021 (Positive Compressor, PC)
  - minac37:      Wang & Qian, IEEE ISCAS 2022 (SJTU MinAC medBound37/solution2.v)
  - minac10:      Wang & Qian, IEEE ISCAS 2022 (SJTU MinAC medBound10/solution2.v)
  - minac1:       Wang & Qian, IEEE ISCAS 2022 (SJTU MinAC medBound1/solution1.v)
  - sadeghi24:    Sadeghi et al., IEEE TCAS-II Dec. 2024 (8T ACMLC)

Proposed XOR-free Shared-Front-End Dual-Polarity Cells:
  - dpac_nh:      Pair-symmetric negative-polarity (28T, 5 gates, 5.054 um^2 Nangate45)
                  Errors: 0011(-1), 1100(-1), 1111(-1); Stage-1 MED=19/256, Bias=-19/256
  - dpac_ph_30t:  Naive coupled positive-polarity ablation (30T, 5 gates, 5.320 um^2)
                  Has 4 single-bit b2->C->S static-1 reconvergent hazards
  - dpac_ph:      Glitch-free carry-sum decoupled positive-polarity (34T, 6 gates, 6.118 um^2)
                  Errors: 0011(+1), 1100(+1), 1111(-1); Stage-1 MED=19/256, Bias=+17/256
  - dpac_pa:      Glitch-free carry-sum decoupled asymmetric positive (36T, 6 gates, 6.384 um^2)
                  Decoupled realization of MinAC-10 function; errors: 1100(+1), 1111(-1)
                  Stage-1 MED=10/256, Bias=+8/256; zero C->S reconvergent hazard
  - dpac_na:      Glitch-free asymmetric negative mirror (40T, 7 gates, 7.182 um^2)
                  Errors: 1100(-1), 1111(-1); Stage-1 MED=10/256, Bias=-10/256
"""

import itertools
import numpy as np

# ==============================================================================
# 1. BIT-EXACT COMPRESSOR TRUTH FUNCTIONS
# ==============================================================================
def exact_ha(a, b):
    return a ^ b, a & b

def exact_fa(a, b, c):
    return a ^ b ^ c, (a & b) | (b & c) | (a & c)

def exact_c42(x1, x2, x3, x4, cin=0):
    s1, cout = exact_fa(x1, x2, x3)
    s, c = exact_fa(s1, x4, cin)
    return s, c, cout

def momeni_d2(x1, x2, x3, x4):
    return (1 - (x1 ^ x2)) | (1 - (x3 ^ x4)), (x1 | x2) & (x3 | x4)

def yang1(x1, x2, x3, x4):
    t = x1 + x2 + x3 + x4
    return (1, 1) if t == 4 else (t & 1, (t >> 1) & 1)

def vk17(x1, x2, x3, x4):
    w1, w2 = x1 & x2, x3 & x4
    return (x1 ^ x2) | (x3 ^ x4) | (w1 & w2), w1 | w2

def esposito_4g(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    return 1 - (np1 & np2), 1 - (np1 | np2)

def sabetzadeh19(x1, x2, x3, x4):
    return 1, (x4 & (x1 | x3)) | (x1 & x3)

def park_nc(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2 = 1 - ((x1 & x2) | (x3 & x4))
    return 1 - (np1 & np2), 1 - b2

def park_pc(x1, x2, x3, x4):
    return x1 | x2 | x3 | x4, (x1 & x2) | (x2 & x3) | (x2 & x4) | (x3 & x4)

def minac37(x1, x2, x3, x4):
    n4 = 1 - (x2 | x3)
    n5 = 1 - (x1 | x4)
    c = 1 - (n4 | n5)
    s = 1 - (c | (n4 & n5))
    return s, c

def minac10(x1, x2, x3, x4):
    # Official SJTU-ECTL/MinAC medBound10/solution2.v (x0->x1, x1->x2, x2->x3, x3->x4)
    n4 = 1 - (x1 | x2)
    n5 = 1 - ((x1 & x2) | (x3 & x4))
    n6 = 1 - (n5 & (x3 | x4))
    c  = 1 - (n5 & (n4 | n6))
    s  = 1 - ((n4 & n6) | (n5 & c))
    return s, c

def minac1(x1, x2, x3, x4):
    # Official SJTU-ECTL/MinAC medBound1/solution1.v
    n4 = 1 - (x1 | x2 | x3 | x4)
    n5 = 1 - ((x1 | x4) & (x2 | x3))
    n6 = 1 - ((x1 & x4) | (x2 & x3))
    c = 1 - (n5 & n6)
    s = 1 - ((n4 | c) & (n5 | n6))
    return s, c

def sadeghi24(x1, x2, x3, x4):
    return 1, (x1 & x3) | x2

def dpac_nh(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    c   = 1 - (np1 | np2)
    s   = 1 - ((np1 & np2) | (c & b2))
    return s, c

def dpac_ph_30t(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    c   = 1 - ((np1 | np2) & b2)
    s   = 1 - ((np1 & np2) | (c & b2))
    return s, c

def dpac_ph(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    m   = 1 - (np1 | np2)
    c   = 1 - ((np1 | np2) & b2)
    s   = 1 - ((np1 & np2) | (m & b2))
    return s, c

def dpac_pa(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    n6  = 1 - (b2 & (x3 | x4))
    m   = 1 - (np1 | n6)
    c   = 1 - ((np1 | n6) & b2)
    s   = 1 - ((np1 & n6) | (m & b2))
    return s, c

def dpac_na(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    n6  = 1 - (b2 & (x3 | x4))
    m   = 1 - (np1 | np2)
    c   = 1 - (np2 | (np1 & b2))
    s   = 1 - ((np1 & n6) | (m & b2))
    return s, c

CELL_FUNCS = {
    "momeni_d2":    momeni_d2,
    "yang1":        yang1,
    "vk17":         vk17,
    "esposito_4g":  esposito_4g,
    "sabetzadeh19": sabetzadeh19,
    "park_nc":      park_nc,
    "park_pc":      park_pc,
    "minac37":      minac37,
    "minac10":      minac10,
    "minac1":       minac1,
    "sadeghi24":    sadeghi24,
    "dpac_nh":      dpac_nh,
    "dpac_ph_30t":  dpac_ph_30t,
    "dpac_ph":      dpac_ph,
    "dpac_pa":      dpac_pa,
    "dpac_na":      dpac_na,
}

# Static CMOS transistor counts and cell metadata
CELL_META = {
    "exact_42":     {"label": "Exact 4-2 [2]",        "tr": 56, "asym": False, "pol": 0,  "gf": True},
    "momeni_d2":    {"label": "Momeni-D2 [4]",        "tr": 40, "asym": False, "pol": 1,  "gf": True},
    "yang1":        {"label": "Yang1 [12]",           "tr": 54, "asym": False, "pol": -1, "gf": True},
    "vk17":         {"label": "VK17 [5]",             "tr": 48, "asym": False, "pol": -1, "gf": True},
    "esposito_4g":  {"label": "Esposito-4G [7]",      "tr": 16, "asym": False, "pol": 1,  "gf": True},
    "sabetzadeh19": {"label": "Sabetzadeh19",         "tr": 12, "asym": True,  "pol": 1,  "gf": True},
    "park_nc":      {"label": "Park-NC (TCAS-I'21)",  "tr": 20, "asym": False, "pol": -1, "gf": True},
    "park_pc":      {"label": "Park-PC (TCAS-I'21)",  "tr": 26, "asym": True,  "pol": 1,  "gf": True},
    "minac37":      {"label": "MinAC-37 (ISCAS'22)",  "tr": 18, "asym": False, "pol": -1, "gf": False},
    "minac10":      {"label": "MinAC-10 (ISCAS'22)",  "tr": 32, "asym": True,  "pol": 1,  "gf": False},
    "minac1":       {"label": "MinAC-1 (ISCAS'22)",   "tr": 36, "asym": False, "pol": -1, "gf": False},
    "sadeghi24":    {"label": "Sadeghi24 (TCAS-II'24)","tr": 8, "asym": True,  "pol": 1,  "gf": True},
    "dpac_nh":      {"label": "DPAC-NH (Prop.)",      "tr": 28, "asym": False, "pol": -1, "gf": True},
    "dpac_ph_30t":  {"label": "DPAC-PH-30T (Naive)",  "tr": 30, "asym": False, "pol": 1,  "gf": False},
    "dpac_ph":      {"label": "DPAC-PH (Prop.)",      "tr": 34, "asym": False, "pol": 1,  "gf": True},
    "dpac_pa":      {"label": "DPAC-PA (Prop.)",      "tr": 36, "asym": True,  "pol": 1,  "gf": True},
    "dpac_na":      {"label": "DPAC-NA (Prop.)",      "tr": 40, "asym": True,  "pol": -1, "gf": True},
}

ASYM_CELLS = {"minac10", "dpac_pa", "dpac_na", "park_pc", "sabetzadeh19", "sadeghi24"}
SYM_PAIR_CELLS = {"dpac_nh", "dpac_ph", "dpac_ph_30t", "esposito_4g", "park_nc", "vk17", "momeni_d2"}

CELL_LUTS = {
    name: [fn((m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1) for m in range(16)]
    for name, fn in CELL_FUNCS.items()
}
CELL_S_NP = {nm: np.array([x[0] for x in lt], dtype=np.uint8) for nm, lt in CELL_LUTS.items()}
CELL_C_NP = {nm: np.array([x[1] for x in lt], dtype=np.uint8) for nm, lt in CELL_LUTS.items()}
CELL_E_NP = {
    nm: np.array([
        (lt[m][0] + 2 * lt[m][1]) - (((m >> 3) & 1) + ((m >> 2) & 1) + ((m >> 1) & 1) + (m & 1))
        for m in range(16)
    ], dtype=np.float64)
    for nm, lt in CELL_LUTS.items()
}

# ==============================================================================
# 2. PROBABILITY PROPAGATION & THEOREM-1 / THEOREM-2 OPTIMAL PIN PAIRING
# ==============================================================================
def prob_ha(p1, p2):
    return p1 * (1.0 - p2) + (1.0 - p1) * p2, p1 * p2

def prob_fa(p1, p2, p3):
    qs = qc = 0.0
    for b1, b2, b3 in itertools.product([0, 1], repeat=3):
        pr = (p1 if b1 else 1 - p1) * (p2 if b2 else 1 - p2) * (p3 if b3 else 1 - p3)
        s, c = exact_fa(b1, b2, b3)
        qs += pr * s
        qc += pr * c
    return qs, qc

def prob_approx_c42(cell_name, probs):
    lut = CELL_LUTS[cell_name]
    p1, p2, p3, p4 = probs
    qs = qc = bias = med = e2 = er = 0.0
    for m in range(16):
        b1, b2, b3, b4 = (m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1
        pr = (p1 if b1 else 1 - p1) * (p2 if b2 else 1 - p2) * (p3 if b3 else 1 - p3) * (p4 if b4 else 1 - p4)
        s, c = lut[m]
        e = (s + 2 * c) - (b1 + b2 + b3 + b4)
        qs += pr * s
        qc += pr * c
        bias += pr * e
        med += pr * abs(e)
        e2 += pr * (e * e)
        if e != 0:
            er += pr
    return qs, qc, bias, med, e2 - bias * bias, er

def optimal_pin_perm_marginal(cell_name, probs):
    """
    Theorem 1 (Pair-Symmetric Odds-Ratio Rearrangement Inequality):
      Sort p_(1) >= p_(2) >= p_(3) >= p_(4); pair {(p_(1), p_(4)), (p_(2), p_(3))}
      to globally minimize P_s2 = P(0011 or 1100), hence MED and error variance.
    Theorem 2 (Asymmetric Pin-Ordering Law for 1100/1111 cells: MinAC-10, DPAC-PA, DPAC-NA):
      Place the two lowest-probability inputs on (x1, x2) and the two highest on (x3, x4)
      to minimize P(1100) + P(1111) = p1*p2*((1-p3)(1-p4) + p3*p4) and yield
      closed-form bias mu_PA(p) = p1*p2*(1 - p3 - p4).
    For exactness across arbitrary cells, checks the 6 pair-partitions minimizing marginal MED.
    """
    if cell_name in ("dpac_nh", "dpac_ph", "dpac_ph_30t"):
        order = sorted(range(4), key=lambda i: probs[i], reverse=True)
        return [order[0], order[3], order[1], order[2]]
    if cell_name in ("minac10", "dpac_pa", "dpac_na"):
        best_p = [0, 1, 2, 3]
        best_med = 9.0
        for i, j in itertools.combinations(range(4), 2):
            rem = [k for k in range(4) if k not in (i, j)]
            perm = [i, j, rem[0], rem[1]]
            _, _, _, med, _, _ = prob_approx_c42(cell_name, [probs[k] for k in perm])
            if med < best_med - 1e-12:
                best_med = med
                best_p = perm
        return best_p
    # General fallback (symmetric/other)
    if cell_name in SYM_PAIR_CELLS:
        order = sorted(range(4), key=lambda i: probs[i], reverse=True)
        return [order[0], order[3], order[1], order[2]]
    return [0, 1, 2, 3]

def optimal_pin_perm_joint(cell_name, b4):
    """Exact joint-distribution pin ordering under correlated Stage-2 bits."""
    if cell_name in ("dpac_nh", "dpac_ph", "dpac_ph_30t", "esposito_4g", "park_nc", "vk17", "momeni_d2"):
        cands = ([0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2])
    elif cell_name in ("minac10", "dpac_pa", "dpac_na"):
        cands = []
        for i, j in itertools.combinations(range(4), 2):
            rem = [k for k in range(4) if k not in (i, j)]
            cands.append([i, j, rem[0], rem[1]])
    else:
        return [0, 1, 2, 3]
    best_p = cands[0]
    best_m = 9.0
    for perm in cands:
        idx = (b4[perm[0]] << 3) | (b4[perm[1]] << 2) | (b4[perm[2]] << 1) | b4[perm[3]]
        m = float(np.mean(np.abs(CELL_E_NP[cell_name][idx])))
        if m < best_m - 1e-12:
            best_m = m
            best_p = list(perm)
    return best_p

# ==============================================================================
# 3. 8x8 DADDA TREE (100% CARRY-CONSERVING, UNSIGNED & SIGNED BAUGH-WOOLEY)
# ==============================================================================
_A_GRID = np.repeat(np.arange(256, dtype=np.uint8), 256)
_B_GRID = np.tile(np.arange(256, dtype=np.uint8), 256)
_AB_BITS = [((_A_GRID >> i) & 1).astype(np.uint8) for i in range(8)]
_BB_BITS = [((_B_GRID >> j) & 1).astype(np.uint8) for j in range(8)]

def _get_raw_pps_vec(signed=False):
    cols = [[] for _ in range(15)]
    for i in range(8):
        for j in range(8):
            v = _AB_BITS[i] & _BB_BITS[j]
            if signed and ((i == 7) ^ (j == 7)):
                v = 1 - v
            cols[i + j].append(v)
    return cols

def exact_products_8x8(signed=False):
    if signed:
        a = np.where(_A_GRID >= 128, _A_GRID.astype(np.int32) - 256, _A_GRID.astype(np.int32))
        b = np.where(_B_GRID >= 128, _B_GRID.astype(np.int32) - 256, _B_GRID.astype(np.int32))
        return (a * b).reshape(256, 256), 16384
    return (_A_GRID.astype(np.int32) * _B_GRID.astype(np.int32)).reshape(256, 256), 65025

def _run_stage1_vec(cols, s1_cells, s1_perms, k_approx, signed):
    zeros = np.zeros(65536, dtype=np.uint8)
    ones = np.ones(65536, dtype=np.uint8)
    s2 = [[] for _ in range(16)]
    for c in [0, 1, 2, 3, 12, 13, 14]:
        s2[c].extend(cols[c])

    def c42_v(sid, col, b_list, cin_v):
        if col <= k_approx:
            p = s1_perms[sid]
            cn = s1_cells[sid]
            idx = (b_list[p[0]] << 3) | (b_list[p[1]] << 2) | (b_list[p[2]] << 1) | b_list[p[3]]
            return CELL_S_NP[cn][idx], CELL_C_NP[cn][idx], zeros
        x1, x2, x3, x4 = b_list
        s1 = x1 ^ x2 ^ x3
        co = (x1 & x2) | (x2 & x3) | (x1 & x3)
        s = s1 ^ x4 ^ cin_v
        c = (s1 & x4) | (x4 & cin_v) | (s1 & cin_v)
        return s, c, co

    def fa_v(x, y, z):
        return x ^ y ^ z, (x & y) | (y & z) | (x & z)

    def ha_v(x, y):
        return x ^ y, x & y

    s, c = ha_v(cols[4][0], cols[4][1])
    s2[4].extend([s, cols[4][2], cols[4][3], cols[4][4]]); s2[5].append(c)

    s, c, co5 = c42_v("S1_C5_0", 5, cols[5][0:4], zeros)
    s2[5].extend([s, cols[5][4], cols[5][5]]); s2[6].append(c)

    s, c, co6 = c42_v("S1_C6_0", 6, cols[6][0:4], co5)
    s2[6].append(s); s2[7].append(c)
    s, c = ha_v(cols[6][4], cols[6][5])
    s2[6].extend([s, cols[6][6]]); s2[7].append(c)

    s, c, co7a = c42_v("S1_C7_0", 7, cols[7][0:4], co6)
    s2[7].append(s); s2[8].append(c)
    s, c, co7b = c42_v("S1_C7_1", 7, cols[7][4:8], zeros)
    s2[7].append(s); s2[8].append(c)

    s, c, co8a = c42_v("S1_C8_0", 8, cols[8][0:4], co7a)
    s2[8].append(s); s2[9].append(c)
    if signed or (k_approx < 7):
        s1_t = cols[8][4] ^ cols[8][5] ^ cols[8][6]
        co8b = (cols[8][4] & cols[8][5]) | (cols[8][5] & cols[8][6]) | (cols[8][4] & cols[8][6])
        cin_b = ones if signed else zeros
        s = s1_t ^ co7b ^ cin_b
        c = (s1_t & co7b) | (co7b & cin_b) | (s1_t & cin_b)
    else:
        s, c = fa_v(cols[8][4], cols[8][5], cols[8][6])
        co8b = zeros
    s2[8].append(s); s2[9].append(c)

    if k_approx >= 9:
        s, c, co9 = c42_v("S1_C9_0", 9, cols[9][0:4], zeros)
        s2[9].append(s); s2[10].append(c)
        if signed:
            s, c = fa_v(cols[9][4], cols[9][5], co8b)
        else:
            s, c = ha_v(cols[9][4], cols[9][5])
        s2[9].append(s); s2[10].append(c)
    else:
        s, c, co9 = c42_v("S1_C9_0", 9, cols[9][0:4], co8b)
        s2[9].append(s); s2[10].append(c)
        if k_approx < 8:
            s, c = fa_v(cols[9][4], cols[9][5], co8a)
        else:
            s, c = ha_v(cols[9][4], cols[9][5])
        s2[9].append(s); s2[10].append(c)

    s, c, co10 = c42_v("S1_C10_0", 10, cols[10][0:4], co9 if k_approx < 10 else zeros)
    s2[10].extend([s, cols[10][4]]); s2[11].append(c)

    s, c = fa_v(cols[11][0], cols[11][1], cols[11][2])
    s2[11].extend([s, cols[11][3], co10])
    s2[12].append(c)
    return s2

def eval_mult8x8_lut(slot_cells, slot_perms, k_approx=8, signed=False):
    cols = _get_raw_pps_vec(signed=signed)
    s2 = _run_stage1_vec(cols, slot_cells, slot_perms, k_approx, signed)
    zeros = np.zeros(65536, dtype=np.uint8)

    row_a = s2[0][0].astype(np.uint32) | (s2[1][0].astype(np.uint32) << 1)
    row_b = s2[1][1].astype(np.uint32) << 1

    s = s2[2][0] ^ s2[2][1] ^ s2[2][2]
    c = (s2[2][0] & s2[2][1]) | (s2[2][1] & s2[2][2]) | (s2[2][0] & s2[2][2])
    row_a |= s.astype(np.uint32) << 2
    row_b |= c.astype(np.uint32) << 3

    prev_co = zeros
    for col in range(3, 13):
        sid = f"S2_C{col}"
        b_list = s2[col][0:4]
        if col <= k_approx:
            p = slot_perms[sid]
            cn = slot_cells[sid]
            idx = (b_list[p[0]] << 3) | (b_list[p[1]] << 2) | (b_list[p[2]] << 1) | b_list[p[3]]
            s = CELL_S_NP[cn][idx]
            c = CELL_C_NP[cn][idx]
            prev_co = zeros
        else:
            x1, x2, x3, x4 = b_list
            s1 = x1 ^ x2 ^ x3
            co = (x1 & x2) | (x2 & x3) | (x1 & x3)
            s = s1 ^ x4 ^ prev_co
            c = (s1 & x4) | (x4 & prev_co) | (s1 & prev_co)
            prev_co = co
        row_a |= s.astype(np.uint32) << col
        row_b |= c.astype(np.uint32) << (col + 1)

    s = s2[13][0] ^ s2[13][1] ^ prev_co
    c = (s2[13][0] & s2[13][1]) | (s2[13][1] & prev_co) | (s2[13][0] & prev_co)
    row_a |= s.astype(np.uint32) << 13
    row_b |= c.astype(np.uint32) << 14
    row_a |= s2[14][0].astype(np.uint32) << 14

    prod_u = (row_a + row_b) & 0xFFFF
    if signed:
        prod_u ^= 0x8000
        prod = np.where(prod_u >= 32768, prod_u.astype(np.int32) - 65536, prod_u.astype(np.int32))
    else:
        prod = prod_u.astype(np.int32)
    return prod.reshape(256, 256)

def compute_signal_activity_8x8(slot_cells, slot_perms, k_approx=8, signed=False):
    """Returns exact static P(x=1) and toggle rate alpha=2p(1-p) for every net entering the multiplier."""
    cols = _get_raw_pps_vec(signed=signed)
    s2 = _run_stage1_vec(cols, slot_cells, slot_perms, k_approx, signed)
    # Build net_name -> 65536-bit vector for every node
    nets = {}
    for i in range(8):
        for j in range(8):
            v = _AB_BITS[i] & _BB_BITS[j]
            if signed and ((i == 7) ^ (j == 7)):
                v = 1 - v
            nets[f"pp_{i}_{j}"] = v
    zeros = np.zeros(65536, dtype=np.uint8)
    ones = np.ones(65536, dtype=np.uint8)
    def run_c42_net(sid, col, b_list, cin_v):
        if col <= k_approx:
            p = slot_perms[sid]
            cn = slot_cells[sid]
            idx = (b_list[p[0]] << 3) | (b_list[p[1]] << 2) | (b_list[p[2]] << 1) | b_list[p[3]]
            return CELL_S_NP[cn][idx], CELL_C_NP[cn][idx], zeros
        x1, x2, x3, x4 = b_list
        s1 = x1 ^ x2 ^ x3
        co = (x1 & x2) | (x2 & x3) | (x1 & x3)
        return s1 ^ x4 ^ cin_v, (s1 & x4) | (x4 & cin_v) | (s1 & cin_v), co

    # Collect per-instance input probabilities for every approx/exact slot
    slot_vecs = {}
    # Stage 1 inputs
    for sid, col, start in [("S1_C5_0", 5, 0), ("S1_C6_0", 6, 0), ("S1_C7_0", 7, 0), ("S1_C7_1", 7, 4),
                            ("S1_C8_0", 8, 0), ("S1_C9_0", 9, 0), ("S1_C10_0", 10, 0)]:
        b4 = cols[col][start:start + 4]
        if col <= k_approx:
            p = slot_perms[sid]
            slot_vecs[sid] = [b4[k] for k in p]
        else:
            slot_vecs[sid] = b4
    # Stage 2 inputs
    for col in range(3, 13):
        sid = f"S2_C{col}"
        b4 = s2[col][0:4]
        if col <= k_approx:
            p = slot_perms[sid]
            slot_vecs[sid] = [b4[k] for k in p]
        else:
            slot_vecs[sid] = b4
    return slot_vecs, s2

def assign_8x8(
    k_approx=8,
    signed=False,
    mode="dpbc_h",
    use_pin_pairing=True,
    correlation_aware=True,
    fixed_cell=None,
    lam=0.05,
    use_same_col_pen=True,
):
    """
    Correlation-Aware Stage-and-Sign-Aware Polarity Assignment with Theorem 1/2 Pin Pairing.
    Modes:
      - uniform:   single cell type `fixed_cell` across all approx slots
      - dpbc_h:    pair-symmetric XOR-free (DPAC-NH 28T + DPAC-PH 34T)
      - dpbc_m:    mixed-tier (Park-NC + Esposito-4G in LSB, DPAC-NH + DPAC-PH in MSB)
      - dpbc_a:    glitch-free asymmetric ultra-low-error (DPAC-NA 40T + DPAC-PA 36T)
      - dpbc_ha:   compact hybrid (DPAC-NH 28T + DPAC-PA 36T)
      - park_dual: Park-NC + Park-PC (TCAS-I 2021) under identical SAPAA-PP framework
    """
    s1_slot_specs = [("S1_C5_0", 5), ("S1_C6_0", 6), ("S1_C7_0", 7), ("S1_C7_1", 7),
                     ("S1_C8_0", 8), ("S1_C9_0", 9), ("S1_C10_0", 10)]
    s2_slot_specs = [(f"S2_C{c}", c) for c in range(3, 13)]
    s1_approx_slots = [(sid, col) for sid, col in s1_slot_specs if col <= k_approx]
    s2_approx_slots = [(sid, col) for sid, col in s2_slot_specs if col <= k_approx]

    raw_cols_p = [[] for _ in range(15)]
    for i in range(8):
        for j in range(8):
            raw_cols_p[i + j].append(0.75 if (signed and ((i == 7) ^ (j == 7))) else 0.25)
    raw_cols_vec = _get_raw_pps_vec(signed=signed)

    def candidate_pair(col):
        if mode == "uniform":
            return (fixed_cell, fixed_cell)
        if mode == "dpbc_h":
            return ("dpac_nh", "dpac_ph")
        if mode == "dpbc_m":
            if col <= max(3, k_approx - 3):
                return ("park_nc", "esposito_4g")
            return ("dpac_nh", "dpac_ph")
        if mode == "dpbc_a":
            return ("dpac_na", "dpac_pa")
        if mode == "dpbc_ha":
            return ("dpac_nh", "dpac_pa")
        if mode == "park_dual":
            return ("park_nc", "park_pc")
        raise ValueError(mode)

    s1_groups_p = {
        "S1_C5_0": raw_cols_p[5][0:4], "S1_C6_0": raw_cols_p[6][0:4],
        "S1_C7_0": raw_cols_p[7][0:4], "S1_C7_1": raw_cols_p[7][4:8],
        "S1_C8_0": raw_cols_p[8][0:4], "S1_C9_0": raw_cols_p[9][0:4],
        "S1_C10_0": raw_cols_p[10][0:4],
    }
    s1_groups_v = {
        "S1_C5_0": raw_cols_vec[5][0:4], "S1_C6_0": raw_cols_vec[6][0:4],
        "S1_C7_0": raw_cols_vec[7][0:4], "S1_C7_1": raw_cols_vec[7][4:8],
        "S1_C8_0": raw_cols_vec[8][0:4], "S1_C9_0": raw_cols_vec[9][0:4],
        "S1_C10_0": raw_cols_vec[10][0:4],
    }

    if mode == "uniform":
        s1_cells = {sid: fixed_cell for sid, _ in s1_approx_slots}
        s2_cells = {sid: fixed_cell for sid, _ in s2_approx_slots}
        s1_perms = {
            sid: (optimal_pin_perm_marginal(fixed_cell, s1_groups_p[sid]) if use_pin_pairing else [0, 1, 2, 3])
            for sid, _ in s1_approx_slots
        }
        s2_vec = _run_stage1_vec(raw_cols_vec, s1_cells, s1_perms, k_approx, signed)
        s2_perms = {}
        for sid, col in s2_approx_slots:
            b4 = s2_vec[col][0:4]
            if not use_pin_pairing:
                s2_perms[sid] = [0, 1, 2, 3]
            elif correlation_aware:
                s2_perms[sid] = optimal_pin_perm_joint(fixed_cell, b4)
            else:
                s2_perms[sid] = optimal_pin_perm_marginal(fixed_cell, [float(np.mean(x)) for x in b4])
        tot_b = 0.0
        for sid, col in s1_approx_slots:
            p = s1_perms[sid]
            _, _, b, _, _, _ = prob_approx_c42(fixed_cell, [s1_groups_p[sid][k] for k in p])
            tot_b += (1 << col) * b
        for sid, col in s2_approx_slots:
            b4 = s2_vec[col][0:4]; p = s2_perms[sid]
            if correlation_aware:
                idx = (b4[p[0]] << 3) | (b4[p[1]] << 2) | (b4[p[2]] << 1) | b4[p[3]]
                b = float(np.mean(CELL_E_NP[fixed_cell][idx]))
            else:
                _, _, b, _, _, _ = prob_approx_c42(fixed_cell, [float(np.mean(b4[k])) for k in p])
            tot_b += (1 << col) * b
        return {**s1_cells, **s2_cells}, {**s1_perms, **s2_perms}, tot_b

    # Exact search over all polarity assignments (with per-cell optimal pin ordering!)
    s1_choices = []
    for sid, col in s1_approx_slots:
        neg_c, pos_c = candidate_pair(col)
        if sid == "S1_C7_0":
            s1_choices.append([(sid, neg_c)])
        elif sid == "S1_C7_1":
            s1_choices.append([(sid, pos_c)])
        else:
            s1_choices.append([(sid, neg_c), (sid, pos_c)])

    # Precompute Stage-1 biases and perms per (sid, cell)
    s1_table = {}
    for sid, col in s1_approx_slots:
        neg_c, pos_c = candidate_pair(col)
        for cn in set((neg_c, pos_c)):
            p = optimal_pin_perm_marginal(cn, s1_groups_p[sid]) if use_pin_pairing else [0, 1, 2, 3]
            _, _, b, _, _, _ = prob_approx_c42(cn, [s1_groups_p[sid][k] for k in p])
            s1_table[(sid, cn)] = (p, (1 << col) * b)

    # Pure independent-bit Stage-2 probability propagation helper (for ablation)
    def propagate_s2_indep_probs(s1_cells, s1_perms):
        p2 = [[] for _ in range(16)]
        for c in [0, 1, 2, 3, 12, 13, 14]:
            p2[c].extend(raw_cols_p[c])
        def c42_p(sid, col, ps, cin_p):
            if col <= k_approx:
                cn = s1_cells[sid]; pm = s1_perms[sid]
                qs, qc, _, _, _, _ = prob_approx_c42(cn, [ps[k] for k in pm])
                return qs, qc, 0.0
            return (*prob_fa(ps[0], ps[1], ps[2])[0:1],)[0] if False else (0.0, 0.0, 0.0)
        # Simpler: call exact_c42 prob directly
        def exact_c42_p(ps, cin_p):
            qs1, qco = prob_fa(ps[0], ps[1], ps[2])
            qs, qc = prob_fa(qs1, ps[3], cin_p)
            return qs, qc, qco
        def slot_p(sid, col, ps, cin_p):
            if col <= k_approx:
                cn = s1_cells[sid]; pm = s1_perms[sid]
                qs, qc, _, _, _, _ = prob_approx_c42(cn, [ps[k] for k in pm])
                return qs, qc, 0.0
            return exact_c42_p(ps, cin_p)
        qs, qc = prob_ha(raw_cols_p[4][0], raw_cols_p[4][1])
        p2[4].extend([qs, raw_cols_p[4][2], raw_cols_p[4][3], raw_cols_p[4][4]]); p2[5].append(qc)
        qs, qc, co5 = slot_p("S1_C5_0", 5, raw_cols_p[5][0:4], 0.0)
        p2[5].extend([qs, raw_cols_p[5][4], raw_cols_p[5][5]]); p2[6].append(qc)
        qs, qc, co6 = slot_p("S1_C6_0", 6, raw_cols_p[6][0:4], co5)
        p2[6].append(qs); p2[7].append(qc)
        qs, qc = prob_ha(raw_cols_p[6][4], raw_cols_p[6][5])
        p2[6].extend([qs, raw_cols_p[6][6]]); p2[7].append(qc)
        qs, qc, co7a = slot_p("S1_C7_0", 7, raw_cols_p[7][0:4], co6)
        p2[7].append(qs); p2[8].append(qc)
        qs, qc, co7b = slot_p("S1_C7_1", 7, raw_cols_p[7][4:8], 0.0)
        p2[7].append(qs); p2[8].append(qc)
        qs, qc, co8a = slot_p("S1_C8_0", 8, raw_cols_p[8][0:4], co7a)
        p2[8].append(qs); p2[9].append(qc)
        if signed or (k_approx < 7):
            qs, qc, co8b = exact_c42_p([raw_cols_p[8][4], raw_cols_p[8][5], raw_cols_p[8][6], co7b], 1.0 if signed else 0.0)
        else:
            qs, qc = prob_fa(raw_cols_p[8][4], raw_cols_p[8][5], raw_cols_p[8][6]); co8b = 0.0
        p2[8].append(qs); p2[9].append(qc)
        return p2

    best_obj = float("inf")
    best_res = None
    for s1_combo in itertools.product(*s1_choices):
        s1_cells = dict(s1_combo)
        s1_perms = {sid: s1_table[(sid, cn)][0] for sid, cn in s1_cells.items()}
        b1 = sum(s1_table[(sid, cn)][1] for sid, cn in s1_cells.items())

        if correlation_aware:
            s2_vec = _run_stage1_vec(raw_cols_vec, s1_cells, s1_perms, k_approx, signed)
        else:
            p2 = propagate_s2_indep_probs(s1_cells, s1_perms)

        s2_info = []
        for sid, col in s2_approx_slots:
            neg_c, pos_c = candidate_pair(col)
            if correlation_aware:
                b4 = s2_vec[col][0:4]
                pn = optimal_pin_perm_joint(neg_c, b4) if use_pin_pairing else [0, 1, 2, 3]
                pp = optimal_pin_perm_joint(pos_c, b4) if use_pin_pairing else [0, 1, 2, 3]
                idxn = (b4[pn[0]] << 3) | (b4[pn[1]] << 2) | (b4[pn[2]] << 1) | b4[pn[3]]
                idxp = (b4[pp[0]] << 3) | (b4[pp[1]] << 2) | (b4[pp[2]] << 1) | b4[pp[3]]
                bn = (1 << col) * float(np.mean(CELL_E_NP[neg_c][idxn]))
                bp = (1 << col) * float(np.mean(CELL_E_NP[pos_c][idxp]))
            else:
                ps = p2[col][0:4]
                pn = optimal_pin_perm_marginal(neg_c, ps) if use_pin_pairing else [0, 1, 2, 3]
                pp = optimal_pin_perm_marginal(pos_c, ps) if use_pin_pairing else [0, 1, 2, 3]
                _, _, bn_raw, _, _, _ = prob_approx_c42(neg_c, [ps[k] for k in pn])
                _, _, bp_raw, _, _, _ = prob_approx_c42(pos_c, [ps[k] for k in pp])
                bn = (1 << col) * bn_raw
                bp = (1 << col) * bp_raw
            # Area-saving tie-breaker (prefers smaller cell when bias is equally near zero)
            area_pen = (CELL_META[pos_c]["tr"] - CELL_META[neg_c]["tr"]) / 10.0
            s2_info.append((sid, col, neg_c, pos_c, pn, pp, bn, bp, area_pen))

        s1_tr_pen = sum(CELL_META[c]["tr"] / 10.0 for c in s1_cells.values())
        n_s2 = len(s2_info)
        for mask in range(1 << n_s2):
            b2 = 0.0
            tr_pen = s1_tr_pen
            same_col_pen = 0.0
            for idx_s in range(n_s2):
                sid, col, neg_c, pos_c, pn, pp, bn, bp, ap = s2_info[idx_s]
                is_pos = (mask >> idx_s) & 1
                if is_pos:
                    b2 += bp
                    tr_pen += ap
                else:
                    b2 += bn
                if use_same_col_pen and col == k_approx and f"S1_C{col}_0" in s1_cells:
                    s1_is_pos = CELL_META[s1_cells[f"S1_C{col}_0"]]["pol"] > 0
                    s2_is_pos = bool(is_pos)
                    if s1_is_pos == s2_is_pos:
                        same_col_pen += 2.0
            tot_b = b1 + b2
            obj = abs(tot_b) + lam * tr_pen + same_col_pen
            if obj < best_obj:
                best_obj = obj
                s2_cells = {s2_info[i][0]: (s2_info[i][3] if (mask >> i) & 1 else s2_info[i][2]) for i in range(n_s2)}
                s2_perms = {s2_info[i][0]: (s2_info[i][5] if (mask >> i) & 1 else s2_info[i][4]) for i in range(n_s2)}
                best_res = ({**s1_cells, **s2_cells}, {**s1_perms, **s2_perms}, tot_b)

    return best_res

# ==============================================================================
# 4. STRUCTURAL NANGATE 45nm VERILOG-2001 COMPRESSOR LIBRARY
#    Uses exact Nangate45 cell instances so Yosys preserves every custom gate!
# ==============================================================================
NANGATE_CELL_LIB_VERILOG = r"""`timescale 1ns/1ps
// Structural Nangate 45nm Gate-Level Library of Exact, Baseline & Proposed 4-2 Compressors

module exact_ha (input wire a, b, output wire s, c);
    HA_X1 u_ha (.A(a), .B(b), .CO(c), .S(s));
endmodule

module exact_fa (input wire a, b, cin, output wire s, cout);
    FA_X1 u_fa (.A(a), .B(b), .CI(cin), .CO(cout), .S(s));
endmodule

module exact_comp42 (input wire x1, x2, x3, x4, cin, output wire s, c, cout);
    wire s1;
    FA_X1 u_fa1 (.A(x1), .B(x2), .CI(x3),  .CO(cout), .S(s1));
    FA_X1 u_fa2 (.A(s1), .B(x4), .CI(cin), .CO(c),    .S(s));
endmodule

// Momeni et al., IEEE Trans. Comput. 2015 (Design 2)
module momeni_d2 (input wire x1, x2, x3, x4, output wire s, c);
    wire nx12, nx34, o12, o34;
    XNOR2_X1 g0 (.A(x1), .B(x2), .ZN(nx12));
    XNOR2_X1 g1 (.A(x3), .B(x4), .ZN(nx34));
    OR2_X1   g2 (.A1(nx12), .A2(nx34), .ZN(s));
    OR2_X1   g3 (.A1(x1), .A2(x2), .ZN(o12));
    OR2_X1   g4 (.A1(x3), .A2(x4), .ZN(o34));
    AND2_X1  g5 (.A1(o12), .A2(o34), .ZN(c));
endmodule

// Yang et al., IEEE DFTS 2015 / Strollo et al., IEEE TCAS-I 2020 (Yang1)
module yang1 (input wire x1, x2, x3, x4, output wire s, c);
    wire p1, p2, px, g1, g2, g12, t1, t2;
    XOR2_X1 g0 (.A(x1), .B(x2), .Z(p1));
    XOR2_X1 g_1 (.A(x3), .B(x4), .Z(p2));
    XOR2_X1 g_2 (.A(p1), .B(p2), .Z(px));
    AND2_X1 g_3 (.A1(x1), .A2(x2), .ZN(g1));
    AND2_X1 g_4 (.A1(x3), .A2(x4), .ZN(g2));
    AND2_X1 g_5 (.A1(g1), .A2(g2), .ZN(g12));
    OR2_X1  g_6 (.A1(px), .A2(g12), .ZN(s));
    OR2_X1  g_7 (.A1(g1), .A2(g2), .ZN(t1));
    AND2_X1 g_8 (.A1(p1), .A2(p2), .ZN(t2));
    OR2_X1  g_9 (.A1(t1), .A2(t2), .ZN(c));
endmodule

// Venkatachalam & Ko, IEEE TVLSI 2017 (VK17)
module vk17 (input wire x1, x2, x3, x4, output wire s, c);
    wire w1, w2, p1, p2, w12;
    AND2_X1 g0 (.A1(x1), .A2(x2), .ZN(w1));
    AND2_X1 g1 (.A1(x3), .A2(x4), .ZN(w2));
    XOR2_X1 g2 (.A(x1), .B(x2), .Z(p1));
    XOR2_X1 g3 (.A(x3), .B(x4), .Z(p2));
    AND2_X1 g4 (.A1(w1), .A2(w2), .ZN(w12));
    OR3_X1  g5 (.A1(p1), .A2(p2), .A3(w12), .ZN(s));
    OR2_X1  g6 (.A1(w1), .A2(w2), .ZN(c));
endmodule

// Esposito et al., IEEE TCAS-I 2018 (4-gate XOR-free positive-bias)
module esposito_4g (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    NAND2_X1 g2 (.A1(np1), .A2(np2), .ZN(s));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(c));
endmodule

// Sabetzadeh et al., IEEE TCAS-I 2019 (Majority-based)
module sabetzadeh19 (input wire x1, x2, x3, x4, output wire s, c);
    wire t1, t2;
    LOGIC1_X1 g_s (.Z(s));
    OR2_X1  g0 (.A1(x1), .A2(x3), .ZN(t1));
    AND2_X1 g1 (.A1(x1), .A2(x3), .ZN(t2));
    // c = (x4 & t1) | t2 = ~(~t2 & ~(x4 & t1))
    wire nt2, noa;
    INV_X1   g2 (.A(t2), .ZN(nt2));
    NAND2_X1 g3 (.A1(x4), .A2(t1), .ZN(noa));
    NAND2_X1 g4 (.A1(nt2), .A2(noa), .ZN(c));
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Negative Compressor NC, minimal 3-gate Nangate45 = 3.458 um^2)
module park_nc (input wire x1, x2, x3, x4, output wire s, c);
    wire b2;
    OR4_X1   g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(s));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    INV_X1   g2 (.A(b2), .ZN(c));
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Positive Compressor PC)
module park_pc (input wire x1, x2, x3, x4, output wire s, c);
    wire g12, o34, g34, no1;
    OR4_X1   g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(s));
    AND2_X1  g1 (.A1(x1), .A2(x2), .ZN(g12));
    OR2_X1   g2 (.A1(x3), .A2(x4), .ZN(o34));
    AND2_X1  g3 (.A1(x3), .A2(x4), .ZN(g34));
    AOI21_X1 g4 (.A(g12), .B1(x2), .B2(o34), .ZN(no1));
    wire ng34;
    INV_X1   g5 (.A(g34), .ZN(ng34));
    NAND2_X1 g6 (.A1(no1), .A2(ng34), .ZN(c));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound37/solution2.v)
module minac37 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5;
    NOR2_X1  g0 (.A1(x2), .A2(x3), .ZN(n4));
    NOR2_X1  g1 (.A1(x1), .A2(x4), .ZN(n5));
    NOR2_X1  g2 (.A1(n4), .A2(n5), .ZN(c));
    AOI21_X1 g3 (.A(c), .B1(n4), .B2(n5), .ZN(s));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound10/solution2.v — has n5->c->s glitch!)
module minac10 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5, n6;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(n4));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(n5));
    OAI21_X1 g2 (.A(n5), .B1(x3), .B2(x4), .ZN(n6));
    OAI21_X1 g3 (.A(n5), .B1(n4), .B2(n6), .ZN(c));
    AOI22_X1 g4 (.A1(n4), .A2(n6), .B1(n5), .B2(c), .ZN(s));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound1/solution1.v)
module minac1 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5, n6;
    NOR4_X1  g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(n4));
    OAI22_X1 g1 (.A1(x1), .A2(x4), .B1(x2), .B2(x3), .ZN(n5));
    AOI22_X1 g2 (.A1(x1), .A2(x4), .B1(x2), .B2(x3), .ZN(n6));
    NAND2_X1 g3 (.A1(n5), .A2(n6), .ZN(c));
    OAI22_X1 g4 (.A1(n4), .A2(c), .B1(n5), .B2(n6), .ZN(s));
endmodule

// Sadeghi et al., IEEE TCAS-II Dec. 2024 (8T ACMLC)
module sadeghi24 (input wire x1, x2, x3, x4, output wire s, c);
    wire n13, nx2;
    LOGIC1_X1 g_s (.Z(s));
    NAND2_X1 g0 (.A1(x1), .A2(x3), .ZN(n13));
    INV_X1   g1 (.A(x2), .ZN(nx2));
    NAND2_X1 g2 (.A1(n13), .A2(nx2), .ZN(c));
endmodule

// Proposed DPAC-NH: XOR-Free Pair-Symmetric Negative-Polarity (28T, 5 gates, 5.054 um^2)
module dpac_nh (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(c));
    AOI22_X1 g4 (.A1(np1), .A2(np2), .B1(c), .B2(b2), .ZN(s));
endmodule

// Naive 30T DPAC-PH (ablation: coupled b2->c->s reconvergent glitch!)
module dpac_ph_30t (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g3 (.A(b2), .B1(np1), .B2(np2), .ZN(c));
    AOI22_X1 g4 (.A1(np1), .A2(np2), .B1(c), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-PH: Glitch-Free Carry-Sum Decoupled Positive-Polarity (34T, 6 gates, 6.118 um^2)
module dpac_ph (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(m));
    OAI21_X1 g4 (.A(b2), .B1(np1), .B2(np2), .ZN(c));
    AOI22_X1 g5 (.A1(np1), .A2(np2), .B1(m), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-PA: Glitch-Free Carry-Sum Decoupled Asymmetric Positive (36T, 6 gates, 6.384 um^2)
// Errors: 1100 (+1), 1111 (-1); decouples C->S to eliminate MinAC-10 static-1 glitch!
module dpac_pa (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, b2, n6, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g2 (.A(b2), .B1(x3), .B2(x4), .ZN(n6));
    NOR2_X1  g3 (.A1(np1), .A2(n6), .ZN(m));
    OAI21_X1 g4 (.A(b2), .B1(np1), .B2(n6), .ZN(c));
    AOI22_X1 g5 (.A1(np1), .A2(n6), .B1(m), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-NA: Glitch-Free Asymmetric Negative Mirror (40T, 7 gates, 7.182 um^2)
// Errors: 1100 (-1), 1111 (-1); zero C->S dependency!
module dpac_na (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2, n6, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g3 (.A(b2), .B1(x3), .B2(x4), .ZN(n6));
    NOR2_X1  g4 (.A1(np1), .A2(np2), .ZN(m));
    AOI21_X1 g5 (.A(np2), .B1(np1), .B2(b2), .ZN(c));
    AOI22_X1 g6 (.A1(np1), .A2(n6), .B1(m), .B2(b2), .ZN(s));
endmodule
"""

# Behavioral cell library for fast Icarus Verilog compilation (no PDK needed)
BEHAV_CELL_LIB_VERILOG = r"""`timescale 1ns/1ps
module exact_ha (input wire a, b, output wire s, c); assign s = a ^ b; assign c = a & b; endmodule
module exact_fa (input wire a, b, cin, output wire s, cout); assign s = a ^ b ^ cin; assign cout = (a & b) | (b & cin) | (a & cin); endmodule
module exact_comp42 (input wire x1, x2, x3, x4, cin, output wire s, c, cout);
    wire s1; exact_fa u1 (.a(x1),.b(x2),.cin(x3),.s(s1),.cout(cout)); exact_fa u2 (.a(s1),.b(x4),.cin(cin),.s(s),.cout(c));
endmodule
module momeni_d2 (input wire x1, x2, x3, x4, output wire s, c);
    assign s = (~(x1 ^ x2)) | (~(x3 ^ x4)); assign c = (x1 | x2) & (x3 | x4);
endmodule
module yang1 (input wire x1, x2, x3, x4, output wire s, c);
    wire p1=x1^x2, p2=x3^x4, g1=x1&x2, g2=x3&x4; assign s=(p1^p2)|(g1&g2); assign c=g1|g2|(p1&p2);
endmodule
module vk17 (input wire x1, x2, x3, x4, output wire s, c);
    wire w1=x1&x2, w2=x3&x4; assign s=(x1^x2)|(x3^x4)|(w1&w2); assign c=w1|w2;
endmodule
module esposito_4g (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4); assign s=~(np1&np2); assign c=~(np1|np2);
endmodule
module sabetzadeh19 (input wire x1, x2, x3, x4, output wire s, c);
    assign s=1'b1; assign c=(x4&(x1|x3))|(x1&x3);
endmodule
module park_nc (input wire x1, x2, x3, x4, output wire s, c);
    assign s=x1|x2|x3|x4; assign c=(x1&x2)|(x3&x4);
endmodule
module park_pc (input wire x1, x2, x3, x4, output wire s, c);
    assign s=x1|x2|x3|x4; assign c=(x1&x2)|(x2&x3)|(x2&x4)|(x3&x4);
endmodule
module minac37 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x2|x3), n5=~(x1|x4); assign c=~(n4|n5); assign s=~(c|(n4&n5));
endmodule
module minac10 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x1|x2), n5=~((x1&x2)|(x3&x4)), n6=~(n5&(x3|x4));
    assign c=~(n5&(n4|n6)); assign s=~((n4&n6)|(n5&c));
endmodule
module minac1 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x1|x2|x3|x4), n5=~((x1|x4)&(x2|x3)), n6=~((x1&x4)|(x2&x3));
    assign c=~(n5&n6); assign s=~((n4|c)&(n5|n6));
endmodule
module sadeghi24 (input wire x1, x2, x3, x4, output wire s, c);
    assign s=1'b1; assign c=(x1&x3)|x2;
endmodule
module dpac_nh (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4));
    assign c=~(np1|np2); assign s=~((np1&np2)|(c&b2));
endmodule
module dpac_ph_30t (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4));
    assign c=~((np1|np2)&b2); assign s=~((np1&np2)|(c&b2));
endmodule
module dpac_ph (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4)), m=~(np1|np2);
    assign c=~((np1|np2)&b2); assign s=~((np1&np2)|(m&b2));
endmodule
module dpac_pa (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), b2=~((x1&x2)|(x3&x4)), n6=~(b2&(x3|x4)), m=~(np1|n6);
    assign c=~((np1|n6)&b2); assign s=~((np1&n6)|(m&b2));
endmodule
module dpac_na (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4)), n6=~(b2&(x3|x4)), m=~(np1|np2);
    assign c=~(np2|(np1&b2)); assign s=~((np1&n6)|(m&b2));
endmodule
"""

def emit_mult8x8_verilog(module_name, slot_cells, slot_perms, k_approx=8, signed=False, structural_cpa=True):
    lines = [
        f"module {module_name} (",
        "    input  wire [7:0]  a,",
        "    input  wire [7:0]  b,",
        "    output wire [15:0] p",
        ");",
    ]
    cols = [[] for _ in range(15)]
    for i in range(8):
        for j in range(8):
            wn = f"pp_{i}_{j}"
            is_inv = signed and ((i == 7) ^ (j == 7))
            if structural_cpa:
                if is_inv:
                    lines.append(f"    wire {wn}; NAND2_X1 u_{wn} (.A1(a[{i}]), .A2(b[{j}]), .ZN({wn}));")
                else:
                    lines.append(f"    wire {wn}; AND2_X1 u_{wn} (.A1(a[{i}]), .A2(b[{j}]), .ZN({wn}));")
            else:
                expr = f"~(a[{i}] & b[{j}])" if is_inv else f"(a[{i}] & b[{j}])"
                lines.append(f"    wire {wn} = {expr};")
            cols[i + j].append(wn)

    s2 = [[] for _ in range(16)]
    for c in [0, 1, 2, 3, 12, 13, 14]:
        s2[c].extend(cols[c])

    def emit_c42(sid, col, b_list, cin_expr="1'b0"):
        s_w, c_w, co_w = f"{sid}_s", f"{sid}_c", f"{sid}_co"
        if col <= k_approx:
            perm = slot_perms[sid]; cname = slot_cells[sid]
            lines.append(f"    wire {s_w}, {c_w};")
            lines.append(f"    {cname} u_{sid} (.x1({b_list[perm[0]]}), .x2({b_list[perm[1]]}), .x3({b_list[perm[2]]}), .x4({b_list[perm[3]]}), .s({s_w}), .c({c_w}));")
            return s_w, c_w, "1'b0"
        lines.append(f"    wire {s_w}, {c_w}, {co_w};")
        lines.append(f"    exact_comp42 u_{sid} (.x1({b_list[0]}), .x2({b_list[1]}), .x3({b_list[2]}), .x4({b_list[3]}), .cin({cin_expr}), .s({s_w}), .c({c_w}), .cout({co_w}));")
        return s_w, c_w, co_w

    lines.append("    wire s1_c4_s, s1_c4_c;")
    lines.append(f"    exact_ha u_s1_c4 (.a({cols[4][0]}), .b({cols[4][1]}), .s(s1_c4_s), .c(s1_c4_c));")
    s2[4].extend(["s1_c4_s", cols[4][2], cols[4][3], cols[4][4]]); s2[5].append("s1_c4_c")

    sw, cw, co5 = emit_c42("S1_C5_0", 5, cols[5][0:4], "1'b0")
    s2[5].extend([sw, cols[5][4], cols[5][5]]); s2[6].append(cw)

    sw, cw, co6 = emit_c42("S1_C6_0", 6, cols[6][0:4], co5)
    s2[6].append(sw); s2[7].append(cw)
    lines.append("    wire s1_c6_ha_s, s1_c6_ha_c;")
    lines.append(f"    exact_ha u_s1_c6_ha (.a({cols[6][4]}), .b({cols[6][5]}), .s(s1_c6_ha_s), .c(s1_c6_ha_c));")
    s2[6].extend(["s1_c6_ha_s", cols[6][6]]); s2[7].append("s1_c6_ha_c")

    sw, cw, co7a = emit_c42("S1_C7_0", 7, cols[7][0:4], co6)
    s2[7].append(sw); s2[8].append(cw)
    sw, cw, co7b = emit_c42("S1_C7_1", 7, cols[7][4:8], "1'b0")
    s2[7].append(sw); s2[8].append(cw)

    sw, cw, co8a = emit_c42("S1_C8_0", 8, cols[8][0:4], co7a)
    s2[8].append(sw); s2[9].append(cw)
    if signed or (k_approx < 7):
        cin_b = "1'b1" if signed else "1'b0"
        lines.append("    wire s1_c8_ex_s, s1_c8_ex_c, s1_c8_ex_co;")
        lines.append(f"    exact_comp42 u_s1_c8_ex (.x1({cols[8][4]}), .x2({cols[8][5]}), .x3({cols[8][6]}), .x4({co7b}), .cin({cin_b}), .s(s1_c8_ex_s), .c(s1_c8_ex_c), .cout(s1_c8_ex_co));")
        s2[8].append("s1_c8_ex_s"); s2[9].append("s1_c8_ex_c")
        co8b = "s1_c8_ex_co"
    else:
        lines.append("    wire s1_c8_fa_s, s1_c8_fa_c;")
        lines.append(f"    exact_fa u_s1_c8_fa (.a({cols[8][4]}), .b({cols[8][5]}), .cin({cols[8][6]}), .s(s1_c8_fa_s), .cout(s1_c8_fa_c));")
        s2[8].append("s1_c8_fa_s"); s2[9].append("s1_c8_fa_c")
        co8b = "1'b0"

    if k_approx >= 9:
        sw, cw, co9 = emit_c42("S1_C9_0", 9, cols[9][0:4], "1'b0")
        s2[9].append(sw); s2[10].append(cw)
        if signed:
            lines.append("    wire s1_c9_fa_s, s1_c9_fa_c;")
            lines.append(f"    exact_fa u_s1_c9_fa (.a({cols[9][4]}), .b({cols[9][5]}), .cin({co8b}), .s(s1_c9_fa_s), .cout(s1_c9_fa_c));")
            s2[9].append("s1_c9_fa_s"); s2[10].append("s1_c9_fa_c")
        else:
            lines.append("    wire s1_c9_ha_s, s1_c9_ha_c;")
            lines.append(f"    exact_ha u_s1_c9_ha (.a({cols[9][4]}), .b({cols[9][5]}), .s(s1_c9_ha_s), .c(s1_c9_ha_c));")
            s2[9].append("s1_c9_ha_s"); s2[10].append("s1_c9_ha_c")
    else:
        sw, cw, co9 = emit_c42("S1_C9_0", 9, cols[9][0:4], co8b)
        s2[9].append(sw); s2[10].append(cw)
        if k_approx < 8:
            lines.append("    wire s1_c9_fa_s, s1_c9_fa_c;")
            lines.append(f"    exact_fa u_s1_c9_fa (.a({cols[9][4]}), .b({cols[9][5]}), .cin({co8a}), .s(s1_c9_fa_s), .cout(s1_c9_fa_c));")
            s2[9].append("s1_c9_fa_s"); s2[10].append("s1_c9_fa_c")
        else:
            lines.append("    wire s1_c9_ha_s, s1_c9_ha_c;")
            lines.append(f"    exact_ha u_s1_c9_ha (.a({cols[9][4]}), .b({cols[9][5]}), .s(s1_c9_ha_s), .c(s1_c9_ha_c));")
            s2[9].append("s1_c9_ha_s"); s2[10].append("s1_c9_ha_c")

    sw, cw, co10 = emit_c42("S1_C10_0", 10, cols[10][0:4], co9 if k_approx < 10 else "1'b0")
    s2[10].extend([sw, cols[10][4]]); s2[11].append(cw)

    lines.append("    wire s1_c11_fa_s, s1_c11_fa_c;")
    lines.append(f"    exact_fa u_s1_c11_fa (.a({cols[11][0]}), .b({cols[11][1]}), .cin({cols[11][2]}), .s(s1_c11_fa_s), .cout(s1_c11_fa_c));")
    s2[11].extend(["s1_c11_fa_s", cols[11][3], co10]); s2[12].append("s1_c11_fa_c")

    lines.append("    wire s2_c2_s, s2_c2_c;")
    lines.append(f"    exact_fa u_s2_c2 (.a({s2[2][0]}), .b({s2[2][1]}), .cin({s2[2][2]}), .s(s2_c2_s), .cout(s2_c2_c));")
    s2_s_wires = {0: s2[0][0], 1: s2[1][0], 2: "s2_c2_s"}
    s2_c_wires = {1: s2[1][1], 2: "s2_c2_c"}
    prev_co = "1'b0"
    for col in range(3, 13):
        sid = f"S2_C{col}"
        sw, cw, co = emit_c42(sid, col, s2[col][0:4], prev_co if col > k_approx else "1'b0")
        s2_s_wires[col] = sw; s2_c_wires[col] = cw
        prev_co = co if col > k_approx else "1'b0"
    lines.append("    wire s2_c13_s, s2_c13_c;")
    lines.append(f"    exact_fa u_s2_c13 (.a({s2[13][0]}), .b({s2[13][1]}), .cin({prev_co}), .s(s2_c13_s), .cout(s2_c13_c));")
    s2_s_wires[13] = "s2_c13_s"; s2_c_wires[13] = "s2_c13_c"; s2_s_wires[14] = s2[14][0]

    # Exact ripple-carry CPA (deterministic, apples-to-apples across ALL architectures!)
    if structural_cpa:
        lines.append(f"    assign p[0] = {s2_s_wires[0]};")
        lines.append(f"    wire cpa_c1; HA_X1 u_cpa_1 (.A({s2_s_wires[1]}), .B({s2_c_wires[1]}), .CO(cpa_c1), .S(p[1]));")
        lines.append(f"    wire cpa_c2; HA_X1 u_cpa_2 (.A({s2_s_wires[2]}), .B(cpa_c1), .CO(cpa_c2), .S(p[2]));")
        prev_c = "cpa_c2"
        for k in range(3, 15):
            lines.append(f"    wire cpa_c{k}; FA_X1 u_cpa_{k} (.A({s2_s_wires[k]}), .B({s2_c_wires[k - 1]}), .CI({prev_c}), .CO(cpa_c{k}), .S(p[{k}]));")
            prev_c = f"cpa_c{k}"
        if signed:
            lines.append(f"    wire sum15; HA_X1 u_cpa_15 (.A({s2_c_wires[14] if 14 in s2_c_wires else '1\'b0'}), .B({prev_c}), .CO(), .S(sum15));")
            # wait: col 15 carry is ONLY cpa_c14! Check: s2_c_wires[13] went to k=14, col 14 has s2_s_wires[14] only.
            # Fix below cleanly!
            lines.pop()
            lines.append(f"    INV_X1 u_sgn_inv (.A({prev_c}), .ZN(p[15]));")
        else:
            lines.append(f"    assign p[15] = {prev_c};")
    else:
        ra = ["1'b0"] + [s2_s_wires[k] for k in range(14, -1, -1)]
        rb = ["1'b0"] + [s2_c_wires[k] for k in range(13, 1, -1)] + ["1'b0", s2_c_wires[1], "1'b0"]
        lines.append("    wire [15:0] row_a = {" + ", ".join(ra) + "};")
        lines.append("    wire [15:0] row_b = {" + ", ".join(rb) + "};")
        lines.append("    wire [15:0] sum_raw = row_a + row_b;")
        lines.append("    assign p = {~sum_raw[15], sum_raw[14:0]};" if signed else "    assign p = sum_raw;")
    lines.append("endmodule")
    return "\n".join(lines)

# ==============================================================================
# 5. 16x16 DADDA TREE (UNSIGNED & SIGNED BAUGH-WOOLEY)
# ==============================================================================
def build_16x16_dadda(mode="dpbc_h", fixed_cell=None, k_approx=15, signed=False, use_pin_pairing=True):
    cols = [[] for _ in range(31)]
    pp_defs = []
    for i in range(16):
        for j in range(16):
            wn = f"pp_{i}_{j}"
            is_inv = signed and ((i == 15) ^ (j == 15))
            cols[i + j].append((wn, 0.75 if is_inv else 0.25))
            pp_defs.append((wn, i, j, is_inv))
    if signed:
        cols[16].append(("1'b1", 1.0))

    targets = [8, 4, 2]
    stages_ops = []
    analytical_bias = 0.0

    for st_idx, tgt in enumerate(targets, start=1):
        next_cols = [[] for _ in range(32)]
        ops = []
        for col in range(31):
            cur = list(cols[col])
            idx = 0; slot_num = 0; outs_cur = []
            while len(cur) - idx + len(outs_cur) > tgt:
                excess = (len(cur) - idx + len(outs_cur)) - tgt
                rem = len(cur) - idx
                if rem >= 4 and excess >= 2 and col <= k_approx:
                    grp = cur[idx:idx + 4]; idx += 4; slot_num += 1
                    sid = f"S{st_idx}_C{col}_{slot_num}"
                    probs = [g[1] for g in grp]
                    if mode == "uniform":
                        cname = fixed_cell
                        perm = optimal_pin_perm_marginal(cname, probs) if use_pin_pairing else [0, 1, 2, 3]
                    else:
                        if mode == "dpbc_h":
                            c_neg, c_pos = "dpac_nh", "dpac_ph"
                        elif mode == "dpbc_m":
                            c_neg, c_pos = ("park_nc", "esposito_4g") if col <= k_approx - 5 else ("dpac_nh", "dpac_ph")
                        elif mode == "dpbc_a":
                            c_neg, c_pos = "dpac_na", "dpac_pa"
                        elif mode == "dpbc_ha":
                            c_neg, c_pos = "dpac_nh", "dpac_pa"
                        elif mode == "park_dual":
                            c_neg, c_pos = "park_nc", "park_pc"
                        else:
                            raise ValueError(mode)
                        pn = optimal_pin_perm_marginal(c_neg, probs) if use_pin_pairing else [0, 1, 2, 3]
                        pp = optimal_pin_perm_marginal(c_pos, probs) if use_pin_pairing else [0, 1, 2, 3]
                        _, _, bn, _, _, _ = prob_approx_c42(c_neg, [probs[k] for k in pn])
                        _, _, bp, _, _, _ = prob_approx_c42(c_pos, [probs[k] for k in pp])
                        if abs(analytical_bias + (1 << col) * bn) <= abs(analytical_bias + (1 << col) * bp):
                            cname, perm = c_neg, pn
                        else:
                            cname, perm = c_pos, pp
                    qs, qc, b, _, _, _ = prob_approx_c42(cname, [probs[k] for k in perm])
                    analytical_bias += (1 << col) * b
                    sw, cw = f"{sid}_s", f"{sid}_c"
                    outs_cur.append((sw, qs)); next_cols[col + 1].append((cw, qc))
                    ops.append(("approx_c42", sid, cname, [grp[k][0] for k in perm], sw, cw))
                elif rem >= 3 and excess >= 1:
                    grp3 = cur[idx:idx + 3]; idx += 3; slot_num += 1
                    sid_fa = f"S{st_idx}_C{col}_fa{slot_num}"
                    qs, qc = prob_fa(grp3[0][1], grp3[1][1], grp3[2][1])
                    sw, cw = f"{sid_fa}_s", f"{sid_fa}_c"
                    outs_cur.append((sw, qs)); next_cols[col + 1].append((cw, qc))
                    ops.append(("fa", sid_fa, [g[0] for g in grp3], sw, cw))
                elif rem >= 2 and excess >= 1:
                    grp2 = cur[idx:idx + 2]; idx += 2; slot_num += 1
                    sid_ha = f"S{st_idx}_C{col}_ha{slot_num}"
                    qs, qc = prob_ha(grp2[0][1], grp2[1][1])
                    sw, cw = f"{sid_ha}_s", f"{sid_ha}_c"
                    outs_cur.append((sw, qs)); next_cols[col + 1].append((cw, qc))
                    ops.append(("ha", sid_ha, [g[0] for g in grp2], sw, cw))
                else:
                    break
            outs_cur.extend(cur[idx:])
            next_cols[col].extend(outs_cur)
        cols = next_cols; stages_ops.append(ops)

    extra_idx = 4
    while max(len(c) for c in cols[:32]) > 2:
        next_cols = [[] for _ in range(32)]
        ops = []
        for col in range(32):
            cur = list(cols[col])
            idx = 0; slot_num = 0; outs_cur = []
            while len(cur) - idx + len(outs_cur) > 2:
                rem = len(cur) - idx
                if rem >= 3:
                    grp3 = cur[idx:idx + 3]; idx += 3; slot_num += 1
                    sid = f"S{extra_idx}_C{col}_fa{slot_num}"
                    qs, qc = prob_fa(grp3[0][1], grp3[1][1], grp3[2][1])
                    sw, cw = f"{sid}_s", f"{sid}_c"
                    outs_cur.append((sw, qs))
                    if col + 1 < 32: next_cols[col + 1].append((cw, qc))
                    ops.append(("fa", sid, [g[0] for g in grp3], sw, cw))
                elif rem >= 2:
                    grp2 = cur[idx:idx + 2]; idx += 2; slot_num += 1
                    sid = f"S{extra_idx}_C{col}_ha{slot_num}"
                    qs, qc = prob_ha(grp2[0][1], grp2[1][1])
                    sw, cw = f"{sid}_s", f"{sid}_c"
                    outs_cur.append((sw, qs))
                    if col + 1 < 32: next_cols[col + 1].append((cw, qc))
                    ops.append(("ha", sid, [g[0] for g in grp2], sw, cw))
                else:
                    break
            outs_cur.extend(cur[idx:])
            next_cols[col].extend(outs_cur)
        cols = next_cols; stages_ops.append(ops); extra_idx += 1

    return {"pp_defs": pp_defs, "stages_ops": stages_ops, "final_cols": cols, "signed": signed, "analytical_bias": analytical_bias}

def eval_mult16x16_batch(tree_spec, a_arr, b_arr):
    N = len(a_arr)
    vals = {"1'b1": np.ones(N, dtype=np.uint8), "1'b0": np.zeros(N, dtype=np.uint8)}
    ab = [(a_arr >> i) & 1 for i in range(16)]
    bb = [(b_arr >> j) & 1 for j in range(16)]
    for wn, i, j, is_inv in tree_spec["pp_defs"]:
        v = (ab[i] & bb[j]).astype(np.uint8)
        if is_inv: v = 1 - v
        vals[wn] = v
    for ops in tree_spec["stages_ops"]:
        for op in ops:
            kind = op[0]
            if kind == "approx_c42":
                _, sid, cname, ins, sw, cw = op
                idx = (vals[ins[0]] << 3) | (vals[ins[1]] << 2) | (vals[ins[2]] << 1) | vals[ins[3]]
                vals[sw] = CELL_S_NP[cname][idx]; vals[cw] = CELL_C_NP[cname][idx]
            elif kind == "fa":
                _, sid, ins, sw, cw = op
                x, y, z = vals[ins[0]], vals[ins[1]], vals[ins[2]]
                vals[sw] = x ^ y ^ z; vals[cw] = (x & y) | (y & z) | (x & z)
            elif kind == "ha":
                _, sid, ins, sw, cw = op
                x, y = vals[ins[0]], vals[ins[1]]
                vals[sw] = x ^ y; vals[cw] = x & y
    cols = tree_spec["final_cols"]
    row_a = np.zeros(N, dtype=np.uint64); row_b = np.zeros(N, dtype=np.uint64)
    for k in range(32):
        if len(cols[k]) >= 1: row_a |= vals[cols[k][0][0]].astype(np.uint64) << k
        if len(cols[k]) >= 2: row_b |= vals[cols[k][1][0]].astype(np.uint64) << k
    prod_u = (row_a + row_b) & np.uint64(0xFFFFFFFF)
    if tree_spec["signed"]:
        prod_u ^= np.uint64(0x80000000)
        return prod_u.astype(np.int32).astype(np.int64)
    return prod_u.astype(np.int64)

def emit_mult16x16_structural_verilog(module_name, tree_spec):
    lines = [
        f"module {module_name} (",
        "    input  wire [15:0] a,",
        "    input  wire [15:0] b,",
        "    output wire [31:0] p",
        ");",
    ]
    for wn, i, j, is_inv in tree_spec["pp_defs"]:
        if is_inv:
            lines.append(f"    wire {wn}; NAND2_X1 u_{wn} (.A1(a[{i}]), .A2(b[{j}]), .ZN({wn}));")
        else:
            lines.append(f"    wire {wn}; AND2_X1 u_{wn} (.A1(a[{i}]), .A2(b[{j}]), .ZN({wn}));")
    for ops in tree_spec["stages_ops"]:
        for op in ops:
            kind = op[0]
            if kind == "approx_c42":
                _, sid, cname, ins, sw, cw = op
                lines.append(f"    wire {sw}, {cw};")
                lines.append(f"    {cname} u_{sid} (.x1({ins[0]}), .x2({ins[1]}), .x3({ins[2]}), .x4({ins[3]}), .s({sw}), .c({cw}));")
            elif kind == "fa":
                _, sid, ins, sw, cw = op
                lines.append(f"    wire {sw}, {cw};")
                lines.append(f"    exact_fa u_{sid} (.a({ins[0]}), .b({ins[1]}), .cin({ins[2]}), .s({sw}), .cout({cw}));")
            elif kind == "ha":
                _, sid, ins, sw, cw = op
                lines.append(f"    wire {sw}, {cw};")
                lines.append(f"    exact_ha u_{sid} (.a({ins[0]}), .b({ins[1]}), .s({sw}), .c({cw}));")
    cols = tree_spec["final_cols"]
    # Exact ripple-carry CPA for deterministic apples-to-apples timing/area/power
    prev_c = "1'b0"
    for k in range(32):
        has_a = len(cols[k]) >= 1
        has_b = len(cols[k]) >= 2
        wa = cols[k][0][0] if has_a else "1'b0"
        wb = cols[k][1][0] if has_b else "1'b0"
        out_p = f"sum_b{k}" if (k == 31 and tree_spec["signed"]) else f"p[{k}]"
        out_w = f"wire sum_b{k}; " if (k == 31 and tree_spec["signed"]) else ""
        if k == 0:
            if has_a and not has_b:
                lines.append(f"    assign {out_p} = {wa};")
            elif has_a and has_b:
                lines.append(f"    wire cpa_c0; HA_X1 u_cpa_0 (.A({wa}), .B({wb}), .CO(cpa_c0), .S({out_p}));")
                prev_c = "cpa_c0"
        elif k < 31:
            if prev_c == "1'b0":
                if has_a and has_b:
                    lines.append(f"    wire cpa_c{k}; HA_X1 u_cpa_{k} (.A({wa}), .B({wb}), .CO(cpa_c{k}), .S({out_p}));")
                    prev_c = f"cpa_c{k}"
                else:
                    lines.append(f"    assign {out_p} = {wa if has_a else wb};")
            else:
                if has_a and has_b:
                    lines.append(f"    wire cpa_c{k}; FA_X1 u_cpa_{k} (.A({wa}), .B({wb}), .CI({prev_c}), .CO(cpa_c{k}), .S({out_p}));")
                    prev_c = f"cpa_c{k}"
                elif has_a:
                    lines.append(f"    wire cpa_c{k}; HA_X1 u_cpa_{k} (.A({wa}), .B({prev_c}), .CO(cpa_c{k}), .S({out_p}));")
                    prev_c = f"cpa_c{k}"
                else:
                    lines.append(f"    assign {out_p} = {prev_c}; prev_c_done_{k}=0;")
                    prev_c = "1'b0"
        else:
            if prev_c != "1'b0" and has_a:
                lines.append(f"    {out_w}HA_X1 u_cpa_31 (.A({wa}), .B({prev_c}), .CO(), .S({out_p}));")
            elif prev_c != "1'b0":
                lines.append(f"    {out_w}assign {out_p} = {prev_c};")
            else:
                lines.append(f"    {out_w}assign {out_p} = {wa};")
            if tree_spec["signed"]:
                lines.append("    INV_X1 u_sgn_inv (.A(sum_b31), .ZN(p[31]));")
    lines.append("endmodule")
    return "\n".join(lines)

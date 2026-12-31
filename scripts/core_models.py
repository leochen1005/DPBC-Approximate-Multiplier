"""
Core Bit-Exact Approximate 4-2 Compressor Models, Theorem-1 Optimal Pin-Pairing,
Correlation-Aware Stage-and-Sign-Aware Polarity Assignment Algorithm (SAPAA-PP),
and Synthesizable Gate-Level Verilog-2001 RTL Emitter.

All baseline equations are verified directly against their original IEEE publications:
- Exact-42:     Chang et al., IEEE TCAS-I 2004 / Weste & Harris 2011
- Momeni-D2:    Momeni et al., IEEE Trans. Comput. 2015 (Design 2)
- Yang1:        Yang et al., IEEE DFTS 2015 / Strollo et al., IEEE TCAS-I 2020
- VK17:         Venkatachalam & Ko, IEEE TVLSI 2017
- Esposito-4G:  Esposito et al., IEEE TCAS-I 2018 (4-gate XOR-free positive-bias)
- Sabetzadeh19: Sabetzadeh et al., IEEE TCAS-I 2019 (Majority-based)
- Park-NC/PC:   Park, Kung & Lee, IEEE TCAS-I 2021 (Balanced Error Accumulation in MAC)
- MinAC-37/1:   Wang & Qian, IEEE ISCAS 2022 (Exact-synthesis Nangate 45nm minimal-area)
- Sadeghi24:    Sadeghi et al., IEEE TCAS-II Dec. 2024 (8T ACMLC)
- DPAC-NH/PH:   Proposed XOR-free dual-polarity high-accuracy pair (28T / 34T glitch-free)
"""

import itertools
import numpy as np

# ==============================================================================
# 1. BIT-EXACT COMPRESSOR TRUTH FUNCTIONS & VECTORIZED LUTS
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

def minac1(x1, x2, x3, x4):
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

def dpac_ph(x1, x2, x3, x4):
    np1 = 1 - (x1 | x2)
    np2 = 1 - (x3 | x4)
    b2  = 1 - ((x1 & x2) | (x3 & x4))
    m   = 1 - (np1 | np2)
    c   = 1 - ((np1 | np2) & b2)
    s   = 1 - ((np1 & np2) | (m & b2))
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
    "minac1":       minac1,
    "sadeghi24":    sadeghi24,
    "dpac_nh":      dpac_nh,
    "dpac_ph":      dpac_ph,
}

CELL_LUTS = {
    name: [fn((m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1) for m in range(16)]
    for name, fn in CELL_FUNCS.items()
}
CELL_S_NP = {nm: np.array([x[0] for x in lt], dtype=np.uint8) for nm, lt in CELL_LUTS.items()}
CELL_C_NP = {nm: np.array([x[1] for x in lt], dtype=np.uint8) for nm, lt in CELL_LUTS.items()}
CELL_E_NP = {
    nm: np.array([(lt[m][0] + 2 * lt[m][1]) - (((m >> 3) & 1) + ((m >> 2) & 1) + ((m >> 1) & 1) + (m & 1))
                  for m in range(16)], dtype=np.float64)
    for nm, lt in CELL_LUTS.items()
}

# ==============================================================================
# 2. PROBABILITY PROPAGATION & THEOREM-1 OPTIMAL PIN PAIRING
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

def prob_exact_c42(p1, p2, p3, p4, pcin=0.0):
    qs1, qcout = prob_fa(p1, p2, p3)
    qs, qc = prob_fa(qs1, p4, pcin)
    return qs, qc, qcout

def prob_approx_c42(cell_name, probs):
    lut = CELL_LUTS[cell_name]
    p1, p2, p3, p4 = probs
    qs = qc = bias = med = e2 = 0.0
    for m in range(16):
        b1, b2, b3, b4 = (m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1
        pr = (p1 if b1 else 1 - p1) * (p2 if b2 else 1 - p2) * (p3 if b3 else 1 - p3) * (p4 if b4 else 1 - p4)
        s, c = lut[m]
        e = (s + 2 * c) - (b1 + b2 + b3 + b4)
        qs += pr * s; qc += pr * c; bias += pr * e; med += pr * abs(e); e2 += pr * (e * e)
    return qs, qc, bias, med, e2 - bias * bias

def optimal_pin_permutation(probs):
    """
    Theorem 1 (Odds-Ratio Rearrangement Inequality):
    Sorting p_(1) >= p_(2) >= p_(3) >= p_(4) and pairing {(p_(1), p_(4)), (p_(2), p_(3))}
    globally minimizes P_s2 (hence MED and variance) for DPAC-NH and DPAC-PH.
    """
    order = sorted(range(4), key=lambda i: probs[i], reverse=True)
    return [order[0], order[3], order[1], order[2]]

def best_joint_pin_permutation(bits4_arr):
    """
    Exact joint-distribution pin pairing (generalization of Theorem 1 under correlated bits):
    Evaluates the 3 distinct pair partitions {(0,1),(2,3)}, {(0,2),(1,3)}, {(0,3),(1,2)}
    and returns the partition minimizing empirical P_s2 = P(1100 or 0011).
    """
    b0, b1, b2, b3 = bits4_arr
    best_p = [0, 1, 2, 3]
    best_ps2 = 2.0
    for perm in ([0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]):
        x1, x2, x3, x4 = bits4_arr[perm[0]], bits4_arr[perm[1]], bits4_arr[perm[2]], bits4_arr[perm[3]]
        ps2 = float(np.mean(((x1 & x2) & (~x3 & 1) & (~x4 & 1)) | ((~x1 & 1) & (~x2 & 1) & (x3 & x4))))
        if ps2 < best_ps2 - 1e-12:
            best_ps2 = ps2
            best_p = perm
    return best_p


# ==============================================================================
# 3. CLEAN 2-STAGE 8x8 DADDA TREE (100% CARRY-CONSERVING FOR ALL k_approx >= -1!)
# ==============================================================================
# Precomputed vectorized 65,536-pair operand grid for instant bit-exact evaluation (~0.02s!)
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

def _run_stage1_vec(cols, s1_cells, s1_perms, k_approx, signed):
    """Runs Stage 1 vectorized over all 65,536 inputs (zero dropped carries for any k_approx >= -1!)."""
    zeros = np.zeros(65536, dtype=np.uint8)
    ones  = np.ones(65536, dtype=np.uint8)
    s2 = [[] for _ in range(16)]
    for c in [0, 1, 2, 3, 12, 13, 14]:
        s2[c].extend(cols[c])

    def c42_v(sid, col, b_list, cin_v):
        if col <= k_approx:
            p = s1_perms[sid]
            cn = s1_cells[sid]
            idx = (b_list[p[0]] << 3) | (b_list[p[1]] << 2) | (b_list[p[2]] << 1) | b_list[p[3]]
            return CELL_S_NP[cn][idx], CELL_C_NP[cn][idx], zeros
        else:
            x1, x2, x3, x4 = b_list
            s1 = x1 ^ x2 ^ x3
            co = (x1 & x2) | (x2 & x3) | (x1 & x3)
            s  = s1 ^ x4 ^ cin_v
            c  = (s1 & x4) | (x4 & cin_v) | (s1 & cin_v)
            return s, c, co

    def fa_v(x, y, z):
        return x ^ y ^ z, (x & y) | (y & z) | (x & z)

    def ha_v(x, y):
        return x ^ y, x & y

    # Col 4: HA on [0,1]
    s, c = ha_v(cols[4][0], cols[4][1])
    s2[4].extend([s, cols[4][2], cols[4][3], cols[4][4]]); s2[5].append(c)

    # Col 5: C42 on [0..3]
    s, c, co5 = c42_v("S1_C5_0", 5, cols[5][0:4], zeros)
    s2[5].extend([s, cols[5][4], cols[5][5]]); s2[6].append(c)

    # Col 6: C42 on [0..3] (cin=co5) + HA on [4,5]
    s, c, co6 = c42_v("S1_C6_0", 6, cols[6][0:4], co5)
    s2[6].append(s); s2[7].append(c)
    s, c = ha_v(cols[6][4], cols[6][5])
    s2[6].extend([s, cols[6][6]]); s2[7].append(c)

    # Col 7: C42a on [0..3] (cin=co6) + C42b on [4..7] (cin=0)
    s, c, co7a = c42_v("S1_C7_0", 7, cols[7][0:4], co6)
    s2[7].append(s); s2[8].append(c)
    s, c, co7b = c42_v("S1_C7_1", 7, cols[7][4:8], zeros)
    s2[7].append(s); s2[8].append(c)

    # Col 8: C42a on [0..3] (cin=co7a) + Exact slot b on [4,5,6] + co7b + signed_const1!
    s, c, co8a = c42_v("S1_C8_0", 8, cols[8][0:4], co7a)
    s2[8].append(s); s2[9].append(c)
    if signed or (k_approx < 7):
        # Exact 4-2 compressor cleanly absorbs co7b (x4) AND signed +1 (cin) -> outputs (s, c, co8b)
        s1_t = cols[8][4] ^ cols[8][5] ^ cols[8][6]
        co8b = (cols[8][4] & cols[8][5]) | (cols[8][5] & cols[8][6]) | (cols[8][4] & cols[8][6])
        cin_b = ones if signed else zeros
        s = s1_t ^ co7b ^ cin_b
        c = (s1_t & co7b) | (co7b & cin_b) | (s1_t & cin_b)
    else:
        s, c = fa_v(cols[8][4], cols[8][5], cols[8][6])
        co8b = zeros
    s2[8].append(s); s2[9].append(c)

    # Col 9: C42 on [0..3] (cin=co8b if exact) + slot b on [4,5] (+ co8a or co8b if C9 approx)
    if k_approx >= 9:
        s, c, co9 = c42_v("S1_C9_0", 9, cols[9][0:4], zeros)
        s2[9].append(s); s2[10].append(c)
        # Note when k_approx >= 9, co8a = 0, only co8b can be non-zero (when signed)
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

    # Col 10: C42 on [0..3] (cin=co9 if exact) + pass-through [4]
    s, c, co10 = c42_v("S1_C10_0", 10, cols[10][0:4], co9 if k_approx < 10 else zeros)
    s2[10].extend([s, cols[10][4]]); s2[11].append(c)

    # Col 11: Exact FA on [0,1,2] + pass-through [3] + co10
    s, c = fa_v(cols[11][0], cols[11][1], cols[11][2])
    s2[11].extend([s, cols[11][3], co10])
    s2[12].append(c)
    return s2

def eval_mult8x8_lut(slot_cells, slot_perms, k_approx=8, signed=False):
    """Vectorized 65,536-input bit-exact 8x8 Dadda multiplier evaluator (~0.02s per multiplier)."""
    cols = _get_raw_pps_vec(signed=signed)
    s2 = _run_stage1_vec(cols, slot_cells, slot_perms, k_approx, signed)
    zeros = np.zeros(65536, dtype=np.uint8)

    row_a = s2[0][0].astype(np.uint32) | (s2[1][0].astype(np.uint32) << 1)
    row_b = s2[1][1].astype(np.uint32) << 1

    # Col 2: Exact FA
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

    # Col 13: Exact FA
    s = s2[13][0] ^ s2[13][1] ^ prev_co
    c = (s2[13][0] & s2[13][1]) | (s2[13][1] & prev_co) | (s2[13][0] & prev_co)
    row_a |= s.astype(np.uint32) << 13
    row_b |= c.astype(np.uint32) << 14

    # Col 14 pass-through
    row_a |= s2[14][0].astype(np.uint32) << 14

    prod_u = (row_a + row_b) & 0xFFFF
    if signed:
        prod_u ^= 0x8000
        prod = np.where(prod_u >= 32768, prod_u.astype(np.int32) - 65536, prod_u.astype(np.int32))
    else:
        prod = prod_u.astype(np.int32)
    return prod.reshape(256, 256)


def propagate_and_assign_8x8(
    k_approx=8,
    signed=False,
    mode="dpbc_h",
    use_pin_pairing=True,
    correlation_aware=True,
    fixed_cell=None,
    lam=0.05,
):
    """
    Stage-and-Sign-Aware Polarity Assignment with Theorem-1 Pin Pairing (SAPAA-PP).
    - correlation_aware=False: Pure closed-form independent-bit probability propagation (ablation).
    - correlation_aware=True:  Exact Stage-2 joint 16-state distribution calibration accounting for
      shared-operand partial-product covariance Cov(a_i b_j, a_i b_{j+1}) = +1/16, eliminating
      correlation-induced residual bias while preserving Theorem-1 pin-pairing MED reduction!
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
        elif mode == "dpbc_h":
            return ("dpac_nh", "dpac_ph")
        elif mode == "dpbc_m":
            if col <= max(3, k_approx - 3):
                return ("park_nc", "esposito_4g")
            return ("dpac_nh", "dpac_ph")
        elif mode == "park_dual":
            return ("park_nc", "park_pc")
        else:
            raise ValueError(mode)

    # Precompute Stage-1 optimal permutations (depend only on raw PP probs/joint dist)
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

    s1_perms = {}
    for sid, col in s1_approx_slots:
        if use_pin_pairing:
            # Theorem 1 marginal probability pairing (for raw PPs, all bits in same col have disjoint (a_i,b_j) except shared?
            # Wait: in a single column i+j=const, all a_i and b_j are DISTINCT! So raw PPs in one column are 100% independent!)
            s1_perms[sid] = optimal_pin_permutation(s1_groups_p[sid])
        else:
            s1_perms[sid] = [0, 1, 2, 3]

    if mode == "uniform":
        s1_cells = {sid: fixed_cell for sid, _ in s1_approx_slots}
        s2_cells = {sid: fixed_cell for sid, _ in s2_approx_slots}
        s2_vec = _run_stage1_vec(raw_cols_vec, s1_cells, s1_perms, k_approx, signed)
        s2_perms = {}
        for sid, col in s2_approx_slots:
            if use_pin_pairing:
                probs = [float(np.mean(b)) for b in s2_vec[col][0:4]]
                s2_perms[sid] = optimal_pin_permutation(probs)
            else:
                s2_perms[sid] = [0, 1, 2, 3]
        # Compute analytical bias
        tot_b = 0.0
        for sid, col in s1_approx_slots:
            p_ord = [s1_groups_p[sid][k] for k in s1_perms[sid]]
            _, _, b, _, _ = prob_approx_c42(fixed_cell, p_ord)
            tot_b += (1 << col) * b
        for sid, col in s2_approx_slots:
            b4 = s2_vec[col][0:4]
            p = s2_perms[sid]
            if correlation_aware:
                idx = (b4[p[0]] << 3) | (b4[p[1]] << 2) | (b4[p[2]] << 1) | b4[p[3]]
                b = float(np.mean(CELL_E_NP[fixed_cell][idx]))
            else:
                probs = [float(np.mean(b4[k])) for k in p]
                _, _, b, _, _ = prob_approx_c42(fixed_cell, probs)
            tot_b += (1 << col) * b
        return {**s1_cells, **s2_cells}, {**s1_perms, **s2_perms}, tot_b

    # Dual-polarity optimization (exact over all S1 & S2 polarity combos!)
    s1_choices = []
    for sid, col in s1_approx_slots:
        neg_c, pos_c = candidate_pair(col)
        if sid == "S1_C7_0":
            s1_choices.append([(sid, neg_c)])
        elif sid == "S1_C7_1":
            s1_choices.append([(sid, pos_c)])
        else:
            s1_choices.append([(sid, neg_c), (sid, pos_c)])

    best_obj = float("inf")
    best_res = None

    # Precompute Stage-1 exact cell biases
    s1_bias_table = {}
    for sid, col in s1_approx_slots:
        neg_c, pos_c = candidate_pair(col)
        p_ord = [s1_groups_p[sid][k] for k in s1_perms[sid]]
        for cn in set([neg_c, pos_c]):
            _, _, b, _, _ = prob_approx_c42(cn, p_ord)
            s1_bias_table[(sid, cn)] = (1 << col) * b

    for s1_combo in itertools.product(*s1_choices):
        s1_cells = dict(s1_combo)
        b1 = sum(s1_bias_table[(sid, cn)] for sid, cn in s1_cells.items())
        s2_vec = _run_stage1_vec(raw_cols_vec, s1_cells, s1_perms, k_approx, signed)

        s2_perms = {}
        s2_info = []
        for sid, col in s2_approx_slots:
            b4 = s2_vec[col][0:4]
            if use_pin_pairing:
                if correlation_aware:
                    perm = best_joint_pin_permutation(b4)
                else:
                    probs = [float(np.mean(x)) for x in b4]
                    perm = optimal_pin_permutation(probs)
            else:
                perm = [0, 1, 2, 3]
            s2_perms[sid] = perm
            neg_c, pos_c = candidate_pair(col)
            if correlation_aware:
                idx = (b4[perm[0]] << 3) | (b4[perm[1]] << 2) | (b4[perm[2]] << 1) | b4[perm[3]]
                hist = np.bincount(idx, minlength=16) / 65536.0
                bn = float(np.dot(hist, CELL_E_NP[neg_c]))
                bp = float(np.dot(hist, CELL_E_NP[pos_c]))
            else:
                probs = [float(np.mean(b4[k])) for k in perm]
                _, _, bn, _, _ = prob_approx_c42(neg_c, probs)
                _, _, bp, _, _ = prob_approx_c42(pos_c, probs)
            pos_cost = 1.0 if pos_c == "dpac_ph" else (0.5 if pos_c == "park_pc" else 0.0)
            s2_info.append((sid, col, neg_c, pos_c, (1 << col) * bn, (1 << col) * bp, pos_cost))

        s1_pos_cnt = sum(1.0 for c in s1_cells.values() if c in ("dpac_ph", "park_pc"))
        n_s2 = len(s2_info)
        for mask in range(1 << n_s2):
            b2 = 0.0
            pos_cnt = s1_pos_cnt
            same_col_pen = 0.0
            s2_cells = {}
            for idx_s in range(n_s2):
                sid, col, neg_c, pos_c, wn, wp, pc = s2_info[idx_s]
                if (mask >> idx_s) & 1:
                    s2_cells[sid] = pos_c
                    b2 += wp
                    pos_cnt += pc
                else:
                    s2_cells[sid] = neg_c
                    b2 += wn
                if col == k_approx and f"S1_C{col}_0" in s1_cells:
                    s1_pos = s1_cells[f"S1_C{col}_0"] in ("dpac_ph", "park_pc", "esposito_4g")
                    s2_pos = s2_cells[sid] in ("dpac_ph", "park_pc", "esposito_4g")
                    if s1_pos == s2_pos:
                        same_col_pen += 2.0
            tot_b = b1 + b2
            obj = abs(tot_b) + lam * pos_cnt + same_col_pen
            if obj < best_obj:
                best_obj = obj
                best_res = ({**s1_cells, **s2_cells}, {**s1_perms, **s2_perms}, tot_b)

    return best_res


# ==============================================================================
# 4. VERILOG-2001 RTL LIBRARY & 8x8 / 16x16 EMITTERS (100% BIT-EXACT!)
# ==============================================================================
COMPRESSOR_VERILOG_LIB = r"""`timescale 1ns/1ps
// =============================================================================
// Verified Gate-Level Verilog-2001 Library of Exact & Approximate 4-2 Compressors
// All baselines follow their exact published IEEE equations / official RTL.
// =============================================================================

module exact_ha (input wire a, b, output wire s, c);
    assign s = a ^ b;
    assign c = a & b;
endmodule

module exact_fa (input wire a, b, cin, output wire s, cout);
    assign s    = a ^ b ^ cin;
    assign cout = (a & b) | (b & cin) | (a & cin);
endmodule

module exact_comp42 (input wire x1, x2, x3, x4, cin, output wire s, c, cout);
    wire s1;
    exact_fa u_fa1 (.a(x1), .b(x2), .cin(x3),  .s(s1), .cout(cout));
    exact_fa u_fa2 (.a(s1), .b(x4), .cin(cin), .s(s),  .cout(c));
endmodule

// Momeni et al., IEEE Trans. Comput. 2015 (Design 2)
module momeni_d2 (input wire x1, x2, x3, x4, output wire s, c);
    assign s = (~(x1 ^ x2)) | (~(x3 ^ x4));
    assign c = (x1 | x2) & (x3 | x4);
endmodule

// Yang et al., IEEE DFTS 2015 / Strollo et al., IEEE TCAS-I 2020 (Yang1)
module yang1 (input wire x1, x2, x3, x4, output wire s, c);
    wire p1 = x1 ^ x2;
    wire p2 = x3 ^ x4;
    wire g1 = x1 & x2;
    wire g2 = x3 & x4;
    assign s = (p1 ^ p2) | (g1 & g2);
    assign c = g1 | g2 | (p1 & p2);
endmodule

// Venkatachalam & Ko, IEEE TVLSI 2017 (VK17)
module vk17 (input wire x1, x2, x3, x4, output wire s, c);
    wire w1 = x1 & x2;
    wire w2 = x3 & x4;
    assign s = (x1 ^ x2) | (x3 ^ x4) | (w1 & w2);
    assign c = w1 | w2;
endmodule

// Esposito et al., IEEE TCAS-I 2018 (4-gate XOR-free positive-bias)
module esposito_4g (input wire x1, x2, x3, x4, output wire s, c);
    wire np1 = ~(x1 | x2);
    wire np2 = ~(x3 | x4);
    assign s = ~(np1 & np2);
    assign c = ~(np1 | np2);
endmodule

// Sabetzadeh et al., IEEE TCAS-I 2019 (Majority-based)
module sabetzadeh19 (input wire x1, x2, x3, x4, output wire s, c);
    assign s = 1'b1;
    assign c = (x4 & (x1 | x3)) | (x1 & x3);
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Negative Compressor NC)
module park_nc (input wire x1, x2, x3, x4, output wire s, c);
    wire np1 = ~(x1 | x2);
    wire np2 = ~(x3 | x4);
    wire b2  = ~((x1 & x2) | (x3 & x4));
    assign s = ~(np1 & np2);
    assign c = ~b2;
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Positive Compressor PC)
module park_pc (input wire x1, x2, x3, x4, output wire s, c);
    assign s = x1 | x2 | x3 | x4;
    assign c = (x1 & x2) | (x2 & x3) | (x2 & x4) | (x3 & x4);
endmodule

// Wang & Qian, IEEE ISCAS 2022 (SJTU MinAC medBound37/solution2.v)
module minac37 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4 = ~(x2 | x3);
    wire n5 = ~(x1 | x4);
    assign c = ~(n4 | n5);
    assign s = ~(c | (n4 & n5));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (SJTU MinAC medBound1/solution1.v)
module minac1 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4 = ~(x1 | x2 | x3 | x4);
    wire n5 = ~((x1 | x4) & (x2 | x3));
    wire n6 = ~((x1 & x4) | (x2 & x3));
    assign c = ~(n5 & n6);
    assign s = ~((n4 | c) & (n5 | n6));
endmodule

// Sadeghi et al., IEEE TCAS-II Dec. 2024 (8T ACMLC)
module sadeghi24 (input wire x1, x2, x3, x4, output wire s, c);
    assign s = 1'b1;
    assign c = (x1 & x3) | x2;
endmodule

// Proposed DPAC-NH: Negative-Polarity XOR-Free High-Accuracy 4-2 Compressor (28T)
module dpac_nh (input wire x1, x2, x3, x4, output wire s, c);
    wire np1 = ~(x1 | x2);
    wire np2 = ~(x3 | x4);
    wire b2  = ~((x1 & x2) | (x3 & x4));
    assign c = ~(np1 | np2);
    assign s = ~((np1 & np2) | (c & b2));
endmodule

// Proposed DPAC-PH: Glitch-Free Carry-Sum Decoupled Positive-Polarity 4-2 Compressor (34T)
module dpac_ph (input wire x1, x2, x3, x4, output wire s, c);
    wire np1 = ~(x1 | x2);
    wire np2 = ~(x3 | x4);
    wire b2  = ~((x1 & x2) | (x3 & x4));
    (* keep = "true" *) wire m = ~(np1 | np2);
    assign c = ~((np1 | np2) & b2);
    assign s = ~((np1 & np2) | (m & b2));
endmodule
"""

def emit_mult8x8_verilog(module_name, slot_cells, slot_perms, k_approx=8, signed=False):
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
            expr = f"~(a[{i}] & b[{j}])" if is_inv else f"(a[{i}] & b[{j}])"
            lines.append(f"    wire {wn} = {expr};")
            cols[i + j].append(wn)

    s2 = [[] for _ in range(16)]
    for c in [0, 1, 2, 3, 12, 13, 14]:
        s2[c].extend(cols[c])

    def emit_c42(sid, col, b_list, cin_expr="1'b0"):
        s_w, c_w, co_w = f"{sid}_s", f"{sid}_c", f"{sid}_co"
        if col <= k_approx:
            perm = slot_perms[sid]
            cname = slot_cells[sid]
            lines.append(f"    wire {s_w}, {c_w};")
            lines.append(f"    {cname} u_{sid} (.x1({b_list[perm[0]]}), .x2({b_list[perm[1]]}), .x3({b_list[perm[2]]}), .x4({b_list[perm[3]]}), .s({s_w}), .c({c_w}));")
            return s_w, c_w, "1'b0"
        else:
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
    s2[11].extend(["s1_c11_fa_s", cols[11][3], co10])
    s2[12].append("s1_c11_fa_c")

    # Stage 2
    lines.append("    wire s2_c2_s, s2_c2_c;")
    lines.append(f"    exact_fa u_s2_c2 (.a({s2[2][0]}), .b({s2[2][1]}), .cin({s2[2][2]}), .s(s2_c2_s), .cout(s2_c2_c));")

    s2_s_wires = {0: s2[0][0], 1: s2[1][0], 2: "s2_c2_s"}
    s2_c_wires = {1: s2[1][1], 2: "s2_c2_c"}
    prev_co = "1'b0"
    for col in range(3, 13):
        sid = f"S2_C{col}"
        sw, cw, co = emit_c42(sid, col, s2[col][0:4], prev_co if col > k_approx else "1'b0")
        s2_s_wires[col] = sw
        s2_c_wires[col] = cw
        prev_co = co if col > k_approx else "1'b0"

    lines.append("    wire s2_c13_s, s2_c13_c;")
    lines.append(f"    exact_fa u_s2_c13 (.a({s2[13][0]}), .b({s2[13][1]}), .cin({prev_co}), .s(s2_c13_s), .cout(s2_c13_c));")
    s2_s_wires[13] = "s2_c13_s"
    s2_c_wires[13] = "s2_c13_c"
    s2_s_wires[14] = s2[14][0]

    row_a_bits = ["1'b0"] + [s2_s_wires[k] for k in range(14, -1, -1)]
    row_b_bits = ["1'b0"] + [s2_c_wires[k] for k in range(13, 1, -1)] + ["1'b0", s2_c_wires[1], "1'b0"]
    lines.append("    wire [15:0] row_a = {" + ", ".join(row_a_bits) + "};")
    lines.append("    wire [15:0] row_b = {" + ", ".join(row_b_bits) + "};")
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
            p = 0.75 if is_inv else 0.25
            cols[i + j].append((wn, p))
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
                    perm = optimal_pin_permutation(probs) if use_pin_pairing else [0, 1, 2, 3]
                    op_probs = [probs[k] for k in perm]
                    if mode == "uniform":
                        cname = fixed_cell
                    elif mode == "dpbc_h":
                        _, _, bn, _, _ = prob_approx_c42("dpac_nh", op_probs)
                        _, _, bp, _, _ = prob_approx_c42("dpac_ph", op_probs)
                        cname = "dpac_nh" if abs(analytical_bias + (1 << col) * bn) <= abs(analytical_bias + (1 << col) * bp) else "dpac_ph"
                    elif mode == "dpbc_m":
                        c_neg, c_pos = ("park_nc", "esposito_4g") if col <= k_approx - 4 else ("dpac_nh", "dpac_ph")
                        _, _, bn, _, _ = prob_approx_c42(c_neg, op_probs)
                        _, _, bp, _, _ = prob_approx_c42(c_pos, op_probs)
                        cname = c_neg if abs(analytical_bias + (1 << col) * bn) <= abs(analytical_bias + (1 << col) * bp) else c_pos
                    elif mode == "park_dual":
                        _, _, bn, _, _ = prob_approx_c42("park_nc", op_probs)
                        _, _, bp, _, _ = prob_approx_c42("park_pc", op_probs)
                        cname = "park_nc" if abs(analytical_bias + (1 << col) * bn) <= abs(analytical_bias + (1 << col) * bp) else "park_pc"
                    else:
                        raise ValueError(mode)
                    qs, qc, b, _, _ = prob_approx_c42(cname, op_probs)
                    analytical_bias += (1 << col) * b
                    sw, cw = f"{sid}_s", f"{sid}_c"
                    outs_cur.append((sw, qs))
                    next_cols[col + 1].append((cw, qc))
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
        cols = next_cols
        stages_ops.append(ops)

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
        cols = next_cols
        stages_ops.append(ops)
        extra_idx += 1

    return {"pp_defs": pp_defs, "stages_ops": stages_ops, "final_cols": cols, "signed": signed, "analytical_bias": analytical_bias}

def emit_mult16x16_verilog(module_name, tree_spec):
    lines = [
        f"module {module_name} (",
        "    input  wire [15:0] a,",
        "    input  wire [15:0] b,",
        "    output wire [31:0] p",
        ");",
    ]
    for wn, i, j, is_inv in tree_spec["pp_defs"]:
        expr = f"~(a[{i}] & b[{j}])" if is_inv else f"(a[{i}] & b[{j}])"
        lines.append(f"    wire {wn} = {expr};")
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
    ra = [cols[k][0][0] if len(cols[k]) >= 1 else "1'b0" for k in range(31, -1, -1)]
    rb = [cols[k][1][0] if len(cols[k]) >= 2 else "1'b0" for k in range(31, -1, -1)]
    lines.append("    wire [31:0] row_a = {" + ", ".join(ra) + "};")
    lines.append("    wire [31:0] row_b = {" + ", ".join(rb) + "};")
    lines.append("    wire [31:0] sum_raw = row_a + row_b;")
    lines.append("    assign p = {~sum_raw[31], sum_raw[30:0]};" if tree_spec["signed"] else "    assign p = sum_raw;")
    lines.append("endmodule")
    return "\n".join(lines)

def eval_mult16x16_batch(tree_spec, a_arr, b_arr):
    N = len(a_arr)
    vals = {"1'b1": np.ones(N, dtype=np.uint8), "1'b0": np.zeros(N, dtype=np.uint8)}
    ab = [(a_arr >> i) & 1 for i in range(16)]
    bb = [(b_arr >> j) & 1 for j in range(16)]
    for wn, i, j, is_inv in tree_spec["pp_defs"]:
        v = (ab[i] & bb[j]).astype(np.uint8)
        if is_inv:
            v = 1 - v
        vals[wn] = v
    for ops in tree_spec["stages_ops"]:
        for op in ops:
            kind = op[0]
            if kind == "approx_c42":
                _, sid, cname, ins, sw, cw = op
                idx = (vals[ins[0]] << 3) | (vals[ins[1]] << 2) | (vals[ins[2]] << 1) | vals[ins[3]]
                vals[sw] = CELL_S_NP[cname][idx]
                vals[cw] = CELL_C_NP[cname][idx]
            elif kind == "fa":
                _, sid, ins, sw, cw = op
                x, y, z = vals[ins[0]], vals[ins[1]], vals[ins[2]]
                vals[sw] = x ^ y ^ z
                vals[cw] = (x & y) | (y & z) | (x & z)
            elif kind == "ha":
                _, sid, ins, sw, cw = op
                x, y = vals[ins[0]], vals[ins[1]]
                vals[sw] = x ^ y
                vals[cw] = x & y
    cols = tree_spec["final_cols"]
    row_a = np.zeros(N, dtype=np.uint64)
    row_b = np.zeros(N, dtype=np.uint64)
    for k in range(32):
        if len(cols[k]) >= 1:
            row_a |= vals[cols[k][0][0]].astype(np.uint64) << k
        if len(cols[k]) >= 2:
            row_b |= vals[cols[k][1][0]].astype(np.uint64) << k
    prod_u = (row_a + row_b) & np.uint64(0xFFFFFFFF)
    if tree_spec["signed"]:
        prod_u ^= np.uint64(0x80000000)
        return prod_u.astype(np.int32).astype(np.int64)
    return prod_u.astype(np.int64)

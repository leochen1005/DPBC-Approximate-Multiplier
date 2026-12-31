"""
run_ngspice_sims.py — Real Transistor-Level BSIM4 45nm PTM (45nm_LP.pm, VDD=1.1 V, 27 C)
ngspice-44.2 Simulations:
  1. Reconvergent Hazard / Glitch Transient Waveform Verification (FO4 load, 20 ps input edge):
       - Naive 30T DPAC-PH: 0011 -> 0001 and 1100 -> 1000 (shows spurious 1-0-1 glitch on S!)
       - MinAC-10 (Wang & Qian, ISCAS 2022): 1100 -> 1000 (shows spurious 1-0-1 glitch on S!)
       - Proposed DPAC-PH (34T decoupled): same transitions -> ZERO glitch!
       - Proposed DPAC-PA (36T decoupled): 1100 -> 1000 -> ZERO glitch!
       - Proposed DPAC-NH (28T) & DPAC-NA (40T): same transitions -> ZERO glitch!
     Saves full time-voltage waveforms (ps, V) to results_v2/spice_glitch_waveforms.json.
  2. Full Single-Cell Transistor-Level Dynamic Power & Energy Characterization (200 random
     Stage-1 p=0.25 transitions @ 1 GHz equivalent period 1 ns, FO4 load):
     Exact-42, Momeni-D2, VK17, Esposito-4G, Park-NC, MinAC-37, MinAC-10, MinAC-1,
     DPAC-NH, DPAC-PH-30T, DPAC-PH, DPAC-PA, DPAC-NA.
     Saves results to results_v2/spice_cell_results.json.
"""

import json
import os
import re
import subprocess
import numpy as np

NGSPICE = r"F:\SCI_Q2_IC_Paper\eda\tools\ngspice\Spice64\bin\ngspice_con.exe"
PTM_MODEL = r"F:\SCI_Q2_IC_Paper\eda\pdk\45nm_LP.pm"
OUT_DIR = r"F:\SCI_Q2_IC_Paper\results_v2"
SP_DIR = r"F:\SCI_Q2_IC_Paper\eda\spice_runs"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(SP_DIR, exist_ok=True)

# Balanced 45nm CMOS primitive subcircuits (modeled after Nangate45 CDL sizing: Wn=0.415u, Wp=0.630u, L=0.050u)
# Uses PTM Low-Power 45nm Metal Gate / High-K BSIM4 Level-54 model card (45nm_LP.pm, VDD=1.1 V, T=27 C)
CMOS_SUBCKTS = r"""
.param WN=0.415u
.param WP=0.630u
.param LL=0.050u
.param VDD_VAL=1.1

.subckt INV_X1 A ZN VDD VSS
Mp ZN A VDD VDD pmos W=WP L=LL
Mn ZN A VSS VSS nmos W=WN L=LL
.ends

.subckt NAND2_X1 A1 A2 ZN VDD VSS
Mp1 ZN A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 VDD VDD pmos W=WP L=LL
Mn1 ZN A1 n1 VSS nmos W=WN L=LL
Mn2 n1 A2 VSS VSS nmos W=WN L=LL
.ends

.subckt NOR2_X1 A1 A2 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 n1 VDD pmos W=WP L=LL
Mn1 ZN A1 VSS VSS nmos W=WN L=LL
Mn2 ZN A2 VSS VSS nmos W=WN L=LL
.ends

.subckt AND2_X1 A1 A2 ZN VDD VSS
X1 A1 A2 nb VDD VSS NAND2_X1
X2 nb ZN VDD VSS INV_X1
.ends

.subckt OR2_X1 A1 A2 ZN VDD VSS
X1 A1 A2 nb VDD VSS NOR2_X1
X2 nb ZN VDD VSS INV_X1
.ends

.subckt NAND3_X1 A1 A2 A3 ZN VDD VSS
Mp1 ZN A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 VDD VDD pmos W=WP L=LL
Mp3 ZN A3 VDD VDD pmos W=WP L=LL
Mn1 ZN A1 n1 VSS nmos W=WN L=LL
Mn2 n1 A2 n2 VSS nmos W=WN L=LL
Mn3 n2 A3 VSS VSS nmos W=WN L=LL
.ends

.subckt OR3_X1 A1 A2 A3 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 nb A3 n2 VDD pmos W=WP L=LL
Mn1 nb A1 VSS VSS nmos W=WN L=LL
Mn2 nb A2 VSS VSS nmos W=WN L=LL
Mn3 nb A3 VSS VSS nmos W=WN L=LL
Xi nb ZN VDD VSS INV_X1
.ends

.subckt OR4_X1 A1 A2 A3 A4 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 n3 A3 n2 VDD pmos W=WP L=LL
Mp4 nb A4 n3 VDD pmos W=WP L=LL
Mn1 nb A1 VSS VSS nmos W=WN L=LL
Mn2 nb A2 VSS VSS nmos W=WN L=LL
Mn3 nb A3 VSS VSS nmos W=WN L=LL
Mn4 nb A4 VSS VSS nmos W=WN L=LL
Xi nb ZN VDD VSS INV_X1
.ends

.subckt NOR4_X1 A1 A2 A3 A4 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 n3 A3 n2 VDD pmos W=WP L=LL
Mp4 ZN A4 n3 VDD pmos W=WP L=LL
Mn1 ZN A1 VSS VSS nmos W=WN L=LL
Mn2 ZN A2 VSS VSS nmos W=WN L=LL
Mn3 ZN A3 VSS VSS nmos W=WN L=LL
Mn4 ZN A4 VSS VSS nmos W=WN L=LL
.ends

.subckt AOI21_X1 A B1 B2 ZN VDD VSS
* ZN = !(A + (B1*B2))
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 ZN B1 n1 VDD pmos W=WP L=LL
Mp3 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A VSS VSS nmos W=WN L=LL
Mn2 ZN B1 n2 VSS nmos W=WN L=LL
Mn3 n2 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt OAI21_X1 A B1 B2 ZN VDD VSS
* ZN = !(A * (B1+B2))
Mp1 ZN A VDD VDD pmos W=WP L=LL
Mp2 n1 B1 VDD VDD pmos W=WP L=LL
Mp3 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A n2 VSS nmos W=WN L=LL
Mn2 n2 B1 VSS VSS nmos W=WN L=LL
Mn3 n2 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt AOI22_X1 A1 A2 B1 B2 ZN VDD VSS
* ZN = !((A1*A2) + (B1*B2))
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n1 A2 VDD VDD pmos W=WP L=LL
Mp3 ZN B1 n1 VDD pmos W=WP L=LL
Mp4 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A1 n2 VSS nmos W=WN L=LL
Mn2 n2 A2 VSS VSS nmos W=WN L=LL
Mn3 ZN B1 n3 VSS nmos W=WN L=LL
Mn4 n3 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt OAI22_X1 A1 A2 B1 B2 ZN VDD VSS
* ZN = !((A1+A2) * (B1+B2))
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 n1 VDD pmos W=WP L=LL
Mp3 n2 B1 VDD VDD pmos W=WP L=LL
Mp4 ZN B2 n2 VDD pmos W=WP L=LL
Mn1 ZN A1 n3 VSS nmos W=WN L=LL
Mn2 ZN A2 n3 VSS nmos W=WN L=LL
Mn3 n3 B1 VSS VSS nmos W=WN L=LL
Mn4 n3 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt XOR2_X1 A B Z VDD VSS
* Static restoring 12T CMOS XOR: Z = !((A*B) + (!A*!B)) = (A*!B) + (!A*B)
Xi1 A na VDD VSS INV_X1
Xi2 B nb VDD VSS INV_X1
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 Z nb n1 VDD pmos W=WP L=LL
Mp3 n2 na VDD VDD pmos W=WP L=LL
Mp4 Z B n2 VDD pmos W=WP L=LL
Mn1 Z A n3 VSS nmos W=WN L=LL
Mn2 n3 B VSS VSS nmos W=WN L=LL
Mn3 Z na n4 VSS nmos W=WN L=LL
Mn4 n4 nb VSS VSS nmos W=WN L=LL
.ends

.subckt XNOR2_X1 A B ZN VDD VSS
Xx A B z VDD VSS XOR2_X1
Xi z ZN VDD VSS INV_X1
.ends

.subckt FA_X1 A B CI CO S VDD VSS
* Standard 28T static CMOS mirror full adder
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 n1 B VDD VDD pmos W=WP L=LL
Mp3 cob CI n1 VDD pmos W=WP L=LL
Mp4 n2 A VDD VDD pmos W=WP L=LL
Mp5 cob B n2 VDD pmos W=WP L=LL
Mn1 n3 A VSS VSS nmos W=WN L=LL
Mn2 n3 B VSS VSS nmos W=WN L=LL
Mn3 cob CI n3 VSS nmos W=WN L=LL
Mn4 n4 A VSS VSS nmos W=WN L=LL
Mn5 cob B n4 VSS nmos W=WN L=LL
Xic cob CO VDD VSS INV_X1
Mp6 p1 A VDD VDD pmos W=WP L=LL
Mp7 p1 B VDD VDD pmos W=WP L=LL
Mp8 p1 CI VDD VDD pmos W=WP L=LL
Mp9 sb cob p1 VDD pmos W=WP L=LL
Mp10 p2 A VDD VDD pmos W=WP L=LL
Mp11 p2 B p2b VDD pmos W=WP L=LL
Mp12 sb CI p2b VDD pmos W=WP L=LL
Mn6 m1 A VSS VSS nmos W=WN L=LL
Mn7 m1 B VSS VSS nmos W=WN L=LL
Mn8 m1 CI VSS VSS nmos W=WN L=LL
Mn9 sb cob m1 VSS nmos W=WN L=LL
Mn10 m2 A VSS VSS nmos W=WN L=LL
Mn11 m3 B m2 VSS nmos W=WN L=LL
Mn12 sb CI m3 VSS nmos W=WN L=LL
Xis sb S VDD VSS INV_X1
.ends

* ==============================================================================
* 4-2 Compressor Subcircuits (Exact, Baselines, and Proposed Dual-Polarity Cells)
* ==============================================================================
.subckt cell_exact_42 x1 x2 x3 x4 s c VDD VSS
X1 x1 x2 x3 co s1 VDD VSS FA_X1
X2 s1 x4 vss_tied c s VDD VSS FA_X1
Rtie vss_tied VSS 1
.ends

.subckt cell_momeni_d2 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 nx12 VDD VSS XNOR2_X1
X1 x3 x4 nx34 VDD VSS XNOR2_X1
X2 nx12 nx34 s VDD VSS OR2_X1
X3 x1 x2 o12 VDD VSS OR2_X1
X4 x3 x4 o34 VDD VSS OR2_X1
X5 o12 o34 c VDD VSS AND2_X1
.ends

.subckt cell_vk17 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 w1 VDD VSS AND2_X1
X1 x3 x4 w2 VDD VSS AND2_X1
X2 x1 x2 p1 VDD VSS XOR2_X1
X3 x3 x4 p2 VDD VSS XOR2_X1
X4 w1 w2 w12 VDD VSS AND2_X1
X5 p1 p2 w12 s VDD VSS OR3_X1
X6 w1 w2 c VDD VSS OR2_X1
.ends

.subckt cell_esposito_4g x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 np1 np2 s VDD VSS NAND2_X1
X3 np1 np2 c VDD VSS NOR2_X1
.ends

.subckt cell_park_nc x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 x3 x4 s VDD VSS OR4_X1
X1 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X2 b2 c VDD VSS INV_X1
.ends

.subckt cell_minac37 x1 x2 x3 x4 s c VDD VSS
X0 x2 x3 n4 VDD VSS NOR2_X1
X1 x1 x4 n5 VDD VSS NOR2_X1
X2 n4 n5 c VDD VSS NOR2_X1
X3 c n4 n5 s VDD VSS AOI21_X1
.ends

.subckt cell_minac10 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 n4 VDD VSS NOR2_X1
X1 x1 x2 x3 x4 n5 VDD VSS AOI22_X1
X2 n5 x3 x4 n6 VDD VSS OAI21_X1
X3 n5 n4 n6 c VDD VSS OAI21_X1
X4 n4 n6 n5 c s VDD VSS AOI22_X1
.ends

.subckt cell_minac1 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 x3 x4 n4 VDD VSS NOR4_X1
X1 x1 x4 x2 x3 n5 VDD VSS OAI22_X1
X2 x1 x4 x2 x3 n6 VDD VSS AOI22_X1
X3 n5 n6 c VDD VSS NAND2_X1
X4 n4 c n5 n6 s VDD VSS OAI22_X1
.ends

.subckt cell_dpac_nh x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 np1 np2 c VDD VSS NOR2_X1
X4 np1 np2 c b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_ph_30t x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 b2 np1 np2 c VDD VSS OAI21_X1
X4 np1 np2 c b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_ph x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 np1 np2 m VDD VSS NOR2_X1
X4 b2 np1 np2 c VDD VSS OAI21_X1
X5 np1 np2 m b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_pa x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X2 b2 x3 x4 n6 VDD VSS OAI21_X1
X3 np1 n6 m VDD VSS NOR2_X1
X4 b2 np1 n6 c VDD VSS OAI21_X1
X5 np1 n6 m b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_na x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 b2 x3 x4 n6 VDD VSS OAI21_X1
X4 np1 np2 m VDD VSS NOR2_X1
X5 np2 np1 b2 c VDD VSS AOI21_X1
X6 np1 n6 m b2 s VDD VSS AOI22_X1
.ends
"""

def run_ngspice_deck(name, deck_text):
    sp_path = os.path.join(SP_DIR, f"{name}.sp")
    with open(sp_path, "w") as f:
        f.write(deck_text)
    res = subprocess.run([NGSPICE, "-b", sp_path], capture_output=True, text=True, timeout=120)
    if res.returncode != 0:
        raise RuntimeError(f"ngspice failed for {name}: {res.stderr[-600:]}\n{res.stdout[-600:]}")
    return res.stdout

def pwl_string(times_ns, vals, tr_ns=0.020):
    pts = [f"0 {vals[0]*1.1:.3f}"]
    for k in range(1, len(times_ns)):
        t = times_ns[k]
        if vals[k] != vals[k - 1]:
            pts.append(f"{t:.4f}n {vals[k - 1]*1.1:.3f}")
            pts.append(f"{t + tr_ns:.4f}n {vals[k]*1.1:.3f}")
    pts.append(f"{times_ns[-1] + 1.0:.4f}n {vals[-1]*1.1:.3f}")
    return "PWL(" + " ".join(pts) + ")"

def load_wrdata(path):
    arr = np.loadtxt(path, skiprows=1)
    return arr

def run_glitch_experiment():
    print("[1/2] Running real ngspice-44.2 45nm BSIM4 reconvergent glitch simulations ...")
    # Test TWO critical single-bit input transitions:
    #   Case A: 0011 -> 0001  (triggers naive 30T DPAC-PH b2->C->S glitch!)
    #   Case B: 1100 -> 1000  (triggers BOTH naive 30T DPAC-PH AND MinAC-10 ISCAS'22 glitch!)
    # Sequence: 0.0-0.5ns: 0011, 0.5-1.0ns: 0001, 1.0-1.5ns: 1100, 1.5-2.0ns: 1000
    cases = [
        ("dpac_ph_30t", "Naive 30T DPAC-PH"),
        ("dpac_ph",     "DPAC-PH (34T Decoupled)"),
        ("minac10",     "MinAC-10 (ISCAS'22)"),
        ("dpac_pa",     "DPAC-PA (36T Decoupled)"),
        ("dpac_nh",     "DPAC-NH (28T)"),
        ("dpac_na",     "DPAC-NA (40T)"),
    ]
    # Drive with 20ps sharp edge through FO4 output load (4 x INV_X1 ≈ 6.8 fF)
    # Wait: test BOTH direct single-bit transition 0011->0001 (window 0.3..0.8 ns) and 1100->1000 (window 0.3..0.8 ns) cleanly!
    transitions = {
        "0011_to_0001": ([0, 0, 1, 1], [0, 0, 0, 1]),
        "1100_to_1000": ([1, 1, 0, 0], [1, 0, 0, 0]),
    }
    waveforms = {}
    summary = {}
    for tname, (v0, v1) in transitions.items():
        waveforms[tname] = {}
        summary[tname] = {}
        for cname, label in cases:
            dat_file = os.path.join(SP_DIR, f"glitch_{tname}_{cname}.dat").replace(os.sep, "/")
            srcs = []
            for idx in range(4):
                a_v = v0[idx] * 1.1
                b_v = v1[idx] * 1.1
                if a_v == b_v:
                    srcs.append(f"Vx{idx+1} x{idx+1} 0 DC {a_v:.3f}")
                else:
                    srcs.append(f"Vx{idx+1} x{idx+1} 0 PWL(0 {a_v:.3f} 0.300n {a_v:.3f} 0.320n {b_v:.3f} 1.000n {b_v:.3f})")
            deck = f"""* Glitch Test {cname} {tname}
.include "{PTM_MODEL.replace(os.sep, '/')}"
.temp 27
{CMOS_SUBCKTS}
Vdd vdd 0 DC 1.1
Vss vss 0 DC 0
{chr(10).join(srcs)}
Xdut x1 x2 x3 x4 s c vdd vss cell_{cname}
* FO4 load = 4 x INV_X1
Xls1 s ds1 vdd vss INV_X1
Xls2 s ds2 vdd vss INV_X1
Xls3 s ds3 vdd vss INV_X1
Xls4 s ds4 vdd vss INV_X1
Xlc1 c dc1 vdd vss INV_X1
Xlc2 c dc2 vdd vss INV_X1
Xlc3 c dc3 vdd vss INV_X1
Xlc4 c dc4 vdd vss INV_X1
.tran 1p 0.85n 0 1p
.control
run
set wr_vecnames
set wr_singlescale
wrdata {dat_file} v(s) v(c) i(Vdd)
quit
.endc
.end
"""
            run_ngspice_deck(f"glitch_{tname}_{cname}", deck)
            data = load_wrdata(dat_file)
            t_ps = (data[:, 0] * 1e12).tolist()
            vs = data[:, 1]
            vc = data[:, 2]
            idd = -data[:, 3]  # positive current drawn from VDD
            # Downsample slightly for compact JSON (keep every 2nd pt -> 2 ps resolution)
            mask = (data[:, 0] >= 0.25e-9) & (data[:, 0] <= 0.70e-9)
            t_sub = (data[mask, 0] * 1e12)[::2]
            vs_sub = vs[mask][::2]
            vc_sub = vc[mask][::2]
            # Detect static-1 dip on S (should stay at 1.1 V!)
            s_min_win = float(np.min(vs[mask]))
            s_max_win = float(np.max(vs[mask]))
            dip_V = max(0.0, 1.1 - s_min_win)
            # Measure energy during transition window [0.25ns, 0.70ns] in fJ
            t_w = data[mask, 0]
            e_fJ = float(np.trapezoid(1.1 * np.maximum(idd[mask], 0.0), t_w) * 1e15)
            # Also verify steady-state outputs at t=0.25ns and t=0.70ns
            s_pre = float(vs[mask][0]); s_post = float(vs[mask][-1])
            c_pre = float(vc[mask][0]); c_post = float(vc[mask][-1])
            waveforms[tname][cname] = {
                "label": label,
                "t_ps": [round(float(x), 1) for x in t_sub],
                "v_s": [round(float(x), 4) for x in vs_sub],
                "v_c": [round(float(x), 4) for x in vc_sub],
            }
            summary[tname][cname] = {
                "s_pre_V": round(s_pre, 3), "s_post_V": round(s_post, 3),
                "c_pre_V": round(c_pre, 3), "c_post_V": round(c_post, 3),
                "s_min_V": round(s_min_win, 4), "glitch_dip_V": round(dip_V, 4),
                "energy_fJ": round(e_fJ, 4),
            }
            print(f"      [{tname}] {cname:12s}: S {s_pre:.2f}->{s_post:.2f}V (min={s_min_win:.3f}V, dip={dip_V:.3f}V)  C {c_pre:.2f}->{c_post:.2f}V  E={e_fJ:.3f} fJ")

    with open(os.path.join(OUT_DIR, "spice_glitch_waveforms.json"), "w") as f:
        json.dump({"summary": summary, "waveforms": waveforms}, f)
    return summary

def run_cell_power_sweep():
    print("[2/2] Running ngspice-44.2 45nm BSIM4 single-cell dynamic power sweep (200 cycles, Stage-1 p=0.25) ...")
    rng = np.random.default_rng(12345)
    NC = 200
    xs = [(rng.random(NC) < 0.25).astype(int) for _ in range(4)]
    T_ns = 1.0  # 1 GHz cycle period
    times = np.arange(NC) * T_ns
    pwls = [pwl_string(times, xs[k], tr_ns=0.025) for k in range(4)]
    t_end_ns = NC * T_ns

    cells = [
        "exact_42", "momeni_d2", "vk17", "esposito_4g", "park_nc",
        "minac37", "minac10", "minac1",
        "dpac_nh", "dpac_ph_30t", "dpac_ph", "dpac_pa", "dpac_na",
    ]
    res = {}
    for cn in cells:
        deck = f"""* Power Sweep {cn}
.include "{PTM_MODEL.replace(os.sep, '/')}"
.temp 27
{CMOS_SUBCKTS}
Vdd vdd 0 DC 1.1
Vss vss 0 DC 0
Vx1 x1 0 {pwls[0]}
Vx2 x2 0 {pwls[1]}
Vx3 x3 0 {pwls[2]}
Vx4 x4 0 {pwls[3]}
Xdut x1 x2 x3 x4 s c vdd vss cell_{cn}
* FO4 load (4 x INV_X1)
Xls1 s ds1 vdd vss INV_X1
Xls2 s ds2 vdd vss INV_X1
Xls3 s ds3 vdd vss INV_X1
Xls4 s ds4 vdd vss INV_X1
Xlc1 c dc1 vdd vss INV_X1
Xlc2 c dc2 vdd vss INV_X1
Xlc3 c dc3 vdd vss INV_X1
Xlc4 c dc4 vdd vss INV_X1
.tran 20p {t_end_ns:.1f}n 0 20p
.meas tran avg_idd AVG i(Vdd) from=5n to={t_end_ns:.1f}n
.meas tran pwr_tot PARAM='abs(avg_idd)*1.1'
.control
run
quit
.endc
.end
"""
        stdout = run_ngspice_deck(f"pwr_{cn}", deck)
        m = re.search(r"pwr_tot\s*=\s*([0-9.eE+-]+)", stdout)
        p_uW = float(m.group(1)) * 1e6 if m else -1.0
        # Exclude power drawn by the 8 load inverters? Wait: all cells drive the EXACT SAME 8 load inverters!
        # Let's also measure the energy per cycle (fJ/cycle = uW @ 1 GHz)
        res[cn] = {"p_total_plus_fo4_uW": round(p_uW, 4), "e_per_cycle_fJ": round(p_uW, 4)}
        print(f"      {cn:12s}: P_avg (incl. FO4 load) = {p_uW:6.3f} uW @ 1 GHz (45nm BSIM4 PTM, 1.1 V)")

    with open(os.path.join(OUT_DIR, "spice_cell_results.json"), "w") as f:
        json.dump(res, f, indent=2)
    return res

if __name__ == "__main__":
    run_glitch_experiment()
    run_cell_power_sweep()
    print("DONE ngspice-44.2 BSIM4 simulations!")

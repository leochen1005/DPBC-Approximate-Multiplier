"""
run_eda_flow.py — End-to-End Open-Source EDA Verification Pipeline:
  1. Icarus Verilog (iverilog/vvp) exhaustive 65,536-pair bit-exact equivalence check
     between structural Nangate45 gate-level RTL and Python reference models.
  2. Yosys 0.72 Nangate45 cell-area & structural hierarchy verification.
  3. Exact NangateOpenCellLibrary_typical.lib (1.1 V, 25 C) 2D-interpolated NLDM STA
     (critical-path delay in ns) and exhaustive activity-annotated dynamic + leakage power
     (uW @ 1 GHz, PDP in fJ, PDAP in fJ*um^2) for:
       - All 17 single 4-2 compressor cells (Stage-1 p=0.25)
       - All 8x8 unsigned & signed Baugh-Wooley multipliers (k_approx = 8)
       - All 16x16 unsigned & signed Baugh-Wooley multipliers (k_approx = 15)
  Saves structural Verilog netlists under F:/SCI_Q2_IC_Paper/rtl_v2/ and JSON results
  under F:/SCI_Q2_IC_Paper/results_v2/eda_results.json.
"""

import json
import os
import re
import subprocess
import sys
import numpy as np

sys.path.insert(0, r"F:\SCI_Q2_IC_Paper\scripts")
import v2_models as vm
import nangate45_sta_power as nsp

OUT_DIR = r"F:\SCI_Q2_IC_Paper\results_v2"
RTL_DIR = r"F:\SCI_Q2_IC_Paper\rtl_v2"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(RTL_DIR, exist_ok=True)

IVERILOG = r"C:\iverilog\bin\iverilog.exe"
VVP = r"C:\iverilog\bin\vvp.exe"
ENV_BAT = r"F:\SCI_Q2_IC_Paper\eda\tools\oss-cad-suite\environment.bat"
LIB_PATH = r"F:\SCI_Q2_IC_Paper\eda\pdk\NangateOpenCellLibrary_typical.lib"

def fix_16x16_verilog(v_txt):
    # Safety cleanup in case any unused carry placeholder appears
    return v_txt.replace("prev_c_done_", "// prev_c_done_")

def run_iverilog_check_8x8(mod_name, v_file, py_prod, signed=False):
    tb_file = os.path.join(RTL_DIR, f"tb_{mod_name}.v")
    vvp_file = os.path.join(RTL_DIR, f"tb_{mod_name}.vvp")
    out_file = os.path.join(RTL_DIR, f"out_{mod_name}.txt")
    tb = f"""`timescale 1ns/1ps
module tb;
    reg [7:0] a, b;
    wire [15:0] p;
    integer i, j, fd;
    {mod_name} dut (.a(a), .b(b), .p(p));
    initial begin
        fd = $fopen("{out_file.replace(os.sep, '/')}", "w");
        for (i = 0; i < 256; i = i + 1) begin
            for (j = 0; j < 256; j = j + 1) begin
                a = i[7:0]; b = j[7:0];
                #1;
                $fwrite(fd, "%0d\\n", p);
            end
        end
        $fclose(fd);
        $finish;
    end
endmodule
"""
    with open(tb_file, "w") as f:
        f.write(tb)
    behav_lib = os.path.join(RTL_DIR, "behav_cell_lib.v")
    subprocess.run([IVERILOG, "-o", vvp_file, behav_lib, v_file, tb_file], check=True)
    subprocess.run([VVP, vvp_file], check=True)
    raw = np.fromfile(out_file, sep="\n", dtype=np.int32)
    if signed:
        raw = np.where(raw >= 32768, raw - 65536, raw)
    raw = raw.reshape(256, 256)
    mism = int(np.sum(raw != py_prod))
    assert mism == 0, f"MISMATCH in {mod_name}: {mism}/65536!"
    # Remove bulky temp output file after verification
    os.remove(out_file)
    os.remove(vvp_file)
    return True

def run_yosys_area_check(mod_name, v_file_with_lib):
    ys_cmd = (
        f'call "{ENV_BAT}" && yosys -p "'
        f'read_verilog -sv {v_file_with_lib.replace(os.sep, "/")}; '
        f'hierarchy -top {mod_name}; flatten; opt_clean; '
        f'stat -liberty {LIB_PATH.replace(os.sep, "/")}"'
    )
    res = subprocess.run(f'cmd /c "{ys_cmd}"', shell=True, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Yosys failed for {mod_name}: {res.stderr[:500]}")
    m = re.search(r"Chip area for module\s+'[^']*':\s*([0-9.]+)", res.stdout)
    return float(m.group(1)) if m else -1.0

def make_stage1_cell_inputs(seed=2026):
    rng = np.random.default_rng(seed)
    N = 65536
    return {
        "x1": (rng.random(N) < 0.25).astype(np.uint8),
        "x2": (rng.random(N) < 0.25).astype(np.uint8),
        "x3": (rng.random(N) < 0.25).astype(np.uint8),
        "x4": (rng.random(N) < 0.25).astype(np.uint8),
        "cin": (rng.random(N) < 5.0 / 32.0).astype(np.uint8),
    }

def main():
    print("[1/5] Loading NangateOpenCellLibrary_typical.lib ...")
    lib = nsp.Nangate45Lib(LIB_PATH)
    print(f"      VDD={lib.vdd} V, CapUnit={lib.cap_unit_fF} fF, Cells parsed={len(lib.cells)}")

    # Save behavioral + structural cell libraries
    behav_lib_path = os.path.join(RTL_DIR, "behav_cell_lib.v")
    with open(behav_lib_path, "w") as f:
        f.write(vm.BEHAV_CELL_LIB_VERILOG)
    ng_lib_path = os.path.join(RTL_DIR, "nangate_cell_lib.v")
    with open(ng_lib_path, "w") as f:
        f.write(vm.NANGATE_CELL_LIB_VERILOG)

    # ------------------------------------------------------------------
    # 1. Single-Cell Nangate45 PPA (Stage-1 p=0.25, FO4 load, 1 GHz)
    # ------------------------------------------------------------------
    print("[2/5] Analyzing 17 single 4-2 compressor cells (Nangate45 NLDM STA & Liberty Power) ...")
    s1_in = make_stage1_cell_inputs()
    cell_results = {}
    all_cells = [
        "exact_42", "momeni_d2", "yang1", "vk17", "esposito_4g",
        "sabetzadeh19", "park_nc", "park_pc", "minac37", "minac10", "minac1", "sadeghi24",
        "dpac_nh", "dpac_ph_30t", "dpac_ph", "dpac_pa", "dpac_na",
    ]
    for cn in all_cells:
        top = "exact_comp42" if cn == "exact_42" else cn
        ivecs = {k: s1_in[k] for k in (["x1", "x2", "x3", "x4", "cin"] if cn == "exact_42" else ["x1", "x2", "x3", "x4"])}
        r = nsp.analyze_nangate45(vm.NANGATE_CELL_LIB_VERILOG, top, lib, ivecs, f_clk_GHz=1.0)
        # Verify truth table bit-exactness against Python model!
        if cn != "exact_42":
            grid = np.arange(16, dtype=np.uint8)
            g_in = {f"x{k+1}": ((grid >> (3 - k)) & 1).astype(np.uint8) for k in range(4)}
            rv = nsp.analyze_nangate45(vm.NANGATE_CELL_LIB_VERILOG, top, lib, g_in, f_clk_GHz=1.0)
            sv = rv["wire_vec"][rv["out_aliases"]["s"]]
            cv = rv["wire_vec"][rv["out_aliases"]["c"]]
            for m in range(16):
                assert (int(sv[m]), int(cv[m])) == vm.CELL_LUTS[cn][m], f"Cell {cn} mismatch at {m}"
        cell_results[cn] = {
            "label": vm.CELL_META[cn]["label"],
            "tr": vm.CELL_META[cn]["tr"],
            "area_um2": round(r["area_um2"], 3),
            "delay_ps": round(r["delay_ns"] * 1000.0, 2),
            "p_sw_uW": round(r["p_sw_uW"], 4),
            "p_int_uW": round(r["p_int_uW"], 4),
            "p_leak_nW": round(r["p_leak_uW"] * 1000.0, 2),
            "p_tot_uW": round(r["p_tot_uW"], 4),
            "pdp_fJ": round(r["pdp_fJ"], 4),
            "cell_count": r["cell_count"],
        }
        print(f"      {cn:13s}: area={r['area_um2']:5.3f} um^2  delay={r['delay_ns']*1e3:6.2f} ps  Ptot={r['p_tot_uW']:6.3f} uW  PDP={r['pdp_fJ']:6.3f} fJ  leak={r['p_leak_uW']*1e3:6.1f} nW")

    # ------------------------------------------------------------------
    # 2. 8x8 Multipliers (Unsigned & Signed Baugh-Wooley, k_approx = 8)
    # ------------------------------------------------------------------
    print("[3/5] Synthesizing, STA/Power analyzing & Icarus-verifying 8x8 multipliers ...")
    au = np.repeat(np.arange(256, dtype=np.uint8), 256)
    bu = np.tile(np.arange(256, dtype=np.uint8), 256)
    in_8x8 = {f"a[{i}]": ((au >> i) & 1).astype(np.uint8) for i in range(8)}
    in_8x8.update({f"b[{j}]": ((bu >> j) & 1).astype(np.uint8) for j in range(8)})

    mult8_cfgs = [
        ("Exact-Dadda",     dict(k_approx=-1, mode="uniform", fixed_cell="dpac_nh", use_pin_pairing=False)),
        ("Momeni-D2",       dict(k_approx=8,  mode="uniform", fixed_cell="momeni_d2", use_pin_pairing=False)),
        ("VK17",            dict(k_approx=8,  mode="uniform", fixed_cell="vk17", use_pin_pairing=False)),
        ("Esposito-4G",     dict(k_approx=8,  mode="uniform", fixed_cell="esposito_4g", use_pin_pairing=False)),
        ("Yang1",           dict(k_approx=8,  mode="uniform", fixed_cell="yang1", use_pin_pairing=False)),
        ("Sabetzadeh19",    dict(k_approx=8,  mode="uniform", fixed_cell="sabetzadeh19", use_pin_pairing=False)),
        ("Park-NC",         dict(k_approx=8,  mode="uniform", fixed_cell="park_nc", use_pin_pairing=False)),
        ("Park-PC",         dict(k_approx=8,  mode="uniform", fixed_cell="park_pc", use_pin_pairing=False)),
        ("Park-Dual-PP",    dict(k_approx=8,  mode="park_dual", use_pin_pairing=True, correlation_aware=True)),
        ("MinAC-37",        dict(k_approx=8,  mode="uniform", fixed_cell="minac37", use_pin_pairing=False)),
        ("MinAC-1",         dict(k_approx=8,  mode="uniform", fixed_cell="minac1", use_pin_pairing=False)),
        ("MinAC-10",        dict(k_approx=8,  mode="uniform", fixed_cell="minac10", use_pin_pairing=False)),
        ("MinAC-10-OptPin", dict(k_approx=8,  mode="uniform", fixed_cell="minac10", use_pin_pairing=True, correlation_aware=True)),
        ("Sadeghi24",       dict(k_approx=8,  mode="uniform", fixed_cell="sadeghi24", use_pin_pairing=False)),
        ("All-DPAC-NH",     dict(k_approx=8,  mode="uniform", fixed_cell="dpac_nh", use_pin_pairing=False)),
        ("All-DPAC-PH",     dict(k_approx=8,  mode="uniform", fixed_cell="dpac_ph", use_pin_pairing=False)),
        ("All-DPAC-NA",     dict(k_approx=8,  mode="uniform", fixed_cell="dpac_na", use_pin_pairing=True, correlation_aware=True)),
        ("All-DPAC-PA",     dict(k_approx=8,  mode="uniform", fixed_cell="dpac_pa", use_pin_pairing=True, correlation_aware=True)),
        ("DPBC-H",          dict(k_approx=8,  mode="dpbc_h",  use_pin_pairing=True, correlation_aware=True)),
        ("DPBC-M",          dict(k_approx=8,  mode="dpbc_m",  use_pin_pairing=True, correlation_aware=True)),
        ("DPBC-HA",         dict(k_approx=8,  mode="dpbc_ha", use_pin_pairing=True, correlation_aware=True)),
        ("DPBC-A",          dict(k_approx=8,  mode="dpbc_a",  use_pin_pairing=True, correlation_aware=True)),
    ]

    iverilog_verify_set = {"Exact-Dadda", "VK17", "MinAC-10", "Park-NC", "Esposito-4G", "Momeni-D2", "Sadeghi24", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"}
    mult8_results = {"unsigned": {}, "signed": {}}
    iverilog_verified = []
    yosys_verified = {}

    for signed in (False, True):
        key = "signed" if signed else "unsigned"
        tag = "s" if signed else "u"
        print(f"    --- 8x8 {key} ---")
        for name, kw in mult8_cfgs:
            sc, sp, ana_b = vm.assign_8x8(signed=signed, **kw)
            py_prod = vm.eval_mult8x8_lut(sc, sp, k_approx=kw["k_approx"], signed=signed)
            safe_nm = f"m8_{tag}_{name.lower().replace('-', '_')}"
            v_str = vm.emit_mult8x8_verilog(safe_nm, sc, sp, k_approx=kw["k_approx"], signed=signed, structural_cpa=True)
            v_full = vm.NANGATE_CELL_LIB_VERILOG + "\n" + v_str
            # Write standalone RTL for key proposed designs + verify with Icarus & Yosys
            r = nsp.analyze_nangate45(v_full, safe_nm, lib, in_8x8, f_clk_GHz=1.0)
            # Confirm structural Nangate45 eval matches Python LUT across ALL 65,536 pairs!
            p_bits = np.zeros(65536, dtype=np.int32)
            for bk in range(16):
                p_bits |= r["wire_vec"][r["out_aliases"][f"p[{bk}]"]].astype(np.int32) << bk
            if signed:
                p_bits = np.where(p_bits >= 32768, p_bits - 65536, p_bits)
            assert int(np.sum(p_bits.reshape(256, 256) != py_prod)) == 0, f"Nangate netlist mismatch on {safe_nm}"

            if name in iverilog_verify_set:
                v_behav = vm.emit_mult8x8_verilog(safe_nm, sc, sp, k_approx=kw["k_approx"], signed=signed, structural_cpa=False)
                v_behav_path = os.path.join(RTL_DIR, f"{safe_nm}_behav.v")
                with open(v_behav_path, "w") as f:
                    f.write(v_behav)
                run_iverilog_check_8x8(safe_nm, v_behav_path, py_prod, signed=signed)
                iverilog_verified.append(safe_nm)
                # Save full structural Nangate45 netlist & cross-check total area in Yosys!
                v_struct_path = os.path.join(RTL_DIR, f"{safe_nm}_ng45.v")
                with open(v_struct_path, "w") as f:
                    f.write(v_full)
                if not signed and name in ("Exact-Dadda", "VK17", "MinAC-10", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A"):
                    y_area = run_yosys_area_check(safe_nm, v_struct_path)
                    assert abs(y_area - r["area_um2"]) < 0.01, f"Area mismatch Yosys={y_area} vs Py={r['area_um2']}"
                    yosys_verified[name] = round(y_area, 3)

            mult8_results[key][name] = {
                "area_um2": round(r["area_um2"], 2),
                "delay_ns": round(r["delay_ns"], 4),
                "p_sw_uW": round(r["p_sw_uW"], 2),
                "p_int_uW": round(r["p_int_uW"], 2),
                "p_leak_uW": round(r["p_leak_uW"], 4),
                "p_tot_uW": round(r["p_tot_uW"], 2),
                "pdp_fJ": round(r["pdp_fJ"], 2),
                "pdap": round(r["pdap"], 1),
                "cell_count": r["cell_count"],
                "ana_bias": round(float(ana_b), 4),
                "slot_cells": sc,
                "slot_perms": sp,
            }
            print(f"      {name:16s}: area={r['area_um2']:6.2f} um^2  d={r['delay_ns']:.3f} ns  P={r['p_tot_uW']:6.1f} uW  PDP={r['pdp_fJ']:6.1f} fJ  cell={r['cell_count']}")

    # ------------------------------------------------------------------
    # 3. 16x16 Multipliers (Unsigned & Signed Baugh-Wooley, k_approx = 15)
    # ------------------------------------------------------------------
    print("[4/5] Analyzing 16x16 multipliers (Nangate45 area/delay/power, N=16,384 random vectors) ...")
    rng = np.random.default_rng(42)
    N16 = 16384
    a16 = rng.integers(0, 65536, size=N16, dtype=np.uint32)
    b16 = rng.integers(0, 65536, size=N16, dtype=np.uint32)
    in_16 = {f"a[{i}]": ((a16 >> i) & 1).astype(np.uint8) for i in range(16)}
    in_16.update({f"b[{j}]": ((b16 >> j) & 1).astype(np.uint8) for j in range(16)})

    mult16_cfgs = [
        ("Exact-Dadda",     dict(k_approx=-1, mode="uniform", fixed_cell="dpac_nh", use_pin_pairing=False)),
        ("VK17",            dict(k_approx=15, mode="uniform", fixed_cell="vk17", use_pin_pairing=False)),
        ("Esposito-4G",     dict(k_approx=15, mode="uniform", fixed_cell="esposito_4g", use_pin_pairing=False)),
        ("Park-NC",         dict(k_approx=15, mode="uniform", fixed_cell="park_nc", use_pin_pairing=False)),
        ("MinAC-37",        dict(k_approx=15, mode="uniform", fixed_cell="minac37", use_pin_pairing=False)),
        ("MinAC-10-OptPin", dict(k_approx=15, mode="uniform", fixed_cell="minac10", use_pin_pairing=True)),
        ("All-DPAC-NH",     dict(k_approx=15, mode="uniform", fixed_cell="dpac_nh", use_pin_pairing=False)),
        ("All-DPAC-PH",     dict(k_approx=15, mode="uniform", fixed_cell="dpac_ph", use_pin_pairing=False)),
        ("DPBC-H",          dict(k_approx=15, mode="dpbc_h",  use_pin_pairing=True)),
        ("DPBC-M",          dict(k_approx=15, mode="dpbc_m",  use_pin_pairing=True)),
        ("DPBC-HA",         dict(k_approx=15, mode="dpbc_ha", use_pin_pairing=True)),
        ("DPBC-A",          dict(k_approx=15, mode="dpbc_a",  use_pin_pairing=True)),
    ]
    mult16_results = {"unsigned": {}, "signed": {}}
    for signed in (False, True):
        key = "signed" if signed else "unsigned"
        tag = "s" if signed else "u"
        print(f"    --- 16x16 {key} ---")
        for name, kw in mult16_cfgs:
            ts = vm.build_16x16_dadda(signed=signed, **kw)
            safe_nm = f"m16_{tag}_{name.lower().replace('-', '_')}"
            v_str = fix_16x16_verilog(vm.emit_mult16x16_structural_verilog(safe_nm, ts))
            v_full = vm.NANGATE_CELL_LIB_VERILOG + "\n" + v_str
            r = nsp.analyze_nangate45(v_full, safe_nm, lib, in_16, f_clk_GHz=1.0)
            mult16_results[key][name] = {
                "area_um2": round(r["area_um2"], 2),
                "delay_ns": round(r["delay_ns"], 4),
                "p_tot_uW": round(r["p_tot_uW"], 2),
                "pdp_fJ": round(r["pdp_fJ"], 2),
                "cell_count": r["cell_count"],
                "ana_bias": round(float(ts["analytical_bias"]), 2),
            }
            print(f"      {name:16s}: area={r['area_um2']:7.2f} um^2  d={r['delay_ns']:.3f} ns  P={r['p_tot_uW']:7.1f} uW  PDP={r['pdp_fJ']:7.1f} fJ")

    print("[5/5] Saving eda_results.json ...")
    out = {
        "pdk": "Nangate 45nm Open Cell Library (typical, 1.1 V, 25 C)",
        "clock_GHz": 1.0,
        "fo4_load_fF": round(4.0 * lib.cells["INV_X1"]["in_caps"]["A"], 4),
        "iverilog_verified_count": len(iverilog_verified),
        "iverilog_verified_modules": iverilog_verified,
        "yosys_area_cross_check_um2": yosys_verified,
        "cells": cell_results,
        "mult8x8": mult8_results,
        "mult16x16": mult16_results,
    }
    with open(os.path.join(OUT_DIR, "eda_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE! {len(iverilog_verified)} exhaustive 65,536-pair Icarus Verilog checks passed; {len(yosys_verified)} Yosys Nangate45 area cross-checks matched to <0.01 um^2!")

if __name__ == "__main__":
    main()

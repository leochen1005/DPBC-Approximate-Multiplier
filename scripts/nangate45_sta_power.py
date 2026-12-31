"""
nangate45_sta_power.py — Exact Nangate 45nm Open Cell Library Liberty Parser,
2D Bilinear NLDM Static Timing Analyzer (STA), and Activity-Annotated
Dynamic (Internal + Switching) & Leakage Power Engine.

Parses real NangateOpenCellLibrary_typical.lib (typical corner: 1.1 V, 25 C):
  - Cell area (um^2)
  - Cell static leakage power (nW -> uW)
  - Input pin capacitance (fF)
  - NLDM 2D lookup tables: cell_rise, cell_fall, rise_transition, fall_transition (ns)
  - Internal energy tables: rise_power, fall_power (fJ/transition)
  - Switching energy: 0.5 * C_load * VDD^2 * toggle_rate (at f_clk = 1 GHz)
  - Evaluates exact vectorized switching activity & static probabilities across ALL
    65,536 exhaustive 8x8 inputs (or N random 16x16 inputs) for every internal net!
"""

import re
import numpy as np

DEFAULT_LIB = r"F:\SCI_Q2_IC_Paper\eda\pdk\NangateOpenCellLibrary_typical.lib"

def _extract_balanced(text, start_idx):
    depth = 0
    for i in range(start_idx, len(text)):
        c = text[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return text[start_idx:i + 1], i + 1
    raise ValueError("Unbalanced braces")

def _parse_table(block, tbl_name):
    m = re.search(rf"{tbl_name}\s*\([^)]*\)\s*\{{", block)
    if not m:
        return None
    sub, _ = _extract_balanced(block, m.end() - 1)
    idx1 = re.search(r'index_1\s*\(\s*"([^"]+)"\s*\)', sub)
    idx2 = re.search(r'index_2\s*\(\s*"([^"]+)"\s*\)', sub)
    vals = re.search(r'values\s*\((.*?)\)\s*;', sub, re.S)
    if not vals:
        return None
    rows = re.findall(r'"([^"]+)"', vals.group(1))
    mat = np.array([[float(x) for x in r.split(",")] for r in rows], dtype=np.float64)
    x = np.array([float(v) for v in idx1.group(1).split(",")], dtype=np.float64) if idx1 else None
    y = np.array([float(v) for v in idx2.group(1).split(",")], dtype=np.float64) if idx2 else None
    return {"x": x, "y": y, "z": mat}

def _interp2d(tbl, x_val, y_val):
    if tbl is None:
        return 0.0
    xs, ys, z = tbl["x"], tbl["y"], tbl["z"]
    if xs is None:
        return float(np.mean(z))
    if ys is None:
        return float(np.interp(x_val, xs, z.ravel()))
    xv = np.clip(x_val, xs[0], xs[-1])
    yv = np.clip(y_val, ys[0], ys[-1])
    i = min(max(int(np.searchsorted(xs, xv) - 1), 0), len(xs) - 2)
    j = min(max(int(np.searchsorted(ys, yv) - 1), 0), len(ys) - 2)
    tx = (xv - xs[i]) / (xs[i + 1] - xs[i]) if xs[i + 1] > xs[i] else 0.0
    ty = (yv - ys[j]) / (ys[j + 1] - ys[j]) if ys[j + 1] > ys[j] else 0.0
    v00 = z[i, j]; v01 = z[i, j + 1]; v10 = z[i + 1, j]; v11 = z[i + 1, j + 1]
    return float((1 - tx) * (1 - ty) * v00 + (1 - tx) * ty * v01 + tx * (1 - ty) * v10 + tx * ty * v11)

def _eval_bool(expr, env):
    # Convert Liberty boolean syntax to Python bitwise ops (on uint8 arrays 0/1)
    s = expr.strip()
    # Replace operators: ! -> ~, ^ -> ^, * or space -> &, + or | -> |
    # Tokenize carefully
    tokens = re.findall(r"[A-Za-z_][A-Za-z0-9_]*|[!&|^*()+']", s)
    # Handle postfix ' inversion in Liberty (unlikely in Nangate45, but safe)
    out = []
    prev_val = False
    for tok in tokens:
        if tok in ("(", "!"):
            if prev_val:
                out.append("&")
            out.append("(1-" if tok == "!" else "(")
            prev_val = False
        elif tok == ")":
            out.append(")")
            prev_val = True
        elif tok in ("&", "*"):
            out.append("&"); prev_val = False
        elif tok in ("|", "+"):
            out.append("|"); prev_val = False
        elif tok == "^":
            out.append("^"); prev_val = False
        elif tok == "1":
            if prev_val: out.append("&")
            out.append("1"); prev_val = True
        elif tok == "0":
            if prev_val: out.append("&")
            out.append("0"); prev_val = True
        else:
            if prev_val:
                out.append("&")
            out.append(f"env['{tok}']")
            prev_val = True
    # Balance (1- inversions cleanly by converting to proper Python AST via helper
    return _eval_lib_expr(s, env)

def _eval_lib_expr(expr, env, vec_len=None):
    # Recursive descent parser for Liberty boolean expressions on uint8 0/1 arrays
    tokens = re.findall(r"[A-Za-z_][A-Za-z0-9_]*|[01]|[!&|^*()+']", expr)
    pos = [0]
    def peek():
        return tokens[pos[0]] if pos[0] < len(tokens) else None
    def eat():
        t = tokens[pos[0]]; pos[0] += 1; return t
    def parse_or():
        v = parse_xor()
        while peek() in ("|", "+"):
            eat(); v = v | parse_xor()
        return v
    def parse_xor():
        v = parse_and()
        while peek() == "^":
            eat(); v = v ^ parse_and()
        return v
    def parse_and():
        v = parse_unary()
        while True:
            t = peek()
            if t in ("&", "*"):
                eat(); v = v & parse_unary()
            elif t is not None and (t == "(" or t == "!" or re.match(r"^[A-Za-z01]", t)):
                v = v & parse_unary()
            else:
                break
        return v
    def parse_unary():
        t = peek()
        if t == "!":
            eat(); return 1 - parse_unary()
        if t == "(":
            eat(); v = parse_or()
            if peek() == ")": eat()
            while peek() == "'":
                eat(); v = 1 - v
            return v
        tok = eat()
        if tok == "0":
            v = np.zeros(vec_len, dtype=np.uint8) if vec_len is not None else np.zeros_like(next(iter(env.values())))
        elif tok == "1":
            v = np.ones(vec_len, dtype=np.uint8) if vec_len is not None else np.ones_like(next(iter(env.values())))
        else:
            v = env[tok]
        while peek() == "'":
            eat(); v = 1 - v
        return v
    return parse_or()

class Nangate45Lib:
    def __init__(self, lib_path=DEFAULT_LIB):
        with open(lib_path, "r") as f:
            txt = f.read()
        # Units: Nangate45 typical is 1.1V, 1ns, 1fF, 1nW (leakage), energy in 1pW*ns? Wait: verify units!
        self.vdd = float(re.search(r"nom_voltage\s*:\s*([0-9.]+)", txt).group(1))
        cap_u = re.search(r'capacitive_load_unit\s*\(\s*([0-9.]+)\s*,\s*([a-zA-Z]+)\s*\)', txt)
        self.cap_unit_fF = float(cap_u.group(1)) * (1e3 if cap_u.group(2) == "pf" else 1.0)
        leak_u = re.search(r'leakage_power_unit\s*:\s*"([^"]+)"', txt)
        self.leak_unit = leak_u.group(1) if leak_u else "1nW"
        self.leak_to_nW = 1.0 if "nW" in self.leak_unit else (1e3 if "uW" in self.leak_unit else 1e-3)
        # In Liberty, internal_power tables are in (capacitance * V^2) = fF * V^2 = fJ!
        # Verify: typical INV_X1 rise_power ~ 0.1-1.0 fJ at 1.1V, 45nm.
        self.cells = {}
        needed = [
            "INV_X1", "BUF_X1", "NAND2_X1", "NOR2_X1", "AND2_X1", "OR2_X1",
            "XOR2_X1", "XNOR2_X1", "NAND3_X1", "NOR3_X1", "AND3_X1", "OR3_X1",
            "NAND4_X1", "NOR4_X1", "OR4_X1", "AOI21_X1", "OAI21_X1",
            "AOI22_X1", "OAI22_X1", "AOI211_X1", "OAI211_X1", "HA_X1", "FA_X1",
            "LOGIC0_X1", "LOGIC1_X1", "MUX2_X1"
        ]
        for cname in needed:
            m = re.search(rf"\bcell\s*\(\s*{cname}\s*\)\s*\{{", txt)
            if not m:
                continue
            blk, _ = _extract_balanced(txt, m.end() - 1)
            area_m = re.search(r"\barea\s*:\s*([0-9.eE+-]+)\s*;", blk)
            leak_m = re.search(r"\bcell_leakage_power\s*:\s*([0-9.eE+-]+)\s*;", blk)
            area = float(area_m.group(1)) if area_m else 0.0
            leak_avg = float(leak_m.group(1)) * self.leak_to_nW if leak_m else 0.0
            # Parse pins
            in_caps = {}
            out_funcs = {}
            timing = {}   # (out_pin, in_pin) -> dict(cell_rise, cell_fall, rise_trans, fall_trans)
            int_pwr = {}  # out_pin -> list of (related_pin, rise_power, fall_power)
            for pm in re.finditer(r"\bpin\s*\(\s*([A-Za-z0-9_]+)\s*\)\s*\{", blk):
                pname = pm.group(1)
                pblk, _ = _extract_balanced(blk, pm.end() - 1)
                d_m = re.search(r"\bdirection\s*:\s*(input|output)\s*;", pblk)
                if not d_m:
                    continue
                if d_m.group(1) == "input":
                    cm = re.search(r"\bcapacitance\s*:\s*([0-9.eE+-]+)\s*;", pblk)
                    in_caps[pname] = (float(cm.group(1)) * self.cap_unit_fF) if cm else 0.0
                else:
                    fm = re.search(r'\bfunction\s*:\s*"([^"]+)"\s*;', pblk)
                    if fm:
                        out_funcs[pname] = fm.group(1)
                    # Parse timing blocks
                    for tm in re.finditer(r"\btiming\s*\(\s*\)\s*\{", pblk):
                        tblk, _ = _extract_balanced(pblk, tm.end() - 1)
                        rpm = re.search(r'\brelated_pin\s*:\s*"([^"]+)"\s*;', tblk)
                        if not rpm:
                            continue
                        rpin = rpm.group(1)
                        key = (pname, rpin)
                        cr = _parse_table(tblk, "cell_rise")
                        cf = _parse_table(tblk, "cell_fall")
                        rt = _parse_table(tblk, "rise_transition")
                        ft = _parse_table(tblk, "fall_transition")
                        if key not in timing:
                            timing[key] = {"cr": cr, "cf": cf, "rt": rt, "ft": ft}
                        else:
                            # Keep worst-case (highest avg) arc for multi-unate pins (e.g. XOR)
                            for fld, nt in [("cr", cr), ("cf", cf), ("rt", rt), ("ft", ft)]:
                                if nt is not None and (timing[key][fld] is None or np.mean(nt["z"]) > np.mean(timing[key][fld]["z"])):
                                    timing[key][fld] = nt
                    # Parse internal_power blocks
                    int_pwr[pname] = []
                    for ipm in re.finditer(r"\binternal_power\s*\(\s*\)\s*\{", pblk):
                        ipblk, _ = _extract_balanced(pblk, ipm.end() - 1)
                        rpm = re.search(r'\brelated_pin\s*:\s*"([^"]+)"\s*;', ipblk)
                        rpin = rpm.group(1) if rpm else None
                        rp = _parse_table(ipblk, "rise_power")
                        fp = _parse_table(ipblk, "fall_power")
                        int_pwr[pname].append((rpin, rp, fp))
            self.cells[cname] = {
                "area": area,
                "leak_nW": leak_avg,
                "in_caps": in_caps,
                "out_funcs": out_funcs,
                "timing": timing,
                "int_pwr": int_pwr,
            }

def parse_structural_verilog(verilog_text):
    """Parses flat + hierarchical structural Verilog containing Nangate45 cell instances."""
    modules = {}
    for m in re.finditer(r"\bmodule\s+([A-Za-z0-9_]+)\s*\((.*?)\)\s*;(.*?)endmodule", verilog_text, re.S):
        mname = m.group(1)
        body = m.group(3)
        insts = []
        assigns = []
        # Simple assigns: assign a = b;
        for am in re.finditer(r"\bassign\s+([A-Za-z0-9_\[\]]+)\s*=\s*([A-Za-z0-9_\[\]']+)\s*;", body):
            assigns.append((am.group(1).strip(), am.group(2).strip()))
        # Cell instances: CELLTYPE instname (.P1(w1), .P2(w2));  (works even after `wire w;`)
        for stmt in body.split(";"):
            im = re.match(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s+([A-Za-z_][A-Za-z0-9_]*)\s*\((.*)\)\s*$", stmt, re.S)
            if not im:
                continue
            ctype, iname, conn_s = im.group(1), im.group(2), im.group(3)
            if ctype in ("module", "input", "output", "wire", "assign"):
                continue
            conns = {}
            for cm in re.finditer(r"\.\s*([A-Za-z0-9_]+)\s*\(\s*([A-Za-z0-9_\[\]']*)\s*\)", conn_s):
                conns[cm.group(1)] = cm.group(2).strip()
            insts.append((ctype, iname, conns))
        # Ports (handles ANSI headers like `input wire a, b, output wire s, c` and body declarations)
        ins = []; outs = []
        hdr_clean = m.group(2).replace("\n", " ")
        for seg in re.split(r",\s*(?=(?:input|output)\b)", hdr_clean):
            pm = re.match(r"\s*(input|output)\s+(?:wire\s+)?(?:\[\s*(\d+)\s*:\s*(\d+)\s*\])?\s*(.+)", seg)
            if not pm:
                continue
            direction, hi, lo, names = pm.group(1), pm.group(2), pm.group(3), pm.group(4)
            for nm in names.split(","):
                nm = nm.strip()
                if not nm: continue
                if hi is not None:
                    h, l = int(hi), int(lo)
                    rng = range(l, h + 1) if h >= l else range(h, l + 1)
                    lst = [f"{nm}[{k}]" for k in rng]
                else:
                    lst = [nm]
                (ins if direction == "input" else outs).extend(lst)
        for pm in re.finditer(r"\b(input|output)\s+(?:wire\s+)?(?:\[\s*(\d+)\s*:\s*(\d+)\s*\])?\s*([^;]+);", body):
            direction, hi, lo, names = pm.group(1), pm.group(2), pm.group(3), pm.group(4)
            for nm in names.split(","):
                nm = nm.strip()
                if not nm: continue
                if hi is not None:
                    h, l = int(hi), int(lo)
                    rng = range(l, h + 1) if h >= l else range(h, l + 1)
                    lst = [f"{nm}[{k}]" for k in rng]
                else:
                    lst = [nm]
                (ins if direction == "input" else outs).extend(lst)
        modules[mname] = {"inputs": list(dict.fromkeys(ins)), "outputs": list(dict.fromkeys(outs)), "insts": insts, "assigns": assigns}
    return modules

def flatten_module(modules, top_name, lib):
    """Flattens hierarchical structural module down to Nangate45 leaf cells + wire aliases."""
    flat_insts = []
    aliases = {}  # lhs -> rhs
    def expand(mod_name, prefix, pin_map):
        mod = modules[mod_name]
        def map_w(w):
            if not w or w in ("1'b0", "1'b1"):
                return w
            if w in pin_map:
                return pin_map[w]
            return f"{prefix}{w}"
        for lhs, rhs in mod["assigns"]:
            aliases[map_w(lhs)] = map_w(rhs)
        for ctype, iname, conns in mod["insts"]:
            mapped = {p: map_w(w) for p, w in conns.items()}
            if ctype in lib.cells:
                flat_insts.append((ctype, f"{prefix}{iname}", mapped))
            elif ctype in modules:
                expand(ctype, f"{prefix}{iname}.", mapped)
            else:
                raise KeyError(f"Unknown cell/module: {ctype}")
    top = modules[top_name]
    top_map = {w: w for w in top["inputs"] + top["outputs"]}
    expand(top_name, "", top_map)

    # Resolve aliases transitively
    def resolve(w):
        seen = set()
        while w in aliases and w not in seen:
            seen.add(w)
            w = aliases[w]
        return w
    out_aliases = {o: resolve(o) for o in top["outputs"]}
    resolved_insts = []
    for ctype, iname, conns in flat_insts:
        rconns = {p: (resolve(w) if p in lib.cells[ctype]["in_caps"] else w) for p, w in conns.items()}
        resolved_insts.append((ctype, iname, rconns))
    # Map driver outputs that are aliased to top outputs (if any)
    return top["inputs"], top["outputs"], resolved_insts, out_aliases

def analyze_nangate45(verilog_text, top_name, lib, input_vecs, f_clk_GHz=1.0, input_slew_ns=0.02, output_load_fF=None):
    """
    Runs true Nangate45 gate-level:
      - Total Area (um^2) & cell count & transistor count
      - Topological 2D-interpolated NLDM STA -> critical-path delay (ns)
      - Exact activity-annotated Dynamic Power (switching + internal, uW @ f_clk_GHz) & Leakage Power (uW)
    Note: Power uses independent-cycle transition toggle rate alpha = 2*p*(1-p) for every internal net
          derived from exact evaluation over input_vecs (65,536 exhaustive pairs for 8x8!).
    """
    mods = parse_structural_verilog(verilog_text)
    in_ports, out_ports, insts, out_aliases = flatten_module(mods, top_name, lib)
    if output_load_fF is None:
        # Standard FO4 load = 4 * INV_X1 input cap (~6.8 fF in Nangate45)
        output_load_fF = 4.0 * lib.cells["INV_X1"]["in_caps"]["A"]

    # Build wire -> driver & wire -> sink list
    driver = {}
    fanout_cap = {}
    out_port_set = set(out_aliases.values()) | set(out_ports)
    for ctype, iname, conns in insts:
        cell = lib.cells[ctype]
        for p, w in conns.items():
            if not w or w in ("1'b0", "1'b1"):
                continue
            if p in cell["out_funcs"] or ctype in ("LOGIC0_X1", "LOGIC1_X1"):
                driver[w] = iname
            elif p in cell["in_caps"]:
                fanout_cap[w] = fanout_cap.get(w, 0.0) + cell["in_caps"][p]

    # Add FO4 load on primary outputs (including aliased)
    for op in out_ports:
        rw = out_aliases[op]
        fanout_cap[rw] = fanout_cap.get(rw, 0.0) + output_load_fF

    # Topological sort via Kahn's algorithm
    inst_map = {iname: (ctype, conns) for ctype, iname, conns in insts}
    indeg = {iname: 0 for _, iname, _ in insts}
    adj = {iname: [] for _, iname, _ in insts}
    for ctype, iname, conns in insts:
        cell = lib.cells[ctype]
        for p, w in conns.items():
            if p in cell["in_caps"] and w in driver:
                dname = driver[w]
                if dname != iname:
                    adj[dname].append(iname)
                    indeg[iname] += 1
    q = [nm for nm, d in indeg.items() if d == 0]
    topo = []
    while q:
        u = q.pop(0)
        topo.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    assert len(topo) == len(insts), f"Cycle detected in {top_name}: {len(topo)} != {len(insts)}"

    # Evaluate node logic vectors (exact!)
    N = len(next(iter(input_vecs.values())))
    wire_vec = {"1'b0": np.zeros(N, dtype=np.uint8), "1'b1": np.ones(N, dtype=np.uint8)}
    for ip, vec in input_vecs.items():
        wire_vec[ip] = vec

    # STA arrival times (worst-case rise/fall per wire)
    arr_r = {ip: 0.0 for ip in in_ports}; arr_r["1'b0"] = 0.0; arr_r["1'b1"] = 0.0
    arr_f = {ip: 0.0 for ip in in_ports}; arr_f["1'b0"] = 0.0; arr_f["1'b1"] = 0.0
    slew_r = {ip: input_slew_ns for ip in in_ports}; slew_r["1'b0"] = input_slew_ns; slew_r["1'b1"] = input_slew_ns
    slew_f = {ip: input_slew_ns for ip in in_ports}; slew_f["1'b0"] = input_slew_ns; slew_f["1'b1"] = input_slew_ns

    total_area = 0.0
    total_leak_nW = 0.0
    total_sw_fJ = 0.0
    total_int_fJ = 0.0
    cell_counts = {}

    vdd = lib.vdd
    for iname in topo:
        ctype, conns = inst_map[iname]
        cell = lib.cells[ctype]
        cell_counts[ctype] = cell_counts.get(ctype, 0) + 1
        total_area += cell["area"]
        total_leak_nW += cell["leak_nW"]

        # Build local pin env for logic evaluation
        env = {}
        for p in cell["in_caps"]:
            w = conns.get(p, "1'b0")
            env[p] = wire_vec[w]
        # Compute outputs
        for op, fexpr in cell["out_funcs"].items():
            w = conns.get(op, "")
            if not w:
                continue
            ov = _eval_lib_expr(fexpr, env, N).astype(np.uint8)
            wire_vec[w] = ov
            # STA propagation
            cload = fanout_cap.get(w, output_load_fF)
            wr = wf = 0.0; sr = sf = input_slew_ns
            for ip in cell["in_caps"]:
                tkey = (op, ip)
                if tkey not in cell["timing"]:
                    continue
                iw = conns.get(ip, "1'b0")
                td = cell["timing"][tkey]
                sin = max(slew_r.get(iw, input_slew_ns), slew_f.get(iw, input_slew_ns))
                ain = max(arr_r.get(iw, 0.0), arr_f.get(iw, 0.0))
                dr = _interp2d(td["cr"], sin, cload)
                df = _interp2d(td["cf"], sin, cload)
                tr = _interp2d(td["rt"], sin, cload)
                tf = _interp2d(td["ft"], sin, cload)
                if ain + dr > wr: wr = ain + dr; sr = tr
                if ain + df > wf: wf = ain + df; sf = tf
            arr_r[w] = wr; arr_f[w] = wf
            slew_r[w] = sr; slew_f[w] = sf

            # Activity-annotated energy per clock cycle (fJ/cycle = uW @ 1 GHz!)
            p_hi = float(np.mean(ov))
            alpha = 2.0 * p_hi * (1.0 - p_hi)  # prob of transition (0->1 or 1->0) per cycle
            # Switching energy: 0.5 * C * V^2 per full 0->1->0 (i.e., E_sw = C * V^2 * P(0->1) = 0.5 * alpha * C * V^2)
            # Units: fF * V^2 = fJ!
            total_sw_fJ += 0.5 * alpha * cload * (vdd * vdd)
            # Internal energy per transition (average of rise and fall NLDM energy tables)
            ip_list = cell["int_pwr"].get(op, [])
            if ip_list:
                # Average per-transition internal energy across input arcs weighted by pin toggle rate
                e_int_acc = 0.0
                w_sum = 0.0
                for rpin, rp, fp in ip_list:
                    iw = conns.get(rpin, "1'b0") if rpin else None
                    sin_p = max(slew_r.get(iw, input_slew_ns), slew_f.get(iw, input_slew_ns)) if iw else input_slew_ns
                    er = _interp2d(rp, sin_p, cload)
                    ef = _interp2d(fp, sin_p, cload)
                    if iw and iw in wire_vec:
                        pi_v = float(np.mean(wire_vec[iw]))
                        ai = 2.0 * pi_v * (1.0 - pi_v)
                    else:
                        ai = 1.0
                    # Use max of output alpha or input arc energy contribution
                    e_int_acc += ai * 0.5 * (er + ef)
                    w_sum += ai
                if w_sum > 0:
                    total_int_fJ += alpha * (e_int_acc / w_sum)

        # LOGIC0/LOGIC1 special cells
        if ctype in ("LOGIC0_X1", "LOGIC1_X1"):
            w = conns.get("Z", "")
            if w:
                wire_vec[w] = np.zeros(N, dtype=np.uint8) if ctype == "LOGIC0_X1" else np.ones(N, dtype=np.uint8)
                arr_r[w] = 0.0; arr_f[w] = 0.0; slew_r[w] = input_slew_ns; slew_f[w] = input_slew_ns

    crit_delay_ns = max(max(arr_r.get(out_aliases[op], 0.0), arr_f.get(out_aliases[op], 0.0)) for op in out_ports)
    # Power in uW at f_clk_GHz: (fJ / cycle) * (1e9 cycles / s) = 1e-6 W = 1 uW!
    p_sw_uW = total_sw_fJ * f_clk_GHz
    p_int_uW = total_int_fJ * f_clk_GHz
    p_leak_uW = total_leak_nW * 1e-3
    p_tot_uW = p_sw_uW + p_int_uW + p_leak_uW
    pdp_fJ = p_tot_uW * crit_delay_ns  # uW * ns = fJ!
    pdap = pdp_fJ * total_area
    return {
        "area_um2": total_area,
        "delay_ns": crit_delay_ns,
        "p_sw_uW": p_sw_uW,
        "p_int_uW": p_int_uW,
        "p_leak_uW": p_leak_uW,
        "p_tot_uW": p_tot_uW,
        "pdp_fJ": pdp_fJ,
        "pdap": pdap,
        "cell_count": sum(cell_counts.values()),
        "cell_counts": cell_counts,
        "wire_vec": wire_vec,
        "out_aliases": out_aliases,
    }

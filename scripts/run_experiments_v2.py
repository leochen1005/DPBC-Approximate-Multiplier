"""
run_experiments_v2.py — Comprehensive v2 Experimental Verification Suite:
  1. Single-cell Stage-1 (p=0.25) & Stage-2-representative (0.5, 0.15, 0.5, 0.15) stats
  2. Exhaustive 65,536-pair 8x8 unsigned & signed Baugh-Wooley accuracy (22 architectures!)
  3. Ablation Study: Theorem 1/2 Pin Pairing & Correlation-Aware SAPAA-PP vs Naive/Indep
  4. Even-Cardinality Dominant-Column Parity Sweep (k_approx in {5, 6, 7, 8, 9}, unsigned & signed)
  5. Multi-Term MAC Accumulation Scaling Law (K = 1, 9, 25, 64, 128, 256; M = 10,000 trials; unsigned & signed)
  6. 16x16 Scalability (unsigned & signed Baugh-Wooley; N = 50,000 random pairs + 1,000 MAC-64/128 blocks)
  7. Real Standard Application Benchmarks:
       - 5x5 Gaussian smoothing on 4 real standard images (skimage.data: camera, coins, moon, astronaut gray)
       - Real image blending (camera + coins, 256x256)
       - 64-tap Hamming-windowed sinc low-pass FIR filter (2,000 samples, multi-tone + noise)
       - Real quantized INT8 neural network (PyTorch MLP 784->64->10 trained on MNIST 60k train set,
         evaluated on 2,000 real MNIST test images using EXACT bit-exact approximate 8x8 signed Baugh-Wooley
         multiplier LUT in BOTH FC1 and FC2 layers!)
  Saves JSON results to F:/SCI_Q2_IC_Paper/results_v2/experiments_v2.json
  and image maps for Figure 5 to F:/SCI_Q2_IC_Paper/results_v2/app_vis_arrays.npz.
"""

import json
import os
import sys
import numpy as np
from skimage import data, color, transform
from skimage.metrics import structural_similarity as ssim_fn
from scipy.signal import firwin
import torch
import torch.nn as nn
from torchvision import datasets, transforms

sys.path.insert(0, r"F:\SCI_Q2_IC_Paper\scripts")
import v2_models as vm

OUT_DIR = r"F:\SCI_Q2_IC_Paper\results_v2"
os.makedirs(OUT_DIR, exist_ok=True)

def mult_stats(prod, ex, pmax):
    e = (prod - ex).astype(np.float64)
    er = float(np.mean(e != 0) * 100.0)
    med = float(np.mean(np.abs(e)))
    nmed = float(med / pmax)
    bias = float(np.mean(e))
    rmse = float(np.sqrt(np.mean(e * e)))
    max_ed = int(np.max(np.abs(e)))
    mask = ex != 0
    mred = float(np.mean(np.abs(e[mask]) / np.abs(ex[mask])))
    return {
        "ER": round(er, 2), "MED": round(med, 2), "NMED": round(nmed, 6),
        "MRED": round(mred, 5), "Bias": round(bias, 3), "RMSE": round(rmse, 2),
        "MaxED": max_ed,
    }

def train_and_quantize_mnist():
    torch.manual_seed(2026)
    np.random.seed(2026)
    tfm = transforms.ToTensor()
    train_ds = datasets.MNIST(root=r"F:\SCI_Q2_IC_Paper\data", train=True, download=False, transform=tfm)
    test_ds = datasets.MNIST(root=r"F:\SCI_Q2_IC_Paper\data", train=False, download=False, transform=tfm)
    train_loader = torch.utils.data.DataLoader(train_ds, batch_size=256, shuffle=True)

    model = nn.Sequential(
        nn.Flatten(),
        nn.Linear(784, 64, bias=True),
        nn.ReLU(),
        nn.Linear(64, 10, bias=True),
    )
    opt = torch.optim.Adam(model.parameters(), lr=2e-3)
    crit = nn.CrossEntropyLoss()
    model.train()
    for epoch in range(5):
        for xb, yb in train_loader:
            opt.zero_grad()
            loss = crit(model(xb), yb)
            loss.backward()
            opt.step()

    model.eval()
    # Symmetric INT8 post-training quantization (activations in [-127, 127], or uint8 [0,127] after ReLU/input)
    # Using signed int8 [-127, 127] so signed Baugh-Wooley 8x8 multiplier is exercised directly!
    w1 = model[1].weight.detach().numpy()
    b1 = model[1].bias.detach().numpy()
    w2 = model[3].weight.detach().numpy()
    b2 = model[3].bias.detach().numpy()

    X_test = test_ds.data.numpy()[:2000].reshape(2000, 784).astype(np.float32) / 255.0
    Y_test = test_ds.targets.numpy()[:2000]

    # Quantize input x in [0,1] -> int8 [0, 127] (scale = 1/127)
    s_x = 1.0 / 127.0
    x_q = np.clip(np.round(X_test / s_x), -127, 127).astype(np.int16)
    s_w1 = np.max(np.abs(w1)) / 127.0
    w1_q = np.clip(np.round(w1 / s_w1), -127, 127).astype(np.int16)
    b1_q = np.round(b1 / (s_x * s_w1)).astype(np.float64)

    # Exact float hidden to calibrate h scale
    h_ex_int = x_q.astype(np.float64) @ w1_q.T.astype(np.float64) + b1_q
    h_ex_relu = np.maximum(0.0, h_ex_int) * (s_x * s_w1)
    s_h = np.max(h_ex_relu) / 127.0
    s_w2 = np.max(np.abs(w2)) / 127.0
    w2_q = np.clip(np.round(w2 / s_w2), -127, 127).astype(np.int16)
    b2_q = np.round(b2 / (s_h * s_w2)).astype(np.float64)

    # Exact quantized baseline accuracy
    h_q_ex = np.clip(np.round(h_ex_relu / s_h), 0, 127).astype(np.int16)
    out_ex = h_q_ex.astype(np.float64) @ w2_q.T.astype(np.float64) + b2_q
    fp_acc = float(np.mean(np.argmax(model(torch.tensor(X_test)).detach().numpy(), axis=1) == Y_test) * 100.0)
    ex_acc = float(np.mean(np.argmax(out_ex, axis=1) == Y_test) * 100.0)
    print(f"      MNIST 2,000 test images: FP32 Acc={fp_acc:.2f}%, Exact INT8 Acc={ex_acc:.2f}%")
    return x_q, w1_q, b1_q, s_x * s_w1, s_h, w2_q, b2_q, Y_test, out_ex, fp_acc, ex_acc

def eval_mnist_approx(lut_signed, x_q, w1_q, b1_q, s1, s_h, w2_q, b2_q, Y_test, out_ex):
    # Index LUT using two's complement uint8 indexing: (a & 0xFF, b & 0xFF)
    xq_u = (x_q & 0xFF).astype(np.uint8)
    w1_u = (w1_q & 0xFF).astype(np.uint8)
    w2_u = (w2_q & 0xFF).astype(np.uint8)
    # Vectorized chunked matmul using exact 8x8 signed LUT! (2000 x 784 x 64)
    N = xq_u.shape[0]
    h_acc = np.zeros((N, w1_u.shape[0]), dtype=np.float64)
    for n0 in range(0, N, 50):
        n1 = min(N, n0 + 50)
        # Chunk over input dim 784 in blocks of 64 to keep memory tiny
        sub = np.zeros((n1 - n0, w1_u.shape[0]), dtype=np.int64)
        for d0 in range(0, 784, 56):
            d1 = min(784, d0 + 56)
            a_blk = xq_u[n0:n1, d0:d1, None]         # (B, D, 1)
            b_blk = w1_u[None, :, d0:d1].transpose(0, 2, 1)  # (1, D, 64)
            sub += np.sum(lut_signed[a_blk, b_blk], axis=1, dtype=np.int64)
        h_acc[n0:n1] = sub.astype(np.float64) + b1_q
    h_relu = np.maximum(0.0, h_acc) * s1
    h_q = np.clip(np.round(h_relu / s_h), 0, 127).astype(np.int16)
    hq_u = (h_q & 0xFF).astype(np.uint8)
    out = np.sum(lut_signed[hq_u[:, :, None], w2_u.T[None, :, :]], axis=1, dtype=np.int64).astype(np.float64) + b2_q
    acc = float(np.mean(np.argmax(out, axis=1) == Y_test) * 100.0)
    agr = float(np.mean(np.argmax(out, axis=1) == np.argmax(out_ex, axis=1)) * 100.0)
    sig_pow = float(np.mean(out_ex ** 2))
    err_pow = float(np.mean((out - out_ex) ** 2))
    snr = float(10.0 * np.log10(sig_pow / max(err_pow, 1e-18)))
    return round(acc, 2), round(agr, 2), round(snr, 2)

def eval_gaussian_4imgs(lut_u, imgs_dict):
    # 5x5 integer Gaussian kernel (weights 5..205, sum = 1365 -> scale to 0..255)
    g1d = np.array([1, 4, 6, 4, 1], dtype=np.int32)
    kern = np.outer(g1d, g1d)  # sum 256 -> scale by 1365/256 ~ integer 5..205 (keep <=255)
    kern = np.clip(np.round(kern * 5.0), 1, 255).astype(np.uint8)
    ksum = float(np.sum(kern))
    psnrs, ssims, mses = [], [], []
    err_map_cam = None
    for nm, img in imgs_dict.items():
        H, W = img.shape
        pad = np.pad(img, 2, mode="edge")
        acc_ex = np.zeros((H, W), dtype=np.float64)
        acc_ap = np.zeros((H, W), dtype=np.float64)
        for dy in range(5):
            for dx in range(5):
                patch = pad[dy:dy + H, dx:dx + W]
                kval = kern[dy, dx]
                acc_ex += patch.astype(np.float64) * float(kval)
                acc_ap += lut_u[patch, kval].astype(np.float64)
        im_ex = acc_ex / ksum
        im_ap = np.clip(acc_ap / ksum, 0.0, 255.0)
        mse = float(np.mean((im_ap - im_ex) ** 2))
        psnr = float(10.0 * np.log10((255.0 ** 2) / max(mse, 1e-18)))
        ss = float(ssim_fn(im_ex, im_ap, data_range=255.0))
        mses.append(mse); psnrs.append(psnr); ssims.append(ss)
        if nm == "camera":
            err_map_cam = np.abs(im_ap - im_ex)
    return {
        "MSE_mean": round(float(np.mean(mses)), 4),
        "PSNR_mean": round(float(np.mean(psnrs)), 2),
        "PSNR_std": round(float(np.std(psnrs)), 2),
        "SSIM_mean": round(float(np.mean(ssims)), 5),
        "per_image_PSNR": {list(imgs_dict.keys())[i]: round(psnrs[i], 2) for i in range(len(psnrs))},
    }, err_map_cam

def eval_blending(lut_u, img1, img2):
    # Pixel-wise multiplication / 255
    ex = (img1.astype(np.float64) * img2.astype(np.float64)) / 255.0
    ap = np.clip(lut_u[img1, img2].astype(np.float64) / 255.0, 0.0, 255.0)
    mse = float(np.mean((ap - ex) ** 2))
    psnr = float(10.0 * np.log10((255.0 ** 2) / max(mse, 1e-18)))
    ss = float(ssim_fn(ex, ap, data_range=255.0))
    return round(psnr, 2), round(ss, 5)

def eval_fir64(lut_u):
    # Real 64-tap Hamming-windowed sinc low-pass FIR (fc = 0.2 * fs/2), quantized to uint8 [0..255]
    rng = np.random.default_rng(777)
    h_f = firwin(64, 0.22, window="hamming")
    h_q = np.clip(np.round((h_f / np.max(h_f)) * 240.0), 0, 255).astype(np.uint8)
    n_sig = 2000
    t = np.arange(n_sig)
    sig = 127.0 + 60.0 * np.sin(2 * np.pi * 0.04 * t) + 35.0 * np.sin(2 * np.pi * 0.11 * t) + 20.0 * rng.standard_normal(n_sig)
    x_q = np.clip(np.round(sig), 0, 255).astype(np.uint8)
    # 1,937 valid output frames
    M = n_sig - 64
    ex = np.zeros(M, dtype=np.float64)
    ap = np.zeros(M, dtype=np.float64)
    for k in range(64):
        xk = x_q[k:k + M]
        hk = h_q[k]
        ex += xk.astype(np.float64) * float(hk)
        ap += lut_u[xk, hk].astype(np.float64)
    snr = float(10.0 * np.log10(np.mean(ex ** 2) / max(np.mean((ap - ex) ** 2), 1e-18)))
    return round(snr, 2)

def eval_mac_scaling(lut, ex, pmax, signed=False, Ks=(1, 9, 25, 64, 128, 256), M=10000):
    rng = np.random.default_rng(202605 if not signed else 202606)
    e_flat = (lut - ex).astype(np.float64).ravel()
    out = {}
    for K in Ks:
        idx = rng.integers(0, 65536, size=(M, K))
        acc_e = np.sum(e_flat[idx], axis=1)
        nmed = float(np.mean(np.abs(acc_e)) / (K * pmax))
        rmse = float(np.sqrt(np.mean(acc_e ** 2)))
        out[str(K)] = {"NMED_1e4": round(nmed * 1e4, 2), "RMSE": round(rmse, 1)}
    return out

def main():
    print("[1/7] Computing single-cell Stage-1 (p=0.25) and Stage-2-rep (0.5,0.15,0.5,0.15) metrics ...")
    cell_stats = {}
    for cn in vm.CELL_FUNCS:
        _, _, b1, m1, _, er1 = vm.prob_approx_c42(cn, (0.25, 0.25, 0.25, 0.25))
        # Stage-2 with optimal pin ordering vs naive
        s2_raw = (0.5, 0.5, 0.15, 0.15)
        pm = vm.optimal_pin_perm_marginal(cn, s2_raw)
        _, _, b2_n, m2_n, _, _ = vm.prob_approx_c42(cn, s2_raw)
        _, _, b2_o, m2_o, _, _ = vm.prob_approx_c42(cn, [s2_raw[k] for k in pm])
        unif_er = sum(1 for m in range(16) if vm.CELL_E_NP[cn][m] != 0)
        cell_stats[cn] = {
            "unif_er_16": unif_er,
            "s1_er": round(er1, 4), "s1_med": round(m1, 4), "s1_bias": round(b1, 4),
            "s2_bad_med": round(m2_n, 4), "s2_opt_med": round(m2_o, 4), "s2_opt_bias": round(b2_o, 4),
        }

    print("[2/7] Running exhaustive 65,536-pair 8x8 unsigned & signed Baugh-Wooley evaluations ...")
    cfgs = [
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
    luts_u = {}; luts_s = {}
    table8 = {"unsigned": {}, "signed": {}}
    mac_scaling = {"unsigned": {}, "signed": {}}

    for signed in (False, True):
        key = "signed" if signed else "unsigned"
        ex, pmax = vm.exact_products_8x8(signed=signed)
        print(f"    --- {key} ---")
        for nm, kw in cfgs:
            sc, sp, ana_b = vm.assign_8x8(signed=signed, **kw)
            pr = vm.eval_mult8x8_lut(sc, sp, k_approx=kw["k_approx"], signed=signed)
            if signed: luts_s[nm] = pr
            else: luts_u[nm] = pr
            st = mult_stats(pr, ex, pmax)
            st["AnaBias"] = round(float(ana_b), 3)
            table8[key][nm] = st
            if nm != "Exact-Dadda":
                mac_scaling[key][nm] = eval_mac_scaling(pr, ex, pmax, signed=signed)
            print(f"      {nm:16s}: ER={st['ER']:5.2f}% MED={st['MED']:6.2f} NMED={st['NMED']:.5f} MRED={st['MRED']:.5f} Bias={st['Bias']:+7.2f} (ana={st['AnaBias']:+6.2f}) RMSE={st['RMSE']:6.2f}")

    print("[3/7] Running Pin-Pairing & Correlation-Aware SAPAA-PP Ablation ...")
    ablation = {}
    ex_u, pm_u = vm.exact_products_8x8(False)
    for label, mode, pp, ca in [
        ("DPBC-H (no PP, indep)",   "dpbc_h", False, False),
        ("DPBC-H (PP, indep)",      "dpbc_h", True,  False),
        ("DPBC-H (PP, corr-aware)", "dpbc_h", True,  True),
        ("DPBC-A (no PP, indep)",   "dpbc_a", False, False),
        ("DPBC-A (PP, indep)",      "dpbc_a", True,  False),
        ("DPBC-A (PP, corr-aware)", "dpbc_a", True,  True),
        ("DPBC-HA (PP, corr-aware)","dpbc_ha",True,  True),
        ("DPBC-A (no-same-col-pen, signed)", "dpbc_a", True, True),
    ]:
        sgn = "signed" in label
        ex_t, pm_t = vm.exact_products_8x8(sgn)
        sc, sp, ana_b = vm.assign_8x8(k_approx=8, signed=sgn, mode=mode, use_pin_pairing=pp, correlation_aware=ca, use_same_col_pen=(not sgn))
        pr = vm.eval_mult8x8_lut(sc, sp, k_approx=8, signed=sgn)
        st = mult_stats(pr, ex_t, pm_t)
        st["AnaBias"] = round(float(ana_b), 3)
        ablation[label] = st
        print(f"      {label:35s}: MED={st['MED']:6.2f} MRED={st['MRED']:.5f} Bias={st['Bias']:+7.2f} (ana={st['AnaBias']:+6.2f}) RMSE={st['RMSE']:6.2f}")

    print("[4/7] Running Even-Cardinality Dominant-Column Parity Sweep (k=5..9, unsigned & signed) ...")
    parity_sweep = {"unsigned": {}, "signed": {}}
    col_card = {5: "Odd (1+1=2? wait: check)", 6: "Even (2)", 7: "Odd (3)", 8: "Even (2)", 9: "Even (2)"}
    # Exact slot counts per column k in 8x8 Dadda:
    # S1: C5(1), C6(1), C7(2), C8(1), C9(1), C10(1)
    # S2: C3(1), C4(1), C5(1), C6(1), C7(1), C8(1), C9(1), C10(1)
    exact_card = {5: "Even (2)", 6: "Even (2)", 7: "Odd (3)", 8: "Even (2)", 9: "Even (2)"}
    for signed in (False, True):
        key = "signed" if signed else "unsigned"
        ex, pmax = vm.exact_products_8x8(signed=signed)
        for k in (5, 6, 7, 8, 9):
            for fam in ("dpbc_h", "dpbc_a"):
                sc, sp, ana_b = vm.assign_8x8(k_approx=k, signed=signed, mode=fam, use_pin_pairing=True, correlation_aware=True)
                pr = vm.eval_mult8x8_lut(sc, sp, k_approx=k, signed=signed)
                st = mult_stats(pr, ex, pmax)
                ms = eval_mac_scaling(pr, ex, pmax, signed=signed, Ks=(64,), M=5000)
                st["AnaBias"] = round(float(ana_b), 3)
                st["MAC64_1e4"] = ms["64"]["NMED_1e4"]
                st["Parity"] = exact_card[k]
                parity_sweep[key][f"{fam}_k{k}"] = st
            print(f"      [{key:8s}] k={k} ({exact_card[k]:8s})  DPBC-H Bias={parity_sweep[key][f'dpbc_h_k{k}']['Bias']:+6.2f} MED={parity_sweep[key][f'dpbc_h_k{k}']['MED']:6.2f}  DPBC-A Bias={parity_sweep[key][f'dpbc_a_k{k}']['Bias']:+6.2f} MED={parity_sweep[key][f'dpbc_a_k{k}']['MED']:6.2f}")

    print("[5/7] Running 16x16 Scalability (unsigned & signed Baugh-Wooley, N=50,000 random pairs + 1,000 MAC-64/128) ...")
    rng16 = np.random.default_rng(202616)
    N16 = 50000
    a16_u = rng16.integers(0, 65536, size=N16, dtype=np.uint32)
    b16_u = rng16.integers(0, 65536, size=N16, dtype=np.uint32)
    a16_s = np.where(a16_u >= 32768, a16_u.astype(np.int64) - 65536, a16_u.astype(np.int64))
    b16_s = np.where(b16_u >= 32768, b16_u.astype(np.int64) - 65536, b16_u.astype(np.int64))

    m16_cfgs = [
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
    table16 = {"unsigned": {}, "signed": {}}
    for signed in (False, True):
        key = "signed" if signed else "unsigned"
        ex16 = (a16_s * b16_s) if signed else (a16_u.astype(np.int64) * b16_u.astype(np.int64))
        pmax16 = float(32768 ** 2) if signed else float(65535 ** 2)
        print(f"    --- 16x16 {key} ---")
        for nm, kw in m16_cfgs:
            ts = vm.build_16x16_dadda(signed=signed, **kw)
            pr16 = vm.eval_mult16x16_batch(ts, a16_u, b16_u)
            e16 = (pr16 - ex16).astype(np.float64)
            med = float(np.mean(np.abs(e16)))
            nmed = med / pmax16
            nbias = float(np.mean(e16) / pmax16)
            mask = ex16 != 0
            mred = float(np.mean(np.abs(e16[mask]) / np.abs(ex16[mask])))
            # MAC-64 and MAC-128 via random resampling of the 50k errors (1000 blocks)
            idx64 = rng16.integers(0, N16, size=(1000, 64))
            mac64 = float(np.mean(np.abs(np.sum(e16[idx64], axis=1))) / (64.0 * pmax16))
            idx128 = rng16.integers(0, N16, size=(1000, 128))
            mac128 = float(np.mean(np.abs(np.sum(e16[idx128], axis=1))) / (128.0 * pmax16))
            table16[key][nm] = {
                "NMED": float(f"{nmed:.3e}"), "MRED": float(f"{mred:.3e}"),
                "NormBias": float(f"{nbias:.3e}"), "MAC64_NMED": float(f"{mac64:.3e}"),
                "MAC128_NMED": float(f"{mac128:.3e}"),
            }
            print(f"      {nm:16s}: NMED={nmed:.3e} MRED={mred:.3e} NBias={nbias:+.3e} MAC64={mac64:.3e} MAC128={mac128:.3e}")

    print("[6/7] Running Real Image Processing (4 skimage.data images) & 64-Tap Windowed-Sinc FIR ...")
    imgs = {
        "camera": transform.resize(data.camera(), (256, 256), anti_aliasing=True, preserve_range=True).astype(np.uint8),
        "coins":  transform.resize(data.coins(), (256, 256), anti_aliasing=True, preserve_range=True).astype(np.uint8),
        "moon":   transform.resize(data.moon(), (256, 256), anti_aliasing=True, preserve_range=True).astype(np.uint8),
        "astronaut": (color.rgb2gray(transform.resize(data.astronaut(), (256, 256), anti_aliasing=True)) * 255.0).astype(np.uint8),
    }

    print("[7/7] Training PyTorch MLP & running REAL INT8 MNIST (2,000 test images, signed Baugh-Wooley!) ...")
    x_q, w1_q, b1_q, s1, s_h, w2_q, b2_q, Y_test, out_ex, fp_acc, ex_acc = train_and_quantize_mnist()

    app_list = [
        "Momeni-D2", "VK17", "Esposito-4G", "Yang1", "Sabetzadeh19",
        "Park-NC", "Park-Dual-PP", "MinAC-37", "MinAC-1", "MinAC-10", "MinAC-10-OptPin", "Sadeghi24",
        "All-DPAC-NH", "All-DPAC-PH", "DPBC-H", "DPBC-M", "DPBC-HA", "DPBC-A",
    ]
    apps = {}
    err_maps = {"camera_orig": imgs["camera"]}
    for nm in app_list:
        g_res, emap = eval_gaussian_4imgs(luts_u[nm], imgs)
        bl_psnr, bl_ssim = eval_blending(luts_u[nm], imgs["camera"], imgs["coins"])
        fir_snr = eval_fir64(luts_u[nm])
        mn_acc, mn_agr, mn_snr = eval_mnist_approx(luts_s[nm], x_q, w1_q, b1_q, s1, s_h, w2_q, b2_q, Y_test, out_ex)
        apps[nm] = {
            "Gauss4": g_res,
            "Blend_PSNR": bl_psnr, "Blend_SSIM": bl_ssim,
            "FIR64_SNR": fir_snr,
            "MNIST_Acc": mn_acc, "MNIST_Agr": mn_agr, "MNIST_Logit_SNR": mn_snr,
        }
        if nm in ("VK17", "Momeni-D2", "MinAC-10", "Park-NC", "DPBC-H", "DPBC-A"):
            err_maps[f"err_{nm}"] = emap
        print(f"      {nm:16s}: GaussPSNR={g_res['PSNR_mean']:5.2f}±{g_res['PSNR_std']:.2f}dB  Blend={bl_psnr:5.2f}dB  FIR64={fir_snr:5.2f}dB  MNIST={mn_acc:5.2f}% (SNR={mn_snr:5.2f}dB)")

    # Save everything
    np.savez_compressed(os.path.join(OUT_DIR, "app_vis_arrays.npz"), **err_maps)
    payload = {
        "cell_stats": cell_stats,
        "table8": table8,
        "ablation": ablation,
        "parity_sweep": parity_sweep,
        "mac_scaling": mac_scaling,
        "table16": table16,
        "mnist_meta": {"fp32_acc": round(fp_acc, 2), "exact_int8_acc": round(ex_acc, 2), "n_test": 2000},
        "applications": apps,
    }
    with open(os.path.join(OUT_DIR, "experiments_v2.json"), "w") as f:
        json.dump(payload, f, indent=2)
    print("DONE! Saved results_v2/experiments_v2.json and app_vis_arrays.npz.")

if __name__ == "__main__":
    main()

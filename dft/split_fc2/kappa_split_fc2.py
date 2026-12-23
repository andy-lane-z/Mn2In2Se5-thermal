#!/usr/bin/env python3
'''Compare the intrinsic RTA kappa of the split_fc2 FC2 sets (bases.npz from
run_kappa_split_fc2.py; A800 phono3py 4.4.0, mesh 16x16x4, production fc3).

Sets: prod, FM_ctl, fit_l0.0, fit_l0.5, diff_l0.0, diff_l0.5 (diff = prod + (fit - FM_ctl)).
R_direct(l) = kappa_xx(fit_l) / kappa_xx(FM_ctl);   R_diff(l) = kappa_xx(diff_l) / kappa_xx(prod).
Criterion (fixed before the runs, 300 K, direct method): R(0.5) >= 1.15 -> 成立;
1.05-1.15 -> intermediate (stop and report); < 1.05 -> not supported.
Also the 300 K kappa_xx-weighted mean scattering rate 4*pi*Gamma (1-2 THz, = 1/tau in ps^-1).
Writes <out> (results JSON) and prints the table.
'''
import argparse, json
from pathlib import Path
import numpy as np

T_REPORT = [100, 200, 300, 400, 500, 600]
TARGET = {"l0.0": 0.0, "l0.5": 0.5}


def load(d):
    b = np.load(Path(d) / "bases.npz")
    meta = json.loads((Path(d) / "bases_meta.json").read_text())
    return b, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kwork", default=str(Path.home() / "work" / "split_fc2_kappa"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    kwork = Path(a.kwork)
    sets = ["prod", "FM_ctl", "fit_l0.0", "fit_l0.5", "diff_l0.0", "diff_l0.5"]
    B, meta = {}, None
    for s in sets:
        d = kwork / "run" / s
        if not (d / "bases.npz").exists():
            print(f"[WARN] missing {d}/bases.npz; skipped")
            continue
        B[s], m = load(d)
        meta = meta or m
        if list(m["mesh"]) != [16, 16, 4]:
            raise SystemExit(f"{s}: mesh {m['mesh']} != 16 16 4")
    T = B["FM_ctl"]["T"] if "FM_ctl" in B else B["prod"]["T"]
    have_prod = "prod" in B; have_fm = "FM_ctl" in B
    lines = []
    def P(*x):
        s = " ".join(str(i) for i in x); lines.append(s); print(s)

    P("=== intrinsic RTA kappa (W/mK), mesh 16x16x4, production fc3; T =", list(T))
    P("set        " + "".join(f"{int(t):>10d}" for t in T) + "   (xx / zz)")
    for s in ["prod", "FM_ctl", "fit_l0.0", "fit_l0.5", "diff_l0.0", "diff_l0.5"]:
        if s not in B: continue
        k = B[s]["kappa0"][:, [0, 2]]
        P(f"{s:10s} " + "".join(f"{k[i,0]:6.3f}/{k[i,1]:4.3f}" for i in range(len(T))))
    out = {"T": [float(t) for t in T], "sets": {}, "checks": {}, "criteria": {}}
    for s in B:
        k = B[s]["kappa0"][:, [0, 2]]
        out["sets"][s] = {"kappa_xx": [round(float(x), 4) for x in k[:, 0]],
                          "kappa_zz": [round(float(x), 4) for x in k[:, 1]]}
    i300 = int(np.argmin(np.abs(T - 300)))
    # --- checks
    if "FM_ctl" in B:
        k_fm = B["FM_ctl"]["kappa0"][i300, 0]
        dev = k_fm / 2.979 - 1
        ok = abs(dev) <= 0.01
        P(f"\ncheck FM_ctl kappa_xx(300 K) = {k_fm:.4f} vs 2.979: {100*dev:+.2f} %  -> {'OK (<=1 %)' if ok else 'FAIL'}")
        out["checks"]["FM_ctl_kappa_xx_300K"] = {"value": float(k_fm), "expected": 2.979,
                                                 "rel_dev": float(dev), "ok": bool(ok)}
    # --- ratios
    if have_fm and have_prod:
        P("\n=== ratios")
        P("T      R_direct(0.0)  R_direct(0.5)  R_diff(0.0)   R_diff(0.5)   |dR|/R (0.0)  |dR|/R (0.5)   FM_ctl/prod")
        out["ratios"] = {}
        for i, t in enumerate(T):
            r = {}
            for l in ("l0.0", "l0.5"):
                rd = B[f"fit_{l}"]["kappa0"][i, 0] / B["FM_ctl"]["kappa0"][i, 0] if f"fit_{l}" in B else None
                rf = B[f"diff_{l}"]["kappa0"][i, 0] / B["prod"]["kappa0"][i, 0] if f"diff_{l}" in B else None
                r[l] = {"R_direct": rd, "R_diff": rf,
                        "rel_gap": (abs(rd - rf) / rd if (rd and rf) else None)}
            r["FM_ctl_over_prod"] = float(B["FM_ctl"]["kappa0"][i, 0] / B["prod"]["kappa0"][i, 0])
            out["ratios"][str(int(t))] = r
            def fmt(x): return "   —   " if x is None else f"{x:8.3f}"
            P(f"{int(t):4d}  {fmt(r['l0.0']['R_direct'])}      {fmt(r['l0.5']['R_direct'])}     {fmt(r['l0.0']['R_diff'])}     {fmt(r['l0.5']['R_diff'])}     "
              + (fmt(r['l0.0']['rel_gap']) if r['l0.0']['rel_gap'] is not None else "   —   ") + "      "
              + (fmt(r['l0.5']['rel_gap']) if r['l0.5']['rel_gap'] is not None else "   —   ") + f"     {r['FM_ctl_over_prod']:.3f}")
    # --- criterion
    if f"fit_l0.5" in B and "FM_ctl" in B:
        r05 = out["ratios"][str(int(T[i300]))]["l0.5"]["R_direct"]
        if r05 >= 1.15: conclusion = "成立：劈裂显著压低 kappa_in"
        elif r05 >= 1.05: conclusion = "介于两者之间，停下报告"
        else: conclusion = "不支持"
        P(f"\ncriterion (300 K, direct R(0.5) = {r05:.3f}): {conclusion}")
        out["criteria"]["R_direct_l0.5_300K"] = {"value": float(r05), "conclusion": conclusion}
    # --- checks on the two R methods (both lambda)
    for l in ("l0.0", "l0.5"):
        if f"fit_{l}" in B and f"diff_{l}" in B and have_fm and have_prod:
            gap = out["ratios"][str(int(T[i300]))][l]["rel_gap"]
            ok = gap is not None and gap <= 0.05
            P(f"check |R_direct - R_diff|/R_direct at 300 K, lambda={l}: {100*gap:.2f} % -> {'OK (<=5 %)' if ok else 'FAIL'}")
            out["checks"][f"R_method_gap_300K_{l}"] = {"rel_gap": float(gap), "ok": bool(ok)}
    # --- weighted mean scattering rate 1-2 THz (kappa_xx weighted), 300 K
    P("\n=== 300 K, 1-2 THz, kappa_xx-weighted mean scattering rate 4*pi*Gamma (THz = ps^-1)")
    rate_rows = {}
    groups = {"lambda=0 (diff)": "diff_l0.0", "lambda=0.5 (diff)": "diff_l0.5", "lambda=1 (FM_ctl)": "FM_ctl",
              "lambda=0 (direct fit)": "fit_l0.0", "lambda=0.5 (direct fit)": "fit_l0.5",
              "prod (reference)": "prod"}
    for label, s in groups.items():
        if s not in B: continue
        b = B[s]
        freq = b["freq"]; wq = b["weights"].astype(float)
        sel = (freq >= 1.0) & (freq <= 2.0)
        kx = b["mk0"][i300, :, :, 0]
        g = b["g0"][i300]
        # mk0 already contains the q-point weights (kappa = sum(mk0)/N, see kappa_extrinsic.py cmd_bases),
        # so do NOT multiply by the q weights again (user review 2026-12-23: was a double weight)
        wgt = kx * sel
        den = float(wgt.sum())
        rate = float((wgt * (4 * np.pi * g)).sum() / den) if den > 0 else None
        fmean = float((wgt * freq).sum() / den) if den > 0 else None
        nmodes = int(sel.sum())
        rate_rows[label] = {"set": s, "mean_4piGamma_THz": rate, "kappa_xx_weighted_mean_freq_THz": fmean,
                            "n_modes": nmodes}
        P(f"  {label:24s} set={s:10s}  4*pi*Gamma = {rate:.4f} THz (= {rate:.4f} ps^-1),  weighted <nu> = {fmean:.3f} THz, modes {nmodes}")
    out["scattering_rate_1_2THz_300K"] = rate_rows
    # --- lowest frequency (from the fitted FC2 Gamma, results_split_fc2.json if present)
    res_path = kwork / "results_split_fc2.json"
    txt = None
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1))
        print("wrote", a.out)
    print("\n".join(lines) if False else "")


if __name__ == "__main__":
    main()

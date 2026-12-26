#!/usr/bin/env python3
'''Analyse the split_fc2 l0.0 kappa check (FC3 = rotfix only; mesh 16x16x4; T = 100..600).

bases.npz from run_kappa_split_fc2_l00.py in <kwork>/run/<set>_new:
  FM_ctl     POSCAR_relaxed + fc2_FM_ctl.hdf5
  fit_l0.0   l0.0 structure + fc2_l0.0.hdf5
  diff_l0.0  l0.0 structure + fc2_diff_l0.0.hdf5
Gates / ratios (user 2026-12-25):
  FM_ctl 300 K kappa_xx = 3.255 +- 1 %;
  R_direct(0) = kappa_xx(fit_l0.0) / kappa_xx(FM_ctl);
  R_diff(0)   = kappa_xx(diff_l0.0) / 3.2821  (3.2821 = new-FC3 prod 300 K, from the l0.5 run);
  if |R_direct - R_diff| / R_direct > 5 % -> report honestly;
  300 K, 1-2 THz kappa_xx-weighted mean 4*pi*Gamma (same algorithm as kappa_split_fc2.py;
  l0.5 references: FM_ctl_new 0.1018, fit_l0.5_new 0.0696).
kappa_zz: numbers only.
'''
import argparse, json
from pathlib import Path
import numpy as np

SETS = ["FM_ctl", "fit_l0.0", "diff_l0.0"]
FC3 = "new"
FM_EXPECT = 3.255
PROD_300K = 3.2821
L05_REFS = {"FM_ctl_new_4piGamma_300K": 0.1018, "fit_l0.5_new_4piGamma_300K": 0.0696,
            "prod_new_kappa_xx_300K": 3.2821}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kwork", default=str(Path.home() / "work" / "split_fc2_l00_kappa"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    kwork = Path(a.kwork)
    B, meta = {}, None
    for s in SETS:
        d = kwork / "run" / f"{s}_{FC3}"
        if not (d / "bases.npz").exists():
            raise SystemExit(f"missing {d}/bases.npz")
        B[s] = np.load(d / "bases.npz")
        meta = meta or json.loads((d / "bases_meta.json").read_text())
    T = B["FM_ctl"]["T"]
    i300 = int(np.argmin(np.abs(T - 300)))
    out = {"note": "split_fc2 l0.0 kappa check, mesh 16x16x4, FC3 = rotfix only "
                   "(MD5 449055fd3ea8f99ddc5b0bc7f4be444a); kappa_zz numbers only; "
                   "R_diff uses 3.2821 = new-FC3 prod 300 K kappa_xx from the l0.5 run",
           "T": [float(t) for t in T], "T_K_decision": float(T[i300]),
           "fc3": FC3, "sets": {}, "checks": {}, "ratios": {}, "l0.5_references": L05_REFS}
    lines = []
    def P(*x):
        s = " ".join(str(i) for i in x); lines.append(s); print(s)

    P("=== intrinsic RTA kappa (W/mK), mesh 16x16x4, FC3 = rotfix (new), T =", [int(t) for t in T])
    P("set            " + "".join(f"{int(t):>15d}" for t in T) + "    (xx / zz)")
    for s in SETS:
        k = B[s]["kappa0"][:, [0, 2]]
        P(f"{s:14s} " + "".join(f"{k[i, 0]:7.3f}/{k[i, 1]:6.3f}" for i in range(len(T))))
        out["sets"][s] = {"kappa_xx": [round(float(x), 4) for x in k[:, 0]],
                          "kappa_zz": [round(float(x), 4) for x in k[:, 1]]}

    P("\n=== gate: FM_ctl 300 K kappa_xx (new FC3)")
    kfm = float(B["FM_ctl"]["kappa0"][i300, 0])
    dev = kfm / FM_EXPECT - 1
    ok = abs(dev) <= 0.01
    P(f"FM_ctl 300 K kappa_xx = {kfm:.4f} vs {FM_EXPECT}: {100 * dev:+.2f} %  -> {'OK (<=1 %)' if ok else 'FAIL'}")
    out["checks"]["FM_ctl_kappa_xx_300K"] = {"value": kfm, "expected": FM_EXPECT,
                                             "rel_dev": float(dev), "ok": bool(ok)}

    P("\n=== ratios at 300 K (lambda = 0)")
    fit = B["fit_l0.0"]["kappa0"][i300, 0]
    dif = B["diff_l0.0"]["kappa0"][i300, 0]
    rd = float(fit / kfm)
    rf = float(dif / PROD_300K)
    gap = abs(rd - rf) / rd
    P(f"R_direct(0) = fit_l0.0/FM_ctl = {fit:.4f}/{kfm:.4f} = {rd:.4f}")
    P(f"R_diff(0)   = diff_l0.0/3.2821 = {dif:.4f}/{PROD_300K} = {rf:.4f}")
    P(f"gap |R_direct - R_diff|/R_direct = {100 * gap:.2f} %  -> {'OK (<=5 %)' if gap <= 0.05 else '> 5 %: report as is'}")
    out["ratios"]["300K"] = {"R_direct": rd, "R_diff": rf, "rel_gap": float(gap),
                             "FM_ctl_over_prod": float(kfm / PROD_300K),
                             "fit_over_prod": float(fit / PROD_300K),
                             "diff_over_prod": float(dif / PROD_300K),
                             "gap_ok_5pct": bool(gap <= 0.05)}
    P("\n=== R_direct(T) = fit_l0.0/FM_ctl (all T; R_diff(T) needs prod_new(T), only 300 K available)")
    rows = {}
    for i, t in enumerate(T):
        r = float(B["fit_l0.0"]["kappa0"][i, 0] / B["FM_ctl"]["kappa0"][i, 0])
        rows[str(int(t))] = {"R_direct": r}
        P(f"{int(t):4d} K  R_direct {r:.3f}")
    out["ratios"]["R_direct_by_T"] = rows

    P("\n=== 300 K, 1-2 THz, kappa_xx-weighted mean scattering rate 4*pi*Gamma (THz = ps^-1)")
    rate_rows = {}
    for s in SETS:
        b = B[s]
        freq = b["freq"]; sel = (freq >= 1.0) & (freq <= 2.0)
        kx = b["mk0"][i300, :, :, 0]; g = b["g0"][i300]
        wgt = kx * sel
        den = float(wgt.sum())
        rate = float((wgt * (4 * np.pi * g)).sum() / den) if den > 0 else None
        fmean = float((wgt * freq).sum() / den) if den > 0 else None
        rate_rows[f"{s}_new"] = {"mean_4piGamma_THz": rate, "kappa_xx_weighted_mean_freq_THz": fmean,
                                 "n_modes": int(sel.sum())}
        P(f"  {s:10s} FC3=new  4*pi*Gamma = {rate:.4f} THz (= ps^-1), weighted <nu> = {fmean:.3f} THz, modes {int(sel.sum())}")
    out["scattering_rate_1_2THz_300K"] = rate_rows
    P("  (l0.5 references: FM_ctl_new 0.1018, fit_l0.5_new 0.0696)")
    P("\n=== kappa_zz: listed in the kappa table above only; no conclusion.")
    out["problems"] = []
    if not ok:
        out["problems"].append(f"FM_ctl 300 K kappa_xx {kfm:.4f} deviates {100*dev:+.2f} % from {FM_EXPECT} (>1 %)")
    if gap > 0.05:
        out["problems"].append(f"|R_direct - R_diff|/R_direct = {100*gap:.2f} % > 5 % (report as is)")
    if out["problems"]:
        P("!! PROBLEMS: " + "; ".join(out["problems"]))
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1))
        print("wrote", a.out)
    (kwork / "kappa_split_fc2_l0.0.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

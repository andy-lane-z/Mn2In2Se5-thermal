#!/usr/bin/env python3
'''Compare the intrinsic RTA kappa of the split_fc2 FC2 sets for the OLD and the NEW (rotfix) FC3.

bases.npz from run_kappa_split_fc2.py (A800 phono3py 4.4.0, mesh 16x16x4, T = 100..600).
FC2 sets (dirs run/<set>_<fc3>, fc3 = old | new):
  prod, FM_ctl, fit_l0.5, diff_l0.5   (diff = prod + (fit - FM_ctl))
  R_direct(0.5) = kappa_xx(fit_l0.5) / kappa_xx(FM_ctl)
  R_diff(0.5)   = kappa_xx(diff_l0.5) / kappa_xx(prod)

Gates (user 2026-12-24):
  FM_ctl 300 K kappa_xx: old FC3 = 2.979, new FC3 = 3.255, each within 1 %;
  for each FC3 the two R methods at 300 K: |R_direct - R_diff| / R_direct <= 5 %.
Criterion (fixed; 300 K; NEW FC3; R_direct(0.5)):
  >= 1.15 成立; 1.05-1.15 stop and report; < 1.05 not supported;
  if old and new FC3 fall in different regions -> stop and report.
kappa_zz: numbers only, no conclusion.
Also: 300 K kappa_xx-weighted mean scattering rate 4*pi*Gamma over 1-2 THz (all sets, both FC3).
'''
import argparse, json
from pathlib import Path
import numpy as np

SETS = ["prod", "FM_ctl", "fit_l0.5", "diff_l0.5"]
FC3S = ["old", "new"]
FM_EXPECT = {"old": 2.979, "new": 3.255}
REGIONS = [("成立 (>= 1.15)", 1.15, 9.0), ("中间 (1.05-1.15) -> 停下报告", 1.05, 1.15),
           ("不支持 (< 1.05)", -9.0, 1.05)]


def region(r):
    for name, lo, hi in REGIONS:
        if lo <= r < hi:
            return name
    return "?"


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
    B, meta = {}, None
    for fc3 in FC3S:
        for s in SETS:
            d = kwork / "run" / f"{s}_{fc3}"
            if not (d / "bases.npz").exists():
                print(f"[WARN] missing {d}/bases.npz; skipped")
                continue
            B[(s, fc3)], m = load(d)
            meta = meta or m
            if list(m["mesh"]) != [16, 16, 4]:
                raise SystemExit(f"{s}_{fc3}: mesh {m['mesh']} != 16 16 4")
    T = B[("FM_ctl", "old")]["T"] if ("FM_ctl", "old") in B else B[("prod", "old")]["T"]
    i300 = int(np.argmin(np.abs(T - 300)))
    out = {"note": "split_fc2 kappa check, mesh 16x16x4, FC3 old (no rotational constraint) and new (rotfix); "
                   "kappa_zz numbers only",
           "T": [float(t) for t in T], "T_K_decision": float(T[i300]), "fc3": {}, "checks": {}, "ratios": {}}
    lines = []
    def P(*x):
        s = " ".join(str(i) for i in x); lines.append(s); print(s)

    P("=== intrinsic RTA kappa (W/mK), mesh 16x16x4, T =", [int(t) for t in T])
    P("set            " + "".join(f"{int(t):>9d}" for t in T) + "    (xx / zz)")
    for fc3 in FC3S:
        P(f"-- FC3 = {fc3} ({'old, 未加转动约束' if fc3 == 'old' else 'new, rotfix'})")
        for s in SETS:
            if (s, fc3) not in B:
                continue
            k = B[(s, fc3)]["kappa0"][:, [0, 2]]
            P(f"{s:14s} " + "".join(f"{k[i, 0]:5.3f}/{k[i, 1]:4.3f}" for i in range(len(T))))
        out["fc3"].setdefault(fc3, {})
        for s in SETS:
            if (s, fc3) not in B:
                continue
            k = B[(s, fc3)]["kappa0"][:, [0, 2]]
            out["fc3"][fc3][s] = {"kappa_xx": [round(float(x), 4) for x in k[:, 0]],
                                  "kappa_zz": [round(float(x), 4) for x in k[:, 1]]}

    # ---- gates
    P("\n=== gates")
    for fc3 in FC3S:
        if ("FM_ctl", fc3) not in B:
            continue
        kfm = float(B[("FM_ctl", fc3)]["kappa0"][i300, 0])
        dev = kfm / FM_EXPECT[fc3] - 1
        ok = abs(dev) <= 0.01
        P(f"FM_ctl 300 K kappa_xx, FC3={fc3}: {kfm:.4f} vs {FM_EXPECT[fc3]}: {100 * dev:+.2f} %  -> {'OK (<=1 %)' if ok else 'FAIL'}")
        out["checks"][f"FM_ctl_kappa_xx_300K_{fc3}"] = {"value": kfm, "expected": FM_EXPECT[fc3],
                                                        "rel_dev": float(dev), "ok": bool(ok)}

    # ---- ratios (l0.5) at every T
    P("\n=== ratios (lambda = 0.5)")
    P(" R_direct = kappa_xx(fit_l0.5)/kappa_xx(FM_ctl); R_diff = kappa_xx(diff_l0.5)/kappa_xx(prod)")
    out["ratios"] = {}
    for fc3 in FC3S:
        if not all((s, fc3) in B for s in SETS):
            continue
        rows = {}
        for i, t in enumerate(T):
            rd = float(B[("fit_l0.5", fc3)]["kappa0"][i, 0] / B[("FM_ctl", fc3)]["kappa0"][i, 0])
            rf = float(B[("diff_l0.5", fc3)]["kappa0"][i, 0] / B[("prod", fc3)]["kappa0"][i, 0])
            fp = float(B[("FM_ctl", fc3)]["kappa0"][i, 0] / B[("prod", fc3)]["kappa0"][i, 0])
            rows[str(int(t))] = {"R_direct": rd, "R_diff": rf,
                                 "rel_gap": abs(rd - rf) / rd, "FM_ctl_over_prod": fp}
        out["ratios"][fc3] = rows
        P(f"-- FC3 = {fc3}")
        for t in T:
            r = rows[str(int(t))]
            P(f"{int(t):4d} K  R_direct {r['R_direct']:.3f}  R_diff {r['R_diff']:.3f}  gap {100 * r['rel_gap']:.2f} %"
              f"   FM_ctl/prod {r['FM_ctl_over_prod']:.3f}")
    P("\n=== gate: two R methods, 300 K, lambda = 0.5 (|R_direct - R_diff|/R_direct <= 5 %)")
    for fc3 in FC3S:
        rows = out["ratios"].get(fc3)
        if not rows:
            continue
        r = rows[str(int(T[i300]))]
        ok = r["rel_gap"] <= 0.05
        maxgap = max(v["rel_gap"] for v in rows.values())
        P(f"FC3={fc3}: 300 K gap {100 * r['rel_gap']:.2f} %  -> {'OK (<=5 %)' if ok else 'FAIL'}"
          f"   (max over T: {100 * maxgap:.2f} % at {int(T[int(np.argmax([v['rel_gap'] for v in rows.values()]))])} K)")
        out["checks"][f"R_method_gap_300K_{fc3}"] = {"rel_gap": float(r["rel_gap"]), "ok": bool(ok),
                                                     "max_gap_over_T": float(maxgap)}

    # ---- criterion (new FC3 R_direct(0.5) at 300 K; old vs new regions)
    P("\n=== criterion (300 K, lambda = 0.5, R_direct; reference: FC3 extrapolation R(0.5) ~ 1.40, R(0) ~ 1.46)")
    regs = {}
    for fc3 in FC3S:
        rows = out["ratios"].get(fc3)
        if not rows:
            continue
        r = rows[str(int(T[i300]))]["R_direct"]
        regs[fc3] = region(r)
        P(f"FC3={fc3}: R_direct(0.5) = {r:.3f} -> {regs[fc3]}")
    if "old" in regs and "new" in regs:
        rn = out["ratios"]["new"][str(int(T[i300]))]["R_direct"]
        ro = out["ratios"]["old"][str(int(T[i300]))]["R_direct"]
        if regs["old"] != regs["new"]:
            verdict = f"新旧落在不同区间 -> 停下报告（old {regs['old']}: R={ro:.3f}; new {regs['new']}: R={rn:.3f}）"
        else:
            verdict = f"新旧同一区间：{regs['new']}（new R_direct(0.5) = {rn:.3f}; old {ro:.3f}）"
        P("VERDICT: " + verdict)
        out["criteria"] = {"R_direct_l0.5_300K_old": float(ro), "R_direct_l0.5_300K_new": float(rn),
                           "region_old": regs["old"], "region_new": regs["new"], "verdict": verdict,
                           "basis": "new FC3 R_direct(0.5) at 300 K; stop and report if old/new regions differ"}
    P("kappa_zz: listed in the kappa table above only; no conclusion (FM_ctl kappa_zz is ~22 % above production).")

    # ---- scattering rate 1-2 THz at 300 K
    P("\n=== 300 K, 1-2 THz, kappa_xx-weighted mean scattering rate 4*pi*Gamma (THz = ps^-1)")
    rate_rows = {}
    for fc3 in FC3S:
        for s in SETS:
            if (s, fc3) not in B:
                continue
            b = B[(s, fc3)]
            freq = b["freq"]; sel = (freq >= 1.0) & (freq <= 2.0)
            kx = b["mk0"][i300, :, :, 0]; g = b["g0"][i300]
            wgt = kx * sel  # mk0 already contains the q-point weights (kappa = sum(mk0)/N)
            den = float(wgt.sum())
            rate = float((wgt * (4 * np.pi * g)).sum() / den) if den > 0 else None
            fmean = float((wgt * freq).sum() / den) if den > 0 else None
            rate_rows[f"{s}_{fc3}"] = {"mean_4piGamma_THz": rate, "kappa_xx_weighted_mean_freq_THz": fmean,
                                       "n_modes": int(sel.sum())}
            P(f"  {s:10s} FC3={fc3:3s}  4*pi*Gamma = {rate:.4f} THz (= ps^-1), weighted <nu> = {fmean:.3f} THz, "
              f"modes {int(sel.sum())}")
    out["scattering_rate_1_2THz_300K"] = rate_rows

    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1))
        print("wrote", a.out)


if __name__ == "__main__":
    main()

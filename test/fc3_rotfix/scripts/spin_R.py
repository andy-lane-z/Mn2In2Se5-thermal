#!/usr/bin/env python3
"""Build R_xx(T) = kappa_xx(PM)/kappa_xx(FM_ctl) from the rotfix spin bases.

Reads results/spin/<fc3>/<set>/bases.npz (prod, FM_ctl, PM; phono3py 4.4.0,
kappa_extrinsic.py bases, 16x16x4, 12 temperatures, isotopes off) and writes
results/spin/R_xx_vs_T_<fc3>.json (same schema as
dft/spin_disorder_fc2/results/R_xx_vs_T.json, without the jackknife error).
"""
import json
import sys
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent.parent / "results"
SPIN = RES / "spin"
T_EXPECT = [30, 60, 90, 100, 120, 150, 200, 300, 400, 500, 600, 700]


def kxx(fc3, s):
    z = np.load(SPIN / fc3 / s / "bases.npz")
    T = np.asarray(z["T"], float)
    k = np.asarray(z["kappa0"], float)
    return T, 0.5 * (k[:, 0] + k[:, 1]), k[:, 2]


def main():
    out = {}
    for fc3 in ("old", "new"):
        T, fm, fm_z = kxx(fc3, "FM_ctl")
        T2, pm, pm_z = kxx(fc3, "PM")
        T3, prod, prod_z = kxx(fc3, "prod")
        assert np.allclose(T, T2) and np.allclose(T, T3)
        assert len(T) == 12, T
        R = pm / fm
        d = {
            "what": "kappa_xx(PM) / kappa_xx(FM_ctl) for Mn2In2Se5, 16x16x4, %s FC3" % fc3,
            "source": "test/fc3_rotfix/scripts/run_spin (kappa_extrinsic.py bases)",
            "mesh": [16, 16, 4],
            "T_K": [float(t) for t in T],
            "R_xx": [float(v) for v in R],
            "kappa_xx_FM_ctl": [float(v) for v in fm],
            "kappa_xx_PM": [float(v) for v in pm],
            "kappa_xx_prod": [float(v) for v in prod],
            "kappa_zz_FM_ctl": [float(v) for v in fm_z],
            "kappa_zz_PM": [float(v) for v in pm_z],
            "kappa_zz_prod": [float(v) for v in prod_z],
            "note": "intrinsic RTA (isotopes off, as in the original R_xx_vs_T run); "
                    "no jackknife (bases computed on the committed PM FC2)",
        }
        fn = SPIN / ("R_xx_vs_T_%s.json" % fc3)
        fn.write_text(json.dumps(d, indent=1) + "\n")
        out[fc3] = d
        i300 = int(np.argmin(np.abs(T - 300)))
        print("%s: FM_ctl %.4f, PM %.4f, R(300 K) = %.4f  (T: %s)" %
              (fc3, fm[i300], pm[i300], R[i300],
               ", ".join("%.0f:%.4f" % (t, r) for t, r in zip(T, R))))
        print("  wrote", fn)
    return out


if __name__ == "__main__":
    main()

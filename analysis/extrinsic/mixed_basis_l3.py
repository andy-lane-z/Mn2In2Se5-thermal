#!/usr/bin/env python3
"""L3 with a mixed basis: in-plane from the spin-disordered (PM) FC2, kappa_zz from the FM FC2.

The published L3 fit (analysis/extrinsic/kappa_extrinsic.py fit, and the x-fixed version in
test/figures/calc_vs_experiment/make_extrinsic_json.py) uses one FC2 for both directions.
With the spin-disordered FC2 lowering only the in-plane kappa by R_xx(T) = 0.857 at 300 K,
the physically consistent L3 for Mn2In2Se5 takes kappa_xx from the PM bases and kappa_zz
from the FM bases. Everything else (Gamma = Gamma_phph + sum g(x) B + |v|/(4 pi L), Voigt
texture mixing, rms of ln(model/exp) over 290-700 K, L and s grid) is identical.

  python3 mixed_basis_l3.py --bases-xx <PM bases.npz> --bases-zz <FM bases.npz> \\
      --material Mn2In2Se5 --x 0.19 --out mixed_l3.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'analysis' / 'extrinsic'))
import kappa_extrinsic as ke  # noqa: E402

LS = np.concatenate([[np.inf], np.logspace(np.log10(0.005), np.log10(100.0), 61)])   # um
SS = np.linspace(0.0, 2.0 / 3.0, 201)


def mixed_kappa(mxx, mzz, x, L):
    """kappa_xx from the PM bases, kappa_zz from the FM bases, same x and L."""
    Lv = None if not np.isfinite(L) else L
    xx, _ = mxx.kappa(x, Lv)
    _, zz = mzz.kappa(x, Lv)
    return xx, zz


def rms_over_s(mxx, mzz, x, L, dp, te, kexp):
    xx, zz = mixed_kappa(mxx, mzz, x, L)
    kx = ke._interp_log(mxx.T, xx, te)
    kz = ke._interp_log(mzz.T, zz, te)
    para = SS[:, None] * kx[None] + (1 - SS[:, None]) * kz[None]
    perp = (1 - SS[:, None] / 2) * kx[None] + (SS[:, None] / 2) * kz[None]
    return np.sqrt(np.mean(np.log(np.where(dp[None], para, perp) / kexp[None]) ** 2, axis=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bases-xx', required=True, help='bases.npz used for kappa_xx (PM)')
    ap.add_argument('--bases-zz', required=True, help='bases.npz used for kappa_zz (FM)')
    ap.add_argument('--material', default='Mn2In2Se5')
    ap.add_argument('--x', type=float, default=0.19, help='antisite fraction (fixed)')
    ap.add_argument('--x-source', default='Williams et al., J. Mater. Chem. C 12, 1753 (2024), ESI Table S7')
    ap.add_argument('--exp', default=str(REPO / 'experiment/kappa_tot_digitized.csv'))
    ap.add_argument('--tmin', type=float, default=290.0)
    ap.add_argument('--tmax', type=float, default=700.0)
    ap.add_argument('--out', required=True)
    ap.add_argument('--free-x', action='store_true', help='also scan x (x and L are degenerate); writes a second JSON next to --out')
    ap.add_argument('--dx', type=float, default=0.01)
    a = ap.parse_args()

    mxx = ke.Model(str(Path(a.bases_xx)))
    mzz = ke.Model(str(Path(a.bases_zz)))
    if not np.allclose(mxx.T, mzz.T):
        sys.exit('[ERROR] the two bases use different temperature grids')
    rows = ke.read_exp(a.exp, a.material, a.tmin, a.tmax)
    dp = np.array([r[0] == 'Para' for r in rows])
    te = np.array([r[1] for r in rows])
    kexp = np.array([r[2] for r in rows])

    grid = np.array([rms_over_s(mxx, mzz, a.x, L, dp, te, kexp) for L in LS])   # (nL, ns)
    j, k = np.unravel_index(np.argmin(grid), grid.shape)
    rms0, L0, s0 = float(grid[j, k]), float(LS[j]), float(SS[k])
    tol = max(1.25 * rms0, rms0 + 0.02)
    okL, okS = np.where(grid <= tol)
    xx, zz = mixed_kappa(mxx, mzz, a.x, L0)

    out = {'material': a.material, 's': round(s0, 4), 'x': a.x, 'x_source': a.x_source,
           'L_nm': round(1000 * L0, 1), 'rms_log_err': round(rms0, 4),
           'acceptable': {'rms_threshold': round(tol, 4),
                          'L_nm': [round(1000 * LS[okL].min(), 1), round(1000 * LS[okL].max(), 1)],
                          's': [round(float(SS[okS].min()), 4), round(float(SS[okS].max()), 4)]},
           'basis': {'kappa_xx': str(Path(a.bases_xx).parent.name), 'kappa_zz': str(Path(a.bases_zz).parent.name)},
           'note': 'L3 with a mixed basis (PM in-plane, FM kappa_zz), x fixed at the literature value; L and s fitted',
           'rows': [{'T': float(t), 'kxx': round(float(p), 4), 'kzz': round(float(q), 4),
                     'intrinsic_kxx': round(float(i1), 4), 'intrinsic_kzz': round(float(i2), 4)}
                    for t, p, q, i1, i2 in zip(mxx.T, xx, zz, mxx.kappa0[:, 0], mzz.kappa0[:, 2])]}
    Path(a.out).write_text(json.dumps(out, indent=1, ensure_ascii=False))
    i300 = int(np.argmin(abs(mxx.T - 300)))
    print('mixed basis: kappa_xx from %s, kappa_zz from %s' % (out['basis']['kappa_xx'], out['basis']['kappa_zz']))
    print('x = %.3f fixed, L = %.1f nm, s = %.4f, rms = %.4f' % (a.x, out['L_nm'], out['s'], rms0))
    print('acceptable: L %s nm, s %s' % (out['acceptable']['L_nm'], out['acceptable']['s']))
    print('300 K: kappa_xx %.3f, kappa_zz %.3f' % (xx[i300], zz[i300]))
    print('wrote', a.out)

    if a.free_x:
        xr = mxx.xr
        xs = np.round(np.arange(0.0, xr + 1e-9, a.dx), 4)
        g = np.full((len(xs), len(LS)), np.nan)
        sg = np.full_like(g, np.nan)
        for i, x in enumerate(xs):
            for j, L in enumerate(LS):
                r = rms_over_s(mxx, mzz, x, L, dp, te, kexp)
                k = int(np.argmin(r))
                g[i, j], sg[i, j] = r[k], SS[k]
        b = np.unravel_index(np.nanargmin(g), g.shape)
        rx0, Lx0, sx0 = float(g[b]), float(LS[b[1]]), float(sg[b])
        tolx = max(1.25 * rx0, rx0 + 0.02)
        mask = g <= tolx
        xi, lj = np.where(mask)
        free = {'material': a.material, 'x_free': True, 'dx': a.dx,
                'best': {'x': float(xs[b[0]]), 'L_nm': round(1000 * Lx0, 1), 's': round(sx0, 4),
                         'rms_log_err': round(rx0, 4)},
                'acceptable': {'rms_threshold': round(tolx, 4),
                               'x_range': [float(xs[xi].min()), float(xs[xi].max())],
                               'L_nm': [round(1000 * LS[lj].min(), 1), round(1000 * LS[lj].max(), 1)],
                               's': [round(float(sg[mask].min()), 4), round(float(sg[mask].max()), 4)]},
                'basis': out['basis'],
                'note': 'mixed basis (PM in-plane, FM kappa_zz); x, L and s all free'}
        fn2 = str(Path(a.out).with_name(Path(a.out).stem + '_free_x.json'))
        Path(fn2).write_text(json.dumps(free, indent=1, ensure_ascii=False))
        print('free x: best x = %.2f, L = %.1f nm, s = %.4f, rms = %.4f' % (free['best']['x'], free['best']['L_nm'], free['best']['s'], free['best']['rms_log_err']))
        print('free x acceptable: x %s, L %s nm, s %s' % (free['acceptable']['x_range'], free['acceptable']['L_nm'], free['acceptable']['s']))
        print('wrote', fn2)


if __name__ == '__main__':
    main()

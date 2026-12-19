#!/usr/bin/env python3
"""Orientation-average bounds for the 300 K kappa_zz ordering check: parallel, series and
Bruggeman self-consistent effective medium (spherical grains, March-Dollase texture).

Pure post-processing (no recomputation); reads the same inputs as texture_model.py:
  * ../results/summary_tables.md sections A/B (300 K RTA, 20^3, natural isotopes, kappa_in and
    kappa_zz rest term, L = 0.01-0.5 um and infinity);
  * experiment/kappa_tot_digitized.csv, 303 K kappa_tot (MnIn2Se4 Perp 0.933 / Para 0.485,
    Mn2In2Se5 Perp 0.741 / Para 0.320 W/mK).
Writes texture_bounds.csv next to this script.

Models (f = <cos^2 theta>, theta = angle between a grain's c axis and the pressing direction;
f = 1/3 for a random texture, f = 1 for perfectly aligned grains):
  A. parallel (arithmetic average, upper bound):
         Para = kappa_in + (kappa_zz - kappa_in) f
         Perp = kappa_in + (kappa_zz - kappa_in) (1 - f)/2
  B. series (average of the resistivity tensor, lower bound):
         1/Para = (1 - f)/kappa_in + f/kappa_zz
         1/Perp = (1 + f)/(2 kappa_in) + (1 - f)/(2 kappa_zz)
  C. Bruggeman self-consistent effective medium, spherical grains:
         K = diag(K_perp, K_perp, K_par),   <(k - K) [I + P (k - K)]^-1> = 0
         k = kappa_in I + (kappa_zz - kappa_in) c c^T   (c = grain c axis)
         P_ij = (1/4 pi) oint n_i n_j / (n^T K n) dOmega
         March-Dollase weight w(theta) ~ (r^2 cos^2 theta + sin^2 theta / r)^(-3/2),
         r solved from f (f = 1/3 <-> r = 1);  Para = K_par, Perp = K_perp.

Outputs (one row per model, L and material):
  1. f* at which Para(MnIn2Se4) = Para(Mn2In2Se5);
  2. whether Perp(Mn2In2Se5) < Perp(MnIn2Se4) for every f in [1/3, 1], else the crossover f
     and the interval where Mn2In2Se5 has the HIGHER Perp;
  3. the f and the scale s = experimental / model inferred from the measured Perp/Para ratio
     (INFERRED, NOT MEASURED).
"""
import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, root

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import texture_model as tm  # parse_summary / parse_experiment / find_experiment / MATS

F_LO, F_HI = 1.0 / 3.0, 1.0

# --------------------------------------------------------------------------- models A and B


def para_parallel(kin, kzz, f):
    return kin + (kzz - kin) * f


def perp_parallel(kin, kzz, f):
    return kin + (kzz - kin) * (1.0 - f) / 2.0


def para_series(kin, kzz, f):
    return 1.0 / ((1.0 - f) / kin + f / kzz)


def perp_series(kin, kzz, f):
    return 1.0 / ((1.0 + f) / (2.0 * kin) + (1.0 - f) / (2.0 * kzz))


# --------------------------------------------------------------------------- model C: Bruggeman


def md_f(r):
    """f = <cos^2 theta> of the March-Dollase distribution with parameter r (r = 1 -> 1/3)."""
    if abs(r - 1.0) < 1e-12:
        return 1.0 / 3.0
    if r < 1.0:
        x = 1.0 - r ** 3
        return 1.0 / x - r ** 1.5 * math.asin(math.sqrt(x)) / x ** 1.5
    c = r * r - 1.0 / r
    return (math.asinh(math.sqrt(c * r)) / math.sqrt(c) - 1.0 / r) / c


_r_cache = {}


def r_from_f(f):
    """March-Dollase parameter r giving <cos^2 theta> = f (f in (0, 1]); r = 1 at f = 1/3."""
    key = round(float(f), 12)
    if key in _r_cache:
        return _r_cache[key]
    if f >= 1.0:
        r = 0.0
    elif f <= 1e-6:
        r = 1e6
    else:
        lo, hi = (1e-12, 1.0) if f >= 1.0 / 3.0 else (1.0, 1e6)
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if md_f(mid) > f:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-14 * max(1.0, mid):
                break
        r = math.sqrt(lo * hi)
    _r_cache[key] = r
    return r


class _Grid:
    """(theta, phi) quadrature for the orientation average; theta = (pi/2) x^2 concentrates
    points near theta = 0 where the March-Dollase weight peaks for f > 1/3."""

    def __init__(self, n_x=400, n_phi=12):
        x = (np.arange(n_x) + 0.5) / n_x
        th = 0.5 * np.pi * x * x
        u, s = np.cos(th), np.sin(th)
        ph = (np.arange(n_phi) + 0.5) * (2.0 * np.pi) / n_phi
        c = np.stack([s[:, None] * np.cos(ph)[None, :],
                      s[:, None] * np.sin(ph)[None, :],
                      np.repeat(u[:, None], n_phi, axis=1)], axis=-1).reshape(-1, 3)
        self.c = c
        self.cc = c[:, :, None] * c[:, None, :]
        self.u = np.repeat(u[:, None], n_phi, axis=1).reshape(-1)
        self.md_u = u                      # per theta node
        self.base = s * x                  # sin(theta) dtheta/dx, per theta node
        self.n_x = n_x
        self.n_phi = n_phi
        gl_x, gl_w = np.polynomial.legendre.leggauss(200)
        self.gl_u, self.gl_w = gl_x, gl_w

    def weights(self, r):
        md = (r * r * self.md_u ** 2 + (1.0 - self.md_u ** 2) / r) ** (-1.5)
        w = self.base * md
        w = np.repeat(w / w.sum(), self.n_phi) / self.n_phi
        return w


GRID = _Grid()


def _depol(a, b):
    """P_par = P_zz and P_perp = P_xx of a sphere in K = diag(a, a, b)."""
    u, w = GRID.gl_u, GRID.gl_w
    q = 0.5 * np.sum(w * u * u / (a * (1.0 - u * u) + b * u * u))
    p = (1.0 - b * q) / (2.0 * a)
    return p, q


def _brug_residual(x, kin, kzz, w):
    a, b = x
    if a <= 0 or b <= 0:
        return np.array([1e3, 1e3])
    p, q = _depol(a, b)
    D = GRID.cc * (kzz - kin)
    D[:, 0, 0] += kin - a
    D[:, 1, 1] += kin - a
    D[:, 2, 2] += kin - b
    M = np.eye(3)[None, :, :] + np.diag([p, p, q])[None, :, :] @ D
    A = np.linalg.solve(M.transpose(0, 2, 1), D)   # A = D (I + P D)^-1
    Abar = np.tensordot(w, A, axes=(0, 0))
    return np.array([Abar[0, 0], Abar[2, 2]])


def isotropic_bruggeman(kin, kzz):
    """Closed form at f = 1/3: 2 (kin-K)/(2K+kin) + (kzz-K)/(2K+kzz) = 0."""
    def g(k):
        return 2.0 * (kin - k) / (2.0 * k + kin) + (kzz - k) / (2.0 * k + kzz)
    return brentq(g, 1e-6, max(kin, kzz) * 10.0, xtol=1e-14, rtol=1e-14)


_k_cache = {}


def bruggeman_k(kin, kzz, f, x0=None):
    """Self-consistent K_perp, K_par at texture f (March-Dollase r solved from f)."""
    key = (round(kin, 8), round(kzz, 8), round(float(f), 12))
    if key in _k_cache:
        return _k_cache[key]
    kiso = isotropic_bruggeman(kin, kzz)
    if f >= 1.0 - 1e-12:
        out = (kin, kzz)
    elif abs(f - 1.0 / 3.0) < 1e-12:
        out = (kiso, kiso)
    else:
        r = r_from_f(f)
        w = GRID.weights(r)
        s = min(1.0, max(0.0, (f - 1.0 / 3.0) / (1.0 - 1.0 / 3.0)))
        guesses = [np.array([kiso * (1.0 - s) + kin * s, kiso * (1.0 - s) + kzz * s]),
                   np.array([kiso, kiso]),
                   np.array([perp_series(kin, kzz, f), para_series(kin, kzz, f)])]
        if x0 is not None:
            guesses.insert(0, np.asarray(x0, float))
        best = None
        for xg in guesses:
            sol = root(_brug_residual, xg, args=(kin, kzz, w), method='hybr', tol=1e-13)
            err = float(np.max(np.abs(sol.fun)))
            if np.all(sol.x > 0) and (best is None or err < best[0]):
                best = (err, sol)
            if err < 1e-10 and np.all(sol.x > 0):
                break
        if best is None or best[0] > 1e-6:
            raise RuntimeError(f'Bruggeman not converged at f={f}: res={best[0] if best else None}')
        out = (float(best[1].x[0]), float(best[1].x[1]))
    _k_cache[key] = out
    return out


def para_bruggeman(kin, kzz, f, x0=None):
    return bruggeman_k(kin, kzz, f, x0)[1]


def perp_bruggeman(kin, kzz, f, x0=None):
    return bruggeman_k(kin, kzz, f, x0)[0]


MODELS = {
    'parallel': (para_parallel, perp_parallel),
    'series': (para_series, perp_series),
    'bruggeman': (para_bruggeman, perp_bruggeman),
}


def _root(func, lo, hi, n=64):
    """Root of func on [lo, hi]: direct brentq when the endpoints bracket a sign change,
    otherwise a scan for the first sign change."""
    flo, fhi = func(lo), func(hi)
    if flo == 0.0:
        return float(lo)
    if fhi == 0.0:
        return float(hi)
    if flo * fhi < 0:
        return float(brentq(func, lo, hi, xtol=1e-10, rtol=1e-10))
    xs = np.linspace(lo, hi, n + 1)
    fs = np.array([func(x) for x in xs])
    for i in range(n):
        if fs[i] * fs[i + 1] < 0:
            return float(brentq(func, xs[i], xs[i + 1], xtol=1e-10, rtol=1e-10))
    return float('nan')


def _crossings(func, lo, hi, xs):
    """All sign changes of func on the grid xs (endpoints lo, hi), refined by brentq."""
    fs = np.array([func(x) for x in xs])
    out = []
    for i in range(len(xs) - 1):
        if fs[i] * fs[i + 1] < 0:
            out.append(float(brentq(func, xs[i], xs[i + 1], xtol=1e-10, rtol=1e-10)))
        elif fs[i] == 0.0:
            out.append(float(xs[i]))
    return out, fs


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--summary', default=str(HERE.parent / 'results' / 'summary_tables.md'))
    ap.add_argument('--experiment', default=None)
    ap.add_argument('--out', default=str(HERE / 'texture_bounds.csv'))
    a = ap.parse_args()

    summary = tm.parse_summary(Path(a.summary))
    if a.experiment:
        exp_path, exp_src = Path(a.experiment), str(a.experiment)
    else:
        exp_path, exp_src = tm.find_experiment()
    exp = tm.parse_experiment(exp_path) if exp_path is not None else tm.EXP_FALLBACK
    if exp_path is None:
        exp_src = 'embedded 303 K values (experiment/kappa_tot_digitized.csv not found)'

    # --- self-check of the Bruggeman model at f = 1/3 (isotropic closed form)
    kin_inf = summary['inf']['MnIn2Se4']['inplane']
    kzz_inf = summary['inf']['MnIn2Se4']['kzz_rest']
    kiso = isotropic_bruggeman(kin_inf, kzz_inf)
    kp, kz = bruggeman_k(kin_inf, kzz_inf, 1.0 / 3.0)
    print(f'self-check Bruggeman f=1/3 (L=inf MnIn2Se4): isotropic closed form {kiso:.6f}, '
          f'K_perp={kp:.6f}, K_par={kz:.6f}')
    if abs(kp - kiso) > 1e-6 or abs(kz - kiso) > 1e-6:
        raise RuntimeError('Bruggeman self-check failed')

    Ls = sorted(L for L in summary if L != 'inf') + ['inf']
    cols = ['model', 'L_um', 'material', 'kappa_in_W_mK', 'kappa_zz_rest_W_mK',
            'f_star_Para_equal', 'Para_at_f_star_W_mK', 'Perp_at_f_star_W_mK',
            'Perp_215_lower_for_all_f_in_1_3_to_1', 'Perp_crossover_f_in_1_3_to_1',
            'Perp_215_higher_on',
            'Para_exp_303K_W_mK', 'Perp_exp_303K_W_mK', 'ratio_Perp_over_Para_exp',
            'f_inferred_not_measured', 's_inferred_not_measured', 'ratio_Perp_over_Para_model']
    rows = []
    fgrid = np.unique(np.concatenate([np.linspace(F_LO, 1.0, 37)]))
    for mname, (para, perp) in MODELS.items():
        flo = F_LO if mname == 'bruggeman' else 0.0
        for L in Ls:
            v = summary[L]
            k124, z124 = v['MnIn2Se4']['inplane'], v['MnIn2Se4']['kzz_rest']
            k215, z215 = v['Mn2In2Se5']['inplane'], v['Mn2In2Se5']['kzz_rest']
            # 1. f* where Para(MnIn2Se4) = Para(Mn2In2Se5)
            g = lambda f: para(k124, z124, f) - para(k215, z215, f)
            fstar = _root(g, flo, 1.0)
            para_star = para(k124, z124, fstar)
            # 2. Perp check on [1/3, 1]
            dperp = lambda f: perp(k215, z215, f) - perp(k124, z124, f)
            proots, ds = _crossings(dperp, F_LO, F_HI, fgrid)
            always_lower = bool(np.all(ds < 0)) and not proots
            if always_lower:
                higher_on = 'never (Mn2In2Se5 Perp lower for all f)'
            elif proots:
                cuts = [F_LO] + proots + [F_HI]
                segs = []
                for i in range(len(cuts) - 1):
                    mid = 0.5 * (cuts[i] + cuts[i + 1])
                    if dperp(mid) > 0:
                        segs.append(f'[{cuts[i]:.4f}, {cuts[i + 1]:.4f}]')
                higher_on = 'f in ' + ' U '.join(segs) if segs else 'never (Mn2In2Se5 Perp lower for all f)'
            else:
                higher_on = 'all f in [1/3, 1]' if np.all(ds > 0) else 'mixed (no crossing found)'
            for m in tm.MATS:
                kin, kzz = v[m]['inplane'], v[m]['kzz_rest']
                pa, pe = exp[m]['Para'], exp[m]['Perp']
                r_exp = pe / pa
                rf = lambda f: perp(kin, kzz, f) / para(kin, kzz, f) - r_exp
                finf = _root(rf, flo, 1.0)
                para_m = para(kin, kzz, finf)
                s = pa / para_m
                rmod = perp(kin, kzz, finf) / para_m
                rows.append([mname, ('inf' if L == 'inf' else f'{L:g}'), m,
                             f'{kin:.4f}', f'{kzz:.4f}',
                             f'{fstar:.4f}', f'{para_star:.4f}', f'{perp(kin, kzz, fstar):.4f}',
                             'yes' if always_lower else 'no',
                             ('none' if not proots else ';'.join(f'{x:.4f}' for x in proots)),
                             higher_on,
                             f'{pa:.4f}', f'{pe:.4f}', f'{r_exp:.4f}',
                             f'{finf:.4f}', f'{s:.4f}', f'{rmod:.4f}'])

    header = [
        '# Orientation-average bounds for the 300 K kappa_zz ordering check.',
        '# Script: texture_bounds.py (this directory); reads ../results/summary_tables.md and',
        f'#   experiment: {exp_src}.',
        '# Kappa values: 300 K RTA, 20^3 mesh, natural isotopes; kappa_in = in-plane, kappa_zz_rest = rest term.',
        '# Models (f = <cos^2 theta>, theta = c-axis / pressing-direction angle; f = 1/3 random):',
        '#   parallel : Para = kappa_in + (kappa_zz-kappa_in) f ; Perp = kappa_in + (kappa_zz-kappa_in)(1-f)/2',
        '#   series   : 1/Para = (1-f)/kappa_in + f/kappa_zz ; 1/Perp = (1+f)/(2 kappa_in) + (1-f)/(2 kappa_zz)',
        '#   bruggeman: K = diag(K_perp,K_perp,K_par), <(k-K)[I+P(k-K)]^-1> = 0, spherical grains,',
        '#              k = kappa_in I + (kappa_zz-kappa_in) c c^T, P_ij = (1/4pi) oint n_i n_j/(n^T K n) dOmega,',
        '#              March-Dollase w(theta) ~ (r^2 cos^2 theta + sin^2 theta/r)^(-3/2), r solved from f;',
        '#              Para = K_par, Perp = K_perp.',
        f'# Self-check: Bruggeman at f=1/3 gives the isotropic closed form: L=inf MnIn2Se4 K = {kiso:.4f} (K_perp = K_par = {kiso:.4f}).',
        '# L_um = inf is the L = infinity baseline (section A old FC2/FC3 rows).',
        '# f_star_Para_equal: f at which Para(MnIn2Se4) = Para(Mn2In2Se5).',
        '# Perp_215_lower_for_all_f_in_1_3_to_1: Perp(Mn2In2Se5) < Perp(MnIn2Se4) for every f in [1/3, 1]?',
        '# Perp_crossover_f_in_1_3_to_1 / Perp_215_higher_on: f where Perp_215 = Perp_124 and the interval',
        '#   on which Mn2In2Se5 has the HIGHER Perp (perpendicular to the pressing direction).',
        '# inferred, not measured: f_inferred_not_measured and s_inferred_not_measured are inferred from the',
        '#   measured Perp/Para ratio (s = experimental / model); they are NOT directly measured.',
        '# Experiment: 303 K kappa_tot (kappa_e not subtracted): MnIn2Se4 Perp 0.933 / Para 0.485,',
        '#   Mn2In2Se5 Perp 0.741 / Para 0.320 (W/mK).',
    ]
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w', newline='') as fh:
        for l in header:
            fh.write(l + '\n')
        w = csv.writer(fh)
        w.writerow(cols)
        w.writerows(rows)

    print(f'wrote {out} ({len(rows)} rows)')
    print()
    print('model        L       f*       Perp215 lower  crossover f    inferred f (124 / 215)   s (124 / 215)')
    for i in range(0, len(rows), 2):
        r0, r1 = rows[i], rows[i + 1]
        print(f'{r0[0]:11s} {r0[1]:5s} {r0[5]:>8s} {r0[8]:>12s} {r0[9]:>14s}   '
              f'{r0[14]} / {r1[14]}         {r0[15]} / {r1[15]}')
    print()
    print('Perp_215_higher_on:')
    for i in range(0, len(rows), 2):
        r0 = rows[i]
        if r0[8] == 'no':
            print(f'  {r0[0]:11s} L={r0[1]:5s}: {r0[10]}')


if __name__ == '__main__':
    main()

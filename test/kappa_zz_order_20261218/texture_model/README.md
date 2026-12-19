# Texture (orientation-averaging) model for the 300 K κ_zz ordering

Archive of the texture analysis asked for on 2026-12-18. **Pure post-processing** (no new
calculation): generated on wangchao_3090 in `~/work/kappa_zz_order_20261218/texture_model/`.
Files of this directory: `texture_model.py` (script), `texture_model.csv` (all numbers), this README.

## Model

Uniaxial grains, axisymmetric texture about the pressing direction. `f = <cos²θ>`, θ = angle
between a grain's c axis and the pressing direction (f = 1/3 for a completely random texture,
f = 1 for perfectly aligned grains):

```
Para = κ_in + (κ_zz − κ_in) · f
Perp = κ_in + (κ_zz − κ_in) · (1 − f)/2
```

(These are the orientation averages ⟨κ_in sin²θ + κ_zz cos²θ⟩ = Para and
⟨κ_in + (κ_zz − κ_in) sin²θ / 2⟩ = Perp over an axisymmetric distribution.)

### Inputs

* κ_in (in-plane) and κ_zz (rest term = total minus the first Γ–Z q-point) from the boundary-scattering
  table of [`../results/summary_tables.md`](../results/summary_tables.md) §B, L = 0.01–0.5 μm, and the
  L = ∞ row from §A (old FC2/FC3 baseline rows). 300 K, RTA, phono3py 4.4.0, 20³ mesh, natural isotopes.
* 303 K experimental κ_tot from `experiment/kappa_tot_digitized.csv`:
  MnIn₂Se₄ **Perp 0.933 / Para 0.485**, Mn₂In₂Se₅ **Perp 0.741 / Para 0.320** W m⁻¹ K⁻¹.

Run: `cd test/kappa_zz_order_20261218/texture_model && python3 texture_model.py` (reads
`../results/summary_tables.md` and `experiment/kappa_tot_digitized.csv`; standard library only).

## 1. f* at which Para is equal, and the Perp check

```
f* = (κ_in,124 − κ_in,215) / [(κ_in,124 − κ_zz,124) − (κ_in,215 − κ_zz,215)]
```

| L (μm) | f* (Para equal) | ΔPerp at f=0 | ΔPerp at f=1 | Mn₂In₂Se₅ Perp lower for all f∈[0,1]? |
|---:|---:|---:|---:|:---:|
| 0.01 | 0.9315 | −0.1115 | −0.2407 | yes |
| 0.02 | 0.9246 | −0.1667 | −0.3629 | yes |
| 0.05 | 0.9032 | −0.2273 | −0.5093 | yes |
| 0.1 | 0.8752 | −0.2511 | −0.5858 | yes |
| 0.2 | 0.8382 | −0.2551 | −0.6324 | yes |
| 0.5 | 0.7843 | −0.2407 | −0.6640 | yes |
| ∞ | 0.6662 | −0.1721 | −0.6900 | yes |

ΔPerp = Perp(Mn₂In₂Se₅) − Perp(MnIn₂Se₄), in W m⁻¹ K⁻¹. Columns `Perp_215_minus_Perp_124_at_f0` /
`_at_f1` of the CSV. Since Para(MnIn₂Se₄) − Para(Mn₂In₂Se₅) = D·(f* − f) and
ΔPerp(f) = D·[(1 − f)/2 − f*] with D = (κ_in,124 − κ_zz,124) − (κ_in,215 − κ_zz,215) > 0, the difference is
linear in f; both endpoints are negative, so **Perp(Mn₂In₂Se₅) is lower for every f ∈ [0, 1]**
(requirement: f* > 1/2, true at every L). Reference values of the task reproduced:
f*(∞) = 0.666 ≈ 0.67, f*(0.05) = 0.903 ≈ 0.90, f*(0.01) = 0.931 ≈ 0.93, Perp always lower.
(For f < f*, Para(MnIn₂Se₄) > Para(Mn₂In₂Se₅), in particular at random f = 1/3; for f > f* the
Para order is reversed. `Para_at_f_star` is the common value, `Perp_at_f_star` the two Perp values.)

## 2. f and scale s inferred from the measured Perp/Para ratio

**inferred, not measured**: f and s are inferred from the measured 303 K ratio
r = Perp/Para (the same ratio for all L, since both directions are measured at 303 K). In the model
r is independent of s and monotonic in f, so f is fixed by the ratio and s follows:

```
r = [κ_in + (κ_zz − κ_in)(1 − f)/2] / [κ_in + (κ_zz − κ_in) f]
f = [κ_in (1 − r) + (κ_zz − κ_in)/2] / [(κ_zz − κ_in)(r + 1/2)]
s = κ_Para,exp / κ_Para,model(f) = κ_Perp,exp / κ_Perp,model(f)
```

(CSV columns `ratio_Perp_over_Para_exp`, `f_inferred_not_measured`, `s_inferred_not_measured`;
the header of the CSV states "inferred, not measured".) The measured ratios are
r = 0.933/0.485 = 1.9237 (MnIn₂Se₄) and r = 0.741/0.320 = 2.3156 (Mn₂In₂Se₅).

| L (μm) | f inferred, MnIn₂Se₄ | f inferred, Mn₂In₂Se₅ | s inferred, MnIn₂Se₄ | s inferred, Mn₂In₂Se₅ |
|---:|---:|---:|---:|---:|
| 0.01 | 0.6423 | 0.7378 | 0.7708 | 0.6967 |
| 0.02 | 0.6420 | 0.7424 | 0.5695 | 0.5250 |
| 0.05 | 0.6447 | 0.7539 | 0.4276 | 0.3975 |
| 0.1 | 0.6486 | 0.7672 | 0.3710 | 0.3433 |
| 0.2 | 0.6531 | 0.7839 | 0.3378 | 0.3098 |
| 0.5 | 0.6586 | 0.8088 | 0.3139 | 0.2841 |
| ∞ | **0.6671** | **0.8730** | **0.2933** | **0.2581** |

Reference values of the task reproduced at L = ∞: f = 0.67 / 0.87, s = 0.29 / 0.26 (0.6671/0.8730 and
0.2933/0.2581 here; the small differences are rounding).

Readings: at L = ∞ the model (single-crystal κ_in, κ_zz) is 3.4× (MnIn₂Se₄) / 3.9× (Mn₂In₂Se₅) above
the measured κ_tot; boundary scattering alone brings the model down towards the data (s rises to
0.77 / 0.70 at L = 0.01 μm, i.e. model only 1.3–1.4× above experiment). The inferred f differ
between the two samples (0.67 vs 0.87 at L = ∞): each sample's f comes from its own measured ratio,
and a common f could not reproduce both ratios (at f = 0.67 the model gives Perp/Para = 1.61 for
Mn₂In₂Se₅, not the measured 2.32; the measured 2.32 would need f = 0.77 at L = ∞). Inferred f is only weakly sensitive to the boundary L for
MnIn₂Se₄ (0.64–0.67) and moderately for Mn₂In₂Se₅ (0.74–0.87).

## Limitations (read before quoting these numbers)

1. **The model is an arithmetic average over orientations (parallel approximation) and therefore an
   upper bound.** Averaging the conductivity tensor component by component assumes the grains are
   parallel channels that add; a real polycrystal also has grain-boundary resistance, intergrain
   redistribution and elastic/plastic strain, which lower κ. So the model value is an upper bound
   and s < 1 (0.26–0.77) is an effective scale that absorbs everything the model leaves out, not a
   measured quantity; the model has no information on the texture distribution beyond its second
   moment f = ⟨cos²θ⟩ (different distributions with the same f give the same Para/Perp).
2. **The experimental values are κ_tot at 303 K and the electronic thermal conductivity κ_e was not
   subtracted** (experiment/kappa_tot_digitized.csv has an empty `kappa_e_WmK` column). κ_tot
   overestimates the lattice κ; subtracting κ_e would lower the experimental values further (and
   change s; the Perp/Para ratio itself would also shift if κ_e is anisotropic). The comparison here
   is therefore against κ_tot = κ_lat + κ_e, not against κ_lat.

Further caveats: f and s are inferred, not measured (part 2); the 300 K RTA values carry the
caveats of [`../README.md`](../README.md) (κ_zz rest term, FC2/FC3 choices, no LBTE/coherence, no
DFT re-run); the model uses the 303 K experimental point while the RTA table is 300 K (3 K
difference, within the digitisation error).

## 3. Orientation-average bounds: parallel vs series vs Bruggeman self-consistent

Added 2026-12-19: `texture_bounds.py` (script) and `texture_bounds.csv` (42 rows = 3 models ×
7 L × 2 materials). Same inputs as part 1–2 (RTA κ_in, κ_zz rest; 303 K experimental κ_tot).
The models are applied to the same uniaxial grain tensor κ = κ_in I + (κ_zz − κ_in) c cᵀ and the
same f = ⟨cos²θ⟩:

* **A. parallel** (arithmetic average, upper bound) — as above:
  Para = κ_in + Δ·f, Perp = κ_in + Δ·(1 − f)/2, Δ = κ_zz − κ_in.
* **B. series** (average of the resistivity tensor, lower bound):
  1/Para = (1 − f)/κ_in + f/κ_zz;  1/Perp = (1 + f)/(2κ_in) + (1 − f)/(2κ_zz).
* **C. Bruggeman self-consistent** (spherical grains, March–Dollase texture):
  K = diag(K⊥, K⊥, K∥) solves ⟨(k − K)[I + P(k − K)]⁻¹⟩ = 0 with
  P_ij = (1/4π)∮ n_i n_j/(nᵀKn) dΩ, k = κ_in I + Δ c cᵀ; the c-axis distribution is
  w(θ) ∝ (r²cos²θ + sin²θ/r)^(−3/2) with r solved from f (r = 1 ↔ f = 1/3; closed-form
  f(r) used); Para = K∥, Perp = K⊥. Self-check: at f = 1/3 the model reduces to the isotropic
  Bruggeman closed form 2(κ_in−K)/(2K+κ_in) + (κ_zz−K)/(2K+κ_zz) = 0, giving
  **K = 2.3458 W m⁻¹ K⁻¹** for L = ∞ MnIn₂Se₄ (K⊥ = K∥ = 2.3458; the task reference is 2.346).

### 3.1 f* where Para is equal

| L (μm) | f* parallel | f* series | f* Bruggeman |
|---:|---:|---:|---:|
| 0.01 | 0.9315 | 0.2212 | 0.8663 |
| 0.02 | 0.9246 | 0.2097 | 0.8537 |
| 0.05 | 0.9032 | 0.1875 | 0.8164 |
| 0.1 | 0.8752 | 0.1676 | 0.7700 |
| 0.2 | 0.8382 | 0.1486 | 0.7120 |
| 0.5 | 0.7843 | 0.1294 | 0.6349 |
| ∞ | 0.6662 | 0.1017 | 0.4914 |

Task reference for the self-consistent model: 0.491 / 0.816 / 0.866 at L = ∞ / 0.05 / 0.01 μm —
reproduced (0.4914 / 0.8164 / 0.8663). Task reference for the series model: 0.102 / 0.187 / 0.221 —
reproduced (0.1017 / 0.1875 / 0.2212). Note the series f* lies **below f = 1/3**, so for every
physical texture f ∈ [1/3, 1] the series model gives Para(Mn₂In₂Se₅) > Para(MnIn₂Se₄), opposite to
the parallel model (and to the Bruggeman model, whose f* is above 1/3).

### 3.2 Does Mn₂In₂Se₅ keep the lower Perp for f ∈ [1/3, 1]?

| model | L = 0.01 | 0.02 | 0.05 | 0.1 | 0.2 | 0.5 | ∞ |
|---|---|---|---|---|---|---|---|
| parallel | yes | yes | yes | yes | yes | yes | yes |
| Bruggeman | yes | yes | yes | yes | yes | yes | yes |
| series | **no** | **no** | **no** | **no** | **no** | **no** | **no** |

In the **series** model, Perp(MnIn₂Se₄) is the lower one at small f (the two Perp curves cross:
f where Perp_124 = Perp_215 is 0.5577, 0.5807, 0.6250, 0.6648, 0.7027, 0.7411, 0.7965 for
L = 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, ∞ μm); on **f ∈ [1/3, f_cross]** Mn₂In₂Se₅ has the **higher**
Perp, and only for f > f_cross is Mn₂In₂Se₅ back below. Task reference: "L = ∞ f < 0.793, L = 0.05 μm
f < 0.623"; the exact roots of the model are 0.7965 (L = ∞) and 0.6250 (L = 0.05), i.e. 0.3–0.4 %
above the quoted reference (same crossing, same direction). In the parallel and Bruggeman models
Mn₂In₂Se₅ Perp is lower for every f ∈ [1/3, 1] at every L.

### 3.3 f and s inferred from the measured Perp/Para ratio (inferred, not measured)

| L (μm) | f parallel 124/215 | f series 124/215 | f Bruggeman 124/215 | s parallel 124/215 | s series 124/215 | s Bruggeman 124/215 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.6423 / 0.7378 | 0.5580 / 0.6579 | 0.5899 / 0.6888 | 0.7708 / 0.6967 | 1.6488 / 1.1539 | 0.8815 / 0.7655 |
| 0.02 | 0.6420 / 0.7424 | 0.5577 / 0.6639 | 0.5895 / 0.6945 | 0.5695 / 0.5250 | 1.2222 / 0.8466 | 0.6515 / 0.5746 |
| 0.05 | 0.6447 / 0.7539 | 0.5611 / 0.6789 | 0.5929 / 0.7088 | 0.4276 / 0.3975 | 0.8893 / 0.6039 | 0.4874 / 0.4310 |
| 0.1 | 0.6486 / 0.7672 | 0.5659 / 0.6962 | 0.5977 / 0.7252 | 0.3710 / 0.3433 | 0.7406 / 0.4924 | 0.4207 / 0.3689 |
| 0.2 | 0.6531 / 0.7839 | 0.5714 / 0.7181 | 0.6033 / 0.7456 | 0.3378 / 0.3098 | 0.6458 / 0.4185 | 0.3809 / 0.3295 |
| 0.5 | 0.6586 / 0.8088 | 0.5783 / 0.7505 | 0.6101 / 0.7757 | 0.3139 / 0.2841 | 0.5721 / 0.3578 | 0.3517 / 0.2984 |
| ∞ | 0.6671 / 0.8730 | 0.5888 / 0.8343 | 0.6205 / 0.8521 | 0.2933 / 0.2581 | 0.5016 / 0.2891 | 0.3256 / 0.2648 |

Task reference for the self-consistent model: f = 0.621, 0.852 / 0.593, 0.709 / 0.590, 0.689 and
s = 0.326, 0.265 / 0.487, 0.431 / 0.881, 0.765 at L = ∞ / 0.05 / 0.01 μm — reproduced
(0.6205, 0.8521 / 0.5929, 0.7088 / 0.5899, 0.6888; 0.3256, 0.2648 / 0.4874, 0.4310 / 0.8815,
0.7655). The series model is the lower bound: at L = 0.01 μm its s exceeds 1 (1.65 / 1.15), i.e.
the series κ is already below the measured κ_tot — boundary scattering at L = 0.01 μm is too
strong; the parallel model is the upper bound and its s stays ≤ 0.77. The Bruggeman model lies
between the two (s = 0.88 / 0.77 at L = 0.01 μm, 0.33 / 0.26 at L = ∞).

### 3.4 Added limitation

**3. Grain shape / arrangement matters — the three models are not interchangeable.** The parallel
model is an upper bound and the series model a lower bound, but the true polycrystal geometry can
put Para and Perp on different sides of the bounds: **if the grains are plate-like and stacked
along the pressing direction, Para is closer to the series limit and Perp closer to the parallel
limit** (current flows along the stacking direction only through the grain interfaces, whereas
in-plane it can stay inside the high-κ layers). Moreover the three models give different Para
orders: at a random texture (f = 1/3) parallel and Bruggeman give Para(MnIn₂Se₄) > Para(Mn₂In₂Se₅)
(2.67 vs 2.33 and 2.35 vs 2.18 W m⁻¹ K⁻¹), while the series model gives the opposite (1.42 vs
1.78 W m⁻¹ K⁻¹; its Para equality lies at f* = 0.102 < 1/3). **Therefore the ordering of Para
(and hence of κ_zz at 300 K) cannot be judged from the single-crystal κ values alone** — grain
shape/stacking, which bound applies, must be known from microstructure (SEM/TEM) or established
by the model that reproduces the measured anisotropy; the parallel (part 1–2) numbers should be
read as the upper-bound case only.


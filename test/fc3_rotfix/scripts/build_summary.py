#!/usr/bin/env python3
"""Assemble the old/new FC3 (rotfix) comparison table from results/.

Reads (all under test/fc3_rotfix/results/):
  gate/gate_<MAT>_<fc3>/result.json
  inplane_hanhai/inplane_<MAT>_<fc3>_*/result_*.json   (phono3py 4.4.0)
  inplane_jzzn/inplane_<MAT>_<fc3>_*/result_*.json     (phono3py 3.24.0; coh_* = coherence only)
  zz/zz_124_<fc3>/m*/result.json, zz/zz_215_<fc3>/m*/result.json
  zz/kappa_zz_<MAT>_<fc3>.json          (kappa_zz_decompose.py output)
  spin/R_xx_vs_T_<fc3>.json             (spin_R.py output)

Per temperature and step the HanHai (4.4.0) value is used where available, except
the MnIn2Se4 SMM19 coherence which comes from jzzn (3.24.0, the production
choice). Values that exist on both clusters are recorded as cross-checks.
Writes results/summary.json and results/summary_tables.md, and prints the table.
"""
import json
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent.parent / "results"
FC3S = ("old", "new")
MATS = ("MnIn2Se4", "Mn2In2Se5")
MESHES = {"MnIn2Se4": [14, 18, 24, 30], "Mn2In2Se5": [24, 28, 32]}
GATE_EXPECT = {
    ("MnIn2Se4", "old"): 2.956, ("MnIn2Se4", "new"): 3.65,
    ("Mn2In2Se5", "old"): 2.868, ("Mn2In2Se5", "new"): 3.093,
}


def load(p):
    return json.loads(Path(p).read_text())


def pct(old, new):
    return 100.0 * (new - old) / old


def gv(steps, key, field, comp, i):
    """value of steps[key][field][comp] at temperature index i, or None."""
    arr = steps.get(key, {}).get(field, {}).get(comp)
    if arr is None or i >= len(arr):
        return None
    return arr[i]


def merge_inplane():
    raw = {}
    for mat in MATS:
        for fc3 in FC3S:
            for src, base in (("hanhai", RES / "inplane_hanhai"), ("jzzn", RES / "inplane_jzzn"),
                              ("a800", RES / "inplane_a800")):
                if not base.is_dir():
                    continue
                dirs = [d for d in sorted(base.glob(f"inplane_{mat}_{fc3}_*"))
                        if d.is_dir() and not d.name.endswith("_coh")
                        and "_m10" not in d.name]
                dirs += [d for d in sorted(base.glob(f"coh_{mat}_{fc3}")) if d.is_dir()]
                if mat == "Mn2In2Se5":
                    dirs += [d for d in sorted(base.glob(f"coh215_{fc3}_*")) if d.is_dir()]
                for d in dirs:
                    for f in sorted(d.glob("result_*.json")):
                        if f.name == "result.json":
                            continue
                        key = f.stem.replace("result_", "")
                        raw.setdefault((mat, fc3), {}).setdefault(key, []).append((src, load(f)))
    out, cross = {}, {}
    for (mat, fc3), keys in raw.items():
        allT = sorted({float(t) for runs in keys.values() for _, j in runs for t in j["T_K"]})
        merged = {"material": mat, "fc3": fc3, "T_K": allT, "steps": {}}
        for key, runs in keys.items():
            fields = {}
            for src, j in runs:
                for field in ("TOT", "population_LBTE", "population", "coherence"):
                    if field not in j:
                        continue
                    for comp in ("inplane", "kappa_zz"):
                        for t, v in zip(j["T_K"], j[field][comp]):
                            fields.setdefault(field, {}).setdefault(comp, {}).setdefault(
                                round(float(t), 3), {})[src] = v
            pref = ["jzzn", "hanhai"] if (key == "coherence_SMM19" and mat == "MnIn2Se4") else ["hanhai", "a800", "jzzn"]
            step = {}
            for field, comps in fields.items():
                step[field] = {}
                for comp, byT in comps.items():
                    vals = []
                    for t in allT:
                        d = byT.get(round(t, 3), {})
                        if not d:
                            vals.append(None)
                            continue
                        src = next((s for s in pref if s in d), next(iter(d)))
                        vals.append(d[src])
                        if len(d) > 1 and field in ("TOT", "population_LBTE", "coherence"):
                            cross.setdefault(f"{mat}_{fc3}", []).append(
                                {"T": t, "key": key, "field": field, "comp": comp, "used": src,
                                 "values": d})
                    step[field][comp] = vals
            merged["steps"][key] = step
        out[(mat, fc3)] = merged
    return out, cross


def fallback_215(inpl):
    """Mn2In2Se5 temperatures where the direct 16^3 LBTE + coherence run hit the
    8 h limit (or was cancelled) and, per the agreed rule, was not resubmitted.
    Fallback (marked * in the 9-T table): LBTE = 16^3 RTA(T) x
    [10^3 LBTE/RTA(T, isotopes off)] + 16^3 SMM19 coherence(T).  Returns
    {fc3: {T_int: record}}."""
    out = {}
    base = RES / "inplane_hanhai"
    for fc3 in FC3S:
        v = inpl[("Mn2In2Se5", fc3)]
        s = v["steps"]
        fb = {}
        for i, T in enumerate(v["T_K"]):
            if gv(s, "lbte", "population_LBTE", "inplane", i) is not None:
                continue
            Ti = int(round(T))
            d10 = base / f"inplane_Mn2In2Se5_{fc3}_m10_t{Ti}"
            fr, fl = d10 / "result_rta.json", d10 / "result_lbte.json"
            fc_ = base / f"coh215_{fc3}_{Ti}" / "result_coherence_SMM19.json"
            if not (fr.is_file() and fl.is_file() and fc_.is_file()):
                continue
            r10, l10, c16 = load(fr), load(fl), load(fc_)
            rta16 = gv(s, "rta", "TOT", "inplane", i)
            rta16_zz = gv(s, "rta", "TOT", "kappa_zz", i)
            coh = c16["coherence"]["inplane"][0]
            coh_zz = c16["coherence"]["kappa_zz"][0]
            ratio = l10["population_LBTE"]["inplane"][0] / r10["TOT"]["inplane"][0]
            ratio_zz = l10["population_LBTE"]["kappa_zz"][0] / r10["TOT"]["kappa_zz"][0]
            lbte_fb = rta16 * ratio
            fb[Ti] = {
                "T_K": float(T),
                "rta_16cube_inplane": rta16,
                "rta_16cube_kappa_zz": rta16_zz,
                "rta_10cube_inplane": r10["TOT"]["inplane"][0],
                "lbte_10cube_inplane": l10["population_LBTE"]["inplane"][0],
                "lbte_over_rta_10cube_inplane": ratio,
                "lbte_over_rta_10cube_kappa_zz": ratio_zz,
                "lbte_16cube_estimate_inplane": lbte_fb,
                "coherence_SMM19_inplane": coh,
                "lbte_plus_coherence_estimate_inplane": lbte_fb + coh,
                "lbte_16cube_estimate_kappa_zz": rta16_zz * ratio_zz,
                "coherence_SMM19_kappa_zz": coh_zz,
                "lbte_plus_coherence_estimate_kappa_zz": rta16_zz * ratio_zz + coh_zz,
                "method": f"16^3 RTA({Ti} K, isotopes on) x [10^3 LBTE/RTA({Ti} K, isotopes off)] "
                          f"+ 16^3 SMM19 coherence({Ti} K, isotopes on); the direct 16^3 LBTE + "
                          f"coherence run at {Ti} K hit the 8 h limit (or was cancelled) and was "
                          f"not resubmitted",
                "sources": {
                    "rta_16cube": f"results/inplane_hanhai/inplane_Mn2In2Se5_{fc3}_t{Ti}/result_rta.json",
                    "rta_10cube": f"results/inplane_hanhai/inplane_Mn2In2Se5_{fc3}_m10_t{Ti}/result_rta.json",
                    "lbte_10cube": f"results/inplane_hanhai/inplane_Mn2In2Se5_{fc3}_m10_t{Ti}/result_lbte.json",
                    "coherence_SMM19": f"results/inplane_hanhai/coh215_{fc3}_{Ti}/result_coherence_SMM19.json",
                },
            }
        out[fc3] = fb
    return out


def main():
    summary = {"gate": []}
    for mat in MATS:
        for fc3 in FC3S:
            d = load(RES / "gate" / f"gate_{mat}_{fc3}" / "result.json")
            val = d["inplane"][0]
            exp = GATE_EXPECT[(mat, fc3)]
            summary["gate"].append({
                "material": mat, "fc3": fc3, "mesh": d["mesh"], "T_K": d["T_K"][0],
                "isotope": d["isotope"], "inplane": val, "expected": exp,
                "rel_dev_pct": pct(exp, val),
                "pass_1pct": abs(val / exp - 1) <= 0.01})

    inpl, cross = merge_inplane()
    fb215 = fallback_215(inpl)
    summary["fallback_215"] = fb215
    summary["inplane_steps"] = {f"{mat}_{fc3}": v for (mat, fc3), v in inpl.items()}
    summary["cross_cluster"] = cross

    inpl_300 = {}
    for (mat, fc3), v in inpl.items():
        if 300.0 not in v["T_K"]:
            continue
        i = v["T_K"].index(300.0)
        s = v["steps"]
        d = {
            "rta": gv(s, "rta", "TOT", "inplane", i),
            "lbte": gv(s, "lbte", "population_LBTE", "inplane", i),
            "rta_kzz": gv(s, "rta", "TOT", "kappa_zz", i),
            "lbte_kzz": gv(s, "lbte", "population_LBTE", "kappa_zz", i),
        }
        for key in ("coherence_SMM19", "coherence_IBDB19"):
            val = gv(s, key, "coherence", "inplane", i)
            if val is not None:
                d[key] = val
                d[key + "_kzz"] = gv(s, key, "coherence", "kappa_zz", i)
                d[key + "_pop"] = gv(s, key, "population", "inplane", i)
        inpl_300[(mat, fc3)] = d
    summary["inplane_300K"] = {f"{m}_{f}": v for (m, f), v in inpl_300.items()}

    zz = {}
    for mat in MATS:
        for fc3 in FC3S:
            fn = RES / "zz" / f"kappa_zz_{mat}_{fc3}.json"
            if fn.is_file():
                d = load(fn)
                rows = {}
                for r in d["cases"]:
                    n = r["mesh"][0]
                    rows[n] = {"rest": r["intrinsic"]["kappa_zz_rest"],
                               "total": r["intrinsic"]["kappa_zz_total"],
                               "first": r["intrinsic"]["kappa_zz_first_gamma_z_point"],
                               "inplane": r["intrinsic"]["inplane_total"]}
                zz[(mat, fc3)] = {"meshes": rows,
                                  "estimate": d.get("estimate", {}).get("intrinsic", {})}
    summary["zz"] = {f"{mat}_{fc3}": v for (mat, fc3), v in zz.items()}

    spin = {}
    for fc3 in FC3S:
        fn = RES / "spin" / f"R_xx_vs_T_{fc3}.json"
        if fn.is_file():
            spin[fc3] = load(fn)
    summary["spin"] = spin

    rows = []

    def add(group, item, old, new, unit="W/mK", note=""):
        rows.append({"group": group, "item": item, "old": old, "new": new,
                     "change_pct": pct(old, new) if (old is not None and new is not None) else None,
                     "unit": unit, "note": note})

    # ---------------- in-plane, 300 K
    for mat in MATS:
        o, n = inpl_300.get((mat, "old")), inpl_300.get((mat, "new"))
        if not (o and n and o.get("rta") is not None and n.get("rta") is not None):
            continue
        grp = f"{mat} in-plane, 300 K (LBTE + coherence)"
        mesh = 14 if mat == "MnIn2Se4" else 16
        add(grp, f"RTA {mesh}^3 in-plane (isotopes on)", o["rta"], n["rta"])
        has_lbte = o.get("lbte") is not None and n.get("lbte") is not None
        if has_lbte:
            add(grp, f"LBTE {mesh}^3 in-plane (population)", o["lbte"], n["lbte"])
            add(grp, "LBTE / RTA (in-plane)", o["lbte"] / o["rta"], n["lbte"] / n["rta"], unit="")
        cver = "3.24.0" if mat == "MnIn2Se4" else "4.4.0"
        if "coherence_SMM19" in o and "coherence_SMM19" in n:
            add(grp, f"coherence {mesh}^3 in-plane (SMM19, phono3py {cver})",
                o["coherence_SMM19"], n["coherence_SMM19"],
                note=("old reproduces published 0.1466 (+0.4 %)" if mat == "Mn2In2Se5" else ""))
        if "coherence_IBDB19" in o and "coherence_IBDB19" in n:
            add(grp, f"coherence {mesh}^3 in-plane (IBDB19, phono3py 4.4.0)",
                o["coherence_IBDB19"], n["coherence_IBDB19"])
        if has_lbte:
            add(grp, f"LBTE + coherence at {mesh}^3 (no mesh correction)",
                o["lbte"] + o.get("coherence_SMM19", 0), n["lbte"] + n.get("coherence_SMM19", 0))

    # 124 mesh correction and production formula
    zo, zn = zz.get(("MnIn2Se4", "old")), zz.get(("MnIn2Se4", "new"))
    o, n = inpl_300.get(("MnIn2Se4", "old")), inpl_300.get(("MnIn2Se4", "new"))
    if (zo and zn and o and n and o.get("lbte") is not None and n.get("lbte") is not None
            and 14 in zo["meshes"] and 30 in zo["meshes"]):
        ro = zo["meshes"][30]["inplane"] / zo["meshes"][14]["inplane"]
        rn = zn["meshes"][30]["inplane"] / zn["meshes"][14]["inplane"]
        add("MnIn2Se4 in-plane, 300 K (production composition)",
            "RTA mesh correction 30^3 / 14^3 (in-plane)", ro, rn, unit="")
        po = o["lbte"] * ro + o["coherence_SMM19"]
        pn = n["lbte"] * rn + n["coherence_SMM19"]
        add("MnIn2Se4 in-plane, 300 K (production composition)",
            "LBTE(14^3) x mesh corr. + coherence", po, pn,
            note="published old 4.67 (uses 3.24.0 coherence 0.0908)")

    # 215 production formula and 32^3 RTA
    zo, zn = zz.get(("Mn2In2Se5", "old")), zz.get(("Mn2In2Se5", "new"))
    o, n = inpl_300.get(("Mn2In2Se5", "old")), inpl_300.get(("Mn2In2Se5", "new"))
    # 10^3 LBTE/RTA ratio -- the correction mesh the published 215 3.37 used
    # (Mn2In2Se5/lowmesh_m10: ratio 1.0588; the 16^3 LBTE never finished in production)
    m10 = {}
    for fc3 in FC3S:
        d = {"rta": None, "lbte": None}
        for key, fn in (("rta", "result_rta.json"), ("lbte", "result_lbte.json")):
            p = RES / "inplane_hanhai" / f"inplane_Mn2In2Se5_{fc3}_m10" / fn
            if p.is_file():
                jj = load(p)
                fld = "TOT" if key == "rta" else "population_LBTE"
                d[key] = jj[fld]["inplane"][0]
        if d["rta"] is not None and d["lbte"] is not None:
            d["ratio"] = d["lbte"] / d["rta"]
        m10[fc3] = d
    if zo and zn and o and n and 32 in zo["meshes"] and 32 in zn["meshes"]:
        grp = "Mn2In2Se5 in-plane, 300 K (production composition)"
        add(grp, "RTA 32^3 in-plane (isotopes on)",
            zo["meshes"][32]["inplane"], zn["meshes"][32]["inplane"],
            note="published old 3.048")
        mo, mn = m10.get("old", {}), m10.get("new", {})
        grp10 = "Mn2In2Se5 in-plane, 300 K (LBTE/RTA at 10^3, the published correction mesh)"
        if mo.get("ratio") is not None and mn.get("ratio") is not None:
            add(grp10, "LBTE 10^3 in-plane (isotopes off)",
                mo["lbte"], mn["lbte"],
                note="published old 2.9879 (lowmesh_m10 job 415925)")
            add(grp10, "RTA 10^3 in-plane (isotopes off, same run)",
                mo["rta"], mn["rta"],
                note="published old 2.8220")
            add(grp10, "LBTE / RTA at 10^3", mo["ratio"], mn["ratio"], unit="",
                note="published old 1.0588")
        has16 = o.get("lbte") is not None and n.get("lbte") is not None
        if o.get("coherence_SMM19") is not None and n.get("coherence_SMM19") is not None:
            if mo.get("ratio") is not None and mn.get("ratio") is not None:
                p10o = zo["meshes"][32]["inplane"] * mo["ratio"] + o["coherence_SMM19"]
                p10n = zn["meshes"][32]["inplane"] * mn["ratio"] + n["coherence_SMM19"]
                add(grp, "RTA(32^3) x LBTE/RTA(10^3) + coherence(16^3)", p10o, p10n,
                    note="published old 3.37 = 3.048 x 1.059 + 0.1466")
            if has16:
                p16o = zo["meshes"][32]["inplane"] * (o["lbte"] / o["rta"]) + o["coherence_SMM19"]
                p16n = zn["meshes"][32]["inplane"] * (n["lbte"] / n["rta"]) + n["coherence_SMM19"]
                add(grp, "RTA(32^3) x LBTE/RTA(16^3) + coherence(16^3)", p16o, p16n,
                    note="16^3 LBTE direct (never completed in production)")
        if ("old" in spin and "new" in spin and o.get("coherence_SMM19") is not None
                and n.get("coherence_SMM19") is not None
                and mo.get("ratio") is not None and mn.get("ratio") is not None):
            io = int(np.argmin(np.abs(np.asarray(spin["old"]["T_K"]) - 300)))
            inw = int(np.argmin(np.abs(np.asarray(spin["new"]["T_K"]) - 300)))
            spin_po = zo["meshes"][32]["inplane"] * mo["ratio"] + o["coherence_SMM19"]
            spin_pn = zn["meshes"][32]["inplane"] * mn["ratio"] + n["coherence_SMM19"]
            add("Mn2In2Se5 in-plane, 300 K (quoted, spin-disordered)",
                "production ordered x R_xx(300 K)",
                spin_po * spin["old"]["R_xx"][io], spin_pn * spin["new"]["R_xx"][inw],
                note="published old 2.89 = 3.37 x 0.857")

    # ---------------- kappa_zz rest terms
    for mat in MATS:
        vals = {fc3: zz.get((mat, fc3)) for fc3 in FC3S}
        if not (vals["old"] and vals["new"]):
            continue
        grp = f"{mat} kappa_zz rest term, 300 K"
        for N in MESHES[mat]:
            if N in vals["old"]["meshes"] and N in vals["new"]["meshes"]:
                add(grp, f"rest term, mesh {N}^3",
                    vals["old"]["meshes"][N]["rest"], vals["new"]["meshes"][N]["rest"])
        eo, en = vals["old"]["estimate"], vals["new"]["estimate"]
        if mat == "Mn2In2Se5":
            # published convention for Mn2In2Se5: plateau = mean of the rest terms over
            # 24^3-32^3, uncertainty = full range (0.977 +/- 0.008 for the old FC3)
            ro = [vals["old"]["meshes"][N]["rest"] for N in (24, 28, 32) if N in vals["old"]["meshes"]]
            rn = [vals["new"]["meshes"][N]["rest"] for N in (24, 28, 32) if N in vals["new"]["meshes"]]
            if len(ro) == 3 and len(rn) == 3:
                mo, mn = float(np.mean(ro)), float(np.mean(rn))
                add(grp, "plateau mean 24^3-32^3 (+/- full range; published convention)",
                    mo, mn, note="old %.4f +/- %.4f (published old 0.977 +/- 0.008); new %.4f +/- %.4f" % (
                        mo, max(ro) - min(ro), mn, max(rn) - min(rn)))
        if eo and en and eo.get("kappa_zz_estimate") is not None and en.get("kappa_zz_estimate") is not None:
            add(grp, "kappa_zz_decompose.py estimate_intrinsic",
                eo["kappa_zz_estimate"], en["kappa_zz_estimate"],
                note="old unc %s (%s); new unc %s (%s)" % (
                    eo.get("uncertainty"), eo.get("status"),
                    en.get("uncertainty"), en.get("status")))

    # ---------------- spin disorder
    if "old" in spin and "new" in spin:
        so, sn = spin["old"], spin["new"]
        io = int(np.argmin(np.abs(np.asarray(so["T_K"]) - 300)))
        inw = int(np.argmin(np.abs(np.asarray(sn["T_K"]) - 300)))
        grp = "Mn2In2Se5 spin disorder, 16x16x4, 300 K (intrinsic RTA, isotopes off)"
        for key, label in (("kappa_xx_FM_ctl", "kappa_xx FM_ctl"),
                           ("kappa_xx_PM", "kappa_xx PM"),
                           ("kappa_xx_prod", "kappa_xx prod (method check)")):
            add(grp, label, so[key][io], sn[key][inw])
        add(grp, "R_xx = PM / FM_ctl", so["R_xx"][io], sn["R_xx"][inw], unit="",
            note="published old 0.857 +/- 0.018")
        add(grp, "kappa_zz FM_ctl", so["kappa_zz_FM_ctl"][io], sn["kappa_zz_FM_ctl"][inw],
            note="reference only")
        add(grp, "kappa_zz PM", so["kappa_zz_PM"][io], sn["kappa_zz_PM"][inw],
            note="reference only")

    # ---------------- merged in-plane kappa files (one per material and FC3)
    for (mat, fc3), v in inpl.items():
        T = v["T_K"]
        s = v["steps"]
        nT = len(T)
        rec = {"material": mat, "fc3": fc3,
               "mesh": 14 if mat == "MnIn2Se4" else 16,
               "T_K": T,
               "note": "in-plane kappa (W/mK); RTA and LBTE from HanHai phono3py 4.4.0; "
                       "coherence SMM19: jzzn phono3py 3.24.0 for MnIn2Se4 (production choice), "
                       "HanHai 4.4.0 for Mn2In2Se5; coherence IBDB19: HanHai 4.4.0",
               "RTA": {"inplane": [gv(s, "rta", "TOT", "inplane", i) for i in range(nT)],
                       "kappa_zz_total": [gv(s, "rta", "TOT", "kappa_zz", i) for i in range(nT)]},
               "LBTE": {"inplane": [gv(s, "lbte", "population_LBTE", "inplane", i) for i in range(nT)],
                        "kappa_zz_total": [gv(s, "lbte", "population_LBTE", "kappa_zz", i) for i in range(nT)]},
               "coherence_SMM19_inplane": [gv(s, "coherence_SMM19", "coherence", "inplane", i)
                                           for i in range(nT)],
               "coherence_IBDB19_inplane": [gv(s, "coherence_IBDB19", "coherence", "inplane", i)
                                            for i in range(nT)]}
        rec["LBTE_plus_coherence_SMM19_inplane"] = [
            (a + b) if (a is not None and b is not None) else None
            for a, b in zip(rec["LBTE"]["inplane"], rec["coherence_SMM19_inplane"])]
        if mat == "Mn2In2Se5" and fb215.get(fc3):
            rec["fallback_T"] = {str(T): r for T, r in sorted(fb215[fc3].items())}
            est = []
            for i, t in enumerate(T):
                v0 = rec["LBTE_plus_coherence_SMM19_inplane"][i]
                if v0 is None and int(round(t)) in fb215[fc3]:
                    v0 = fb215[fc3][int(round(t))]["lbte_plus_coherence_estimate_inplane"]
                est.append(v0)
            rec["LBTE_plus_coherence_SMM19_inplane_estimate"] = est
        with open(RES / f"kappa_inplane_{mat}_{fc3}.json", "w") as f:
            json.dump(rec, f, indent=1)

    summary["rows"] = rows

    # ---------------- markdown
    lines = ["# FC3 rotfix: old vs new", ""]
    lines.append("## Gate (RTA, 300 K, natural isotopes, in-plane)")
    lines.append("")
    lines.append("| material | mesh | expected old | old | dev | expected new | new | dev | pass (<=1%) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---|")
    for mat in MATS:
        o = next(x for x in summary["gate"] if x["material"] == mat and x["fc3"] == "old")
        n = next(x for x in summary["gate"] if x["material"] == mat and x["fc3"] == "new")
        mesh = "x".join(str(x) for x in o["mesh"])
        ok = o["pass_1pct"] and n["pass_1pct"]
        lines.append("| %s | %s | %.4f | %.4f | %+.2f%% | %.4f | %.4f | %+.2f%% | %s |" % (
            mat, mesh, o["expected"], o["inplane"], o["rel_dev_pct"],
            n["expected"], n["inplane"], n["rel_dev_pct"], "PASS" if ok else "FAIL"))
    lines.append("")
    lines.append("## Old vs new")
    last = None
    for r in rows:
        if r["group"] != last:
            lines.append("")
            lines.append(f"### {r['group']}")
            lines.append("")
            lines.append("| item | old | new | change | unit | note |")
            lines.append("|---|---:|---:|---:|---|---|")
            last = r["group"]
        ch = "-" if r["change_pct"] is None else f"{r['change_pct']:+.2f} %"
        old = "-" if r["old"] is None else f"{r['old']:.4f}"
        new = "-" if r["new"] is None else f"{r['new']:.4f}"
        lines.append(f"| {r['item']} | {old} | {new} | {ch} | {r['unit']} | {r['note']} |")

    # per-T tables
    lines.append("")
    lines.append("## Per-temperature: in-plane RTA / LBTE / coherence (W/mK)")
    for mat in MATS:
        for fc3 in FC3S:
            v = inpl.get((mat, fc3))
            if not v:
                continue
            T = v["T_K"]
            s = v["steps"]
            lines.append("")
            lines.append(f"### {mat} {fc3} FC3, mesh {14 if mat == 'MnIn2Se4' else 16}^3")
            lines.append("")
            lines.append("| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |")
            lines.append("|---:|---:|---:|---:|---:|---:|---:|")
            fb = fb215.get(fc3, {}) if mat == "Mn2In2Se5" else {}
            for i, t in enumerate(T):
                rta = gv(s, "rta", "TOT", "inplane", i)
                lbte = gv(s, "lbte", "population_LBTE", "inplane", i)
                coh = gv(s, "coherence_SMM19", "coherence", "inplane", i)
                cohi = gv(s, "coherence_IBDB19", "coherence", "inplane", i)
                star = ""
                ratio_txt = None
                f = fb.get(int(round(t)))
                if lbte is None and f is not None:
                    lbte = f["lbte_16cube_estimate_inplane"]
                    coh = f["coherence_SMM19_inplane"]
                    ratio_txt = "%.4f" % f["lbte_over_rta_10cube_inplane"]
                    star = "*"
                if rta is None or lbte is None:
                    continue
                lines.append("| %.0f | %.4f | %.4f%s | %s%s | %s | %s%s | %s |" % (
                    t, rta, lbte, star,
                    ratio_txt if ratio_txt else "%.4f" % (lbte / rta), star,
                    "-" if coh is None else "%.4f" % coh,
                    "-" if coh is None else "%.4f" % (lbte + coh), star,
                    "-" if cohi is None else "%.4f" % cohi))
            if fb:
                lines.append("")
                parts = []
                for T, f in sorted(fb.items()):
                    parts.append(
                        "%d K: %.4f x %.4f + %.4f = %.4f (10^3 RTA %.4f, LBTE %.4f, ratio %.4f)"
                        % (T, f["rta_16cube_inplane"], f["lbte_over_rta_10cube_inplane"],
                           f["coherence_SMM19_inplane"],
                           f["lbte_plus_coherence_estimate_inplane"],
                           f["rta_10cube_inplane"], f["lbte_10cube_inplane"],
                           f["lbte_over_rta_10cube_inplane"]))
                lines.append(
                    "\\* Fallback temperatures: the direct 16^3 LBTE + coherence run hit the "
                    "8 h limit or was cancelled and, per the agreed rule, was not resubmitted. "
                    "LBTE = 16^3 RTA(T) x [10^3 LBTE/RTA(T, isotopes off)] + 16^3 SMM19 "
                    "coherence(T, isotopes on); the LBTE/RTA entry is the 10^3 ratio and the "
                    "coherence is direct 16^3 SMM19. " + "; ".join(parts) + ".")
    lines.append("")
    lines.append("## Per-temperature: spin disorder R_xx = kappa_xx(PM)/kappa_xx(FM_ctl)")
    lines.append("")
    if "old" in spin and "new" in spin:
        lines.append("| T (K) | old FM_ctl | old PM | old R_xx | new FM_ctl | new PM | new R_xx | change R_xx |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|")
        so, sn = spin["old"], spin["new"]
        for i, t in enumerate(so["T_K"]):
            lines.append("| %.0f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %+.2f%% |" % (
                t, so["kappa_xx_FM_ctl"][i], so["kappa_xx_PM"][i], so["R_xx"][i],
                sn["kappa_xx_FM_ctl"][i], sn["kappa_xx_PM"][i], sn["R_xx"][i],
                pct(so["R_xx"][i], sn["R_xx"][i])))

    ncross = 0
    if cross:
        blk = ["", "## Cross-cluster / cross-version checks (phono3py 4.4.0 HanHai vs 3.24.0 jzzn)", "",
               "| material_FC3 | key | T (K) | component | used | HanHai 4.4.0 | jzzn 3.24.0 | rel. diff |",
               "|---|---|---:|---|---|---:|---:|---:|"]
        for name in sorted(cross):
            for c in cross[name]:
                vh = c["values"].get("hanhai")
                vz = c["values"].get("jzzn")
                if vh is None or vz is None:
                    continue
                rd = 100.0 * (vz - vh) / vh if vh else 0.0
                if abs(rd) < 0.01:
                    continue
                blk.append("| %s | %s | %.0f | %s | %s | %.6f | %.6f | %+.4f%% |" % (
                    name, c["key"], c["T"], c["comp"], c["used"], vh, vz, rd))
                ncross += 1
        if ncross:
            lines += blk

    (RES / "summary_tables.md").write_text("\n".join(lines) + "\n")
    (RES / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("\n".join(lines))
    print("\nwrote", RES / "summary.json", "and", RES / "summary_tables.md")


if __name__ == "__main__":
    main()

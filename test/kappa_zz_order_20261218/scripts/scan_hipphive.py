#!/usr/bin/env python3
"""Fit the 7-frame 4x4x2 MnIn2Se4 force data with hiPhive (2-body cluster spaces,
several cutoffs) and compare C44(q||c) and C44(in-plane c-pol) before/after each
enforce_rotational_sum_rules option.  Diagnostic for the FC2 refit choice."""
import os, sys, json, argparse, time
import numpy as np, yaml
from ase import Atoms
from phonopy.interface.vasp import read_vasp
from hiphive import ClusterSpace, StructureContainer, ForceConstantPotential, enforce_rotational_sum_rules
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, c44_routes, save_fc2

FC2DIR = os.path.join(ROOT, "test/MnIn2Se4/fc2_442_phonon")
REFIT = os.path.join(HERE, "..", "fc2_refit")
SH = np.array([0.01, 0.02, 0.03])


def load_dataset():
    d = yaml.safe_load(open(os.path.join(FC2DIR, "phonopy_disp.yaml")))
    sc = d["supercell"]
    lat = np.array(sc["lattice"])
    red = np.array([q["coordinates"] for q in sc["points"]])
    syms = [q["symbol"] for q in sc["points"]]
    disps = np.load(os.path.join(REFIT, "dataset_disps.npy"))
    forces = np.load(os.path.join(REFIT, "dataset_forces.npy"))
    return d, lat, red, syms, disps, forces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cutoffs", type=float, nargs="+", default=[5.5, 6.0, 6.5, 7.0, 7.5])
    ap.add_argument("--json", default=os.path.join(REFIT, "hipphive_scan.json"))
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    d, lat, red, syms, disps, forces = load_dataset()
    p = read_vasp(POSCAR)
    cell = np.array(p.cell); sp = np.array(p.scaled_positions) % 1.0
    proto = Atoms(symbols=p.symbols, cell=cell, scaled_positions=(sp + SH) % 1.0, pbc=True)
    pos_sup = ((red + SH) % 1.0) @ lat
    sup_shift = Atoms(symbols=syms, positions=pos_sup, cell=lat, pbc=True)
    structs = []
    for k in range(len(disps)):
        at = Atoms(symbols=syms, positions=pos_sup.copy(), cell=lat, pbc=True)
        at.new_array("displacements", disps[k].copy())
        at.new_array("forces", forces[k].copy())
        structs.append(at)
    out = []
    for r2 in a.cutoffs:
        t0 = time.time()
        try:
            cs = ClusterSpace(proto, [r2])
            scn = StructureContainer(cs)
            for at in structs:
                scn.add_structure(at)
            M, f = scn.get_fit_data()
            params = np.linalg.lstsq(M, f, rcond=None)[0]
        except Exception as e:
            print(f"r2={r2} FAILED {type(e).__name__}: {str(e)[:100]}")
            continue
        res = float(np.linalg.norm(M @ params - f) / np.linalg.norm(f))
        rec = {"cutoff_A": r2, "n_dof": int(cs.n_dofs), "fit_residual": round(res, 5)}
        for tag, rules in [("none", []), ("H", ["Huang"]), ("BH", ["Born-Huang"]), ("BHH", ["Huang", "Born-Huang"])]:
            pp = params if not rules else enforce_rotational_sum_rules(cs, params, sum_rules=rules)
            arr = ForceConstantPotential(cs, pp).get_force_constants(sup_shift).get_fc_array(order=2)
            c1, c2, det = c44_routes(arr, f"r2={r2} {tag}")
            rec[tag] = {"C44_qc": round(c1, 3), "C44_ip": round(c2, 3),
                        "cpol_branch": det["cpol_branch"],
                        "v_qc": det["v_qc_m_s"], "v_ip": det["v_inplane_m_s"]}
            print(f"r2={r2} dof={cs.n_dofs} res={res:.2%} {tag:4s}: C44_qc={c1:7.3f} C44_ip={c2:7.3f}", flush=True)
            if a.outdir and tag == "BHH":
                save_fc2(os.path.join(a.outdir, f"fc2_hipphive_r{r2}_BHH.hdf5"), arr)
        rec["seconds"] = round(time.time() - t0, 1)
        out.append(rec)
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)
        print("wrote", a.json)


if __name__ == "__main__":
    main()

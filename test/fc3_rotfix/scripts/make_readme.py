#!/usr/bin/env python3
"""Build README.md from scripts/README_template.md + results/.

  <!--SUMMARY-->  -> results/summary_tables.md (headings demoted one level)
  <!--MESHFIX-->  -> results/ordered_mesh/ordered_mesh_table.md
  <!--VCA-->      -> results/vca/vca_tables.md
  <!--MD5-->      -> markdown table of the key kappa files with MD5
"""
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RES = ROOT / "results"


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md_block(path):
    """markdown file with its H1 dropped and headings demoted one level."""
    lines = path.read_text().splitlines()
    if lines and lines[0].startswith("# "):
        lines = lines[1:]
    out = []
    for ln in lines:
        if ln.startswith("#### "):
            out.append("##### " + ln[5:])
        elif ln.startswith("### "):
            out.append("#### " + ln[4:])
        elif ln.startswith("## "):
            out.append("### " + ln[3:])
        else:
            out.append(ln)
    return "\n".join(out).strip()


def extra_block(rel):
    p = RES / rel
    return md_block(p) if p.is_file() else ""


def summary_block():
    return md_block(RES / "summary_tables.md")


def md5_block():
    groups = []

    def add(title, rels):
        rows = [r for r in rels if (RES / r).is_file()]
        if rows:
            groups.append((title, rows))

    add("Gate kappa results (RTA, 300 K, isotopes on)",
        [f"gate/gate_{m}_{f}/result.json" for m in ("MnIn2Se4", "Mn2In2Se5") for f in ("old", "new")])
    add("Merged in-plane kappa (RTA / LBTE / coherence / LBTE+coherence; all T computed)",
        [f"kappa_inplane_{m}_{f}.json" for m in ("MnIn2Se4", "Mn2In2Se5") for f in ("old", "new")])
    add("kappa_zz: decomposition JSON (rest term per mesh + estimate)",
        [f"zz/kappa_zz_{m}_{f}.json" for m in ("MnIn2Se4", "Mn2In2Se5") for f in ("old", "new")])
    rows = []
    for m, ms in (("MnIn2Se4", (14, 18, 24, 30)), ("Mn2In2Se5", (24, 28, 32))):
        for f in ("old", "new"):
            for N in ms:
                for fn in ("result.json", f"kappa-m{N}{N}{N}.hdf5"):
                    r = f"zz/zz_{m.replace('MnIn2Se5','215').replace('MnIn2Se4','124')}_{f}/m{N}/{fn}"
                    if (RES / r).is_file():
                        rows.append(r)
    add("kappa_zz: per-mesh RTA runs (result.json + per-mode kappa hdf5)", rows)
    add("Spin disorder: R_xx(T) = kappa_xx(PM)/kappa_xx(FM_ctl)",
        [f"spin/R_xx_vs_T_{f}.json" for f in ("old", "new")])
    add("In-plane raw run JSONs (per chunk / per T): phono3py 4.4.0 (HanHai) and 3.24.0 (jzzn)",
        [str(p.relative_to(RES)) for p in sorted((RES / "inplane_hanhai").glob("**/result_*.json"))
         if p.name != "result.json"]
        + [str(p.relative_to(RES)) for p in sorted((RES / "inplane_jzzn").glob("**/result_*.json"))
           if p.name != "result.json"])
    for title, sub in (("Ordered mesh correction (rotfix FC3, 30^3 / 32^3 RTA): summary, per-branch CSV, MD5",
                        "ordered_mesh"),
                       ("VCA with the rotfix FC3 (Mn/In antisite): result JSONs, summaries, MD5",
                        "vca")):
        base = RES / sub
        if base.is_dir():
            rows = []
            for p in sorted(base.rglob("*")):
                if not p.is_file() or p.name == "MD5SUMS.txt":
                    continue
                if p.stat().st_size > 50 * 1024 * 1024:   # > 50 MB hdf5 not committed
                    continue
                rows.append(str(p.relative_to(RES)))
            add(title, rows)
    out = []
    for title, rels in groups:
        out.append(f"**{title}**")
        out.append("")
        out.append("| file | MD5 |")
        out.append("|---|---|")
        for r in rels:
            out.append(f"| results/{r} | {md5(RES / r)} |")
        out.append("")
    return "\n".join(out).strip()


def main():
    tpl = (HERE / "README_template.md").read_text()
    tpl = tpl.replace("<!--SUMMARY-->", summary_block())
    tpl = tpl.replace("<!--MESHFIX-->", extra_block("ordered_mesh/ordered_mesh_table.md"))
    tpl = tpl.replace("<!--VCA-->", extra_block("vca/vca_tables.md"))
    tpl = tpl.replace("<!--MD5-->", md5_block())
    (ROOT / "README.md").write_text(tpl)
    print("wrote", ROOT / "README.md", len(tpl.splitlines()), "lines")


if __name__ == "__main__":
    main()

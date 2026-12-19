"""Render crystal-vs-prediction figures with PyMOL."""
import csv, glob, json, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
import evaluate_rmsd as E

OUT = os.path.join(os.path.dirname(DATA), "figures")

CASES = [
    ("5AUW", "boltz",    "good_DAPK1_quercetin",  "DAPK1 + quercetin, Boltz-2"),
    ("6M8A", "chai",     "good_IPMK_luteolin",    "IPMK + luteolin, Chai-1"),
    ("5NDF", "boltz",    "bad_GALNT2_luteolin",   "GALNT2 + luteolin, Boltz-2"),
]

PATTERNS = {
    "boltz":    "results/boltz/shard_*/boltz_results_*/predictions/{e}/*.cif",
    "chai":     "results/chai/{e}/*/*.cif",
    "protenix": "results/protenix/{e}/*/predictions/*.cif",
}


def write_pdb(path, atoms, resname=None, chain="A", het=False):
    """Minimal PDB writer -- enough for PyMOL to read coordinates and elements."""
    with open(path, "w") as fh:
        for i, a in enumerate(atoms, 1):
            rec = "HETATM" if het else "ATOM  "
            nm = a["atom"][:4]
            name = f" {nm:<3s}" if len(nm) < 4 else nm
            rn = (resname or a["comp"])[:3]
            seq = 1 if het else int(a["seq_id"])
            x, y, z = a["xyz"]
            fh.write(f"{rec}{i:5d} {name:4s} {rn:>3s} {chain}{seq:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          "
                     f"{a['elem'][:2]:>2s}\n")
        fh.write("END\n")


def prepare(entry, model):
    """Return paths to crystal protein/ligand and the superposed predicted ligand."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    man = {r["entry"]: r for r in
           json.load(open(os.path.join(DATA, "inputs", "manifest.json")))}
    row = man[entry]

    scored = [r for r in csv.DictReader(open(os.path.join(root, "results", "rmsd.csv")))
              if r["entry"] == entry and r["model"] == model and r["status"] == "ok"]
    if not scored:
        raise SystemExit(f"{entry}/{model}: no scored predictions in results/rmsd.csv")
    scored.sort(key=lambda r: float(r["rmsd"]))
    chosen = scored[len(scored) // 2]
    rmsd = float(chosen["rmsd"])

    files = {os.path.basename(f): f for f in
             glob.glob(os.path.join(root, PATTERNS[model].format(e=entry)))}
    pred_file = files.get(chosen["sample"])
    if pred_file is None:
        raise SystemExit(f"{entry}/{model}: sample {chosen['sample']} not on disk")

    crystal, err = E.load_crystal(entry, row)
    if crystal is None:
        raise SystemExit(f"{entry}: {err}")

    pred = E.parse_cif(pred_file)
    pred_prot = E.protein_atoms(pred)
    keys = [k for k in crystal["pocket_keys"]
            if k in pred_prot and k in crystal["prot"]]
    P = np.array([pred_prot[k]["xyz"] for k in keys])
    Q = np.array([crystal["prot"][k]["xyz"] for k in keys])
    R, t = E.kabsch(P, Q)

    lig = max(E.ligand_copies(pred).values(), key=len)
    moved = E.apply_rt(np.array([a["xyz"] for a in lig], dtype=float), R, t)
    pred_lig = [dict(a, xyz=tuple(xyz)) for a, xyz in zip(lig, moved)]

    pred_all = E.protein_all_atoms(pred)
    pkeys = sorted(pred_all, key=lambda k: (k[0], k[1]))
    pmoved = E.apply_rt(np.array([pred_all[k]["xyz"] for k in pkeys], dtype=float), R, t)
    pred_prot_atoms = [dict(pred_all[k], xyz=tuple(xyz))
                       for k, xyz in zip(pkeys, pmoved)]

    ca = [k for k in crystal["prot"] if k[1] == "CA" and k in pred_prot]
    gca = float("nan")
    if ca:
        A = E.apply_rt(np.array([pred_prot[k]["xyz"] for k in ca]), R, t)
        B = np.array([crystal["prot"][k]["xyz"] for k in ca])
        gca = float(np.sqrt(((A - B) ** 2).sum(1).mean()))

    os.makedirs(OUT, exist_ok=True)
    base = os.path.join(OUT, f"_{entry}_{model}")
    cry_prot = sorted(crystal["all"].values(),
                      key=lambda a: (int(a["seq_id"]), a["atom"]))
    write_pdb(base + "_protein.pdb", cry_prot)
    write_pdb(base + "_xtal_lig.pdb", crystal["lig"], chain="L", het=True)
    write_pdb(base + "_pred_lig.pdb", pred_lig, resname="PRD", chain="P", het=True)
    write_pdb(base + "_pred_protein.pdb", pred_prot_atoms, chain="B")
    return base, rmsd, len(keys), gca


PML_POCKET = """
reinitialize
bg_color white
set ray_opaque_background, 1
load {base}_protein.pdb, prot
load {base}_pred_protein.pdb, predprot
load {base}_xtal_lig.pdb, xtal
load {base}_pred_lig.pdb, pred

hide everything
show cartoon, prot
color grey70, prot
set cartoon_transparency, 0.5, prot
show cartoon, predprot
color skyblue, predprot
set cartoon_transparency, 0.5, predprot

show sticks, xtal
color forest, xtal
show sticks, pred
color magenta, pred
set stick_radius, 0.16
util.cnc("xtal and not elem C")
color forest, xtal and elem C
color magenta, pred and elem C

select pocket, byres (prot within 5 of xtal)
show sticks, pocket and not (name C+N+O)
color wheat, pocket and elem C
set stick_radius, 0.08, pocket
select predpocket, byres (predprot within 5 of pred)
show sticks, predpocket and not (name C+N+O)
color lightblue, predpocket and elem C
set stick_radius, 0.08, predpocket

orient xtal or pred
zoom xtal or pred, 4.5
turn x, -15

set ray_shadows, 0
set antialias, 2
set depth_cue, 0
set specular, 0.2
png {out}, width=1600, height=1200, dpi=300, ray=1
"""


PML_OVERVIEW = """
reinitialize
bg_color white
set ray_opaque_background, 1
load {base}_protein.pdb, prot
load {base}_pred_protein.pdb, predprot
load {base}_xtal_lig.pdb, xtal
load {base}_pred_lig.pdb, pred

hide everything
show cartoon, prot
color grey60, prot
show cartoon, predprot
color skyblue, predprot
set cartoon_transparency, 0.25

show spheres, xtal
color forest, xtal
show spheres, pred
color magenta, pred
set sphere_scale, 0.45

orient prot
zoom prot, 2
set ray_shadows, 0
set antialias, 2
set depth_cue, 0
png {out}, width=1600, height=1200, dpi=300, ray=1
"""


def main():
    from pymol import cmd
    os.makedirs(OUT, exist_ok=True)
    summary = []
    for entry, model, label, caption in CASES:
        base, rmsd, npock, gca = prepare(entry, model)
        for tag, tmpl in (("", PML_POCKET), ("_overview", PML_OVERVIEW)):
            png = os.path.join(OUT, f"{label}{tag}.png")
            pml_path = f"{base}{tag}.pml"
            open(pml_path, "w").write(tmpl.format(base=base, out=png))
            cmd.do(f"@{pml_path}")
            cmd.sync(20)
            summary.append(png)
        print(f"  {caption:32s} ligand RMSD {rmsd:6.2f} A   global CA RMSD {gca:5.2f} A   "
              f"pocket atoms {npock:3d}", flush=True)
    print("\nwrote:")
    for s in summary:
        print(" ", s)


if __name__ == "__main__":
    main()

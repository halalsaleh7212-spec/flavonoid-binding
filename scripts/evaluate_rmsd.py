"""Pocket-aligned, symmetry-corrected ligand RMSD for every prediction."""
import argparse, collections, csv, glob, json, os, sys, warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA, STRUCTURES

warnings.filterwarnings("ignore")

POCKET_CUTOFF = 6.0
BACKBONE = {"N", "CA", "C", "O"}
AA3 = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
       'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
       'MSE', 'SEC', 'PYL'}
SOLVENT = {'HOH', 'DOD', 'WAT'}


def parse_cif(path):
    """Minimal mmCIF atom_site reader -> list of dicts."""
    cols, atoms, inloop = {}, [], False
    for line in open(path, errors="ignore"):
        if line.startswith("_atom_site."):
            cols[line.strip().split(".", 1)[1]] = len(cols)
            inloop = True
            continue
        if not inloop:
            continue
        if line.startswith(("ATOM", "HETATM")):
            p = line.split()
            if len(p) < len(cols):
                continue
            g = lambda k, d=None: (p[cols[k]] if k in cols else d)
            try:
                xyz = (float(g("Cartn_x")), float(g("Cartn_y")), float(g("Cartn_z")))
            except (TypeError, ValueError):
                continue
            atoms.append(dict(
                group=line.split(None, 1)[0],
                comp=g("label_comp_id", "UNK"),
                atom=(g("label_atom_id", "") or "").strip('"'),
                elem=(g("type_symbol", "") or "").upper(),
                seq_id=g("label_seq_id", "."),
                auth_chain=g("auth_asym_id", g("label_asym_id", "A")),
                auth_seq=g("auth_seq_id", "."),
                alt=g("label_alt_id", "."),
                occ=float(g("occupancy", "1") or 1),
                xyz=xyz))
        elif atoms and line.startswith("#"):
            break
    return atoms


def protein_atoms(atoms, chain=None):
    """Backbone atoms keyed by (label_seq_id, atom_name), highest-occupancy altloc."""
    out = {}
    for a in atoms:
        if a["comp"] not in AA3 or a["atom"] not in BACKBONE or a["elem"] == "H":
            continue
        if a["seq_id"] in (".", "?", None):
            continue
        if chain is not None and a["auth_chain"] != chain:
            continue
        key = (int(a["seq_id"]), a["atom"])
        if key not in out or a["occ"] > out[key]["occ"]:
            out[key] = a
    return out


def protein_all_atoms(atoms, chain=None):
    """Every protein heavy atom keyed by (label_seq_id, atom_name)."""
    out = {}
    for a in atoms:
        if a["comp"] not in AA3 or a["elem"] == "H":
            continue
        if a["seq_id"] in (".", "?", None):
            continue
        if chain is not None and a["auth_chain"] != chain:
            continue
        key = (int(a["seq_id"]), a["atom"])
        if key not in out or a["occ"] > out[key]["occ"]:
            out[key] = a
    return out


def ligand_copies(atoms, comp=None):
    """Non-protein, non-solvent heavy atoms grouped by (comp, chain, auth_seq)."""
    groups = collections.defaultdict(list)
    for a in atoms:
        if a["comp"] in AA3 or a["comp"] in SOLVENT or a["elem"] == "H":
            continue
        if comp and a["comp"] != comp:
            continue
        if a["alt"] not in (".", "?", "A", ""):
            continue
        groups[(a["comp"], a["auth_chain"], a["auth_seq"])].append(a)
    return groups


def kabsch(P, Q):
    """Rotation R and translation t mapping P onto Q (both N x 3)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def apply_rt(X, R, t):
    return (R @ X.T).T + t


def mol_from_atoms(lig_atoms):
    """RDKit mol from element symbols + coordinates, connectivity from geometry."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    m = Chem.RWMol()
    conf = Chem.Conformer(len(lig_atoms))
    for i, a in enumerate(lig_atoms):
        sym = a["elem"].capitalize()
        m.AddAtom(Chem.Atom(sym))
        conf.SetAtomPosition(i, Point3D(*map(float, a["xyz"])))
    mol = m.GetMol()
    mol.AddConformer(conf)
    try:
        rdDetermineBonds.DetermineConnectivity(mol)
    except Exception as e:
        return None, f"connectivity_failed: {type(e).__name__}"
    return mol, None


def adjacency(mol):
    from rdkit import Chem
    return Chem.GetAdjacencyMatrix(mol)


def symm_rmsd(ref_atoms, pred_atoms, pred_xyz):
    """Symmetry-corrected RMSD. Coordinates already superposed."""
    from spyrmsd import rmsd as spy

    ref_mol, err = mol_from_atoms(ref_atoms)
    if ref_mol is None:
        return None, f"ref_{err}", None
    pred_mol, err = mol_from_atoms(pred_atoms)
    if pred_mol is None:
        return None, f"pred_{err}", None

    aref = np.array([a["elem"] for a in ref_atoms])
    apred = np.array([a["elem"] for a in pred_atoms])
    if sorted(aref) != sorted(apred):
        return None, "element_composition_mismatch", None

    cref = np.array([a["xyz"] for a in ref_atoms], dtype=float)
    try:
        v, iso = spy.symmrmsd(cref, pred_xyz,
                              aref, apred,
                              adjacency(ref_mol), adjacency(pred_mol),
                              center=False, minimize=False,
                              return_best_isomorphism=True)
        return float(v), None, iso
    except Exception as e:
        return None, f"symmrmsd_failed: {type(e).__name__}", None


LDDT_THRESHOLDS = (0.5, 1.0, 2.0, 4.0)
LDDT_INCLUSION = 6.0
CONTACT_CUTOFF = 4.0
CLASH_CUTOFF = 2.0


def lddt_pli(ref_lig_xyz, pred_lig_xyz, ref_prot_xyz, pred_prot_xyz):
    """Superposition-free protein-ligand interface lDDT."""
    if len(ref_prot_xyz) == 0:
        return None, 0
    dref = np.linalg.norm(ref_lig_xyz[:, None, :] - ref_prot_xyz[None, :, :], axis=2)
    mask = dref < LDDT_INCLUSION
    n = int(mask.sum())
    if n == 0:
        return None, 0
    dpred = np.linalg.norm(pred_lig_xyz[:, None, :] - pred_prot_xyz[None, :, :], axis=2)
    diff = np.abs(dpred[mask] - dref[mask])
    return float(np.mean([(diff < t).mean() for t in LDDT_THRESHOLDS])), n


def fnat(ref_lig_xyz, pred_lig_xyz, ref_prot_xyz, pred_prot_xyz):
    """Fraction of native protein-ligand atom contacts recovered."""
    if len(ref_prot_xyz) == 0:
        return None, 0
    dref = np.linalg.norm(ref_lig_xyz[:, None, :] - ref_prot_xyz[None, :, :], axis=2)
    native = dref < CONTACT_CUTOFF
    n = int(native.sum())
    if n == 0:
        return None, 0
    dpred = np.linalg.norm(pred_lig_xyz[:, None, :] - pred_prot_xyz[None, :, :], axis=2)
    return float((dpred[native] < CONTACT_CUTOFF).mean()), n


def count_clashes(lig_xyz, prot_xyz):
    """Predicted ligand heavy atoms closer than CLASH_CUTOFF to any protein atom."""
    if len(prot_xyz) == 0:
        return 0
    d = np.linalg.norm(lig_xyz[:, None, :] - prot_xyz[None, :, :], axis=2)
    return int((d.min(axis=1) < CLASH_CUTOFF).sum())


def score_prediction(pred_path, crystal, manifest_row, pocket_ids, ref_lig):
    return score_atoms(parse_cif(pred_path), crystal, pocket_ids, ref_lig)


def score_atoms(pred, crystal, pocket_ids, ref_lig):
    pred_prot = protein_atoms(pred)
    cry_prot = crystal["prot"]

    ca_keys = [k for k in cry_prot if k[1] == "CA" and k in pred_prot]
    global_ca = None
    if len(ca_keys) >= 12:
        P = np.array([pred_prot[k]["xyz"] for k in ca_keys])
        Q = np.array([cry_prot[k]["xyz"] for k in ca_keys])
        R0, t0 = kabsch(P, Q)
        global_ca = float(np.sqrt(((apply_rt(P, R0, t0) - Q) ** 2).sum(1).mean()))

    keys = [k for k in pocket_ids if k in pred_prot and k in cry_prot]
    if len(keys) < 12:
        return dict(status="too_few_pocket_atoms", n_pocket_atoms=len(keys),
                    global_ca_rmsd=global_ca)

    P = np.array([pred_prot[k]["xyz"] for k in keys])
    Q = np.array([cry_prot[k]["xyz"] for k in keys])
    R, t = kabsch(P, Q)
    pocket_rmsd = float(np.sqrt(((apply_rt(P, R, t) - Q) ** 2).sum(1).mean()))

    pred_all = protein_all_atoms(pred)
    cry_all = crystal["all"]
    pocket_sids = {k[0] for k in pocket_ids}
    akeys = [k for k in cry_all if k[0] in pocket_sids and k in pred_all]
    pocket_allatom = None
    if len(akeys) >= 12:
        Pa = apply_rt(np.array([pred_all[k]["xyz"] for k in akeys]), R, t)
        Qa = np.array([cry_all[k]["xyz"] for k in akeys])
        pocket_allatom = float(np.sqrt(((Pa - Qa) ** 2).sum(1).mean()))

    groups = ligand_copies(pred)
    if not groups:
        return dict(status="no_ligand_in_prediction", pocket_rmsd=pocket_rmsd,
                    global_ca_rmsd=global_ca, pocket_allatom_rmsd=pocket_allatom)
    lig = max(groups.values(), key=len)
    if len(lig) != len(ref_lig):
        return dict(status="incomplete_ligand", pocket_rmsd=pocket_rmsd,
                    global_ca_rmsd=global_ca, pocket_allatom_rmsd=pocket_allatom,
                    n_pred_atoms=len(lig), n_ref_atoms=len(ref_lig))

    lig_xyz = apply_rt(np.array([a["xyz"] for a in lig], dtype=float), R, t)
    val, err, iso = symm_rmsd(ref_lig, lig, lig_xyz)
    if val is None:
        return dict(status=err, pocket_rmsd=pocket_rmsd, global_ca_rmsd=global_ca,
                    pocket_allatom_rmsd=pocket_allatom, n_pred_atoms=len(lig))

    ref_xyz = np.array([a["xyz"] for a in ref_lig], dtype=float)
    centroid = float(np.linalg.norm(lig_xyz.mean(0) - ref_xyz.mean(0)))

    ref_idx, pred_idx = (np.array(iso[0]), np.array(iso[1])) if iso else (None, None)
    lddt = fnat_v = None
    n_pairs = n_contacts = 0
    clashes = None
    if ref_idx is not None:
        rl = ref_xyz[ref_idx]
        pl = lig_xyz[pred_idx]
        ikeys = [k for k in cry_all if k[0] in pocket_sids and k in pred_all]
        if ikeys:
            rp = np.array([cry_all[k]["xyz"] for k in ikeys])
            pp = apply_rt(np.array([pred_all[k]["xyz"] for k in ikeys]), R, t)
            lddt, n_pairs = lddt_pli(rl, pl, rp, pp)
            fnat_v, n_contacts = fnat(rl, pl, rp, pp)
            clashes = count_clashes(pl, pp)

    return dict(status="ok", rmsd=val, pocket_rmsd=pocket_rmsd,
                global_ca_rmsd=global_ca, pocket_allatom_rmsd=pocket_allatom,
                centroid_dist=centroid, lddt_pli=lddt, fnat=fnat_v,
                n_lddt_pairs=n_pairs, n_native_contacts=n_contacts,
                n_clashes=clashes, n_pocket_atoms=len(keys),
                n_pred_atoms=len(lig), n_ref_atoms=len(ref_lig))


def load_crystal(entry, row):
    path = os.path.join(STRUCTURES, f"{entry}.cif")
    if not os.path.exists(path):
        import urllib.request
        os.makedirs(STRUCTURES, exist_ok=True)
        with urllib.request.urlopen(
                f"https://files.rcsb.org/download/{entry}.cif", timeout=120) as f:
            open(path, "wb").write(f.read())
    atoms = parse_cif(path)

    want_comp = (row.get("best_comp") or row["ligand_ccd"].split(";")[0])
    groups = ligand_copies(atoms, comp=want_comp)
    if not groups:
        return None, f"ligand {want_comp} not found in crystal"
    key = None
    for k in groups:
        if (row.get("best_chain") and k[1] == row["best_chain"]
                and str(k[2]) == str(row.get("best_seq_id"))):
            key = k
            break
    if key is None:
        key = max(groups, key=lambda k: len(groups[k]))
    lig = groups[key]
    lig_chain = key[1]

    prot = protein_atoms(atoms, chain=lig_chain)
    if not prot:
        return None, f"no protein backbone in chain {lig_chain}"

    lig_xyz = np.array([a["xyz"] for a in lig])
    pocket = set()
    for (sid, name), a in prot.items():
        if np.linalg.norm(lig_xyz - np.array(a["xyz"]), axis=1).min() <= POCKET_CUTOFF:
            pocket.add(sid)
    pocket_keys = [k for k in prot if k[0] in pocket]

    other = protein_atoms(atoms)
    n_other = 0
    for a in atoms:
        if (a["comp"] in AA3 and a["atom"] in BACKBONE
                and a["auth_chain"] != lig_chain and a["elem"] != "H"):
            if np.linalg.norm(lig_xyz - np.array(a["xyz"]), axis=1).min() <= POCKET_CUTOFF:
                n_other += 1
    return dict(prot=prot, all=protein_all_atoms(atoms, chain=lig_chain),
                lig=lig, lig_key=key, lig_chain=lig_chain,
                pocket_keys=pocket_keys, n_other_chain_contacts=n_other), None


PATTERNS = {
    "boltz":    ["results/boltz/shard_*/boltz_results_*/predictions/{e}/*.cif",
                 "results/pilot/boltz/boltz_results_*/predictions/{e}/*.cif"],
    "chai":     ["results/chai/{e}/*/*.cif", "results/chai/{e}/*.cif",
                 "results/pilot/chai/{e}/*.cif"],
    "protenix": ["results/protenix/{e}/*/predictions/*.cif",
                 "results/pilot/protenix/{e}/*/predictions/*.cif"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="boltz,chai,protenix")
    ap.add_argument("--pilot", action="store_true", help="score pilot outputs only")
    ap.add_argument("--entries", help="comma-separated entry IDs (default: all found)")
    ap.add_argument("--out", default=os.path.join(DATA, "..", "results", "rmsd.csv"))
    args = ap.parse_args()

    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    man = {r["entry"]: r for r in
           json.load(open(os.path.join(DATA, "inputs", "manifest.json")))}

    rows, crystals = [], {}
    for model in args.models.split(","):
        pats = PATTERNS[model]
        if args.pilot:
            pats = [p for p in pats if "pilot" in p]
        else:
            pats = [p for p in pats if "pilot" not in p]
        entries = (args.entries.split(",") if args.entries else sorted(man))
        for entry in entries:
            files = []
            for pat in pats:
                files += sorted(glob.glob(os.path.join(root, pat.format(e=entry))))
            if not files:
                continue
            if entry not in crystals:
                c, err = load_crystal(entry, man[entry])
                crystals[entry] = (c, err)
            c, err = crystals[entry]
            if c is None:
                rows.append(dict(model=model, entry=entry, sample="-",
                                 status=f"crystal_error: {err}"))
                continue
            for i, f in enumerate(files):
                r = score_prediction(f, c, man[entry], c["pocket_keys"], c["lig"])
                r.update(model=model, entry=entry, sample=os.path.basename(f),
                         crystal_chain=c["lig_chain"],
                         other_chain_contacts=c["n_other_chain_contacts"],
                         ligand=man[entry]["ligand_ccd"],
                         resolution=man[entry]["resolution"],
                         ligand_rscc=man[entry]["ligand_rscc"],
                         held_out=man[entry]["cutoff_2021_09_30"])
                rows.append(r)
            print(f"  {model:9s} {entry}  {len(files)} samples", flush=True)

    if not rows:
        sys.exit("no predictions found")

    cols = ["model", "entry", "sample", "ligand", "status",
            "rmsd", "centroid_dist", "lddt_pli", "fnat", "n_clashes",
            "pocket_rmsd", "pocket_allatom_rmsd", "global_ca_rmsd",
            "n_pocket_atoms", "n_lddt_pairs", "n_native_contacts",
            "n_pred_atoms", "n_ref_atoms", "crystal_chain", "other_chain_contacts",
            "resolution", "ligand_rscc", "held_out"]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"\nwrote {args.out}  ({len(rows)} predictions)\n")
    for model in args.models.split(","):
        mr = [r for r in rows if r["model"] == model]
        if not mr:
            continue
        ok = [r for r in mr if r.get("status") == "ok"]
        print(f"=== {model}: {len(mr)} predictions, {len(ok)} scored ===")
        bad = collections.Counter(r["status"] for r in mr if r["status"] != "ok")
        for k, v in bad.most_common():
            print(f"    {v:4d}  {k}")
        if ok:
            def med(k):
                vals = [r[k] for r in ok if r.get(k) is not None]
                return np.median(vals) if vals else float("nan")
            v = np.array([r["rmsd"] for r in ok])
            print(f"    ligand RMSD    median {np.median(v):5.2f}   "
                  f"<2A {(v < 2).mean():.0%}  <5A {(v < 5).mean():.0%}")
            print(f"    lDDT-PLI       median {med('lddt_pli'):5.2f}   "
                  f"(superposition-free, higher better)")
            print(f"    fnat           median {med('fnat'):5.2f}   "
                  f"(native contacts recovered)")
            print(f"    centroid dist  median {med('centroid_dist'):5.2f}")
            print(f"    clashes <2A    median {med('n_clashes'):5.1f}")
            print(f"    pocket bb RMSD median {med('pocket_rmsd'):5.2f}   "
                  f"pocket all-atom {med('pocket_allatom_rmsd'):5.2f}   "
                  f"global CA {med('global_ca_rmsd'):5.2f}")


if __name__ == "__main__":
    main()

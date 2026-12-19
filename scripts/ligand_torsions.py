"""Measure the B-ring torsion of a flavonoid ligand across every PDB entry holding it."""
import collections, json, math, os, sys, urllib.request

from paths import ENTRIES, STRUCTURES, ANALYSIS, ensure_dirs

CACHE = STRUCTURES
ensure_dirs()


def fetch_cif(pdb_id):
    path = os.path.join(CACHE, f"{pdb_id}.cif")
    if not os.path.exists(path):
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        with urllib.request.urlopen(url, timeout=120) as f:
            open(path, "wb").write(f.read())
    return path


def ligand_copies(path, comp):
    """Return {(chain,seq,altloc): {atom_name: (x,y,z)}} for every copy of comp."""
    copies = collections.defaultdict(dict)
    cols, inloop = {}, False
    for line in open(path, errors="ignore"):
        if line.startswith("_atom_site."):
            cols[line.strip().split(".")[1]] = len(cols)
            inloop = True
            continue
        if inloop:
            if line.startswith("#") or line.startswith("loop_"):
                if copies:
                    break
                inloop = False
                cols = {}
                continue
            p = line.split()
            if len(p) < len(cols):
                continue
            if p[cols["label_comp_id"]] != comp:
                continue
            key = (p[cols["auth_asym_id"]], p[cols["auth_seq_id"]], p[cols["label_alt_id"]])
            try:
                copies[key][p[cols["label_atom_id"]].strip('"')] = (
                    float(p[cols["Cartn_x"]]), float(p[cols["Cartn_y"]]), float(p[cols["Cartn_z"]]))
            except ValueError:
                pass
    return copies


def dihedral(p0, p1, p2, p3):
    def sub(a, b): return [a[i] - b[i] for i in range(3)]
    def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
    def dot(a, b): return sum(a[i]*b[i] for i in range(3))
    def norm(a):
        n = math.sqrt(dot(a, a))
        return [x / n for x in a] if n else a
    b0, b1, b2 = sub(p0, p1), sub(p2, p1), sub(p3, p2)
    b1 = norm(b1)
    v = sub(b0, [dot(b0, b1) * x for x in b1])
    w = sub(b2, [dot(b2, b1) * x for x in b1])
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def main(comp, torsion):
    rows = json.load(open(ENTRIES))
    sel = [r for r in rows if comp in r["flav_ligs"] and r["method"] == "X-ray"]
    print(f"{comp}: {len(sel)} X-ray entries; torsion {'-'.join(torsion)}\n")
    out = []
    for r in sorted(sel, key=lambda x: x["id"]):
        try:
            copies = ligand_copies(fetch_cif(r["id"]), comp)
        except Exception as e:
            print(f"  {r['id']}  fetch/parse failed: {e}")
            continue
        prot = next((p["desc"] for p in r["proteins"]), "?")
        up = next((p["uniprot"] for p in r["proteins"] if p["uniprot"]), None)
        for key, at in sorted(copies.items()):
            if all(a in at for a in torsion):
                d = dihedral(*[at[a] for a in torsion])
                out.append(dict(entry=r["id"], chain=key[0], uniprot=up,
                                protein=prot, res=r["res"], tor=d))
                print(f"  {r['id']} {key[0]:2s} {str(r['res']):>5}A  "
                      f"tor={d:8.1f}  {str(up):8s} {prot[:46]}")
            else:
                missing = [a for a in torsion if a not in at]
                print(f"  {r['id']} {key[0]:2s}  missing atoms {missing}")
    if out:
        vals = [abs(o["tor"]) for o in out]
        vals = [v if v <= 90 else 180 - v for v in vals]
        print(f"\n  n={len(vals)}  |twist| min={min(vals):.1f} max={max(vals):.1f} "
              f"mean={sum(vals)/len(vals):.1f} spread={max(vals)-min(vals):.1f} deg")
        json.dump(out, open(os.path.join(ANALYSIS, f"torsion_{comp}.json"), "w"), indent=1)


if __name__ == "__main__":
    comp = sys.argv[1] if len(sys.argv) > 1 else "QUE"
    tor = sys.argv[2].split(",") if len(sys.argv) > 2 else ["O1", "C2", "C1'", "C2'"]
    main(comp, tor)

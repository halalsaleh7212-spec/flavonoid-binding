"""Ligand-level breakdown of the filtered flavonoid complex set."""
import collections, json, os, urllib.request

from paths import ENTRIES, COMPONENTS, CCD_NAMES, xray_filtered
rows = json.load(open(ENTRIES))
comps = json.load(open(COMPONENTS))

xr = xray_filtered(rows)

ent = collections.Counter()
prot = collections.defaultdict(set)
for r in xr:
    ups = {p["uniprot"] for p in r["proteins"] if p["uniprot"]}
    for l in r["flav_ligs"]:
        ent[l] += 1
        prot[l] |= ups

names = {}
cache = CCD_NAMES
if os.path.exists(cache):
    names = json.load(open(cache))
for l in ent:
    if l not in names:
        try:
            with urllib.request.urlopen(
                    f"https://data.rcsb.org/rest/v1/core/chemcomp/{l}", timeout=60) as f:
                d = json.loads(f.read())
            names[l] = d["chem_comp"]["name"]
        except Exception:
            names[l] = "?"
json.dump(names, open(cache, "w"), indent=1)

cls = {}
for label, ids in comps["cores"].items():
    for i in ids:
        cls.setdefault(i, []).append(label)

print(f"FILTERED SET: {len(xr)} complexes, {len(ent)} distinct flavonoid ligands\n")
print(f"{'lig':7s} {'entries':>7s} {'proteins':>8s}  {'class':22s} name")
print("-" * 100)
for l, n in ent.most_common():
    c = ",".join(cls.get(l, ["?"]))[:22]
    print(f"{l:7s} {n:7d} {len(prot[l]):8d}  {c:22s} {names[l][:48]}")

print("\n--- distribution ---")
d = collections.Counter(ent.values())
for k in sorted(d, reverse=True)[:8]:
    print(f"  {d[k]:3d} ligands appear in {k} entries")
print(f"  ligands in exactly 1 entry: {d[1]}")
print(f"  entries covered by the top-10 ligands: "
      f"{sum(n for _, n in ent.most_common(10))}/{len(xr)}")

print("\n--- by scaffold class (entries) ---")
cc = collections.Counter()
for r in xr:
    for l in r["flav_ligs"]:
        for c in cls.get(l, ["?"]):
            cc[c] += 1
for k, v in cc.most_common():
    print(f"  {k:20s} {v}")

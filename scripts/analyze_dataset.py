"""Characterise the flavonoid complex set: filters, promiscuity, split feasibility."""
import collections, json, os

from paths import ENTRIES, xray_filtered

rows = json.load(open(ENTRIES))

xr = xray_filtered(rows)
print(f"all entries {len(rows)} -> X-ray, <=2.5A, has flavonoid: {len(xr)}")

prots = collections.Counter()
for r in xr:
    for p in r["proteins"]:
        if p["uniprot"]:
            prots[p["uniprot"]] += 1
print(f"unique UniProt targets: {len(prots)}  "
      f"(>=5 entries: {sum(1 for v in prots.values() if v >= 5)}, "
      f"singletons: {sum(1 for v in prots.values() if v == 1)})")

lig_prot = collections.defaultdict(set)
lig_ent = collections.Counter()
for r in xr:
    ups = {p["uniprot"] for p in r["proteins"] if p["uniprot"]}
    for l in r["flav_ligs"]:
        lig_ent[l] += 1
        lig_prot[l] |= ups

multi = {l: len(v) for l, v in lig_prot.items() if len(v) >= 2}
print(f"\nunique flavonoid ligands: {len(lig_ent)}")
print(f"  in >=2 distinct proteins: {len(multi)}")
print(f"  in >=4 distinct proteins: {sum(1 for v in multi.values() if v >= 4)}")
print("\nmost promiscuous ligands:")
for l, n in sorted(multi.items(), key=lambda x: -x[1])[:12]:
    print(f"  {l:7s} {n:3d} distinct proteins   {lig_ent[l]:3d} entries")

cov = sum(1 for r in xr if any(l in multi for l in r["flav_ligs"]))
print(f"\nentries with >=1 promiscuous ligand: {cov}/{len(xr)} ({cov/len(xr):.0%})")

yr = collections.Counter(r["date"][:4] for r in xr)
print("\nby year:", " ".join(f"{k}:{v}" for k, v in sorted(yr.items())))
for cut in ["2022", "2023", "2024", "2025"]:
    print(f"  >= {cut}: {sum(v for k, v in yr.items() if k >= cut)}")

groups = collections.defaultdict(list)
for r in xr:
    key = tuple(sorted({p["uniprot"] for p in r["proteins"] if p["uniprot"]})) or ("NA",)
    groups[key].append(r["id"])
sizes = sorted((len(v) for v in groups.values()), reverse=True)
print(f"\nprotein groups: {len(groups)}; top sizes {sizes[:10]}")
print(f"  largest group = {sizes[0]/len(xr):.0%} of data")
print(f"  groups of size 1: {sum(1 for s in sizes if s == 1)}")

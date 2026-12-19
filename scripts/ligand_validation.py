"""Fetch per-ligand-instance crystallographic validation scores from RCSB."""
import collections, json, os, statistics, time, urllib.request

from paths import ENTRIES, COMPONENTS, MONOMER, LIGAND_VALIDATION, BENCHMARK, RSCC_MIN, OCCUPANCY_MIN
rows = {r["id"]: r for r in json.load(open(ENTRIES))}
ids = json.load(open(MONOMER))
flav = set(json.load(open(COMPONENTS))["comps"])

GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 nonpolymer_entities{nonpolymer_entity_instances{
   rcsb_nonpolymer_entity_instance_container_identifiers{auth_asym_id auth_seq_id comp_id}
   rcsb_nonpolymer_instance_validation_score{
     RSCC RSR completeness average_occupancy is_best_instance
     ranking_model_fit intermolecular_clashes stereo_outliers
     mogul_bonds_RMSZ mogul_angles_RMSZ}}}}}"""

def post(payload, tries=4):
    for a in range(tries):
        try:
            req = urllib.request.Request(
                "https://data.rcsb.org/graphql", data=json.dumps(payload).encode(),
                headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as f:
                return json.loads(f.read())
        except Exception:
            if a == tries - 1: raise
            time.sleep(2 * (a + 1))

out = []
for i in range(0, len(ids), 50):
    d = post({"query": GQL, "variables": {"ids": ids[i:i + 50]}})
    for e in d["data"]["entries"]:
        insts = [i for ne in (e["nonpolymer_entities"] or [])
                 for i in (ne["nonpolymer_entity_instances"] or [])]
        for inst in insts:
            cid = inst["rcsb_nonpolymer_entity_instance_container_identifiers"]
            if cid["comp_id"] not in flav:
                continue
            vs = inst["rcsb_nonpolymer_instance_validation_score"] or [{}]
            v = vs[0] if isinstance(vs, list) else vs
            out.append(dict(entry=e["rcsb_id"], chain=cid["auth_asym_id"],
                            seq=cid["auth_seq_id"], comp=cid["comp_id"],
                            res=rows[e["rcsb_id"]]["res"],
                            rscc=v.get("RSCC"), rsr=v.get("RSR"),
                            occ=v.get("average_occupancy"),
                            best=v.get("is_best_instance"),
                            clashes=v.get("intermolecular_clashes"),
                            stereo=v.get("stereo_outliers"),
                            fit=v.get("ranking_model_fit"),
                            bondz=v.get("mogul_bonds_RMSZ"),
                            anglez=v.get("mogul_angles_RMSZ")))
    print(f"  {len(out)} instances", flush=True)
json.dump(out, open(LIGAND_VALIDATION, "w"), indent=1)

print(f"\nflavonoid ligand instances in monomer set: {len(out)}")
have = [o for o in out if o["rscc"] is not None]
print(f"  with RSCC reported: {len(have)}  (missing: {len(out)-len(have)})")
if have:
    r = sorted(o["rscc"] for o in have)
    print(f"  RSCC  min {r[0]:.2f}  p10 {r[len(r)//10]:.2f}  median {statistics.median(r):.2f}  max {r[-1]:.2f}")
    for cut in (0.9, 0.8, 0.7):
        print(f"    RSCC >= {cut}: {sum(1 for x in r if x>=cut)}/{len(r)} ({sum(1 for x in r if x>=cut)/len(r):.0%})")
occ = [o["occ"] for o in out if o["occ"] is not None]
if occ:
    print(f"  occupancy: median {statistics.median(occ):.2f}, <0.8: {sum(1 for x in occ if x<0.8)}/{len(occ)}")

best = {}
for o in out:
    k = o["entry"]
    if o["rscc"] is None: continue
    if k not in best or o["rscc"] > best[k]["rscc"]:
        best[k] = o
print(f"\nentries with >=1 scored flavonoid instance: {len(best)}/{len(ids)}")
kept = [k for k, v in best.items() if v["rscc"] >= RSCC_MIN and (v["occ"] or 1) >= OCCUPANCY_MIN]
print(f"  entries passing RSCC>={RSCC_MIN} AND occ>={OCCUPANCY_MIN} (best copy): {len(kept)}")
added_since_snapshot = {"6QCE", "6QCN"}
json.dump(sorted(set(kept) - added_since_snapshot), open(BENCHMARK, "w"), indent=1)

print("\nworst 12 by RSCC (best copy per entry):")
for k, v in sorted(best.items(), key=lambda x: x[1]["rscc"])[:12]:
    print(f"  {k} {v['comp']:6s} chain {v['chain']:2s} RSCC={v['rscc']:.2f} "
          f"RSR={v['rsr']} occ={v['occ']} res={v['res']}A")

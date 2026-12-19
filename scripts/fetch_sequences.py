"""Attach polymer sequences to the dataset and report MSA workload."""
import collections, hashlib, json, os, urllib.request

from paths import ENTRIES, SEQUENCES, SEQ_DIR, SPLITS, MONOMER, ALL_XRAY, xray_filtered, ensure_dirs
ensure_dirs()
rows = json.load(open(ENTRIES))
xr = xray_filtered(rows)
json.dump(sorted(r["id"] for r in xr), open(ALL_XRAY, "w"), indent=1)

GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 polymer_entities{rcsb_id
   entity_poly{pdbx_seq_one_letter_code_can rcsb_entity_polymer_type}
   rcsb_polymer_entity_container_identifiers{uniprot_ids auth_asym_ids}}}}"""

def post(payload, tries=4):
    import time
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

ids = [r["id"] for r in xr]
seqs = {}
for i in range(0, len(ids), 50):
    d = post({"query": GQL, "variables": {"ids": ids[i:i + 50]}})
    for e in d["data"]["entries"]:
        ents = []
        for p in e["polymer_entities"] or []:
            ep = p.get("entity_poly") or {}
            ents.append(dict(
                entity=p["rcsb_id"],
                type=ep.get("rcsb_entity_polymer_type"),
                seq=(ep.get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
                chains=(p["rcsb_polymer_entity_container_identifiers"].get("auth_asym_ids") or []),
                uniprot=(p["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [None])[0]))
        seqs[e["rcsb_id"]] = ents
    print(f"  {len(seqs)}/{len(ids)}", flush=True)

json.dump(seqs, open(SEQUENCES, "w"), indent=1)

prot_ents = {k: [e for e in v if e["type"] == "Protein"] for k, v in seqs.items()}
nprot = collections.Counter(len(v) for v in prot_ents.values())
print(f"\ncomplexes: {len(xr)}")
print("distinct protein entities per complex:",
      ", ".join(f"{k}:{v}" for k, v in sorted(nprot.items())))
print(f"  single-protein-entity complexes: {nprot.get(1,0)} "
      f"({nprot.get(1,0)/len(xr):.0%})")

uniq = {}
for k, v in prot_ents.items():
    for e in v:
        if e["seq"]:
            uniq.setdefault(hashlib.sha1(e["seq"].encode()).hexdigest(), e["seq"])
print(f"\nunique protein sequences across the set: {len(uniq)}")
lens = sorted(len(s) for s in uniq.values())
print(f"  length: min {lens[0]}, median {lens[len(lens)//2]}, "
      f"max {lens[-1]}, >800aa: {sum(1 for l in lens if l>800)}")
json.dump(sorted(k for k, v in prot_ents.items() if len(v) == 1), open(MONOMER, "w"), indent=1)
json.dump(uniq, open(f"{SEQ_DIR}/all_xray.json", "w"), indent=1)
with open(f"{SEQ_DIR}/all_xray.fasta", "w") as fh:
    for h, s in uniq.items():
        fh.write(f">{h[:12]}\n{s}\n")
print(f"wrote {SEQ_DIR}/all_xray.fasta, {ALL_XRAY}, {MONOMER}")

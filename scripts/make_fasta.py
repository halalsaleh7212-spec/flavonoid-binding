"""Write a deduplicated FASTA of protein sequences for a given entry-ID list."""
import hashlib, json, os, sys

from paths import BENCHMARK, SEQUENCES, SEQ_DIR

ids_path = sys.argv[1] if len(sys.argv) > 1 else BENCHMARK
out_base = sys.argv[2] if len(sys.argv) > 2 else os.path.join(SEQ_DIR, "benchmark")

ids = json.load(open(ids_path))
seqs = json.load(open(SEQUENCES))

uniq, mapping, missing = {}, {}, []
for entry in ids:
    ents = [e for e in seqs.get(entry, []) if e["type"] == "Protein" and e["seq"]]
    if not ents:
        missing.append(entry)
        continue
    hashes = []
    for e in ents:
        h = hashlib.sha1(e["seq"].encode()).hexdigest()
        uniq.setdefault(h, e["seq"])
        hashes.append({"hash": h, "chains": e["chains"],
                       "uniprot": e["uniprot"], "length": len(e["seq"])})
    mapping[entry] = hashes

with open(f"{out_base}.fasta", "w") as fh:
    for h, s in sorted(uniq.items()):
        fh.write(f">{h[:12]}\n")
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")
json.dump(mapping, open(f"{out_base}_map.json", "w"), indent=1)

lens = sorted(len(s) for s in uniq.values())
print(f"entries in:          {len(ids)}")
print(f"entries with seqs:   {len(mapping)}" + (f"  (missing: {missing})" if missing else ""))
print(f"unique sequences:    {len(uniq)}")
print(f"length min/med/max:  {lens[0]} / {lens[len(lens)//2]} / {lens[-1]}")
print(f"wrote {out_base}.fasta and {out_base}_map.json")

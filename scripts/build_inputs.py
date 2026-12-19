"""Build model inputs and a shared manifest for the benchmark set."""
import argparse, csv, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import (ENTRIES, SEQUENCES, BENCHMARK, LIGAND_VALIDATION, CCD, MSA,
                   SEQ_DIR, DATA)

INPUTS = os.path.join(DATA, "inputs")
CUTOFFS = {"cutoff_2021_09_30": "2021-09-30", "cutoff_2024_01_01": "2024-01-01"}

BUFFER = {
    'HOH', 'SO4', 'GOL', 'EDO', 'CL', 'NA', 'MG', 'ZN', 'CA', 'K', 'ACT', 'PEG',
    'DMS', 'PO4', 'TRS', 'MES', 'BME', 'NO3', 'IOD', 'MPD', 'PGE', 'PG4', 'FMT',
    'ACY', 'CIT', 'IMD', 'NH4', 'BR', 'MN', 'NI', 'CU', 'FE', 'CD', 'CO', 'SR',
    'CS', 'LI', 'OXY', 'AZI', 'SCN', 'EPE', 'BTB', 'P6G', '1PE', '2PE', 'SIN',
    'UNL', 'UNX', 'DMSO',
}
CHAIN_IDS = "BCDEFGHIJKLMNOPQRSTUVWXYZ"


def load():
    rows = {r["id"]: r for r in json.load(open(ENTRIES))}
    seqs = json.load(open(SEQUENCES))
    bench = json.load(open(BENCHMARK))
    smiles = json.load(open(os.path.join(CCD, "smiles.json")))
    seqmap = json.load(open(os.path.join(SEQ_DIR, "benchmark_map.json")))
    original_chains = {"1H1M": "B", "6F71": "C", "6QCJ": "B", "7E49": "B"}
    val = {}
    for v in json.load(open(LIGAND_VALIDATION)):
        k = v["entry"]
        if k in original_chains and v["chain"] != original_chains[k]:
            continue
        if v.get("rscc") is None:
            continue
        if k not in val or v["rscc"] > val[k]["rscc"]:
            val[k] = v
    return rows, seqs, bench, smiles, seqmap, val


def build_records(args):
    rows, seqs, bench, smiles, seqmap, val = load()
    recs, skipped = [], []

    for entry in sorted(bench):
        r = rows[entry]
        prot = [e for e in seqs[entry] if e["type"] == "Protein" and e["seq"]]
        if len(prot) != 1:
            skipped.append((entry, f"{len(prot)} protein entities"))
            continue
        p = prot[0]
        h = seqmap[entry][0]["hash"]
        msa = os.path.join(MSA, f"{h[:12]}.a3m")
        if not os.path.exists(msa):
            skipped.append((entry, "no MSA"))
            continue

        flav = sorted(set(r["flav_ligs"]))
        missing = [l for l in flav if l not in smiles]
        if missing:
            skipped.append((entry, f"no SMILES for {missing}"))
            continue

        cof = sorted({l for l in r["all_ligs"]
                      if l not in flav and l not in BUFFER}) if args.cofactors else []
        cof_present = sorted({l for l in r["all_ligs"]
                              if l not in set(r["flav_ligs"]) and l not in BUFFER})

        ligands = [dict(comp=l, smiles=smiles[l]["smiles"], role="flavonoid")
                   for l in flav]
        for l in cof:
            if l in smiles:
                ligands.append(dict(comp=l, smiles=smiles[l]["smiles"], role="cofactor"))

        v = val[entry]
        rec = dict(
            entry=entry, date=r["date"], resolution=r["res"],
            uniprot=p["uniprot"],
            protein=next((q["desc"] for q in r["proteins"] if q.get("desc")), None),
            seq_hash=h[:12], seq_len=len(p["seq"]), sequence=p["seq"], msa=msa,
            n_flavonoid=len(flav),
            ligand_ccd=";".join(flav),
            ligand_smiles=";".join(smiles[l]["smiles"] for l in flav),
            ligand_name=";".join(" ".join(smiles[l]["name"].split()) for l in flav),
            best_chain=v.get("chain"), best_seq_id=v.get("seq"),
            best_comp=v.get("comp"), ligand_rscc=v.get("rscc"),
            ligand_occupancy=v.get("occ"),
            cofactors_in_crystal=";".join(cof_present),
            cofactors_included=";".join(cof),
            ligands=ligands,
        )
        for key, cut in CUTOFFS.items():
            rec[key] = "held_out" if r["date"] > cut else "in_training"
        recs.append(rec)

    return recs, skipped


def write_boltz(rec, path):
    lines = ["version: 1", "sequences:",
             "  - protein:", "      id: A",
             f"      sequence: {rec['sequence']}",
             f"      msa: {rec['msa']}"]
    for i, lig in enumerate(rec["ligands"]):
        lines += ["  - ligand:", f"      id: {CHAIN_IDS[i]}",
                  f"      smiles: '{lig['smiles']}'"]
    open(path, "w").write("\n".join(lines) + "\n")


def write_chai(rec, path):
    out = [f">protein|name={rec['seq_hash']}", rec["sequence"]]
    for i, lig in enumerate(rec["ligands"]):
        out += [f">ligand|name={lig['comp']}_{CHAIN_IDS[i]}", lig["smiles"]]
    open(path, "w").write("\n".join(out) + "\n")


def protenix_record(rec):
    seqs = [{"proteinChain": {"sequence": rec["sequence"], "count": 1,
                              "unpairedMsaPath": rec["msa"]}}]
    for lig in rec["ligands"]:
        seqs.append({"ligand": {"ligand": lig["smiles"], "count": 1}})
    return {"name": rec["entry"], "sequences": seqs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cofactors", action="store_true",
                    help="include non-flavonoid cofactors (default: omit)")
    ap.add_argument("--out", default=INPUTS)
    args = ap.parse_args()

    recs, skipped = build_records(args)
    if skipped:
        raise SystemExit(f"Missing inputs for {len(skipped)} complexes: {skipped[:5]}")
    for d in ("boltz", "chai", "protenix"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)

    for rec in recs:
        e = rec["entry"]
        write_boltz(rec, os.path.join(args.out, "boltz", f"{e}.yaml"))
        write_chai(rec, os.path.join(args.out, "chai", f"{e}.fasta"))
        json.dump([protenix_record(rec)],
                  open(os.path.join(args.out, "protenix", f"{e}.json"), "w"), indent=1)
    json.dump([protenix_record(r) for r in recs],
              open(os.path.join(args.out, "protenix", "_all.json"), "w"), indent=1)

    cols = [k for k in recs[0] if k not in ("ligands", "sequence")]
    with open(os.path.join(args.out, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in recs:
            w.writerow(r)
    json.dump(recs, open(os.path.join(args.out, "manifest.json"), "w"), indent=1)

    print(f"built inputs for {len(recs)} complexes  (cofactors: "
          f"{'included' if args.cofactors else 'omitted'})")
    nlig = sum(len(r["ligands"]) for r in recs)
    print(f"  ligand entities written: {nlig}")
    print(f"  complexes whose crystal has a cofactor we omitted: "
          f"{sum(1 for r in recs if r['cofactors_in_crystal'] and not r['cofactors_included'])}")
    for key in CUTOFFS:
        n = sum(1 for r in recs if r[key] == "held_out")
        print(f"  {key}: {n} held out / {len(recs)}")
    print(f"\nwrote {args.out}/{{boltz,chai,protenix}}/ + manifest.csv/.json")


if __name__ == "__main__":
    main()

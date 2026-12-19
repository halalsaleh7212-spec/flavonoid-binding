"""Fetch canonical SMILES for every flavonoid ligand in the benchmark set."""
import json, os, sys, time, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import ENTRIES, BENCHMARK, CCD

OUT = os.path.join(CCD, "smiles.json")

OVERRIDES = {
    "A1JC8": r"c1cc(cc(c1)C(F)(F)F)C(=O)/C=C/c2ccc3c(c2)OCO3",
}


def parseable(smiles):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return Chem.MolFromSmiles(smiles) is not None


def get(url, tries=4):
    for a in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as f:
                return json.loads(f.read())
        except Exception:
            if a == tries - 1:
                raise
            time.sleep(2 * (a + 1))


def main():
    rows = {r["id"]: r for r in json.load(open(ENTRIES))}
    bench = json.load(open(BENCHMARK))
    ligs = sorted({l for k in bench for l in rows[k]["flav_ligs"]})

    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    print(f"{len(ligs)} ligands; {len(ligs) - len(set(ligs) & set(out))} to fetch")

    for i, lig in enumerate(ligs, 1):
        if lig in out:
            continue
        d = get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{lig}")
        desc = d.get("pdbx_chem_comp_descriptor", [])
        cands = []
        for want in ("SMILES_CANONICAL", "SMILES"):
            same = [x for x in desc if x.get("type") == want]
            cands += [c for c in same if "OpenEye" in (c.get("program") or "")]
            cands += [c for c in same if "OpenEye" not in (c.get("program") or "")]

        pick = next((c for c in cands if parseable(c["descriptor"])), None)
        if pick:
            smiles, kind, prog = pick["descriptor"], pick["type"], pick.get("program")
            if pick is not cands[0]:
                print(f"  {lig}: fell back to {kind}/{prog}, "
                      f"{cands.index(pick)} earlier descriptor(s) unparseable")
        elif lig in OVERRIDES:
            smiles, kind, prog = OVERRIDES[lig], "SMILES_CANONICAL", "OVERRIDES (see source)"
            print(f"  {lig}: all {len(cands)} CCD descriptors unparseable, using override")
        else:
            print(f"  {lig}: NO USABLE SMILES ({len(cands)} candidates, none parse)")
            continue
        out[lig] = dict(smiles=smiles,
                        type=kind,
                        program=prog,
                        name=d["chem_comp"]["name"],
                        formula=d["chem_comp"].get("formula"),
                        weight=d["chem_comp"].get("formula_weight"))
        if i % 20 == 0:
            print(f"  {i}/{len(ligs)}", flush=True)
        time.sleep(0.1)

    json.dump(out, open(OUT, "w"), indent=1)
    missing = [l for l in ligs if l not in out]
    print(f"\nwrote {OUT}: {len(out)} ligands")
    if missing:
        print(f"MISSING SMILES: {missing}")
    broken = [l for l, v in out.items() if not parseable(v["smiles"])]
    print(f"  RDKit-parseable: {len(out) - len(broken)}/{len(out)}")
    if broken:
        print(f"UNPARSEABLE SMILES (add to OVERRIDES): {broken}")
    for l in ligs[:5]:
        if l in out:
            print(f"  {l}: {out[l]['smiles'][:70]}")


if __name__ == "__main__":
    main()

"""Flavonoid substructure filter and naming, as applied to the raw BindingDB rows.

BindingDB was queried per protein (all ligands with a measured affinity <= 100 uM). Each returned ligand was
(1) kept only if it contains a flavonoid core, and (2) named if it is one of the 15 natural flavonoids below.
The saved tables in data/retrieved/ are the output of this step.

    python scripts/flavonoid_filter.py        # re-derives the first-11 table from the saved raw rows and checks it

Raw rows were only kept for the first 11 proteins (data/retrieved/bindingdb_raw_rows_first11.csv.gz);
for the other 26 proteins only the filtered table was saved, so only the first 11 can be re-derived here.
Needs RDKit.
"""
import sys, pathlib
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from common import RET

# 15 natural flavonoids (non-stereo SMILES; identity is checked by canonical SMILES without stereochemistry)
NATURAL_FLAVONOIDS = {
    "quercetin": "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
    "luteolin": "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
    "morin": "O=c1c(O)c(-c2ccc(O)cc2O)oc2cc(O)cc(O)c12",
    "myricetin": "O=c1c(O)c(-c2cc(O)c(O)c(O)c2)oc2cc(O)cc(O)c12",
    "baicalein": "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12",
    "liquiritigenin": "O=C1CC(c2ccc(O)cc2)Oc2cc(O)ccc21",
    "kaempferol": "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
    "rhamnetin": "COc1cc(O)c2c(c1)oc(-c1ccc(O)c(O)c1)c(O)c2=O",
    "apigenin": "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
    "naringenin": "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21",
    "fisetin": "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)ccc12",
    "genistein": "O=c1c(-c2ccc(O)cc2)coc2cc(O)cc(O)c12",
    "daidzein": "O=c1c(-c2ccc(O)cc2)coc2cc(O)ccc12",
    "isoliquiritigenin": "O=C(C=Cc1ccc(O)cc1)c1ccc(O)cc1O",
    "catechin": "Oc1cc(O)c2c(c1)OC(c1ccc(O)c(O)c1)C(O)C2",
}

# flavonoid-core substructures, tried in this order; the first that matches names the core
CORE_SMARTS = {
    "flavone/flavonol/flavanone": "O=[#6]1~[#6]~[#6](~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2)~[#8]~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2~1",
    "isoflavone": "O=[#6]1~[#6](~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2)~[#6]~[#8]~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2~1",
    "chalcone": "O=[#6](~c1ccccc1)~[#6;!R]~[#6;!R]~c1ccccc1",
    "flavan(-3-ol)": "[#6]1(~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2)~[#8]~[#6]2~[#6]~[#6]~[#6]~[#6]~[#6]~2~[#6]~[#6]~1",
}
_PATS = {k: Chem.MolFromSmarts(v) for k, v in CORE_SMARTS.items()}


def canonical(smiles):
    m = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(m, isomericSmiles=False)


_NAME_OF = {canonical(s): n for n, s in NATURAL_FLAVONOIDS.items()}


def core_of(mol):
    return next((k for k, p in _PATS.items() if mol.HasSubstructMatch(p)), None)


def parse_affinity(a):
    """BindingDB gives strings such as '1600', '>100000' or '<10'. Return (qualifier, value in nM or None)."""
    a, q = str(a).strip(), ""
    if a[:1] in "<>":
        q, a = a[0], a[1:]
    try:
        return q, float(a)
    except ValueError:
        return q, None


def filter_rows(raw):
    """raw: columns target, target_name, monomer_id, smiles, affinity_type, affinity, pmid, doi."""
    out = []
    for r in raw.itertuples():
        m = Chem.MolFromSmiles(r.smiles) if isinstance(r.smiles, str) else None
        if m is None:
            continue
        core = core_of(m)
        if core is None:
            continue
        q, v = parse_affinity(r.affinity)
        out.append({"target": r.target, "target_name": r.target_name, "core": core,
                    "named": _NAME_OF.get(Chem.MolToSmiles(m, isomericSmiles=False), ""),
                    "monomer_id": r.monomer_id, "smiles": r.smiles, "type": r.affinity_type,
                    "bound": q, "affinity_nM": v, "pmid": r.pmid, "doi": r.doi})
    return pd.DataFrame(out)


def main():
    raw = pd.read_csv(RET / "bindingdb_raw_rows_first11.csv.gz")
    new = filter_rows(raw)
    old = pd.read_csv(RET / "bindingdb_flavonoid_ligands_by_target.csv")
    key = ["target", "monomer_id", "type", "affinity_nM", "named", "core"]

    def norm(df):
        return df[key].assign(named=lambda x: x.named.fillna("")).astype(str).sort_values(key).reset_index(drop=True)

    same = norm(new).equals(norm(old))
    print(f"raw rows: {len(raw)} | flavonoid-core rows re-derived: {len(new)} | saved table: {len(old)} | identical: {same}")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()

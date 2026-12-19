"""Build the flavonoid protein-ligand complex set from the PDB."""
import json, os, time, urllib.request

from paths import COMPONENTS, ENTRIES, RAW, ensure_dirs
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"

CORES = {
    "flavone_flavonol": "O=c1cc(-c2ccccc2)oc2ccccc12",
    "isoflavone":       "O=c1c(-c2ccccc2)coc2ccccc12",
    "flavanone":        "O=C1CC(c2ccccc2)Oc2ccccc21",
    "chalcone":         "O=C(/C=C/c1ccccc1)c1ccccc1",
    "flavan3ol":        "OC1Cc2ccccc2OC1c1ccccc1",
}


def post(url, payload, tries=5):
    for a in range(tries):
        try:
            req = urllib.request.Request(
                url, data=json.dumps(payload).encode(),
                headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as f:
                body = f.read()
            return json.loads(body) if body else {}
        except Exception:
            if a == tries - 1:
                raise
            time.sleep(2 * (a + 1))


def chem_comps():
    out = {}
    for label, smi in CORES.items():
        q = {"query": {"type": "terminal", "service": "chemical", "parameters": {
                "value": smi, "type": "descriptor", "descriptor_type": "SMILES",
                "match_type": "sub-struct-graph-relaxed"}},
             "return_type": "mol_definition",
             "request_options": {"return_all_hits": True}}
        ids = [x["identifier"] for x in post(SEARCH, q).get("result_set", [])]
        out[label] = ids
        print(f"  {label}: {len(ids)} comps", flush=True)
        time.sleep(0.3)
    return out


def entries_for(comp_ids):
    q = {"query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
            "operator": "in", "value": comp_ids}},
         "return_type": "entry",
         "request_options": {"return_all_hits": True}}
    return [x["identifier"] for x in post(SEARCH, q).get("result_set", [])]


GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 rcsb_entry_info{resolution_combined experimental_method}
 rcsb_accession_info{initial_release_date}
 rcsb_binding_affinity{comp_id type value unit provenance_code}
 rcsb_primary_citation{pdbx_database_id_DOI title journal_abbrev year}
 polymer_entities{rcsb_polymer_entity{pdbx_description}
   entity_poly{rcsb_sample_sequence_length}
   rcsb_entity_source_organism{scientific_name}
   rcsb_polymer_entity_container_identifiers{uniprot_ids}}
 nonpolymer_entities{nonpolymer_comp{chem_comp{id name formula}}}}}"""


def fetch(entry_ids):
    out = []
    for i in range(0, len(entry_ids), 50):
        d = post(GRAPHQL, {"query": GQL, "variables": {"ids": entry_ids[i:i + 50]}})
        out += d["data"]["entries"]
        print(f"  fetched {len(out)}/{len(entry_ids)}", flush=True)
    return out


def flatten(raw, flav):
    rows = []
    for e in raw:
        ligs = [n["nonpolymer_comp"]["chem_comp"]["id"]
                for n in (e["nonpolymer_entities"] or [])]
        rows.append(dict(
            id=e["rcsb_id"],
            res=(e["rcsb_entry_info"]["resolution_combined"] or [None])[0],
            method=e["rcsb_entry_info"]["experimental_method"],
            date=e["rcsb_accession_info"]["initial_release_date"][:10],
            flav_ligs=[l for l in ligs if l in flav],
            all_ligs=ligs,
            affinities=[a for a in (e.get("rcsb_binding_affinity") or [])
                        if a["comp_id"] in flav],
            proteins=[{"desc": p["rcsb_polymer_entity"]["pdbx_description"],
                       "uniprot": (p["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [None])[0],
                       "organism": (p["rcsb_entity_source_organism"] or [{}])[0].get("scientific_name"),
                       "length": (p.get("entity_poly") or {}).get("rcsb_sample_sequence_length")}
                      for p in (e["polymer_entities"] or [])],
            citation=e.get("rcsb_primary_citation") or {}))
    return rows


def main():
    ensure_dirs()
    print("1. substructure search")
    comps = chem_comps()
    flav = sorted({c for v in comps.values() for c in v})
    print(f"   -> {len(flav)} unique flavonoid chem comps")

    print("2. entries")
    ids = entries_for(flav)
    print(f"   -> {len(ids)} entries")

    print("3. metadata")
    raw = fetch(ids)

    rows = [row for row in flatten(raw, set(flav)) if row["date"] <= "2026-10-02"]
    json.dump({"cores": comps, "comps": flav}, open(COMPONENTS, "w"), indent=1)
    json.dump(rows, open(ENTRIES, "w"), indent=1)
    print(f"wrote {ENTRIES} ({len(rows)} rows)")


if __name__ == "__main__":
    main()

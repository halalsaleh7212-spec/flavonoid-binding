"""Fetch the top-50 disease associations (with per-data-type scores) for a list of Ensembl gene ids from the
Open Targets Platform GraphQL API, and flag cancer-related diseases.

    python scripts/00_fetch_open_targets.py ENSG00000196730 ENSG00000140009 > ot_check.csv

STATUS: tested (the API was reachable when this was written). The frozen tables in data/retrieved/ were fetched on
2026-12-06 and 2026-12-07 through the same API; scores can drift between Open Targets releases, so a re-fetch
can differ slightly from the frozen tables. The frozen tables are what the reported results use.
Output columns match data/retrieved/remaining_opentargets_top50.csv (+ ensembl, disease_id).
"""
import csv, json, re, sys, urllib.request

URL = "https://api.platform.opentargets.org/api/v4/graphql"
QUERY = ("query($id:String!){ meta{ dataVersion{ year month iteration } } target(ensemblId:$id){ approvedSymbol "
         "associatedDiseases(page:{index:0,size:50}){ rows{ score disease{ id name therapeuticAreas{ name } } "
         "datatypeScores{ id score } } } } }")
CANCER = re.compile(r"cancer|neoplasm|tumou?r|carcinoma|leuk(a)?emia|lymphoma|melanoma|sarcoma|glioma|myeloma", re.I)
NONLIT = ["genetic_association", "somatic_mutation", "clinical", "genetic_literature", "affected_pathway"]


def graphql(ensembl_id):
    body = json.dumps({"query": QUERY, "variables": {"id": ensembl_id}}).encode()
    req = urllib.request.Request(URL, data=body, headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())["data"]


def main(ids):
    w = csv.writer(sys.stdout)
    w.writerow(["target", "ensembl", "disease_id", "disease", "score", "areas", "cancer_related", "nonlit"])
    for eid in ids:
        data = graphql(eid)
        t = data["target"]
        v = data["meta"]["dataVersion"]
        print(f"# {t['approvedSymbol']}  Open Targets {v['year']}.{v['month']} (iteration {v['iteration']})", file=sys.stderr)
        for r in t["associatedDiseases"]["rows"]:
            areas = [a["name"] for a in r["disease"]["therapeuticAreas"]]
            dt = {x["id"]: x["score"] for x in r["datatypeScores"]}
            w.writerow([t["approvedSymbol"], eid, r["disease"]["id"], r["disease"]["name"], r["score"], "; ".join(areas),
                        bool(CANCER.search(r["disease"]["name"]) or any(CANCER.search(a) for a in areas)),
                        max([dt.get(k, 0) for k in NONLIT])])


if __name__ == "__main__":
    main(sys.argv[1:])

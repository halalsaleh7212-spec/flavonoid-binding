"""Entry-level (whole-structure) validation metrics for the monomer set."""
import json, os, statistics, time, urllib.request

from paths import MONOMER, ENTRY_VALIDATION
ids = json.load(open(MONOMER))

GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 rcsb_entry_info{resolution_combined}
 pdbx_vrpt_summary_geometry{clashscore percent_ramachandran_outliers percent_rotamer_outliers
   bonds_RMSZ angles_RMSZ}
 pdbx_vrpt_summary_diffraction{DCC_Rfree EDS_R percent_RSRZ_outliers data_completeness
   I_over_sigma Fo_Fc_correlation}}}"""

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

out = {}
for i in range(0, len(ids), 50):
    d = post({"query": GQL, "variables": {"ids": ids[i:i + 50]}})
    for e in d["data"]["entries"]:
        g = (e.get("pdbx_vrpt_summary_geometry") or [{}])
        g = g[0] if isinstance(g, list) and g else {}
        x = (e.get("pdbx_vrpt_summary_diffraction") or [{}])
        x = x[0] if isinstance(x, list) and x else {}
        out[e["rcsb_id"]] = dict(
            res=(e["rcsb_entry_info"]["resolution_combined"] or [None])[0],
            clashscore=g.get("clashscore"),
            rama_out=g.get("percent_ramachandran_outliers"),
            rota_out=g.get("percent_rotamer_outliers"),
            rfree=x.get("DCC_Rfree"), eds_r=x.get("EDS_R"),
            rsrz_out=x.get("percent_RSRZ_outliers"),
            completeness=x.get("data_completeness"))
    print(f"  {len(out)}/{len(ids)}", flush=True)
json.dump(out, open(ENTRY_VALIDATION, "w"), indent=1)

def summarise(key, label, worse_is_high=True):
    v = sorted(x[key] for x in out.values() if x.get(key) is not None)
    if not v:
        print(f"  {label}: no data"); return
    print(f"  {label:26s} n={len(v):3d}  median {statistics.median(v):6.2f}  "
          f"p90 {v[int(.9*len(v))]:6.2f}  max {v[-1]:6.2f}")

print(f"\nentry-level validation, {len(out)} monomeric complexes")
for k, l in [("rfree", "R-free"), ("clashscore", "clashscore"),
             ("rsrz_out", "% RSRZ outliers (poly)"), ("rama_out", "% Ramachandran outliers"),
             ("rota_out", "% rotamer outliers"), ("completeness", "data completeness %")]:
    summarise(k, l)

bad = [k for k, v in out.items()
       if (v.get("rfree") or 0) > 0.30 or (v.get("clashscore") or 0) > 20
       or (v.get("rsrz_out") or 0) > 10]
print(f"\nentries failing Rfree>0.30 or clashscore>20 or RSRZ-outliers>10%: {len(bad)}")
for k in sorted(bad)[:12]:
    v = out[k]
    print(f"  {k}  res={v['res']}  Rfree={v['rfree']}  clash={v['clashscore']}  RSRZ={v['rsrz_out']}")

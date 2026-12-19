"""Summarise per-pose predictions by model, release date and evidence tier."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
EVIDENCE = ROOT / "Hala_contributions_tables"
MODELS = {"boltz": "Boltz-2", "protenix": "Protenix", "chai": "Chai-1",
          "harmony-esmfold-known": "Harmony"}


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def by_entry(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["entry"]].append(row)
    return grouped


def hits(rows):
    return sum(row["status"] == "ok" and float(row["rmsd"]) < 2 for row in rows)


def rate(rows):
    return f"{hits(rows)}/{len(rows)} ({hits(rows)/len(rows):.1%})" if rows else "n/a"


def report_priority_targets(entries, proteins):
    """Reconstruct Table 2 from the two curation batches and the ChEMBL cross-check."""
    profiles = {r["uniprot"]: r for filename in ("biological_track_target_prioritisation.csv",
                                                 "remaining_26_human_target_profile.csv")
                for r in read(EVIDENCE / filename)}
    chembl = {r["uniprot"]: r["chembl_best_flavonoid"]
              for r in read(EVIDENCE / "tier_table_37_with_chembl.csv")}
    counts = Counter(r["uniprot"] for r in entries)
    priority = [r for r in proteins if r["tier_final"] == "A"]
    print("Tier A protein, qualifying association, flavonoid measurement, complex count")
    for row in sorted(priority, key=lambda r: (-float(r["ot_num"]), r["target"])):
        accession = row["uniprot"]
        p = profiles[accession]
        association = p.get("OT_best_cancer_assoc_nonliterature") or p["OT_best_cancer_nonlit"]
        activity = chembl[accession] or p.get("bindingdb_best_natural_flavonoid") or p["best_natural_flavonoid"]
        print(row["target"], association, activity, counts[accession], sep=" | ")


def load_tiers(metadata):
    if not EVIDENCE.exists():
        return {}
    proteins = read(EVIDENCE / "tier_table_37_with_kegg.csv")
    report_priority_targets(metadata.values(), proteins)
    tiers = {r["uniprot"]: r["tier_final"] for r in proteins}
    print("Human protein tiers", dict(Counter(tiers.values())))
    species = read(EVIDENCE / "protein_species_check.csv")
    assert set(tiers) == {r["acc"] for r in species if r["human"] == "True"}
    print("KEGG cancer / no pathway", sum(r["any_cancer_core"] == "True" for r in read(EVIDENCE / "kegg_pathways_37.csv")),
          sum(r["n_kegg"] == "0" for r in read(EVIDENCE / "kegg_pathways_37.csv")))
    print("ChEMBL reclassifications", [r["target"] for r in read(EVIDENCE / "tier_table_37_with_chembl.csv")
                                       if r["tier_final"] != r["tier_bindingdb_only"]])
    return tiers


def benchmark():
    metadata = {r["entry"]: r for r in read(ROOT / "data/inputs/manifest.csv")}
    tiers = load_tiers(metadata)
    for row in metadata.values():
        row["tier"] = tiers.get(row["uniprot"], "untiered")
        row["early"] = row["date"] <= "2021-09-30"
    raw = read(RESULTS / "rmsd.csv") + read(RESULTS / "harmony-esmfold-known/baseline/rmsd.csv")
    oracle = []
    chart = {}
    for model, name in MODELS.items():
        groups = by_entry(r for r in raw if r["model"] == model)
        if groups.keys() != metadata.keys():
            raise ValueError(f"{name}: unexpected or missing entries {groups.keys() ^ metadata.keys()}")
        excluded = Counter()
        single, best = [], []
        for entry, group in groups.items():
            valid = [r for r in group if r["status"] == "ok"]
            pose = min(valid, key=lambda r: float(r["rmsd"]), default={})
            ref = metadata[entry]
            oracle.append([entry, ref["uniprot"], ref["best_comp"], name, pose.get("rmsd"),
                           pose.get("lddt_pli"), pose.get("fnat"), ref["cutoff_2021_09_30"],
                           pose.get("status", group[0]["status"])])
            if not valid:
                excluded[group[0]["status"].split(":")[0]] += 1
                continue
            best.append(pose)
            if model == "chai":
                single.append(min(valid, key=lambda r: r["sample"]))
            elif name == "Harmony":
                single.append(next(r for r in group if r["rank"] == "1"))
            else:
                single.append(next(r for r in group if r["sample"].endswith("_0.cif")))
        print(name, "single", rate(single), "oracle", rate(best), "all targets", hits(best), "/", len(metadata))
        print("  Unscorable complexes", dict(excluded))
        print("Oracle medians RMSD, lDDT-PLI, fnat",
              [round(median(float(r[k]) for r in best), digits)
               for k, digits in [("rmsd", 2), ("lddt_pli", 3), ("fnat", 3)]])
        chart[name] = []
        for early in (True, False):
            subset = [r for r in best if metadata[r["entry"]]["early"] == early]
            chart[name].append((hits(subset), len(subset)))
            print("  Early" if early else "  Late", rate(subset))
        if not tiers:
            continue
        for tier in ("A", "B", "C", "untiered"):
            subset = [r for r in best if metadata[r["entry"]]["tier"] == tier]
            early = [r for r in subset if metadata[r["entry"]]["early"]]
            print(" ", tier, rate(subset), "early", rate(early))
        print("  A excluding DAPK1", rate([r for r in best if metadata[r["entry"]]["tier"] == "A"
                                           and metadata[r["entry"]]["uniprot"] != "P53355"]))
    with (RESULTS / "flavonoid_per_complex_oracle.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["pdb_id", "uniprot", "ligand_ccd", "model", "ligand_rmsd_A",
                         "lddt_pli", "fnat", "split_2021_09_30", "score_status"])
        writer.writerows(oracle)
    return chart


def plot_split(chart, path):
    import matplotlib.pyplot as plt
    fig, panels = plt.subplots(1, 2, figsize=(7.2, 1.74), sharey=True)
    fig.subplots_adjust(left=.145, right=.985, top=.79, bottom=.05, wspace=.095)
    periods = [("Through 30 September 2021", "#526574"), ("After 30 September 2021", "#914c38")]
    for column, (ax, (title, color)) in enumerate(zip(panels, periods)):
        ax.set_title(title, loc="left", fontsize=10.2, fontfamily="serif", color="#211f1d", pad=5)
        for row, pair in enumerate(chart.values()):
            k, n = pair[column]
            percent = 100 * k / n
            ax.barh(row, percent, height=.43, color=color)
            ax.text(percent + 2.4, row, f"{percent:.1f}%  ({k}/{n})", va="center",
                    fontsize=8.85, fontfamily="serif", color="#211f1d")
        ax.set(xlim=(0, 121), ylim=(len(chart) - .5, -.5), xticks=[])
        ax.set_yticks(range(len(chart)), chart.keys(), fontfamily="serif", fontsize=10)
        ax.tick_params(length=0, pad=7)
        ax.spines[:].set_visible(False)
        ax.axvline(0, color="#a19b91", lw=.8)
    fig.savefig(path, dpi=350)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="Optional output PNG for the release-date figure")
    args = parser.parse_args()
    split = benchmark()
    if args.plot:
        plot_split(split, args.plot)

"""Split the benchmark complexes across SLURM tasks."""
import argparse, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA

INPUTS = os.path.join(DATA, "inputs")


def entries(rank, world):
    man = json.load(open(os.path.join(INPUTS, "manifest.json")))
    ids = sorted(r["entry"] for r in man)
    return [e for i, e in enumerate(ids) if i % world == rank]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["list", "boltz", "protenix", "count"])
    ap.add_argument("--rank", type=int, default=0)
    ap.add_argument("--world", type=int, default=1)
    ap.add_argument("--out")
    args = ap.parse_args()

    ids = entries(args.rank, args.world)

    if args.mode == "count":
        print(len(ids))

    elif args.mode == "list":
        print("\n".join(ids))

    elif args.mode == "boltz":
        os.makedirs(args.out, exist_ok=True)
        for e in ids:
            src = os.path.join(INPUTS, "boltz", f"{e}.yaml")
            dst = os.path.join(args.out, f"{e}.yaml")
            if not os.path.lexists(dst):
                os.symlink(src, dst)
        print(f"{len(ids)} yaml symlinks -> {args.out}")

    elif args.mode == "protenix":
        allj = json.load(open(os.path.join(INPUTS, "protenix", "_all.json")))
        keep = [j for j in allj if j["name"] in set(ids)]
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        json.dump(keep, open(args.out, "w"), indent=1)
        print(f"{len(keep)} jobs -> {args.out}")


if __name__ == "__main__":
    main()

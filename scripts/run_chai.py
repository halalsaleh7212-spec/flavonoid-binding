"""Run Chai-1 over this task's shard of the benchmark."""
import argparse, os, shutil, sys, time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
from shard import entries

INPUTS = os.path.join(DATA, "inputs")
PQT = Path(os.path.join(DATA, "msa_pqt"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", type=int, default=0)
    ap.add_argument("--world", type=int, default=1)
    ap.add_argument("--out", required=True)
    ap.add_argument("--diffn-samples", type=int, default=5)
    ap.add_argument("--trunk-samples", type=int, default=5)
    ap.add_argument("--trunk-recycles", type=int, default=3)
    ap.add_argument("--diffn-timesteps", type=int, default=200)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--only", help="comma-separated entry IDs; ignores --rank/--world")
    args = ap.parse_args()

    from chai_lab.chai1 import run_inference

    ids = ([e.strip() for e in args.only.split(",") if e.strip()] if args.only
           else entries(args.rank, args.world))
    print(f"[rank {args.rank}/{args.world}] {len(ids)} complexes, device={args.device}",
          flush=True)

    done = skipped = failed = 0
    for i, e in enumerate(ids, 1):
        outdir = Path(args.out) / e
        if outdir.exists() and any(outdir.glob("*.cif")):
            skipped += 1
            continue
        if outdir.exists():
            shutil.rmtree(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        outdir.rmdir()

        fasta = Path(INPUTS) / "chai" / f"{e}.fasta"
        t0 = time.time()
        try:
            run_inference(
                fasta_file=fasta,
                output_dir=outdir,
                msa_directory=PQT,
                use_esm_embeddings=True,
                use_msa_server=False,
                num_trunk_recycles=args.trunk_recycles,
                num_diffn_timesteps=args.diffn_timesteps,
                num_diffn_samples=args.diffn_samples,
                num_trunk_samples=args.trunk_samples,
                seed=args.seed,
                device=args.device,
            )
            n = len(list(outdir.glob("*.cif")))
            print(f"[rank {args.rank}] [{i}/{len(ids)}] {e}  {n} cif  "
                  f"{time.time()-t0:.0f}s", flush=True)
            done += 1
        except Exception as exc:
            print(f"[rank {args.rank}] [{i}/{len(ids)}] {e}  FAILED  "
                  f"{type(exc).__name__}: {exc}", flush=True)
            failed += 1

    print(f"[rank {args.rank}] done={done} skipped={skipped} failed={failed}",
          flush=True)


if __name__ == "__main__":
    main()

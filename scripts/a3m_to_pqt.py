"""Convert the a3m alignments into Chai-1's .aligned.pqt format."""
import hashlib, os, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MSA, DATA

OUT = os.path.join(DATA, "msa_pqt")

try:
    from chai_lab.data.parsing.msas.aligned_pqt import (
        merge_a3m_in_directory, expected_basename)
except ImportError as e:
    sys.exit(f"chai_lab not importable ({e}).\n"
             "Activate the chai venv first:\n"
             "  source $HOME/venvs/chai/bin/activate")


def split_blocks(path):
    """Return (uniref_block, env_block) from a .orig file."""
    raw = open(path, "rb").read()
    blocks = [b.decode("utf-8", errors="replace").strip("\n")
              for b in raw.split(b"\x00")]
    blocks = [b for b in blocks if b.strip()]
    if len(blocks) != 2:
        return None
    env, uniref = blocks
    return uniref, env


def main():
    os.makedirs(OUT, exist_ok=True)
    origs = sorted(f for f in os.listdir(MSA) if f.endswith(".a3m.orig"))
    if not origs:
        sys.exit(f"no .a3m.orig files in {MSA} -- run scripts/fix_msa.py first")
    print(f"{len(origs)} alignments -> {OUT}")

    done = skipped = failed = 0
    for i, fn in enumerate(origs, 1):
        src = os.path.join(MSA, fn)
        blocks = split_blocks(src)
        if blocks is None:
            print(f"  {fn}: unexpected block count, skipping")
            failed += 1
            continue
        uniref, env = blocks

        qseq = next(l for l in uniref.split("\n")
                    if l and not l.startswith(">")).replace("-", "").upper()
        target = os.path.join(OUT, expected_basename(qseq))
        if os.path.exists(target):
            skipped += 1
            continue

        with tempfile.TemporaryDirectory() as tmp:
            open(os.path.join(tmp, "uniref90.a3m"), "w").write(uniref + "\n")
            open(os.path.join(tmp, "bfd_uniclust.a3m"), "w").write(env + "\n")
            try:
                merge_a3m_in_directory(tmp, output_directory=OUT)
                done += 1
            except Exception as exc:
                failed += 1
                print(f"  {fn}: {type(exc).__name__}: {exc}")
        if i % 25 == 0:
            print(f"  {i}/{len(origs)}", flush=True)

    have = [f for f in os.listdir(OUT) if f.endswith(".aligned.pqt")]
    print(f"\nconverted={done} skipped={skipped} failed={failed}")
    print(f"{len(have)} .aligned.pqt in {OUT}")

    if have:
        import pandas as pd
        df = pd.read_parquet(os.path.join(OUT, sorted(have)[0]))
        print(f"\nsample {sorted(have)[0][:20]}...: {df.shape[0]} rows, "
              f"columns={list(df.columns)}")
        if "source_database" in df.columns:
            print("source_database counts:")
            print(df["source_database"].value_counts().to_string())


if __name__ == "__main__":
    main()

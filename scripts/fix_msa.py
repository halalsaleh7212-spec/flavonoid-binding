"""Normalise the a3m files produced by compute_msa.py."""
import os, shutil, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MSA


def fix(path):
    orig = path + ".orig"
    if not os.path.exists(orig):
        shutil.copy2(path, orig)
    raw = open(orig, "rb").read()

    blocks = [b.decode("utf-8", errors="replace").strip("\n")
              for b in raw.split(b"\x00")]
    blocks = [b for b in blocks if b.strip()]
    if len(blocks) == 2:
        env, uniref = blocks
        order = [uniref, env]
        swapped = True
    else:
        order = blocks
        swapped = False

    with open(path, "w") as fh:
        fh.write("\n".join(order).rstrip("\n") + "\n")
    return len(blocks), swapped, sum(b.count(">") for b in order)


def main():
    files = sorted(f for f in os.listdir(MSA) if f.endswith(".a3m"))
    print(f"{len(files)} a3m files in {MSA}")
    swapped = odd = 0
    for f in files:
        n, sw, _ = fix(os.path.join(MSA, f))
        swapped += sw
        if n != 2:
            odd += 1
            print(f"  {f}: {n} block(s), left unchanged")
    print(f"  swapped to UniRef-first : {swapped}")
    print(f"  unexpected block counts : {odd}")

    bad = [f for f in files
           if b"\x00" in open(os.path.join(MSA, f), "rb").read()]
    print(f"  files still containing NUL: {len(bad)}")

    import collections
    kind = collections.Counter()
    for f in files:
        txt = open(os.path.join(MSA, f)).read()
        nonq = [l for l in txt.split("\n")
                if l.startswith(">") and not l.startswith(">query")]
        if nonq:
            h = nonq[0][1:]
            kind["env-like (MGYP/SRR/ERR)" if h.startswith(("MGYP", "SRR", "ERR"))
                 else "uniprot-like"] += 1
    print(f"  first hit per file: {dict(kind)}")


if __name__ == "__main__":
    main()

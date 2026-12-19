"""Fetch the October 2026 benchmark and its reference structures from RCSB."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
from urllib.request import urlopen

from paths import BENCHMARK, ROOT, STRUCTURES, ensure_dirs

ID_DIGEST = "8512f51ef896b38ef32fd9fec4ed0cc17221bbf3ee1ad8a29e88b6ecee1f4ad1"


def run(name):
    subprocess.run([sys.executable, Path(ROOT) / "scripts" / f"{name}.py"], check=True)


def download(entry):
    path = Path(STRUCTURES) / f"{entry}.cif"
    header = f"data_{entry}".encode()
    if path.is_file() and path.stat().st_size > 1024:
        with path.open("rb") as handle:
            if handle.readline().strip().upper() == header.upper():
                return False
    for attempt in range(4):
        try:
            with urlopen(f"https://files.rcsb.org/download/{entry}.cif", timeout=120) as response:
                raw = response.read()
            if raw.split(b"\n", 1)[0].strip().upper() != header.upper() or b"_atom_site." not in raw:
                raise ValueError(f"Invalid RCSB response for {entry}")
            temp = path.with_suffix(".part")
            temp.write_bytes(raw)
            temp.replace(path)
            return True
        except (OSError, ValueError):
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def main():
    ensure_dirs()
    if not Path(BENCHMARK).is_file():
        for step in ("build_dataset", "fetch_sequences", "ligand_validation"):
            run(step)
    entries = sorted(json.loads(Path(BENCHMARK).read_text()))
    if hashlib.sha256(" ".join(entries).encode()).hexdigest() != ID_DIGEST:
        sys.exit("RCSB membership changed. Extract CBIO7102_metadata.zip at the repository root and rerun.")
    run("make_fasta")
    run("fetch_ligand_smiles")
    fetched = 0
    for n, entry in enumerate(entries, 1):
        if download(entry):
            fetched += 1
            print(f"{n}/{len(entries)}  {entry}", flush=True)
    print(f"{len(entries)} structures ready ({fetched} downloaded)")


if __name__ == "__main__":
    main()

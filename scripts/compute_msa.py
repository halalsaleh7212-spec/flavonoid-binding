"""Generate MSAs for the benchmark sequences via the public ColabFold MMseqs2 API."""
import argparse, io, json, os, sys, tarfile, time, urllib.error, urllib.parse, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MSA, SEQ_DIR

HOST = "https://api.colabfold.com"
UA = "cbio-project/1.0 (academic benchmark; contact maintainer)"
POLL_SECONDS = 8
BETWEEN_JOBS = 3
MAX_WAIT = 60 * 45


def req(url, data=None):
    body = urllib.parse.urlencode(data).encode() if data else None
    r = urllib.request.Request(url, data=body, headers={"User-Agent": UA})
    with urllib.request.urlopen(r, timeout=120) as f:
        return f.read()


def submit(seq, mode):
    """Returns the ticket dict. Retries while the server is rate-limiting."""
    while True:
        raw = req(f"{HOST}/ticket/msa", {"q": f">query\n{seq}", "mode": mode})
        t = json.loads(raw)
        if t.get("status") == "RATELIMIT":
            print("    rate-limited, waiting 60s", flush=True)
            time.sleep(60)
            continue
        if t.get("status") == "MAINTENANCE":
            print("    server in maintenance, waiting 5 min", flush=True)
            time.sleep(300)
            continue
        return t


def wait(tid):
    t0 = time.time()
    while True:
        st = json.loads(req(f"{HOST}/ticket/{tid}")).get("status")
        if st == "COMPLETE":
            return True
        if st in ("ERROR", "UNKNOWN"):
            print(f"    ticket {tid} -> {st}", flush=True)
            return False
        if time.time() - t0 > MAX_WAIT:
            print(f"    ticket {tid} timed out after {MAX_WAIT}s", flush=True)
            return False
        time.sleep(POLL_SECONDS)


def download(tid):
    """Returns {member_name: text} for every .a3m in the result tarball."""
    blob = req(f"{HOST}/result/download/{tid}")
    out = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as tar:
        for m in tar.getmembers():
            if m.name.endswith(".a3m"):
                out[os.path.basename(m.name)] = tar.extractfile(m).read().decode(
                    "utf-8", errors="replace")
    return out


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif line:
            buf.append(line)
    if name:
        recs.append((name, "".join(buf)))
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", default=os.path.join(SEQ_DIR, "benchmark.fasta"))
    ap.add_argument("--out", default=MSA)
    ap.add_argument("--mode", default="env",
                    help="env = UniRef + environmental (ColabFold default); "
                         "'' = UniRef only")
    ap.add_argument("--limit", type=int, default=0, help="stop after N sequences")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    recs = read_fasta(args.fasta)
    todo = [(n, s) for n, s in recs
            if not os.path.exists(os.path.join(args.out, f"{n}.a3m"))]
    print(f"{len(recs)} sequences in {args.fasta}; {len(todo)} still to do", flush=True)
    if args.limit:
        todo = todo[:args.limit]
        print(f"limiting this run to {len(todo)}", flush=True)

    done = failed = 0
    for i, (name, seq) in enumerate(todo, 1):
        t0 = time.time()
        print(f"[{i}/{len(todo)}] {name}  len={len(seq)}", flush=True)
        try:
            ticket = submit(seq, args.mode)
            tid = ticket.get("id")
            if not tid:
                print(f"    no ticket id: {ticket}", flush=True)
                failed += 1
                continue
            if not wait(tid):
                failed += 1
                continue
            files = download(tid)
            if not files:
                print("    no .a3m in result tarball", flush=True)
                failed += 1
                continue
            merged = "".join(files[k] for k in sorted(files))
            with open(os.path.join(args.out, f"{name}.a3m"), "w") as fh:
                fh.write(merged)
            depth = merged.count(">")
            print(f"    ok  {list(files)}  depth={depth}  {time.time()-t0:.0f}s",
                  flush=True)
            done += 1
        except urllib.error.HTTPError as e:
            print(f"    HTTP {e.code}: {e.reason}", flush=True)
            failed += 1
            time.sleep(30)
        except Exception as e:
            print(f"    {type(e).__name__}: {e}", flush=True)
            failed += 1
            time.sleep(10)
        time.sleep(BETWEEN_JOBS)

    print(f"\ndone={done} failed={failed} "
          f"total a3m on disk={len([f for f in os.listdir(args.out) if f.endswith('.a3m')])}",
          flush=True)


if __name__ == "__main__":
    main()

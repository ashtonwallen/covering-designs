"""Run cover_sa over many (v,k,t) entries in parallel and log the outcome.

Usage: python sweep.py keys.txt coverdir rundir --workers 4 --secs 40 [--exe path]

keys.txt has one "C(v,k,t)" per line, in priority order. coverdir holds the
incumbent coverings (v_k_t.txt) from extract_covers.py. Results go to
rundir/results.jsonl, one line per entry, written as each entry finishes;
entries already there are skipped, so the sweep can be stopped and restarted.
Any covering smaller than the incumbent lands in rundir/found/.
On Windows the annealer runs at below-normal priority.
"""

import argparse
import json
import os
import re
import socket
import subprocess
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0)


def run_one(key, args, lock):
    v, k, t = map(int, key[2:-1].split(","))
    src = os.path.join(args.coverdir, f"{v}_{k}_{t}.txt")
    if not os.path.exists(src):
        return {"key": key, "status": "missing"}
    with open(src) as f:
        size = sum(1 for line in f if line.strip())
    found_dir = os.path.join(args.rundir, "found")
    os.makedirs(found_dir, exist_ok=True)
    prefix = os.path.join(found_dir, f"{v}_{k}_{t}")
    seed = zlib.crc32(f"{key}/{args.seed}".encode())
    cmd = [args.exe, str(v), str(k), str(t), src, prefix, str(args.secs), str(seed),
           str(args.t0), str(args.t1), str(args.cycle), "1"]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=args.secs * 3 + 120,
                           creationflags=FLAGS)
        out = p.stdout + p.stderr
    except subprocess.TimeoutExpired:
        out = "TIMEOUT"
    sizes = [int(m.group(1)) for m in re.finditer(r"FOUND \d+ \d+ \d+ size (\d+)", out)]
    m = re.search(r"best_unc (\d+) it (\d+)", out)
    rec = {
        "key": key, "incumbent": size, "best_size": min(sizes) if sizes else None,
        "best_unc": int(m.group(1)) if m else None, "iters": int(m.group(2)) if m else None,
        "secs": round(time.time() - t0, 1), "host": socket.gethostname(),
    }
    if "BUG" in out or "TIMEOUT" in out or failed(out):
        rec["note"] = out[-300:]
    with lock:
        with open(os.path.join(args.rundir, "results.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        if sizes:
            print(f"*** {key}: {size} -> {min(sizes)}", flush=True)
    return rec


def failed(out):
    return "usage" in out or "bad params" in out or "oom" in out or "too many" in out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("keys")
    ap.add_argument("coverdir")
    ap.add_argument("rundir")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--secs", type=float, default=40)
    ap.add_argument("--t0", type=float, default=0.6)
    ap.add_argument("--t1", type=float, default=0.05)
    ap.add_argument("--cycle", type=float, default=10)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--exe", default=os.path.join(HERE, "cover_sa.exe" if os.name == "nt" else "cover_sa"))
    args = ap.parse_args()
    os.makedirs(args.rundir, exist_ok=True)
    keys = [k.strip() for k in open(args.keys) if k.strip()]
    done = set()
    res = os.path.join(args.rundir, "results.jsonl")
    if os.path.exists(res):
        for line in open(res):
            try:
                done.add(json.loads(line)["key"])
            except Exception:
                pass
    todo = [k for k in keys if k not in done]
    print(f"{len(todo)} to run ({len(done)} already done), {args.workers} workers, {args.secs}s each", flush=True)
    lock = threading.Lock()
    n = 0
    with ThreadPoolExecutor(args.workers) as ex:
        for _ in ex.map(lambda k: run_one(k, args, lock), todo):
            n += 1
            if n % 25 == 0:
                print(f"{n}/{len(todo)} done", flush=True)


if __name__ == "__main__":
    main()

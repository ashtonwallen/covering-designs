"""Decode the live (v,k,t) table snapshot and compare it with the frozen LJCR data.

The snapshot file is a compact transcription of coveringrepository.com's
download_archive_vkt.aspx, read in a browser on 2026-11-07: groups
"k.t.v0:b,b,..." with block counts in base 36, consecutive v from v0, empty
for a missing v.

Usage: python live_table.py snapshot.b36 coverdata.json [keys.txt out_untouched.txt]
"""
import json
import sys


def load(path):
    live = {}
    for grp in open(path).read().strip().split(";"):
        head, vals = grp.split(":")
        k, t, v0 = map(int, head.split("."))
        for i, b in enumerate(vals.split(",")):
            if b:
                live[(v0 + i, k, t)] = int(b, 36)
    return live


def main():
    live = load(sys.argv[1])
    frozen = {tuple(map(int, key[2:-1].split(","))): e["size"]
              for key, e in json.load(open(sys.argv[2])).items()}
    worse = [(key, live[key], frozen[key]) for key in live if key in frozen and live[key] > frozen[key]]
    better = sum(1 for key in live if key in frozen and live[key] < frozen[key])
    print(f"live entries {len(live)}, frozen {len(frozen)}, improved since freeze {better}, "
          f"live worse than frozen {len(worse)} {worse[:5]}")
    print("C(63,10,3) live:", live.get((63, 10, 3)), "frozen:", frozen.get((63, 10, 3)))
    if len(sys.argv) > 4:
        keys = [k.strip() for k in open(sys.argv[3]) if k.strip()]
        same = [k for k in keys
                if live.get(tuple(map(int, k[2:-1].split(",")))) == frozen.get(tuple(map(int, k[2:-1].split(","))))]
        open(sys.argv[4], "w").write("\n".join(same) + "\n")
        print(f"{len(same)} of {len(keys)} targets unchanged since the freeze")


if __name__ == "__main__":
    main()

"""Stream LJCR covers.json and write selected coverings to text files.

Usage: python extract_covers.py [--follow download.log] covers.json outdir "C(v,k,t)" ...
       python extract_covers.py [--follow download.log] covers.json outdir @keys.txt

Each covering is written as outdir/v_k_t.txt, one block per line, 1-based points.
covers.json is 4 GB with one block per line, so we never load it whole.
With --follow, reads covers.json while it is still downloading.
"""

import os
import sys
import time


def lines(f, follow):
    """Yield complete lines; with follow=path, keep reading a file that is still
    downloading until that path (the download log) contains DONE."""
    buf = ""
    while True:
        chunk = f.readline()
        if chunk:
            buf += chunk
            if buf.endswith("\n"):
                yield buf
                buf = ""
            continue
        if not follow or "DONE" in open(follow).read():
            if buf:
                yield buf
            return
        time.sleep(2)


def main():
    args = sys.argv[1:]
    follow = None
    if args[0] == "--follow":
        follow, args = args[1], args[2:]
    src, outdir = args[0], args[1]
    keys = args[2:]
    if len(keys) == 1 and keys[0].startswith("@"):
        keys = [k.strip() for k in open(keys[0][1:]) if k.strip()]
    want = set(keys)
    os.makedirs(outdir, exist_ok=True)
    cur, out, path, found = None, None, None, 0

    def finish():
        # write to .tmp and rename, so a reader never sees half a covering
        out.close()
        os.replace(path + ".tmp", path)

    with open(src, "r") as f:
        for line in lines(f, follow):
            s = line.strip()
            if s.startswith('"C('):
                if out:
                    finish()
                    out = None
                cur = s.split('"')[1]
                if cur in want:
                    v, k, t = cur[2:-1].split(",")
                    path = os.path.join(outdir, f"{v}_{k}_{t}.txt")
                    out = open(path + ".tmp", "w")
                    found += 1
                elif found == len(want):
                    break
            elif out and s.startswith("["):
                out.write(" ".join(s.strip("[],").split(",")) + "\n")
    if out:
        finish()
    print(f"extracted {found} of {len(want)}")


if __name__ == "__main__":
    main()

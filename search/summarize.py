"""Summarize sweep results: hits, near misses, throughput.

Usage: python summarize.py results.jsonl [more.jsonl ...]
"""
import json
import sys

recs = []
for path in sys.argv[1:]:
    for line in open(path):
        try:
            recs.append(json.loads(line))
        except Exception:
            pass
hits = [r for r in recs if r.get("best_size")]
print(f"{len(recs)} entries run, {len(hits)} improved")
for r in hits:
    print(f"  HIT {r['key']}: {r['incumbent']} -> {r['best_size']}")
near = sorted((r for r in recs if not r.get("best_size") and r.get("best_unc") is not None),
              key=lambda r: r["best_unc"])
print("closest misses (uncovered t-sets left at incumbent-1):")
for r in near[:25]:
    print(f"  {r['key']}: incumbent {r['incumbent']}, best_unc {r['best_unc']}, iters {r['iters']}")
notes = [r for r in recs if r.get("note")]
if notes:
    print(f"{len(notes)} with notes, e.g. {notes[0]['key']}: {notes[0]['note'][-120:]!r}")

#!/usr/bin/env python3
"""Per dataset: best BIC among all ModelFinder candidates vs best BIC among candidates without free-rate (+R) classes,
read from the *.MF.log model table. Usage: supp_mf_summary.py RUNDIR"""
import glob, os, re, sys
run = sys.argv[1]
row = re.compile(r"^\s*\d+\s+(\S+)\s+([\d.]+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s*$")
res = []
for f in sorted(glob.glob(f"{run}/*.MF.log")):
    base = os.path.basename(f)[:-len(".MF.log")]
    if not os.path.exists(f"{run}/{base}.MF.iqtree"):
        continue
    ms = [(m.group(1), float(m.group(6))) for l in open(f) if (m := row.match(l))]
    if not ms: continue
    allb = min(ms, key=lambda x: x[1]); nor = min((x for x in ms if not re.search(r"\+R\d", x[0])), key=lambda x: x[1])
    d = nor[1] - allb[1]
    res.append((base, nor[0], allb[0], d))
print(f"{'dataset':28s} {'best without +R':18s} {'best overall':18s} dBIC")
for b, m1, m2, d in res: print(f"{b:28s} {m1:18s} {m2:18s} {d:8.1f}")
n = len(res)
print(f"\ndatasets: {n} | free-rate model chosen: {sum('+R' in r[2] for r in res)}/{n} | BIC improved: {sum(r[3] > 0.01 for r in res)}/{n} | significantly (>10): {sum(r[3] > 10 for r in res)}/{n}")
print("paper (130 datasets): improved 122/130 (94%), significantly 111/130 (85%)")

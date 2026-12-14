#!/usr/bin/env python3
"""Summarise the survey subset (paper's Supplementary Table 1 protocol): standard model selection (-m TEST)
vs ModelFinder (-m MFP). Usage: supp_summary.py RUNDIR
Improved = BIC(MFP) < BIC(TEST) by more than 0.01; significant = by more than 10 (the paper's threshold);
topology changed = Robinson-Foulds distance between the two ML trees > 0."""
import csv, glob, os, re, sys
from Bio import Phylo

run = sys.argv[1]

def rd(path):
    t = open(path).read()
    bic = float(re.search(r"Bayesian information criterion \(BIC\) score: ([\d.]+)", t).group(1))
    model = re.search(r"Best-fit model according to BIC: (\S+)", t).group(1)
    return bic, model

def splits(t):
    tips = {x.name for x in t.get_terminals()}
    out = set()
    for c in t.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(tips) - 1:
            out.add(min(s, frozenset(tips - s), key=lambda z: sorted(z)))
    return out

rows = []
for f in sorted(glob.glob(f"{run}/*.MFP.iqtree")):
    base = os.path.basename(f)[:-len(".MFP.iqtree")]
    tf = f"{run}/{base}.TEST.iqtree"
    if not os.path.exists(tf):
        continue
    try:
        b_t, m_t = rd(tf); b_m, m_m = rd(f)
        rf = len(splits(Phylo.read(f"{run}/{base}.TEST.treefile", "newick")) ^ splits(Phylo.read(f"{run}/{base}.MFP.treefile", "newick")))
    except Exception as e:  # unfinished run
        print("skip", base, e); continue
    d = b_t - b_m
    rows.append(dict(dataset=base, bic_test=b_t, model_test=m_t, bic_mfp=b_m, model_mfp=m_m,
                     delta_bic=round(d, 2), improved=d > 0.01, significant=d > 10, rf=rf, tree_changed=rf > 0,
                     mfp_has_R="+R" in m_m or "R" in re.sub(r"^[A-Za-z0-9]+", "", m_m).split("+")[-1][:1]))
w = csv.DictWriter(open(f"{run}/summary.csv", "w"), fieldnames=list(rows[0]) if rows else [])
w.writeheader(); w.writerows(rows)
print(f"{'dataset':26s} {'TEST model':14s} {'MFP model':14s} dBIC(TEST-MFP)  RF")
for r in rows:
    print(f"{r['dataset']:26s} {r['model_test']:14s} {r['model_mfp']:14s} {r['delta_bic']:>12}  {r['rf']:>3}")
n = len(rows)
print(f"\ndatasets analysed: {n}")
print(f"MFP BIC better than TEST: {sum(r['improved'] for r in rows)}/{n}  (paper: 122/130)")
print(f"  significantly (dBIC>10): {sum(r['significant'] for r in rows)}/{n}  (paper: 111/130)")
print(f"tree topology changed:    {sum(r['tree_changed'] for r in rows)}/{n}  (paper: 118/130)")
print(f"MFP chose a free-rate (+R) model: {sum('+R' in r['model_mfp'] for r in rows)}/{n}")

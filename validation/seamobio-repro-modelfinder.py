#!/usr/bin/env python3
"""Reproduce the ModelFinder accuracy experiment (Kalyaanamoorthy et al. 2017, Nat Methods 14:587).

Paper (as read in PMC5453245): 100 amino-acid alignments, 10,000 sites, 100-tip tree, simulated with
INDELible under LG+R4 with a bimodal rate distribution. ModelFinder (BIC/AIC/AICc) should pick the right
model; RF distance between true tree and inferred ML tree ranged 0-14 (97 internal edges).

ASSUMPTIONS (not stated in the text; they were in a figure I cannot see):
  - the random 100-tip tree and its branch lengths
  - the R4 rates and weights (chosen bimodal here)
  - simulator is pyvolve, not INDELible
  - IQ-TREE 2.0.7 instead of 1.5.4

Usage: repro_modelfinder.py OUTDIR SEED [ntax] [nsites] [extra iqtree args...]
"""
import json, os, random, re, subprocess, sys, time
import numpy as np
import pyvolve
from Bio import Phylo

out, seed = sys.argv[1], int(sys.argv[2])
ntax = int(sys.argv[3]) if len(sys.argv) > 3 else 100
nsites = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
extra = sys.argv[5:]
os.makedirs(out, exist_ok=True)
rng = random.Random(seed)

class N:
    def __init__(s, name=None):
        s.name, s.kids, s.bl = name, [], 0.0

pool = [N(f"t{i+1}") for i in range(ntax)]
while len(pool) > 1:
    a, b = rng.sample(pool, 2)
    pool.remove(a); pool.remove(b)
    p = N(); p.kids = [a, b]; pool.append(p)
root = pool[0]

def bl(n):
    for k in n.kids:
        k.bl = rng.expovariate(1 / 0.06) + 0.005
        bl(k)
bl(root)

def nwk(n):
    return f"{n.name}:{n.bl:.6f}" if not n.kids else "(" + ",".join(nwk(k) for k in n.kids) + f"):{n.bl:.6f}"
true_nwk = "(" + ",".join(nwk(k) for k in root.kids) + ");"
open(f"{out}/true.nwk", "w").write(true_nwk + "\n")

# bimodal R4: many very slow sites and many fast sites, few intermediates (ASSUMED values)
scen = os.environ.get("SCEN", "A")
if scen == "A":   # first guess: two intermediate classes with only 10% of sites each
    rates = np.array([0.05, 0.35, 1.6, 2.8]); probs = np.array([0.35, 0.10, 0.10, 0.45])
else:             # B: better separated rates, more balanced weights (also my choice)
    rates = np.array([0.05, 0.4, 1.6, 4.0]); probs = np.array([0.30, 0.20, 0.20, 0.30])
rates = rates / (rates * probs).sum()          # mean rate 1
tree = pyvolve.read_tree(tree=true_nwk)
model = pyvolve.Model("LG", rate_factors=list(rates), rate_probs=list(probs))
np.random.seed(seed)
random.seed(seed)   # pyvolve also draws from Python's global random module; unseeded = alignment differs per run
t0 = time.time()
pyvolve.Evolver(tree=tree, partitions=pyvolve.Partition(models=model, size=nsites))(
    seqfile=f"{out}/aln.fa", ratefile=None, infofile=None, seqfmt="fasta", seed=seed)  # Evolver has its own rng; global seeds do not reach it
t_sim = time.time() - t0

mode = os.environ.get("MODE", "MFP")   # MFP = model selection + tree search; MF = model selection only
cmd = ["iqtree2", "-s", f"{out}/aln.fa", "-st", "AA", "-m", mode, "-mset", "LG",
       "-mrate", "E,I,G,I+G,R", "-T", "2", "-seed", str(seed), "--prefix", f"{out}/mf", "-redo", "-quiet"] + extra
t0 = time.time()
r = subprocess.run(cmd, capture_output=True, text=True)
t_iq = time.time() - t0
if r.returncode != 0:
    print("IQ-TREE FAILED", r.stderr[-600:]); sys.exit(1)

log = open(f"{out}/mf.iqtree").read()
runlog = open(f"{out}/mf.log").read()
pat = {"AIC": r"^Akaike Information Criterion:\s+(\S+)", "AICc": r"^Corrected Akaike Information Criterion:\s+(\S+)",
       "BIC": r"^Bayesian Information Criterion:\s+(\S+)"}
best = {c: (re.search(p, runlog, re.M) or [None, None])[1] for c, p in pat.items()}

# estimated free-rate categories under the final model
est = []
m = re.search(r"Category\s+Relative_rate\s+Proportion\n((?:\s+\d+\s+[\d.eE+-]+\s+[\d.eE+-]+\n)+)", log)
if m:
    est = [tuple(map(float, ln.split()[1:])) for ln in m.group(1).strip().splitlines()]

def splits(t):
    tips = {x.name for x in t.get_terminals()}
    s_ = set()
    for c in t.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(tips) - 1:
            s_.add(min(s, frozenset(tips - s), key=lambda z: sorted(z)))
    return s_
tt = Phylo.read(f"{out}/true.nwk", "newick")
rf = None
if mode == "MFP":
    mt = Phylo.read(f"{out}/mf.treefile", "newick")
    rf = len(splits(tt) ^ splits(mt))

res = dict(scenario=scen, mode=mode, seed=seed, ntax=ntax, nsites=nsites, sim_s=round(t_sim, 1), iqtree_s=round(t_iq, 1),
           best=best, true="LG+R4", rf=rf, rf_max=2 * (ntax - 3),
           true_rates=[(round(float(a), 3), round(float(b), 3)) for a, b in zip(rates, probs)], est_rates_props=est,
           cmd=" ".join(cmd))
json.dump(res, open(f"{out}/result.json", "w"), indent=1)
print(json.dumps(res))

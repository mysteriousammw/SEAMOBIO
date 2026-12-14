#!/usr/bin/env python3
"""Simulation benchmark: known tree + known alignment -> MAFFT -> IQ-TREE -> compare to truth.

Usage: simbench.py OUTDIR [ntaxa] [length] [seed]
Writes true.nwk, true_aln.fa, input.fa (unaligned), then runs the pipeline and prints metrics.
"""
import subprocess, sys, time, random, re, io, os
import numpy as np
from scipy.linalg import expm
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

out = sys.argv[1]
ntax = int(sys.argv[2]) if len(sys.argv) > 2 else 16
L = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
os.makedirs(out, exist_ok=True)
rng = random.Random(seed)
nrng = np.random.default_rng(seed)

# ---- random Yule tree with exponential branch lengths -------------------------------
class Node:
    def __init__(s, name=None):
        s.name, s.kids, s.bl = name, [], 0.0

nodes = [Node(f"t{i+1}") for i in range(ntax)]
internal = 0
while len(nodes) > 1:
    a, b = rng.sample(nodes, 2)
    nodes.remove(a); nodes.remove(b)
    p = Node(); p.kids = [a, b]
    internal += 1
    nodes.append(p)
root = nodes[0]

def assign_bl(n):
    for k in n.kids:
        k.bl = rng.expovariate(1 / 0.06) + 0.01
        assign_bl(k)
assign_bl(root)

def newick(n):
    if not n.kids:
        return f"{n.name}:{n.bl:.6f}"
    return "(" + ",".join(newick(k) for k in n.kids) + f"):{n.bl:.6f}"
open(f"{out}/true.nwk", "w").write("(" + ",".join(newick(k) for k in root.kids) + ");\n")

# ---- HKY + discrete gamma(0.5, 4 cats) substitution simulation -----------------------
pi = np.array([0.30, 0.20, 0.20, 0.30])  # A C G T
kappa = 4.0
Q = np.zeros((4, 4))
for i in range(4):
    for j in range(4):
        if i != j:
            ts = {(0, 2), (2, 0), (1, 3), (3, 1)}
            Q[i, j] = pi[j] * (kappa if (i, j) in ts else 1.0)
    Q[i, i] = -Q[i].sum()
Q /= -(pi * np.diag(Q)).sum()
alpha = 0.5
cat_rates = np.array([0.0334, 0.2519, 0.8203, 2.8944])  # discrete gamma a=0.5, mean 1
site_cat = nrng.integers(0, 4, L)
pcache = {}

def evolve(seq, bl):
    new = np.empty_like(seq)
    for c in range(4):
        idx = np.where(site_cat == c)[0]
        P = expm(Q * bl * cat_rates[c])
        for s in range(4):
            sel = idx[seq[idx] == s]
            if len(sel):
                new[sel] = nrng.choice(4, size=len(sel), p=P[s] / P[s].sum())
    return new

seqs = {}
def walk(n, seq):
    if not n.kids:
        seqs[n.name] = seq
        return
    for k in n.kids:
        walk(k, evolve(seq, k.bl))
rootseq = nrng.choice(4, size=L, p=pi)
walk(root, rootseq)

# ---- add indels on tips (known truth), keep original column of each residue -----------
letters = np.array(list("ACGT"))
true_col = {}   # taxon -> list of true column index per residue
unaln = []
true_aln = []
for name in sorted(seqs, key=lambda x: int(x[1:])):
    s = list(letters[seqs[name]])
    gapmask = [False] * L
    if rng.random() < 0.5:
        for _ in range(rng.randint(1, 3)):
            ln = rng.randint(3, 12)
            st = rng.randint(0, L - ln)
            for i in range(st, st + ln):
                gapmask[i] = True
    row = "".join("-" if gapmask[i] else s[i] for i in range(L))
    true_aln.append(SeqRecord(Seq(row), id=name, description=""))
    true_col[name] = [i for i in range(L) if not gapmask[i]]
    unaln.append(SeqRecord(Seq(row.replace("-", "")), id=name, description=""))
SeqIO.write(true_aln, f"{out}/true_aln.fa", "fasta")
SeqIO.write(unaln, f"{out}/input.fa", "fasta")

def run(cmd, outfile=None):
    t = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t
    if outfile:
        open(outfile, "w").write(r.stdout)
    if r.returncode != 0:
        print("FAILED:", " ".join(cmd), r.stderr[-500:])
        sys.exit(1)
    return dt, r

# ---- pipeline: MAFFT -> ModelFinder + ML + UFBoot2 ------------------------------------
t_mafft, r = run(["mafft", "--auto", "--thread", "2", f"{out}/input.fa"], f"{out}/mafft.aln.fa")
t_iq, r = run(["iqtree2", "-s", f"{out}/mafft.aln.fa", "-m", "MFP", "-B", "1000",
               "-T", "2", "--prefix", f"{out}/iq", "-seed", "1", "-redo", "-quiet"])

# ---- metrics --------------------------------------------------------------------------
def splits(tree):
    tips = {t.name for t in tree.get_terminals()}
    out_ = set()
    for cl in tree.get_nonterminals():
        s = frozenset(t.name for t in cl.get_terminals())
        if 1 < len(s) < len(tips) - 1:
            out_.add(min(s, frozenset(tips - s), key=lambda x: sorted(x)))
    return out_

def rf(a, b):
    sa, sb = splits(a), splits(b)
    return len(sa ^ sb), 2 * (len(a.get_terminals()) - 3)

true_t = Phylo.read(f"{out}/true.nwk", "newick")
ml_t = Phylo.read(f"{out}/iq.treefile", "newick")
d, mx = rf(true_t, ml_t)

aln = MultipleSeqAlignment(list(SeqIO.parse(f"{out}/mafft.aln.fa", "fasta")))
nj = DistanceTreeConstructor().nj(DistanceCalculator("identity").get_distance(aln))
nj.root_at_midpoint()
dnj, _ = rf(true_t, nj)

# SP score of MAFFT alignment against the true alignment
def colmap(records, trueq):
    m = {}
    for rec in records:
        r_i = 0
        for c, ch in enumerate(str(rec.seq)):
            if ch != "-":
                m[(rec.id, r_i)] = c
                r_i += 1
    return m
mc = colmap(list(SeqIO.parse(f"{out}/mafft.aln.fa", "fasta")), False)
tc = {}
for name, cols in true_col.items():
    for i, c in enumerate(cols):
        tc[(name, i)] = c
by_true = {}
for k, c in tc.items():
    by_true.setdefault(c, []).append(k)
tot = ok = 0
for c, members in by_true.items():
    for i in range(len(members)):
        for j in range(i + 1, len(members)):
            tot += 1
            ok += mc[members[i]] == mc[members[j]]

log = open(f"{out}/iq.iqtree").read()
model = re.search(r"Best-fit model according to BIC: (.+)", log)
loglik = re.search(r"Log-likelihood of the tree: (.+?) \(", log)
print(f"taxa={ntax} sites={L} seed={seed}")
print(f"MAFFT {t_mafft:.1f}s | IQ-TREE {t_iq:.1f}s")
print(f"true model: HKY+F+G4 (kappa=4, alpha=0.5)  |  ModelFinder BIC pick: {model.group(1) if model else 'n/a'}")
print(f"Robinson-Foulds vs TRUE tree: ML={d}/{mx}  NJ(identity)={dnj}/{mx}")
print(f"MAFFT alignment SP score vs true alignment: {ok}/{tot} = {ok/tot:.4f}")
print(f"ML logL: {loglik.group(1) if loglik else 'n/a'}")

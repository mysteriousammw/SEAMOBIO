#!/usr/bin/env python3
"""SEAMOBIO alignment accuracy test on balifam100 (BAliBASE v3 reference alignments + Pfam homologs; R.C. Edgar,
https://github.com/rcedgar/balifam). Per set: MAFFT --auto on `in/` sequences, then Q score = fraction of reference
residue pairs (in uppercase = core columns only) that the MAFFT alignment also aligns (same as qscore's Q / SP score).
Usage: seamobio-balifam-test.py WORKDIR [max_sets]   Needs: mafft, curl, python3 (no other packages)."""
import itertools, os, subprocess, sys, urllib.request, statistics
W = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 999
R = "https://raw.githubusercontent.com/rcedgar/balifam/master/balifam100"
os.makedirs(W, exist_ok=True)
def get(p):
    f = f"{W}/{p.replace('/', '_')}"
    if not os.path.exists(f): open(f, "wb").write(urllib.request.urlopen(f"{R}/{p}", timeout=60).read())
    return open(f).read()
def fasta(t):
    d, n = {}, None
    for l in t.splitlines():
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
def pairs(aln, core_only):
    cols = {}
    for name, s in aln.items():
        i = 0
        for c, ch in enumerate(s):
            if ch in "-.": continue
            if not core_only or ch.isupper(): cols.setdefault(c, []).append((name, i))
            i += 1
    return {frozenset(p) for m in cols.values() for p in itertools.combinations(m, 2)}
def to_pos(aln):  # (name,residue index) -> column
    return {(n, i): c for n, s in aln.items() for i, c in enumerate(c for c, ch in enumerate(s) if ch not in "-.")}
ids = get("info/ids.txt").split()[:N]
qs = []
for sid in ids:
    inp, ref = fasta(get(f"in/{sid}")), fasta(get(f"ref/{sid}"))
    bad = [n for n in ref if n not in inp or ref[n].replace("-", "").replace(".", "").upper() != inp[n].upper()]
    if bad: print(sid, "SKIP: reference differs from input for", bad[:2]); continue
    open(f"{W}/{sid}.in.fa", "w").write("".join(f">{k}\n{v}\n" for k, v in inp.items()))
    out = subprocess.run(["mafft", "--auto", "--thread", "2", "--quiet", f"{W}/{sid}.in.fa"], capture_output=True, text=True).stdout
    mine = fasta(out)
    mpos = to_pos(mine)
    rp = pairs(ref, True)   # reference residue pairs in core columns (name, residue index)
    # residue index in ref counts all residues (upper and lower), matching the input sequence
    ok = sum(1 for p in rp if len({mpos[x] for x in p}) == 1)
    q = ok / len(rp) if rp else float("nan"); qs.append(q)
    print(f"{sid:14s} seqs={len(inp):4d} ref_seqs={len(ref):3d} core_pairs={len(rp):8d} Q={q:.3f}", flush=True)
print(f"\nsets scored: {len(qs)}  mean Q={statistics.mean(qs):.3f}  median={statistics.median(qs):.3f}  min={min(qs):.3f}")

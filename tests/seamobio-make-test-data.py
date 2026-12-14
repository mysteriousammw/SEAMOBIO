#!/usr/bin/env python3
"""Build real or simulated-with-truth test inputs for the SEAMOBIO engine. Usage: make_test_data.py DIR
Writes into DIR: zika34.fasta (real, Nextstrain Zika tutorial), nt_query.fa / nt_subject.fa (Zika KY785433 vs KY241697),
aa_query.fa / aa_subject.fa (balifam100 PF00009 sequences 1 and 6), trace.ab1 (Biopython test file), and a simulated NGS set with
exact truth: ngs_ref.fa, ngs_r1.fq, ngs_r2.fq, ngs_truth.tsv (40 SNVs + 6 indels, 30x, 2x150, 1% error). SEAMOBIO_BIN holds wgsim."""
import os, random, subprocess, sys, urllib.request
D = sys.argv[1]; os.makedirs(D, exist_ok=True)
BIN = os.environ.get("SEAMOBIO_BIN", "")
def get(u):
    return urllib.request.urlopen(u, timeout=60).read()
def fasta(t):
    d, n = {}, None
    for l in t.splitlines():
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
Z = "https://raw.githubusercontent.com/nextstrain/zika-tutorial/master/data/sequences.fasta"
raw = get(Z).decode(); open(f"{D}/zika34.fasta", "w").write(raw)
z = fasta(raw)
open(f"{D}/nt_query.fa", "w").write(f">BRA/2016/FC_6706 KY785433\n{z['BRA/2016/FC_6706']}\n")
open(f"{D}/nt_subject.fa", "w").write(f">SG_027 KY241697\n{z['SG_027']}\n")
B = "https://raw.githubusercontent.com/rcedgar/balifam/master/balifam100/in/PF00009.100"
p = list(fasta(get(B).decode()).items())
open(f"{D}/aa_query.fa", "w").write(f">{p[0][0]}\n{p[0][1]}\n"); open(f"{D}/aa_subject.fa", "w").write(f">{p[5][0]}\n{p[5][1]}\n")
open(f"{D}/trace.ab1", "wb").write(get("https://raw.githubusercontent.com/biopython/biopython/master/Tests/Abi/3730.ab1"))
# NGS simulation with exact truth
rng = random.Random(1)
g = get("https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/sarscov2/genome/genome.fasta").decode().splitlines()
name, ref = g[0][1:].split()[0], "".join(g[1:]).upper(); L = len(ref)
open(f"{D}/ngs_ref.fa", "w").write(f">{name}\n" + "\n".join(ref[i:i+70] for i in range(0, L, 70)) + "\n")
pos = sorted(rng.sample(range(200, L - 200, 300), 46)); kinds = ["snv"] * 40 + ["ins"] * 3 + ["del"] * 3; rng.shuffle(kinds)
edits = []
for p_, k in zip(pos, kinds):
    if ref[p_] == "N": continue
    if k == "snv": edits.append((p_, ref[p_], rng.choice([b for b in "ACGT" if b != ref[p_]]), k))
    elif k == "ins": edits.append((p_, ref[p_], ref[p_] + "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 3))), k))
    else:
        n = rng.randint(1, 3); edits.append((p_, ref[p_:p_ + 1 + n], ref[p_], k))
out, last = [], 0
for p_, r, a, k in edits:
    out.append(ref[last:p_]); out.append(a); last = p_ + len(r)
out.append(ref[last:]); mut = "".join(out)
open(f"{D}/_mut.fa", "w").write(">sample\n" + "\n".join(mut[i:i+70] for i in range(0, len(mut), 70)) + "\n")
open(f"{D}/ngs_truth.tsv", "w").write("".join(f"{p_+1}\t{r}\t{a}\t{k}\n" for p_, r, a, k in edits))
subprocess.run([os.path.join(BIN, "wgsim"), "-N", str(int(L * 30 / 300)), "-1", "150", "-2", "150", "-e", "0.01", "-r", "0", "-R", "0", "-S", "1",
                f"{D}/_mut.fa", f"{D}/ngs_r1.fq", f"{D}/ngs_r2.fq"], check=True, capture_output=True)
os.remove(f"{D}/_mut.fa")
print("test data written to", D, sorted(os.listdir(D)))

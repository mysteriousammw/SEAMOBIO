#!/usr/bin/env python3
"""NGS variant-calling test with KNOWN truth (simulated, so the right answer is exact).
Reference: SARS-CoV-2 sequence from nf-core/test-datasets (GitHub). We insert 40 SNVs and 6 small indels (truth list),
simulate 2x150 Illumina-like reads (wgsim, 1% error) at 30x, then run: fastp -> bwa mem -> samtools -> bcftools call,
and score precision / recall against the truth.
Usage: seamobio-ngs-variant-test.py WORKDIR BINDIR [seed]    (BINDIR holds fastp bwa samtools bcftools wgsim)"""
import os, random, subprocess, sys, urllib.request
W, B = sys.argv[1], sys.argv[2]; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
os.makedirs(W, exist_ok=True); rng = random.Random(seed)
U = "https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/sarscov2/genome/genome.fasta"
txt = urllib.request.urlopen(U, timeout=60).read().decode()
name = txt.splitlines()[0][1:].split()[0]; ref = "".join(txt.splitlines()[1:]).upper()
open(f"{W}/ref.fa", "w").write(f">{name}\n" + "\n".join(ref[i:i+70] for i in range(0, len(ref), 70)) + "\n")
L = len(ref); print("reference", name, L, "bp")
# truth: SNVs and indels at well-separated positions (>=300 bp apart), none in the first/last 200 bp, no N
pos = sorted(rng.sample(range(200, L - 200, 300), 46)); kinds = ["snv"] * 40 + ["ins"] * 3 + ["del"] * 3; rng.shuffle(kinds)
truth = []; mut = list(ref)
edits = []
for p, k in zip(pos, kinds):
    if ref[p] == "N": continue
    if k == "snv":
        alt = rng.choice([b for b in "ACGT" if b != ref[p]]); edits.append((p, ref[p], alt, k))
    elif k == "ins":
        ins = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 3))); edits.append((p, ref[p], ref[p] + ins, k))
    else:
        n = rng.randint(1, 3); edits.append((p, ref[p:p+1+n], ref[p], k))
out = []; last = 0
for p, r, a, k in edits:
    out.append(ref[last:p]); out.append(a); last = p + len(r)
out.append(ref[last:]); mutseq = "".join(out)
open(f"{W}/sample.fa", "w").write(">sample\n" + "\n".join(mutseq[i:i+70] for i in range(0, len(mutseq), 70)) + "\n")
truthset = {(p + 1, r, a) for p, r, a, k in edits}
open(f"{W}/truth.tsv", "w").write("".join(f"{p+1}\t{r}\t{a}\t{k}\n" for p, r, a, k in edits))
def sh(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True, executable="/bin/bash")
    if r.returncode: print("FAILED:", c[:120], r.stderr[-300:]); sys.exit(1)
    return r.stdout
nreads = int(L * 30 / 300)
sh(f"{B}/wgsim -N {nreads} -1 150 -2 150 -e 0.01 -r 0 -R 0 -S {seed} {W}/sample.fa {W}/r1.fq {W}/r2.fq")
sh(f"{B}/fastp -i {W}/r1.fq -I {W}/r2.fq -o {W}/t1.fq -O {W}/t2.fq -q 20 -l 50 -j {W}/fastp.json -h {W}/fastp.html 2>/dev/null")
sh(f"{B}/bwa index {W}/ref.fa 2>/dev/null")
sh(f"{B}/bwa mem -t 2 {W}/ref.fa {W}/t1.fq {W}/t2.fq 2>/dev/null | {B}/samtools sort -@2 -o {W}/s.bam - && {B}/samtools index {W}/s.bam")
sh(f"{B}/bcftools mpileup -f {W}/ref.fa -Ou -d 1000 -a AD {W}/s.bam | {B}/bcftools call -mv --ploidy 1 -Ou | {B}/bcftools norm -f {W}/ref.fa -Ov -o {W}/calls.vcf")
# normalise the truth the same way as the calls (left-align indels), else one indel looks like 1 FP + 1 FN
with open(f"{W}/truth.vcf", "w") as tv:
    tv.write(f"##fileformat=VCFv4.2\n##contig=<ID={name},length={L}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for p_, r_, a_ in sorted(truthset): tv.write(f"{name}\t{p_}\t.\t{r_}\t{a_}\t.\t.\t.\n")
sh(f"{B}/bcftools norm -f {W}/ref.fa -Ov -o {W}/truth.norm.vcf {W}/truth.vcf 2>/dev/null")
truthset = {(int(l.split("\t")[1]), l.split("\t")[3], l.split("\t")[4]) for l in open(f"{W}/truth.norm.vcf") if l[0] != "#"}
calls = set()
for l in open(f"{W}/calls.vcf"):
    if l[0] == "#": continue
    f = l.split("\t");
    if float([x for x in f[7].split(";") if x.startswith("DP=")][0][3:]) >= 10: calls.add((int(f[1]), f[3], f[4]))
tp = truthset & calls; fp = calls - truthset; fn = truthset - calls
import json; q = json.load(open(f"{W}/fastp.json"))["summary"]
print(f"reads before/after fastp: {q['before_filtering']['total_reads']} / {q['after_filtering']['total_reads']}")
print(f"truth variants: {len(truthset)}  called: {len(calls)}  TP={len(tp)} FP={len(fp)} FN={len(fn)}")
print(f"recall={len(tp)/len(truthset):.3f} precision={len(tp)/max(1,len(calls)):.3f}")
if fp: print("false positives:", sorted(fp)[:8])
if fn: print("missed:", sorted(fn)[:8])

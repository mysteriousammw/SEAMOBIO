#!/usr/bin/env python3
"""Truth test for seamobio-sanger-report.py. Uses Biopython's 3730.ab1 (real trace). The reference is the trimmed read itself with
known edits injected (6 SNVs, one 3-base insertion in the reference, one 2-base deletion in the reference) plus random 200-base flanks.
Expected report: the 6 SNVs, one 3-base deletion (read lacks bases the reference has), one 2-base insertion. Both reference orientations.
Usage: seamobio-sanger-test.py TRACE.ab1 REPORT_SCRIPT WORKDIR [nseeds]"""
import json, os, random, subprocess, sys
from Bio import SeqIO
from Bio.Seq import Seq
trace, script, W = sys.argv[1:4]; ns = int(sys.argv[4]) if len(sys.argv) > 4 else 5
os.makedirs(W, exist_ok=True)
rep0 = json.loads(subprocess.run([sys.executable, "-I", script, trace], capture_output=True, text=True).stdout)
rec = SeqIO.read(trace, "abi"); seq = str(rec.seq).upper()
read = "".join(c if c in "ACGT" else "N" for c in seq[rep0["trim_start"]:rep0["trim_end"]]); print("trimmed read", len(read))
def clean(i):  # position well inside a non-repetitive, unambiguous stretch
    w = read[i-4:i+5]; return "N" not in w and len(set(w)) >= 3
tot = {"tp": 0, "fp": 0, "fn": 0}
for seed in range(1, ns + 1):
    rng = random.Random(seed); cand = [i for i in range(60, len(read) - 60) if clean(i)]
    pick = sorted(rng.sample(cand, 8))
    while any(b - a < 40 for a, b in zip(pick, pick[1:])): pick = sorted(rng.sample(cand, 8))
    snv, ins_ref, del_ref = pick[:6], pick[6], pick[7]
    mut = list(read); truth = set()
    for p in snv:
        alt = rng.choice([b for b in "ACGT" if b != read[p]]); mut[p] = alt
    # build reference with edits applied right to left so coordinates stay valid
    ref = list(read)
    for p in snv: ref[p] = mut[p]
    ref_ins = "".join(rng.choice("ACGT") for _ in range(3)); ref_del_len = 2
    ref_final = [];
    for i, b in enumerate(ref):
        if i == ins_ref: ref_final.extend(ref_ins)          # extra bases in reference -> deletion in read
        if i in (del_ref, del_ref + 1): continue            # bases missing in reference -> insertion in read
        ref_final.append(b)
    ref_s = "".join(ref_final)
    left = "".join(rng.choice("ACGT") for _ in range(200)); right = "".join(rng.choice("ACGT") for _ in range(200))
    full = left + ref_s + right
    # expected coordinates in the full reference
    def newpos(i):  # map read index i to position in ref_s (0-based), accounting for edits before i
        off = (3 if ins_ref <= i else 0) - (2 if del_ref < i - 1 or (del_ref + 1) < i else 0)
        return i + off
    exp = set()
    for p in snv: exp.add(("SNV", 200 + newpos(p) + 1, mut[p], read[p]))
    for orient in ("fwd", "rev"):
        reff = full if orient == "fwd" else str(Seq(full).reverse_complement())
        open(f"{W}/ref.fa", "w").write(f">ref\n{reff}\n")
        out = json.loads(subprocess.run([sys.executable, "-I", script, trace, f"{W}/ref.fa"], capture_output=True, text=True).stdout)
        v = out["variants"]; L = len(full)
        got = set(); other = []
        for x in v:
            if x["type"] == "SNV":
                pos = x["ref_pos"] if orient == "fwd" else L - x["ref_pos"] + 1
                ref_b = x["ref"] if orient == "fwd" else str(Seq(x["ref"]).complement()); rd = x["read"] if orient == "fwd" else str(Seq(x["read"]).complement())
                got.add(("SNV", pos, ref_b, rd))
            else: other.append(x)
        tp = len(exp & got); fp = len(got - exp); fn = len(exp - got)
        ind_ok = sorted((x["type"], x["length"]) for x in other) == [("deletion", 3), ("insertion", 2)]
        print(f"seed {seed} {orient}: strand={out['strand']} SNV tp={tp}/6 fp={fp} fn={fn} | indels reported={[(x['type'], x['length']) for x in other]} {'OK' if ind_ok else 'CHECK'}")
        tot["tp"] += tp; tot["fp"] += fp; tot["fn"] += fn
print("TOTAL SNV:", tot)

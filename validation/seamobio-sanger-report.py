#!/usr/bin/env python3
"""SEAMOBIO Sanger report: read an .ab1 trace, trim by quality, optionally compare with a reference and list differences.
Usage: seamobio-sanger-report.py TRACE.ab1 [REF.fasta] [--json out.json]
Steps: (1) parse bases, Phred scores, peak positions, four raw channels; (2) quality trim (Mott-style running sum, error 0.05);
(3) flag mixed positions (second-highest peak >= HET_RATIO of the highest, default 0.30, my choice, not Tracy's);
(4) local alignment of the trimmed read to the reference (both strands tried), list SNVs and indels with Phred and mixed-peak flag.
Needs Biopython only."""
import json, sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
HET_RATIO = 0.30
args = [a for a in sys.argv[1:] if not a.startswith("--")]; jpath = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
if jpath: args.remove(jpath)
rec = SeqIO.read(args[0], "abi"); raw = rec.annotations["abif_raw"]
seq = str(rec.seq).upper(); q = rec.letter_annotations["phred_quality"]; n = len(seq)
report = {"file": args[0], "bases": n, "mean_phred": round(sum(q) / n, 1) if n else None}
if n == 0 or max(q) == 0:
    report["warning"] = "no usable base quality values in this file (all zero): cannot trim by quality"
    print(json.dumps(report, indent=1)); sys.exit(0)
# Mott-style trimming
best = cur = 0; bs = be = st = 0
for i, x in enumerate(q):
    cur += 0.05 - 10 ** (-x / 10)
    if cur <= 0: cur = 0; st = i + 1
    elif cur > best: best = cur; bs, be = st, i + 1
report.update(trim_start=bs, trim_end=be, kept=be - bs, kept_mean_phred=round(sum(q[bs:be]) / max(1, be - bs), 1))
# mixed positions from raw channels
fwo = raw["FWO_1"].decode() if isinstance(raw["FWO_1"], bytes) else raw["FWO_1"]
ch = {fwo[i]: raw[f"DATA{9 + i}"] for i in range(4)}; ploc = raw["PLOC2"]
mixed = {}
for i in range(min(n, len(ploc))):
    v = sorted(((ch[b][ploc[i]], b) for b in "ACGT"), reverse=True)
    if v[0][0] > 0 and v[1][0] / v[0][0] >= HET_RATIO: mixed[i] = (v[0][1], v[1][1], round(v[1][0] / v[0][0], 2))
report["mixed_positions_in_trimmed"] = [{"read_pos": i + 1, "main": m[0], "second": m[1], "ratio": m[2]} for i, m in mixed.items() if bs <= i < be]
iupac = set(seq[bs:be]) - set("ACGT"); report["ambiguity_codes_in_trimmed"] = sum(seq[bs:be].count(c) for c in iupac)
if len(args) > 1:
    ref = str(next(SeqIO.parse(args[1], "fasta")).seq).upper()
    read = "".join(c if c in "ACGT" else "N" for c in seq[bs:be]); qq = q[bs:be]; idx = list(range(bs, be))
    al = PairwiseAligner(); al.mode = "local"; al.match_score = 2; al.mismatch_score = -3; al.open_gap_score = -5; al.extend_gap_score = -2
    def run(rd):
        a = al.align(ref, rd); return a[0] if len(a) else None
    fw = run(read); rc = run(str(Seq(read).reverse_complement()))
    strand = "+"; best_aln = fw
    if rc is not None and (fw is None or rc.score > fw.score): strand = "-"; best_aln = rc; read = str(Seq(read).reverse_complement()); qq = qq[::-1]; idx = idx[::-1]
    report["strand"] = strand; report["alignment_score"] = best_aln.score if best_aln else None
    var = [];
    if best_aln is not None:
        for (r0, r1), (q0, q1) in zip(best_aln.aligned[0], best_aln.aligned[1]):
            for k in range(r1 - r0):
                a_, b_ = ref[r0 + k], read[q0 + k]
                if a_ != b_ and b_ != "N":
                    j = idx[q0 + k]; var.append({"type": "SNV", "ref_pos": r0 + k + 1, "ref": a_, "read": b_, "phred": qq[q0 + k], "mixed": j in mixed})
        bl = list(zip(best_aln.aligned[0], best_aln.aligned[1]))
        for (a0, a1), (b0, b1) in zip(bl, bl[1:]):
            dr, dq = b0[0] - a0[1], b1[0] - a1[1]
            if dr > 0 and dq == 0: var.append({"type": "deletion", "ref_pos": a0[1] + 1, "length": dr, "ref": ref[a0[1]:b0[0]]})
            elif dq > 0 and dr == 0: var.append({"type": "insertion", "after_ref_pos": a0[1], "length": dq, "read": read[a1[1]:b1[0]]})
            else: var.append({"type": "complex", "ref_span": [a0[1] + 1, b0[0]], "read_span_len": dq})
        report["aligned_ref_span"] = [int(best_aln.aligned[0][0][0]) + 1, int(best_aln.aligned[0][-1][1])]
    report["variants"] = var
print(json.dumps(report, indent=1, default=lambda o: o.item()))
if jpath: json.dump(report, open(jpath, "w"), indent=1, default=lambda o: o.item())

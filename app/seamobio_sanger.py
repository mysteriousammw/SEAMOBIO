"""SEAMOBIO Sanger report as a function (same logic as seamobio-sanger-report.py, validated in validation log section L).

report(ab1_path, ref_fasta=None, het_ratio=0.30) -> dict
Steps: parse trace, Mott-style quality trim (error 0.05), flag mixed positions from raw channels,
optional local alignment to a reference (both strands tried) listing SNVs and indels.
"""
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner


def report(ab1_path, ref_fasta=None, het_ratio=0.30):
    rec = SeqIO.read(ab1_path, "abi")
    raw = rec.annotations["abif_raw"]
    seq = str(rec.seq).upper()
    q = rec.letter_annotations["phred_quality"]
    n = len(seq)
    out = {"bases": n, "mean_phred": round(sum(q) / n, 1) if n else None, "het_ratio_threshold": het_ratio}
    if n == 0 or max(q) == 0:
        out["warning"] = "no usable base quality values in this file (all zero): cannot trim by quality"
        return out
    best = cur = 0
    bs = be = st = 0
    for i, x in enumerate(q):
        cur += 0.05 - 10 ** (-x / 10)
        if cur <= 0:
            cur = 0
            st = i + 1
        elif cur > best:
            best = cur
            bs, be = st, i + 1
    out.update(trim_start=bs, trim_end=be, kept=be - bs,
               kept_mean_phred=round(sum(q[bs:be]) / max(1, be - bs), 1))
    fwo = raw["FWO_1"].decode() if isinstance(raw["FWO_1"], bytes) else raw["FWO_1"]
    ch = {fwo[i]: raw[f"DATA{9 + i}"] for i in range(4)}
    ploc = raw["PLOC2"]
    mixed = {}
    for i in range(min(n, len(ploc))):
        v = sorted(((ch[b][ploc[i]], b) for b in "ACGT"), reverse=True)
        if v[0][0] > 0 and v[1][0] / v[0][0] >= het_ratio:
            mixed[i] = (v[0][1], v[1][1], round(v[1][0] / v[0][0], 2))
    out["mixed_positions_in_trimmed"] = [{"read_pos": i + 1, "main": m[0], "second": m[1], "ratio": m[2]}
                                         for i, m in mixed.items() if bs <= i < be]
    iupac = set(seq[bs:be]) - set("ACGT")
    out["ambiguity_codes_in_trimmed"] = sum(seq[bs:be].count(c) for c in iupac)
    out["trimmed_sequence"] = seq[bs:be]
    if ref_fasta:
        ref = str(next(SeqIO.parse(ref_fasta, "fasta")).seq).upper()
        read = "".join(c if c in "ACGT" else "N" for c in seq[bs:be])
        qq = q[bs:be]
        idx = list(range(bs, be))
        al = PairwiseAligner()
        al.mode = "local"
        al.match_score, al.mismatch_score, al.open_gap_score, al.extend_gap_score = 2, -3, -5, -2

        def run(rd):
            a = al.align(ref, rd)
            return a[0] if len(a) else None
        fw, rc = run(read), run(str(Seq(read).reverse_complement()))
        strand, aln = "+", fw
        if rc is not None and (fw is None or rc.score > fw.score):
            strand, aln = "-", rc
            read = str(Seq(read).reverse_complement())
            qq = qq[::-1]
            idx = idx[::-1]
        out["strand"] = strand
        out["alignment_score"] = float(aln.score) if aln else None
        var = []
        if aln is not None:
            for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(r1 - r0):
                    a_, b_ = ref[r0 + k], read[q0 + k]
                    if a_ != b_ and b_ != "N":
                        var.append({"type": "SNV", "ref_pos": int(r0 + k + 1), "ref": a_, "read": b_,
                                    "phred": int(qq[q0 + k]), "mixed": idx[q0 + k] in mixed})
            bl = list(zip(aln.aligned[0], aln.aligned[1]))
            for (a0, a1), (b0, b1) in zip(bl, bl[1:]):
                dr, dq = int(b0[0] - a0[1]), int(b1[0] - a1[1])
                if dr > 0 and dq == 0:
                    var.append({"type": "deletion", "ref_pos": int(a0[1] + 1), "length": dr, "ref": ref[a0[1]:b0[0]]})
                elif dq > 0 and dr == 0:
                    var.append({"type": "insertion", "after_ref_pos": int(a0[1]), "length": dq, "read": read[a1[1]:b1[0]]})
                else:
                    var.append({"type": "complex", "ref_span": [int(a0[1] + 1), int(b0[0])], "read_span_len": dq})
            out["aligned_ref_span"] = [int(aln.aligned[0][0][0]) + 1, int(aln.aligned[0][-1][1])]
        out["variants"] = var
    return out

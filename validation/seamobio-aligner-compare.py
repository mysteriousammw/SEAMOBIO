#!/usr/bin/env python3
"""Compare multiple sequence aligners on balifam100 (BAliBASE v3 + Pfam homologs, R.C. Edgar, github.com/rcedgar/balifam).
Q = fraction of reference core residue pairs (uppercase columns) reproduced; same metric as seamobio-balifam-test.py.
Usage: seamobio-aligner-compare.py WORKDIR BINDIR [max_sets] [tool,tool,...]   (BINDIR holds mafft muscle clustalo kalign)"""
import itertools, os, subprocess, sys, time, statistics, urllib.request, json
W, BIN = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 999
only = sys.argv[4].split(",") if len(sys.argv) > 4 else None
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
def core_pairs(ref):
    cols = {}
    for name, s in ref.items():
        i = 0
        for c, ch in enumerate(s):
            if ch in "-.": continue
            if ch.isupper(): cols.setdefault(c, []).append((name, i))
            i += 1
    return {frozenset(p) for m in cols.values() for p in itertools.combinations(m, 2)}
def to_pos(aln):
    return {(n, i): c for n, s in aln.items() for i, c in enumerate(c for c, ch in enumerate(s) if ch not in "-.")}
B = BIN
TOOLS = {  # name: (command template; {i}=input, {o}=output file or None to read stdout)
 "mafft_auto":   ([f"{B}/mafft", "--auto", "--thread", "2", "--quiet", "{i}"], None),
 "mafft_fftns2": ([f"{B}/mafft", "--retree", "2", "--maxiterate", "0", "--thread", "2", "--quiet", "{i}"], None),
 "mafft_linsi":  ([f"{B}/mafft", "--localpair", "--maxiterate", "1000", "--thread", "2", "--quiet", "{i}"], None),
 "mafft_ginsi":  ([f"{B}/mafft", "--globalpair", "--maxiterate", "1000", "--thread", "2", "--quiet", "{i}"], None),
 "muscle5":      ([f"{B}/muscle", "-align", "{i}", "-output", "{o}", "-threads", "2"], "o"),
 "muscle5_super5": ([f"{B}/muscle", "-super5", "{i}", "-output", "{o}", "-threads", "2"], "o"),
 "clustalo":     ([f"{B}/clustalo", "-i", "{i}", "-o", "{o}", "--outfmt=fa", "--threads=2", "--force"], "o"),
 "kalign3":      ([f"{B}/kalign", "-i", "{i}", "-o", "{o}", "-f", "fasta", "-n", "2"], "o"),
}
names = only or list(TOOLS)
ids = get("info/ids.txt").split()[:N]
res = {t: [] for t in names}; secs = {t: [] for t in names}
for sid in ids:
    inp, ref = fasta(get(f"in/{sid}")), fasta(get(f"ref/{sid}"))
    fi = f"{W}/{sid}.in.fa"; open(fi, "w").write("".join(f">{k}\n{v}\n" for k, v in inp.items()))
    rp = core_pairs(ref)
    for t in names:
        cmd, mode = TOOLS[t]; fo = f"{W}/{sid}.{t}.out"
        c = [x.replace("{i}", fi).replace("{o}", fo) for x in cmd]
        t0 = time.time()
        r = subprocess.run(c, capture_output=True, text=True, timeout=1800)
        dt = time.time() - t0
        out = open(fo).read() if mode else r.stdout
        try:
            mp = to_pos(fasta(out)); q = sum(1 for p in rp if len({mp[x] for x in p}) == 1) / len(rp)
        except Exception as e:
            print(sid, t, "FAILED", str(e)[:80], r.stderr[-120:]); continue
        res[t].append(q); secs[t].append(dt)
        print(f"{sid} {t:15s} Q={q:.3f} {dt:6.1f}s", flush=True)
print("\n==== SUMMARY (mean Q over sets, mean seconds per set) ====")
summ = {}
for t in names:
    if res[t]:
        summ[t] = dict(n=len(res[t]), meanQ=round(statistics.mean(res[t]), 4), medianQ=round(statistics.median(res[t]), 4),
                       sec=round(statistics.mean(secs[t]), 1))
        print(f"{t:15s} sets={len(res[t]):3d} meanQ={summ[t]['meanQ']:.3f} medianQ={summ[t]['medianQ']:.3f} mean_s={summ[t]['sec']}")
json.dump(summ, open(f"{W}/summary.json", "w"), indent=1)

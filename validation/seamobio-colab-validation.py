# SEAMOBIO validation for Google Colab (free; nothing is stored on your computer).
# How to use: colab.research.google.com -> New notebook -> paste each "# %%" block into its own cell -> Run all.
# Needs open internet (Colab has it). Prints PASS/FAIL lines; copy the full output back to Claude.
# NOT yet tested on Colab: Claude's own machine cannot reach the benchmark hosts. Part 3 may need a fix.

# %% 0. install tools (about 2 minutes)
!apt-get -qq install -y mafft iqtree > /dev/null
!pip -q install biopython phylo-treetime
!mafft --version 2>&1 | head -1; iqtree2 --version 2>&1 | head -1 || iqtree --version | head -1

# %% 1. ModelFinder paper data (Kalyaanamoorthy 2017, Nat Methods): BIC of LG+G4 must match 3876336.03 within 1
!curl -sSfL -o f2.zip https://raw.githubusercontent.com/iqtree/iqtree.github.io/master/ModelFinder/Figure_2.zip
!echo "57257cfcc728360059de9f7b4a5297cc  f2.zip" | md5sum -c -
!mkdir -p f2 && unzip -q -o f2.zip -x '__MACOSX/*' -d f2
!sed -n 4p f2/Figure_2/03_IQT_trees/07_TreeDist/Six_Trees.nwk | sed 's/\[[^]]*\]//g' > t4.nwk
!iqtree2 -s f2/Figure_2/03_IQT_trees/concatenated.trimmed.fst -st AA -m LG+G4 -te t4.nwk -T 2 -seed 1 --prefix lg -redo -quiet
!grep "Bayesian information criterion (BIC) score" lg.iqtree

# %% 2. Real Zika genomes: Americas form one clade; clock rate near published 1.0-1.15e-3
R = "https://raw.githubusercontent.com/nextstrain/zika-tutorial/master"
!curl -sSfL -o seq.fa {R}/data/sequences.fasta
!curl -sSfL -o meta.tsv {R}/data/metadata.tsv
!mafft --auto --thread 2 seq.fa > aln.fa 2>/dev/null
!iqtree2 -s aln.fa -m MFP -B 1000 -T 2 -seed 1 --prefix zika -redo -quiet
import csv
from Bio import Phylo, SeqIO
meta = {r['strain']: r for r in csv.DictReader(open('meta.tsv'), delimiter='\t')}
open('dates.csv','w').write('name,date\n' + ''.join(f"{k},{v['date'].replace('-XX','')}\n" for k, v in meta.items()))
L = len(next(SeqIO.parse('aln.fa','fasta')).seq)
!treetime --tree zika.treefile --aln aln.fa --dates dates.csv --sequence-length {L} --outdir tt > /dev/null 2>&1
rate = float([l for l in open('tt/molecular_clock.txt') if '--rate' in l][0].split()[1])
t = Phylo.read('zika.treefile','newick'); t.root_at_midpoint()
am = [x.name for x in t.get_terminals() if meta[x.name]['region'] in ('South America','North America')]
print('PASS' if len(t.common_ancestor(am).get_terminals()) == len(am) else 'FAIL', '- Americas form one clade')
print('PASS' if 0.82e-3 <= rate <= 1.33e-3 else 'FAIL', f'- clock rate {rate:.3e} (published 1.02e-3 Asian lineage, 1.15e-3 Americas)')

# %% 3. Alignment accuracy against BAliBASE reference alignments (gold standard)
# Step a: find the download link on the BAliBASE page (its address was not visible to Claude).
import re, urllib.request
html = urllib.request.urlopen("https://lbgi.fr/balibase/BAliBASE_R10").read().decode('utf8', 'ignore')
links = sorted(set(re.findall(r'href="([^"]+)"', html)))
print("links on the BAliBASE page:"); [print("  ", l) for l in links]
# Step b: set DATA_URL to the archive link printed above (tar.gz or zip with the reference alignments), then run cell 4.
DATA_URL = ""   # <- paste here

# %% 4. Align each BAliBASE set with MAFFT and score vs reference (sum-of-pairs, all reference columns; core blocks NOT used)
import glob, os, subprocess, itertools
from Bio import AlignIO
assert DATA_URL, "paste the BAliBASE archive link into DATA_URL (cell 3)"
!rm -rf bb && mkdir bb && cd bb && wget -q -O d.arc "{DATA_URL}" && (tar xf d.arc 2>/dev/null || unzip -q d.arc)
def read(p):
    for fmt in ("fasta", "msf", "clustal"):
        try: return AlignIO.read(p, fmt)
        except Exception: pass
def pairs(a):
    pos = {}
    for r in a:
        i = 0
        for c, ch in enumerate(str(r.seq)):
            if ch != '-': pos[(r.id, i)] = c; i += 1
    cols = {}
    for k, c in pos.items(): cols.setdefault(c, []).append(k)
    return {frozenset(p) for m in cols.values() for p in itertools.combinations(m, 2)}
files = sorted(glob.glob('bb/**/*.fasta', recursive=True) + glob.glob('bb/**/*.msf', recursive=True))[:100]
print(len(files), "reference alignments found (first 100 scored)")
scores = []
for f in files:
    ref = read(f)
    if ref is None: continue
    fa = f + '.unaln'
    with open(fa, 'w') as o:
        for r in ref: o.write(f">{r.id}\n{str(r.seq).replace('-','')}\n")
    out = subprocess.run(['mafft', '--auto', '--quiet', fa], capture_output=True, text=True).stdout
    open(f + '.mafft', 'w').write(out)
    mine = AlignIO.read(f + '.mafft', 'fasta')
    m = {r.id: r for r in mine}
    # score on sequence IDs present in both
    rp, mp = pairs(ref), pairs(mine)
    scores.append(len(rp & mp) / max(1, len(rp)))
if scores:
    print(f"mean SP score of MAFFT vs BAliBASE reference: {sum(scores)/len(scores):.3f} over {len(scores)} alignments")
    print("Published MAFFT scores on BAliBASE are about 0.8-0.9 (varies by version and reference set); PASS if mean >= 0.75")
    print('PASS' if sum(scores)/len(scores) >= 0.75 else 'FAIL')

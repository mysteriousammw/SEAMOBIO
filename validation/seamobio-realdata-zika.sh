#!/bin/bash
# SEAMOBIO real-data check: 34 published Zika genomes (nextstrain/zika-tutorial; sources Pettersson 2016 mBio, Faria 2016 etc.)
# Pipeline: MAFFT --auto -> IQ-TREE MFP + UFBoot -> TreeTime clock. Compared with published Zika facts.
# Needs: curl, mafft, iqtree2, python3 + biopython, pip package phylo-treetime. Usage: seamobio-realdata-zika.sh [OUTDIR]
set -euo pipefail
OUT=${1:-./zika-run}; mkdir -p "$OUT"; cd "$OUT"
R=https://raw.githubusercontent.com/nextstrain/zika-tutorial/master
curl -sSfL -o seq.fa $R/data/sequences.fasta; curl -sSfL -o meta.tsv $R/data/metadata.tsv
mafft --auto --thread 2 seq.fa > aln.fa 2>/dev/null
iqtree2 -s aln.fa -m MFP -B 1000 -T 2 -seed 1 --prefix zika -redo -quiet
python3 -I - <<'PY'
import csv
m=list(csv.DictReader(open('meta.tsv'),delimiter='\t'))
open('dates.csv','w').write('name,date\n'+''.join(f"{r['strain']},{r['date'].replace('-XX','')}\n" for r in m))
PY
L=$(python3 -I -c "from Bio import SeqIO;print(len(next(SeqIO.parse('aln.fa','fasta')).seq))")
treetime --tree zika.treefile --aln aln.fa --dates dates.csv --sequence-length $L --outdir tt >/dev/null 2>&1
RATE=$(grep -- '--rate' tt/molecular_clock.txt | awk '{print $2}')
python3 -I - "$RATE" <<'PY'
import sys,csv
from Bio import Phylo
meta={r['strain']:r for r in csv.DictReader(open('meta.tsv'),delimiter='\t')}
t=Phylo.read('zika.treefile','newick'); t.root_at_midpoint()
tips=[x.name for x in t.get_terminals()]
am=[x for x in tips if meta[x]['region'] in('South America','North America')]
c1=len(t.common_ancestor(am).get_terminals())==len(am)
r=float(sys.argv[1]); c2=0.82e-3<=r<=1.33e-3
print(('PASS' if c1 else 'FAIL'),'- all',len(am),'Americas genomes form one clade')
print(('PASS' if c2 else 'FAIL'),f'- clock rate {r:.3e} within published 0.82e-3..1.33e-3 (Asian lineage 1.02e-3; Americas 1.15e-3)')
sys.exit(0 if c1 and c2 else 1)
PY

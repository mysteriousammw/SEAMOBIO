#!/bin/bash
# SEAMOBIO validation runner: re-checks the pipeline against the published ModelFinder paper data.
# Kalyaanamoorthy et al. 2017, Nat Methods 14:587-589, doi 10.1038/nmeth.4285
# Usage: seamobio-run-validation.sh [OUTDIR]       Needs: curl, unzip, md5sum, iqtree2, python3 + biopython.
# Tested with IQ-TREE 2.0.7, MAFFT 7.505, Biopython 1.88. Exits non-zero if any check fails.
set -euo pipefail
OUT=${1:-./seamobio-validation-run}
mkdir -p "$OUT" && cd "$OUT"
BASE=https://raw.githubusercontent.com/iqtree/iqtree.github.io/master/ModelFinder
FAIL=0

echo "== versions"; iqtree2 --version | head -1
iqtree2 --version | head -1 | grep -q "2.0.7" || echo "WARNING: tested with IQ-TREE 2.0.7; BIC values may differ slightly with other versions"

echo "== 1. download the paper's Figure 2 data and verify its checksum"
curl -sSfL -o Figure_2.zip "$BASE/Figure_2.zip"
echo "57257cfcc728360059de9f7b4a5297cc  Figure_2.zip" | md5sum -c -
mkdir -p fig2 && unzip -q -o Figure_2.zip -x '__MACOSX/*' '*.DS_Store' -d fig2 2>/dev/null || true
F=fig2/Figure_2/03_IQT_trees
ALN=$F/concatenated.trimmed.fst
TREES=$F/07_TreeDist/Six_Trees.nwk

echo "== 2. tree distances among the paper's six trees must equal its TreeDist printout"
python3 -I - "$TREES" <<'PY' || FAIL=1
import sys, re
from Bio import Phylo
from io import StringIO
lines = [re.sub(r"\[[^\]]*\]", "", l.strip()) for l in open(sys.argv[1]) if l.strip()]
ts = [Phylo.read(StringIO(l), "newick") for l in lines]
def splits(t):
    tips = {x.name for x in t.get_terminals()}; s_ = set()
    for c in t.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(tips) - 1: s_.add(min(s, frozenset(tips - s), key=lambda z: sorted(z)))
    return s_
S = [splits(t) for t in ts]
paper = [[0,54,66,60,54,54],[54,0,14,12,6,6],[66,14,0,10,16,16],[60,12,10,0,14,14],[54,6,16,14,0,0],[54,6,16,14,0,0]]
mine = [[len(S[i] ^ S[j]) for j in range(6)] for i in range(6)]
ok = mine == paper
print("PASS" if ok else "FAIL", "- distance matrix identical to the paper's:", ok)
sys.exit(0 if ok else 1)
PY

echo "== 3. LG+G4 BIC on the paper's own LG+G4 tree must match the paper (3876336.0315) within 1.0"
sed -n 4p "$TREES" | sed 's/\[[^]]*\]//g' > tree4.nwk
iqtree2 -s "$ALN" -st AA -m LG+G4 -te tree4.nwk -T 2 -seed 1 --prefix lg_g4 -redo -quiet > /dev/null
BIC=$(grep "Bayesian information criterion (BIC) score" lg_g4.iqtree | awk '{print $NF}')
python3 -I -c "
b, p = float('$BIC'), 3876336.0315
ok = abs(b - p) < 1.0
print('PASS' if ok else 'FAIL', f'- BIC {b:.4f} vs paper {p:.4f} (difference {b-p:+.4f})')
import sys; sys.exit(0 if ok else 1)" || FAIL=1

[ "$FAIL" = 0 ] && echo "ALL CHECKS PASSED" || { echo "SOME CHECKS FAILED"; exit 1; }

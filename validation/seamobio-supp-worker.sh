#!/bin/bash
# usage: supp_worker.sh BASE NAME dataset1 dataset2 ...   (paper's Supp. Table 1 README steps 1-2, one thread each)
B=$1; W=$2; shift 2
D=$B/paper_supp1/Supplementary_Table_1; O=$B/supp_runs
for f in "$@"; do
  [ -f $O/$f.MFP.iqtree ] && continue
  iqtree2 -s $D/$f.phy -m TEST -T 1 -seed 1 --prefix $O/$f.TEST -redo -quiet > /dev/null 2>&1
  iqtree2 -s $D/$f.phy -m MFP  -T 1 -seed 1 --prefix $O/$f.MFP  -redo -quiet > /dev/null 2>&1
  echo "DONE $f $(date +%H:%M:%S)" >> $O/progress.log
done
echo "WORKER_$W_DONE" >> $O/progress.log

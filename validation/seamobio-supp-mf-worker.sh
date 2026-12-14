#!/bin/bash
# usage: supp_mf_worker.sh BASE TAG dataset...  One ModelFinder run per dataset (model selection only), 1 thread.
B=$1; W=$2; shift 2
D=$B/paper_supp1/Supplementary_Table_1; O=$B/supp_mid
mkdir -p $O
for f in "$@"; do
  [ -f $O/$f.MF.iqtree ] && continue
  iqtree2 -s $D/$f.phy -m MF -T 1 -seed 1 --prefix $O/$f.MF -redo -quiet > /dev/null 2>&1
  echo "DONE $f $(date +%H:%M:%S)" >> $O/progress.log
done
echo "WORKER_${W}_DONE" >> $O/progress.log

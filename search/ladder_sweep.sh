#!/bin/bash
# twist sweep for long ladder prisms (exact, gadget algebra)
cd /home/fluxx/Workspace/4-3-conj
HUBS="02-14-35 02-15-34 03-14-25 03-15-24 04-12-35 04-13-25 05-12-34 05-13-24"
for s in 4 8 16; do
  for ss in "$s $s $s" "$s $s $((s+1))" "$s $((s+1)) $((s+1))"; do
    for h1 in $HUBS; do
      for h2 in 02-14-35 03-15-24 05-13-24; do
        timeout 900 nice -n 4 python3 search/ladder_galg.py $ss $h1 $h2 2>&1 | grep -v -i highs
      done
    done
  done
done
echo SWEEP DONE

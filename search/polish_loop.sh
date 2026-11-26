#!/bin/bash
# every 10 min: polish the current best structures of the n=18 discovery runs (exact worst-case lengths on their support)
cd /home/fluxx/Workspace/4-3-conj
while true; do
  for f in results/cem/n18_s1_best.json results/cem/n18_s2_best.json; do
    [ -f "$f" ] || continue
    h=$(md5sum "$f" | cut -c1-8)
    if ! grep -q "$h" results/cem/polish.log 2>/dev/null; then
      r=$(timeout 1200 nice -n 4 python3 search/polish.py "$f" 2>&1 | grep -v -i highs | tr '\n' ' ')
      echo "$(date +%H:%M) $f $h :: $r" >> results/cem/polish.log
    fi
  done
  sleep 600
done

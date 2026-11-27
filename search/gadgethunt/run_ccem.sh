#!/bin/sh
# corner CEM sweep: m = 14..18, several seeds; logs in out/ccem_m{m}_s{seed}.log
cd "$(dirname "$0")"
for seed in 1 2 3 4 5 6; do
  for m in 14 16 18 15 17; do
    nice -n 8 python3 ccem.py $m 250 30 $seed out/ccem_m${m}_s${seed} mix out/corner_pool.jsonl > /dev/null 2>&1
  done
done

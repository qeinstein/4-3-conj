#!/bin/sh
# interior-share CEM sweep: score = max 2P+T s.t. P >= 1.25L and interior fractional LP share >= 0.1 (law: <= 4;
# observed t14 max 3.95 = 4 - sigma/2).  logs out/icem_m{m}_s{seed}.log
cd "$(dirname "$0")"
for seed in 1 2 3 4; do
  for m in 14 16 18 15 17; do
    SCORE=interior SD0=0.35 nice -n 8 python3 ccem.py $m 200 30 $seed out/icem_m${m}_s${seed} mix out/corner_pool.jsonl > /dev/null 2>&1
  done
done

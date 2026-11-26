#!/bin/bash
# usage: runA.sh iters fam1 fam2 ...
ulimit -v 700000
it=$1; shift
for f in "$@"; do timeout 1800 nice -n 8 python3 optfam.py $f $it 1 >> log_fam.txt 2>&1; done

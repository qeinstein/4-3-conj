#!/bin/bash
ulimit -v 700000
it=$1; shift
for f in "$@"; do timeout 2400 nice -n 8 python3 optfam.py $f $it 1 >> log_famB.txt 2>&1; done

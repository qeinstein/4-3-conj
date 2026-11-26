#!/bin/bash
# kill python3 jobs whose argv[1] script name matches $1 (exact basename)
for p in $(pgrep -x python3); do
  a=$(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | awk '{print $2}')
  [ "$a" == "$1" ] && kill $p && echo killed $p $a
done

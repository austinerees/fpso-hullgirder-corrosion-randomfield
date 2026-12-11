#!/bin/bash
# sequential CalculiX queue (one job per call); usage: queue.sh job1 job2 ...
cd "$(dirname "$0")"
for j in "$@"; do
  [ -f "$j.sta" ] && grep -q "0.100000E+01  0.100000E+01" "$j.sta" && continue
  OMP_NUM_THREADS=1 ccx -i "$j" > "$j.log" 2>&1
done

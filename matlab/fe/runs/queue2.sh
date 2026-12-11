#!/bin/bash
# wait for a running job (pid $1) then run the remaining jobs sequentially
cd "$(dirname "$0")"
while kill -0 "$1" 2>/dev/null; do sleep 20; done
shift
for j in "$@"; do
  [ -f "$j.sta" ] && grep -q "0.100000E+01  0.100000E+01" "$j.sta" && continue
  OMP_NUM_THREADS=1 ccx -i "$j" > "$j.log" 2>&1
done

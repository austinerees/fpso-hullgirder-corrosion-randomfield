#!/bin/bash
cd "$(dirname "$0")"
for j in mst3_avg_rs3_fine mst3_slight_rs3; do OMP_NUM_THREADS=1 nice ccx -i "$j" > "$j.log" 2>&1; done

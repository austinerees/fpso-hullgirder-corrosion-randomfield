#!/bin/bash
cd "$(dirname "$0")"
while kill -0 "$1" 2>/dev/null; do sleep 20; done
OMP_NUM_THREADS=1 ccx -i pan_innerbot_d40 > pan_innerbot_d40.log 2>&1

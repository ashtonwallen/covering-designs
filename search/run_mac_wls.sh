#!/bin/sh
# Overnight WLS sweep on the Mac mini. Assumes extract_covers.py --follow is
# already running (started by run_mac.sh); re-runs the sweep to pick up new files.
cd ~/Projects/math-records
mkdir -p runs/sweep_wls
while true; do
  finished=0
  grep -q extracted runs/extract.log && finished=1
  nice -n 10 python3 search/sweep.py runs/keys.txt data/ljcr/extracted runs/sweep_wls \
    --exe search/cover_wls --t0 10 --t1 0 --workers ${WORKERS:-6} --secs ${SECS:-40}
  [ $finished = 1 ] && break
  sleep 30
done
echo SWEEP DONE

#!/bin/sh
# Overnight sweep on the Mac mini: extract incumbents while covers.json is
# still downloading, and keep re-running the sweep so it picks up new files.
cd ~/Projects/math-records
mkdir -p runs/sweep1
nohup python3 search/extract_covers.py --follow data/ljcr/download.log \
  data/ljcr/covers.json data/ljcr/extracted @runs/keys.txt > runs/extract.log 2>&1 &
while true; do
  finished=0
  grep -q extracted runs/extract.log && finished=1
  nice -n 10 python3 search/sweep.py runs/keys.txt data/ljcr/extracted runs/sweep1 \
    --workers ${WORKERS:-6} --secs ${SECS:-40}
  [ $finished = 1 ] && break
  sleep 30
done
echo SWEEP DONE

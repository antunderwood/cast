#!/bin/bash
# Download, verify, retry up to 4 rounds.
cd ${ONT_ROOT:-/home/user/ont}
while pgrep -f scripts/download.sh > /dev/null; do sleep 30; done
for round in 1 2 3 4; do
  python3 scripts/verify_reads.py
  python3 scripts/verify_reads.py | grep -q "BAD 0" && { echo FETCH COMPLETE; exit 0; }
  scripts/download.sh
done
python3 scripts/verify_reads.py; echo FETCH ENDED

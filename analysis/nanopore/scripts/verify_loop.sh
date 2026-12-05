#!/bin/bash
cd ${ONT_ROOT:-/home/user/ont}
while pgrep -f scripts/download.sh > /dev/null; do
  python3 scripts/verify_reads.py $(grep -h "ill checked" download.log | cut -d' ' -f1 | sort -u) > /dev/null
  sleep 300
done

#!/bin/bash
cd ${ONT_ROOT:-/home/user/ont}
isos=$(tail -n +2 meta/samples.tsv | cut -f1)
for i in $isos; do scripts/assemble.sh $i || echo "FAILED $i remask" >> run.log; done
python3 scripts/compare.py work results $isos && scripts/ska_check.sh $isos > results/ska.tsv && echo "REMASK COMPARE DONE" >> run.log

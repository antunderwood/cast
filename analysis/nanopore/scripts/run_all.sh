#!/bin/bash
# Assemble every isolate whose reads are verified, in a fixed order, then compare.
cd ${ONT_ROOT:-/home/user/ont}
isos=$(tail -n +2 meta/samples.tsv | cut -f1)
while true; do
  left=0
  for i in $isos; do
    grep -q "$i ALL DONE" run.log 2>/dev/null && continue
    [ "$(grep -c "^FAILED $i\$" run.log 2>/dev/null)" -ge 2 ] && continue
    left=1
    if [ -f reads/$i.ready ]; then scripts/assemble.sh $i || echo "FAILED $i" >> run.log; fi
  done
  [ $left = 0 ] && break
  pgrep -f fetch_all.sh > /dev/null || { all=1; for i in $isos; do [ -f reads/$i.ready ] || all=0; done; [ $all = 1 ] || { echo "RUN_ALL: missing reads, stopping" >> run.log; break; }; }
  sleep 60
done
python3 scripts/compare.py work results $isos >> run.log 2>&1 && echo "COMPARE DONE" >> run.log

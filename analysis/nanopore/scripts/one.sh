#!/bin/bash
cd ${ONT_ROOT:-/home/user/ont}
scripts/assemble.sh $1 && echo "$1 manual done" >> run.log || echo "FAILED $1 manual" >> run.log

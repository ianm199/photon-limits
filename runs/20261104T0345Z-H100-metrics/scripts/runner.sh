#!/bin/bash
# Runs q/*.sh one at a time in name order (one CUDA process at a time). touch q/STOP to end after the current job.
Q=/workspace/q
while [ ! -e $Q/STOP ]; do
  j=$(ls $Q/*.sh 2>/dev/null | sort | head -1)
  if [ -z "$j" ]; then sleep 5; continue; fi
  b=${j%.sh}; mv "$j" "$b.running"
  echo "$(date -u +%FT%TZ) start $(basename $b)" >> $Q/runner.log
  bash "$b.running" > "$b.log" 2>&1; rc=$?
  if [ $rc = 0 ]; then mv "$b.running" "$b.done"; else mv "$b.running" "$b.failed"; fi
  echo "$(date -u +%FT%TZ) end $(basename $b) rc=$rc" >> $Q/runner.log
done

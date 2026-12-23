#!/bin/sh
# Relaunch every run_point job that left a checkpoint (after a workspace restart). Tag format: D-0.50_w12_chi192_dt0.10_per8
cd "$(dirname "$0")"
for f in ckpt/*.pkl; do
  [ -e "$f" ] || continue
  t=$(basename "$f" .pkl)
  D=$(echo $t | sed 's/^D\([-+0-9.]*\)_w.*/\1/'); W=$(echo $t | sed 's/.*_w\([0-9]*\)_.*/\1/')
  C=$(echo $t | sed 's/.*_chi\([0-9]*\)_.*/\1/'); DT=$(echo $t | sed 's/.*_dt\([0-9.]*\)_.*/\1/'); P=$(echo $t | sed 's/.*_per\([0-9]*\)$/\1/')
  pgrep -f "run_point.py $D $W $C $DT $P" >/dev/null && continue
  echo "resuming $t"; setsid nohup nice -n 5 python3 run_point.py $D $W $C $DT $P >> log_$t.txt 2>&1 &
done

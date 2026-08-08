#!/bin/zsh
BIN=./build/bin/highs-bilevel
CCLW=/Users/work/Development/Repositories/bobilib/collection/interdiction/knapsack-interdiction/cclw
for inst in interdiction40-1 interdiction40-5 interdiction40-7 interdiction45-1 interdiction50-1; do
  out=$($BIN -i $CCLW/$inst -t 60 2>&1)
  st=$(echo $out | grep -E "^  Status" | head -1 | sed 's/.*Status *//')
  obj=$(echo $out | grep -E "^  Primal bound" | head -1 | awk '{print $3}')
  tim=$(echo $out | grep -E "^  Timing" | head -1 | awk '{print $2}')
  echo "$inst | $st $obj ${tim}s"
done

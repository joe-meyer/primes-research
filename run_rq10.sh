#!/bin/bash
# I14: real quadratic fields at X = 1e10 on the desktop, 8 threads, sequential
cd /n/Programming/prime-patterns
for d in 2 5 13 29 3 7; do
  echo "=== d=$d $(date -Is)"
  gpu-angles/target/release/realquad.exe --d $d --x 1e10 --bins-log2 22 --rings 6 --z 100,1000,2154 --threads 8 --out out/rq10 2>&1 | grep -E "^d =|pass|done|panick|rror"
done
echo "=== ALL DONE $(date -Is)"

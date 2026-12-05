#!/bin/bash
# Real quadratic fields, class number 1, X = 1e10 on the desktop (6 threads, below-normal priority).
exec > /n/Programming/prime-patterns/out/rq/run_rq.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
mkdir -p ../out/rq
for d in 2 3 5 6 7 11 13 14 17 21 23 29 33 37 41 53 61 69 77 93; do
  echo "=== d=$d $(date -Is)"
  ./target/release/realquad.exe --d $d --x 1e10 --bins-log2 22 --rings 6 --z 100,1000,2154 --threads 6 --out ../out/rq 2>&1 | grep -E "^d =|done:|panick|rror|MISMATCH"
  ./target/release/arcvar.exe ../out/rq/hist_RQ${d}_1e10 && rm -f ../out/rq/hist_RQ${d}_1e10.bin
done
echo "=== ALL DONE $(date -Is)"
touch ../out/rq/run_rq.done

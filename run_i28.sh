#!/bin/bash
# I28: raw rough sets (z = 100, 1000, 5000) + ideal density for fresh cubic fields 316, 785, 568 at X = 1e9, 8 threads
cd /n/Programming/prime-patterns
for f in 316 785 568; do
  for z in 100 1000 5000; do
    extra=""; [ "$z" = "1000" ] && extra="--liouville"
    echo "=== field $f z=$z $(date -Is)"
    gpu-angles/target/release/cubictorus.exe --params out/params_gen_$f.json --x 1e9 --m-log2 10 --rings 2 --z $z --raw-last $extra --threads 8 --out out/i28/f${f}_z$z 2>&1 | grep -E "^field|pass 0|done|panick|rror"
  done
done
echo "=== ALL DONE $(date -Is)"

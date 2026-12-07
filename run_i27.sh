#!/bin/bash
# I27: raw rough sets (z = 100, 1000, 5000) + ideal density for fresh cubic fields at X = 1e9, 8 threads (desktop stability rule)
cd /n/Programming/prime-patterns
for f in 321 404; do
  for z in 100 1000 5000; do
    extra=""; [ "$z" = "1000" ] && extra="--liouville"
    echo "=== field $f z=$z $(date -Is)"
    gpu-angles/target/release/cubictorus.exe --params out/params_gen_$f.json --x 1e9 --m-log2 10 --rings 2 --z $z --raw-last $extra --threads 8 --out out/i27/f${f}_z$z 2>&1 | grep -E "^field|pass 0|done|panick|rror"
  done
done
echo "=== field 473 liouville (rho) $(date -Is)"
gpu-angles/target/release/cubictorus.exe --params out/params_gen_473.json --x 1e9 --m-log2 10 --rings 2 --z "" --liouville --threads 8 --out out/i27/f473_rho 2>&1 | grep -E "^field|pass 0|done|panick|rror"
echo "=== ALL DONE $(date -Is)"

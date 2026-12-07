#!/bin/bash
# I30: y-smooth-norm counts per torus cell (+ all-point counts) for fields 7, 148, 316 at X = 1e9, 8 threads
cd /n/Programming/prime-patterns
for f in 7 148 316; do
  if [ "$f" = "7" ]; then src="--field 7"; else src="--params out/params_gen_$f.json"; fi
  echo "=== field $f $(date -Is)"
  gpu-angles/target/release/cubictorus.exe $src --x 1e9 --m-log2 10 --rings 2 --z 1000 --smooth 1000000,31623,1000,178 --threads 8 --out out/i30/f$f 2>&1 | grep -E "^field|done|smooth|panick|rror"
done
echo "=== ALL DONE $(date -Is)"

#!/bin/bash
# Q1 on the desktop: field 148, X = 1e9, raw rough set at z = 100 and 5000 (8 threads, desktop stability rule)
cd /n/Programming/prime-patterns
for z in 100 5000; do
  echo "=== field 148 z=$z $(date -Is)"
  gpu-angles/target/release/cubictorus.exe --params out/params_gen_148.json --x 1e9 --m-log2 10 --rings 2 --z $z --raw-last --threads 8 --out out/ctraw_z148/z$z 2>&1 | grep -E "^field|pass|done|panick|rror"
done
echo "=== ALL DONE $(date -Is)"

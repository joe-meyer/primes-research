#!/bin/bash
exec > /n/Programming/prime-patterns/out/ctg/run_desktop2.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
for d in 568 621; do
  echo "=== field $d $(date -Is)"
  ./target-raw/release/cubictorus.exe --params ../out/params_gen_$d.json --x 1e10 --m-log2 11 --rings 6 --z 100,1000,2154 --threads 14 --out ../out/ctg 2>&1 | grep -E "^field|pass|done|panick|rror"
done
echo "=== ALL DONE $(date -Is)"
touch /n/Programming/prime-patterns/out/ctg/run_desktop2.done

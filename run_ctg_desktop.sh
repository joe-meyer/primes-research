#!/bin/bash
# non-cyclic totally real cubic fields, X=1e10, desktop share
exec > /n/Programming/prime-patterns/out/ctg/run_desktop.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
for d in 473 785 148 321 404 316; do
  echo "=== field $d $(date -Is)"
  ./target/release/cubictorus.exe --params ../out/params_gen_$d.json --x 1e10 --m-log2 11 --rings 6 --z 100,1000,2154 --threads 12 --out ../out/ctg 2>&1 | grep -E "^field|pass|CHECK|done|panick|rror"
done
echo "=== ALL DONE $(date -Is)"
touch /n/Programming/prime-patterns/out/ctg/run_desktop.done

#!/bin/bash
exec > /n/Programming/prime-patterns/out/ct/run_ct.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
for f in 7 9; do
  echo "=== field $f $(date -Is)"
  ./target/release/cubictorus.exe --field $f --x 1e10 --m-log2 11 --rings 6 --z 100,1000,2154 --threads 6 --check --out ../out/ct10 2>&1 | grep -E "^field|pass|CHECK|done:|panick|rror"
done
echo "=== ALL DONE $(date -Is)"
touch /n/Programming/prime-patterns/out/ct/run_ct.done

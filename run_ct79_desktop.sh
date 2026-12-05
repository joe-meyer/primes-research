#!/bin/bash
exec > /n/Programming/prime-patterns/out/ct10/run79.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
echo "=== q=79 $(date -Is)"
./target/release/cubictorus.exe --params ../out/params_79.json --x 1e10 --m-log2 11 --rings 6 --z 100,1000,2154 --threads 6 --check --out ../out/ct10 2>&1 | grep -E "^field|pass|CHECK|done:|panick|rror"
echo "=== ALL DONE $(date -Is)"
touch /n/Programming/prime-patterns/out/ct10/run79.done

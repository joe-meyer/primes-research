#!/bin/bash
exec > /n/Programming/prime-patterns/out/qt/run_qt.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
echo "=== qt 1e9 $(date -Is)"
./target/release/quartictorus.exe --x 1e9 --m-log2 7 --rings 6 --z 100,1000,2154 --threads 6 --check --out ../out/qt 2>&1 | grep -E "^Q|pass|CHECK|done:|panick|rror"
echo "=== ALL DONE $(date -Is)"
touch /n/Programming/prime-patterns/out/qt/run_qt.done

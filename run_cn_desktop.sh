#!/bin/bash
# Class-number>1 imaginary quadratic fields at X = 1e11 on the desktop's RX 6700 XT.
# 6 CPU threads, below-normal priority (started via `start /belownormal`), GPU work in short slices (no TDR).
exec > /n/Programming/prime-patterns/out/gpu_desktop/run_cn.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
mkdir -p ../out/gpu_desktop
for d in -20 -24 -35 -40; do
  echo "=== D=$d $(date -Is)"
  ./target/release/angles.exe --threads 6 --disc $d --x 1e11 --z 100,1000,4642 --out ../out/gpu_desktop 2>&1 | grep -E "band [0-9]+/[0-9]+ |done:|shader|panick|error|MISMATCH|lost"
  ./target/release/arcvar.exe ../out/gpu_desktop/hist_D${d#-}_1e11 && rm -f ../out/gpu_desktop/hist_D${d#-}_1e11.bin
done
echo "=== ALL DONE $(date -Is)"
touch ../out/gpu_desktop/run_cn.done

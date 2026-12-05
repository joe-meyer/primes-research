#!/bin/bash
# Second desktop batch: larger class numbers. Starts when the first desktop batch has finished. 6 threads, short GPU slices.
exec > /n/Programming/prime-patterns/out/gpu_desktop/run_cn3.log 2>&1
cd /n/Programming/prime-patterns/gpu-angles
for d in -71 -95 -119 -104; do
  echo "=== D=$d $(date -Is)"
  ./target/release/angles.exe --threads 6 --disc $d --x 1e11 --z 100,1000,4642 --out ../out/gpu_desktop 2>&1 | grep -E "done:|shader|panick|error|MISMATCH|lost|not a"
  ./target/release/arcvar.exe ../out/gpu_desktop/hist_D${d#-}_1e11 && rm -f ../out/gpu_desktop/hist_D${d#-}_1e11.bin
done
echo "=== ALL DONE $(date -Is)"
touch ../out/gpu_desktop/run_cn3.done

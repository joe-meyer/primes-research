#!/bin/bash
# I31 sweep: every validated field in out/i31/fields.json at X = 1e7 (m-log2 8) and 1e8 (m-log2 9); 8 threads; sweep sets + hash-control densities
cd /n/Programming/prime-patterns
for D in $(python -c "import json;print(' '.join(str(f['D']) for f in json.load(open('out/i31/fields.json'))))"); do
  for cfg in "1e7 8 7" "1e8 9 8"; do
    set -- $cfg
    echo "=== field $D X=$1 $(date -Is)"
    gpu-angles/target/release/cubictorus.exe --params out/i31/params_$D.json --x $1 --m-log2 $2 --rings 2 --z 1000 --sweep --hash-control 0.6,0.3,0.15,0.05,0.01 --threads 8 --out out/i31/f${D}_x$3 2>&1 | grep -E "sweep|done|panick|rror"
  done
done
echo "=== ALL DONE $(date -Is)"

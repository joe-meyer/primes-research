#!/bin/bash
# I24: Liouville-weighted histogram, cubic fields 7 and 148 at X = 1e9 (8 threads, desktop stability rule)
cd /n/Programming/prime-patterns
echo "=== field 7 $(date -Is)"
gpu-angles/target/release/cubictorus.exe --field 7 --x 1e9 --m-log2 10 --rings 3 --z "" --liouville --threads 8 --out out/lam7 2>&1 | grep -E "^field|pass|spf|liouville|done|panick|rror"
echo "=== field 148 $(date -Is)"
gpu-angles/target/release/cubictorus.exe --params out/params_gen_148.json --x 1e9 --m-log2 10 --rings 3 --z "" --liouville --threads 8 --out out/lam148 2>&1 | grep -E "^field|pass|spf|liouville|done|panick|rror"
echo "=== ALL DONE $(date -Is)"

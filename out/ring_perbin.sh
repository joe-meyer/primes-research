cd /n/Programming/prime-patterns
for C in law ring; do
 for spec in "out/tgpu/hist_T5_11_1e10 out/params_cyc_11.json 4 16 8" "out/qt/hist_QT17_1e10 out/params_q_17.json 8 64 13" "out/ctgpu/hist_CT733_1e10 out/params_gen_733.json 8 1024 13"; do
  echo "=== CONDUCTOR=$C $spec"; CONDUCTOR=$C MODEL=ngp K=1 python -W ignore ct_hecke_torus.py $spec
 done
done

#!/bin/bash
# poll all machines for finished non-cyclic cubic fields, pull histograms, run ct_delta
cd /n/Programming/prime-patterns
S="-i $HOME/.ssh/id_rsa -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=10"
done_list=" 473 785 148 321 404 316 564 469 "
pull_and_analyze() {  # $1=field
  CTDIR=ctg python ct_delta.py $1 1e10 z2154 2>&1 | grep -E "K=   30|dy\(K=30\)" | head -2
}
while true; do
  # desktop
  if grep -q "hist_CT316_1e10" out/ctg/run_desktop.log 2>/dev/null && [[ "$done_list" != *" 316 "* ]]; then echo "desktop field 316:"; pull_and_analyze 316; done_list="$done_list""316 "; fi
  # desktop second batch
  for d in 568; do
    [[ "$done_list" == *" $d "* ]] && continue
    if grep -q "hist_CT${d}_1e10" out/ctg/run_desktop2.log 2>/dev/null; then echo "desktop field $d:"; pull_and_analyze $d; done_list="$done_list$d "; fi
  done
  # laptop
  for d in 733; do
    [[ "$done_list" == *" $d "* ]] && continue
    if ssh $S meyer@192.168.0.134 "grep -q hist_CT${d}_1e10 ~/pp/run_ctg.log" 2>/dev/null; then
      scp -q $S meyer@192.168.0.134:~/pp/out/ctg/hist_CT${d}_1e10.* out/ctg/ && { echo "laptop field $d:"; pull_and_analyze $d; done_list="$done_list$d "; }
    fi
  done
  # host2
  for d in 564 469; do
    [[ "$done_list" == *" $d "* ]] && continue
    if ssh $S root@host2.joemeyer.me "pct exec 120 -- grep -q hist_CT${d}_1e10 /root/run_ctg_h2.log" 2>/dev/null; then
      ssh $S root@host2.joemeyer.me "pct pull 120 /root/ctg/hist_CT${d}_1e10.bin /root/g_$d.bin; pct pull 120 /root/ctg/hist_CT${d}_1e10.json /root/g_$d.json" 2>/dev/null
      scp -q $S root@host2.joemeyer.me:/root/g_$d.bin out/ctg/hist_CT${d}_1e10.bin && scp -q $S root@host2.joemeyer.me:/root/g_$d.json out/ctg/hist_CT${d}_1e10.json && { echo "host2 field $d:"; pull_and_analyze $d; done_list="$done_list$d "; }
    fi
  done
  # host2 field 621 (exact-norm binary)
  if [[ "$done_list" != *" 621 "* ]] && ssh $S root@host2.joemeyer.me "pct exec 120 -- grep -q hist_CT621_1e10 /root/run_621_h2.log" 2>/dev/null; then
    ssh $S root@host2.joemeyer.me "pct pull 120 /root/ctg/hist_CT621_1e10.bin /root/g_621.bin; pct pull 120 /root/ctg/hist_CT621_1e10.json /root/g_621.json" 2>/dev/null
    scp -q $S root@host2.joemeyer.me:/root/g_621.bin out/ctg/hist_CT621_1e10.bin && scp -q $S root@host2.joemeyer.me:/root/g_621.json out/ctg/hist_CT621_1e10.json && { echo "host2 field 621:"; pull_and_analyze 621; done_list="$done_list""621 "; }
  fi
  # host1 (756, loop already stopped; check file + process gone)
  if [[ "$done_list" != *" 756 "* ]] && ssh $S root@host1.joemeyer.me "pct exec 121 -- test -f /root/ctg/hist_CT756_1e10.json && ! pct exec 121 -- pgrep cubictorus2" 2>/dev/null; then
    ssh $S root@host1.joemeyer.me "pct pull 121 /root/ctg/hist_CT756_1e10.bin /root/h_756.bin; pct pull 121 /root/ctg/hist_CT756_1e10.json /root/h_756.json" 2>/dev/null
    scp -q $S root@host1.joemeyer.me:/root/h_756.bin out/ctg/hist_CT756_1e10.bin && scp -q $S root@host1.joemeyer.me:/root/h_756.json out/ctg/hist_CT756_1e10.json && { echo "host1 field 756:"; pull_and_analyze 756; done_list="$done_list""756 "; }
  fi
  n=$(echo $done_list | wc -w); [ "$n" -ge 12 ] && echo "ALL 12 FIELDS DONE" && break
  sleep 120
done

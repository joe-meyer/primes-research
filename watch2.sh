#!/bin/bash
# remote-only runs: pull finished histograms, run ct_delta.  entries: host:ct:field:dir_remote:log_remote:localdir
cd /n/Programming/prime-patterns
S="-i $HOME/.ssh/id_rsa -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=10"
declare -A done_
items=("host2.joemeyer.me:120:621:ctg:run_621_h2.log:ctgx" "host2.joemeyer.me:120:404:ctgx:queue_h2.log:ctgx" "host2.joemeyer.me:120:733:ctgx:queue_h2.log:ctgx" "host1.joemeyer.me:121:568:ctgx:queue_h1.log:ctgx" "host1.joemeyer.me:121:756:ctg:run_ctg.log:ctg756")
while true; do
  for it in "${items[@]}"; do
    IFS=: read host ct d rdir rlog ldir <<< "$it"
    key="$host$d"; [ -n "${done_[$key]}" ] && continue
    if ssh $S root@$host "pct exec $ct -- grep -q hist_CT${d}_1e10 /root/$rlog" 2>/dev/null; then
      mkdir -p out/$ldir
      ssh $S root@$host "pct pull $ct /root/$rdir/hist_CT${d}_1e10.bin /root/p_$d.bin; pct pull $ct /root/$rdir/hist_CT${d}_1e10.json /root/p_$d.json" 2>/dev/null
      scp -q $S root@$host:/root/p_$d.bin out/$ldir/hist_CT${d}_1e10.bin && scp -q $S root@$host:/root/p_$d.json out/$ldir/hist_CT${d}_1e10.json && {
        echo "$host field $d ($rdir) pass0:"; ssh $S root@$host "pct exec $ct -- grep -E 'pass 0' /root/$rlog" 2>/dev/null | sed 's/rough candidates.*float/... float/' | tail -2
        CTDIR=$ldir python ct_delta.py $d 1e10 z2154 2>&1 | grep -E "K=   30|dy\(K=30\)" | head -2; done_[$key]=1; }
    fi
  done
  [ ${#done_[@]} -ge ${#items[@]} ] && echo ALL_DONE && break
  sleep 120
done

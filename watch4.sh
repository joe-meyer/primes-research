#!/bin/bash
# wait for queue5_h2.sh on host2 (568 and 756 exact, cubictorus4), pull both into out/ctgx
S="-i $HOME/.ssh/id_rsa -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=10"
cd /n/Programming/prime-patterns
until ssh $S root@host2.joemeyer.me 'pct exec 120 -- grep -qE "ALL DONE" /root/queue5_h2.log' 2>/dev/null; do sleep 30; done
for d in 568 756; do
  ssh $S root@host2.joemeyer.me "pct pull 120 /root/ctgx/hist_CT${d}_1e10.bin /root/p_$d.bin; pct pull 120 /root/ctgx/hist_CT${d}_1e10.json /root/p_$d.json" 2>/dev/null
  scp -q $S root@host2.joemeyer.me:/root/p_$d.bin out/ctgx/hist_CT${d}_1e10.bin && scp -q $S root@host2.joemeyer.me:/root/p_$d.json out/ctgx/hist_CT${d}_1e10.json && echo "pulled $d"
done
ssh $S root@host2.joemeyer.me 'pct exec 120 -- cat /root/queue5_h2.log' 2>/dev/null | grep -v WARN | cut -c1-200

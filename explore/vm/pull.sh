#!/bin/bash
# GPU side: copy finished sections from the CPU machine until all have arrived. $1 = internal IP
mkdir -p /ssd/x && cd /ssd/x
while true; do
  F=$(curl -s http://$1:8000/PREP_FINISHED -o /dev/null -w "%{http_code}")
  for i in $(curl -s http://$1:8000/x/ | grep -o '>[A-Z0-9]*\.done<' | tr -d '><' | sed 's/.done//'); do [ -f $i.done ] || echo $i; done > /tmp/todo
  xargs -a /tmp/todo -P 5 -I{} sh -c 'for e in json counts.npz nuc.npz cells.npz 112.npy 56.npy; do curl -sf --retry 3 -O http://'$1':8000/x/{}.$e || exit 1; done; touch {}.done'
  [ "$F" = 200 ] && [ ! -s /tmp/todo ] && break
  sleep 10
done
touch /ssd/PULL_FINISHED

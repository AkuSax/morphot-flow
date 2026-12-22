#!/bin/bash
# Data machine: copy finished feature files from the extra machines. Spot machines can vanish at any time. Args: internal hosts
while true; do
  for h in "$@"; do
    for d in $(curl -s -m 5 http://$h:8000/ | grep -o '>[a-z0-9]*_[0-9]*/<' | tr -d '></'); do
      mkdir -p /ssd/f/$d /ssd/f_tmp
      for f in $(curl -s -m 5 http://$h:8000/$d/ | grep -o '>[A-Z0-9]*\.npy<' | tr -d '><'); do
        [ -f /ssd/f/$d/$f ] || { curl -sf -m 60 -o /ssd/f_tmp/$d.$f http://$h:8000/$d/$f && mv /ssd/f_tmp/$d.$f /ssd/f/$d/$f; }
      done
    done
  done
  sleep 10
done

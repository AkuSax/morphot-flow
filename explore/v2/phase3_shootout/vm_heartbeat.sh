#!/bin/bash
# Detached heartbeat and log sync for a morphot-* VM. Run as root from a startup script.
#
#   bash vm_heartbeat.sh start --dest gs://BUCKET/RUN [--log FILE]... [--interval 30]
#   bash vm_heartbeat.sh stage NAME        # setup, train, score, ...
#   bash vm_heartbeat.sh pid PID           # the worker to watch
#   bash vm_heartbeat.sh stop [STAGE]      # last beat and log sync, then end
#
# Writes DEST/heartbeat.json and DEST/logs/<name>. The loop is a systemd unit, so it is not
# a child of the calling script: a bare `wait` there cannot block on it, and a dropped SSH
# session cannot kill it. Failures here never stop the job.
set -u
export HB_DIR=${HB_DIR:-/var/tmp/morphot-heartbeat}
UNIT=${HB_UNIT:-morphot-heartbeat}
SHUTDOWN_FILE=${HB_SHUTDOWN_FILE:-/run/systemd/shutdown/scheduled}

put() { timeout 120 gcloud storage cp -q "$1" "$2" </dev/null >/dev/null 2>&1; }
conf() { cat "$HB_DIR/$1" 2>/dev/null; }

vm_id() {
    [ -s "$HB_DIR/vm_id" ] || curl -sf -m 5 -H 'Metadata-Flavor: Google' \
        http://metadata.google.internal/computeMetadata/v1/instance/id >"$HB_DIR/vm_id" 2>/dev/null
    conf vm_id | tr -cd '0-9'
}

cpu_pct() {     # average since the previous beat; null on the first
    local _ u n s i w q sq st rest total idle prev_total prev_idle
    read -r _ u n s i w q sq st rest </proc/stat
    total=$((u + n + s + i + ${w:-0} + ${q:-0} + ${sq:-0} + ${st:-0}))
    idle=$((i + ${w:-0}))
    prev_total=0 prev_idle=0
    [ -s "$HB_DIR/cpu_prev" ] && read -r prev_total prev_idle <"$HB_DIR/cpu_prev"
    echo "$total $idle" >"$HB_DIR/cpu_prev"
    awk -v t=$((total - ${prev_total:-0})) -v i=$((idle - ${prev_idle:-0})) -v p="${prev_total:-0}" \
        'BEGIN { if (p == 0 || t <= 0) print "null"; else printf "%.1f\n", 100 * (t - i) / t }'
}

gpu_pct() {     # busiest GPU; null without one
    timeout 20 nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null |
        awk '$1 ~ /^[0-9.]+$/ { n++; if ($1 > m) m = $1 } END { if (n) print m + 0; else print "null" }'
}

pid_alive() {   # null until a worker is registered; a zombie counts as dead
    local pid
    pid=$(conf pid | tr -cd '0-9')
    if [ -z "$pid" ]; then echo null
    elif [ -d "/proc/$pid" ] && ! grep -qs '^State:[[:space:]]*Z' "/proc/$pid/status"; then echo true
    else echo false; fi
}

shutdown_at() {
    local usec
    usec=$(sed -n 's/^USEC=\([0-9]\{7,\}\)$/\1/p' "$SHUTDOWN_FILE" 2>/dev/null)
    if [ -n "$usec" ]; then date -u -d "@$((usec / 1000000))" '+"%Y-%m-%dT%H:%M:%SZ"'
    else echo null; fi
}

beat() {
    local dest log name
    dest=$(conf dest)
    [ -n "$dest" ] || return 1
    printf '{"utc_ts":"%s","vm_id":"%s","stage":"%s","pid_alive":%s,"cpu_pct":%s,"gpu_pct":%s,"nproc":%s,"shutdown_at":%s}\n' \
        "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$(vm_id)" "$(conf stage | tr -cd 'A-Za-z0-9 ._:/-' | cut -c1-80)" \
        "$(pid_alive)" "$(cpu_pct)" "$(gpu_pct)" "$(nproc)" "$(shutdown_at)" >"$HB_DIR/heartbeat.$$.tmp"
    mv -f "$HB_DIR/heartbeat.$$.tmp" "$HB_DIR/heartbeat.json"
    put "$HB_DIR/heartbeat.json" "$dest/heartbeat.json"
    while IFS= read -r log; do
        [ -f "$log" ] || continue
        name=$(basename "$log")
        # Upload a copy: gcloud can reject a file that grows during the upload.
        cp -f "$log" "$HB_DIR/sync/$name" 2>/dev/null && put "$HB_DIR/sync/$name" "$dest/logs/$name"
    done <"$HB_DIR/logs"
    return 0
}

cmd=${1:-help}
[ $# -gt 0 ] && shift
case "$cmd" in
start)
    dest= interval=30 logs=()
    while [ $# -gt 0 ]; do
        case "$1" in
        --dest) dest=${2%/}; shift 2 ;;
        --log) logs+=("$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"); shift 2 ;;
        --interval) interval=$2; shift 2 ;;
        *) echo "vm_heartbeat: unknown option $1" >&2; exit 64 ;;
        esac
    done
    case "$dest" in gs://*) ;; *) echo "vm_heartbeat: --dest gs://... is required" >&2; exit 64 ;; esac
    self=$(cd "$(dirname "$0")" && pwd)/$(basename "$0")
    mkdir -p "$HB_DIR/sync"
    systemctl stop "$UNIT" >/dev/null 2>&1
    rm -f "$HB_DIR/pid" "$HB_DIR/cpu_prev" "$HB_DIR/vm_id"
    echo "$dest" >"$HB_DIR/dest"
    echo "$interval" >"$HB_DIR/interval"
    echo setup >"$HB_DIR/stage"
    printf '%s\n' "${logs[@]+"${logs[@]}"}" >"$HB_DIR/logs"
    systemd-run --quiet --collect --unit="$UNIT" --property=Restart=always --property=RestartSec=5 \
        --setenv=PATH="$PATH" --setenv=HOME="${HOME:-/root}" --setenv=HB_DIR="$HB_DIR" \
        /bin/bash "$self" loop </dev/null
    ;;
stage) echo "${1:-}" >"$HB_DIR/stage" ;;
pid) echo "${1:-}" >"$HB_DIR/pid" ;;
stop)
    systemctl stop "$UNIT" >/dev/null 2>&1
    [ -n "${1:-}" ] && echo "$1" >"$HB_DIR/stage"
    beat
    ;;
beat) beat ;;
loop)
    while true; do
        beat
        sleep "$(conf interval || echo 30)"
    done
    ;;
*) sed -n '2,12p' "$0"; exit 64 ;;
esac

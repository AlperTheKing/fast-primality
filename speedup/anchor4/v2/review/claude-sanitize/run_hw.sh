#!/bin/bash
# High-water marks of the pool, the slot table, the component scratch and the anchor strings
# (bin/a4v2-hw), over input files and option sets.  usage: run_hw.sh OUT FILE... ; option sets
# are read from the environment variable OPTSETS (one set per line) or default to the list below.
D=../../../../../speedup/anchor4/v2/review/claude-sanitize
cd "$D"
out="$1"; shift
: "${OPTSETS:=
-J
-S
-P
-P -J
-k 256
-k 256 -J
-k 64
--no-ladder -J
-k 1024 -J --no-fallback
-k 4096 -J --no-fallback
-k 4096 -P -J --no-fallback
-k 4096 -S --no-fallback
-k 4096 --no-fallback
-k 4096 -J --no-fallback --no-lift --no-dyadic --no-learn --no-ladder
-k 2048 -J --no-fallback -B 1048576
-k 4096 -J --no-fallback -B 1048576}"
: > "$out"
while IFS= read -r opts; do
    for f in "$@"; do
        # shellcheck disable=SC2086
        bin/a4v2-hw -v --seeded $opts < "$f" 2> logs/hw_run.$$.err > logs/hw_run.$$.out
        rc=$?
        printf '%-70s %-22s rc=%d %s ' "[$opts]" "$(basename "$f")" "$rc" "$(awk '{print $1}' logs/hw_run.$$.out | sort | uniq -c | tr '\n' ' ' | tr -s ' ')" >> "$out"
        awk -f hw_summary.awk logs/hw_run.$$.err >> "$out"
        grep -v '^HW ' logs/hw_run.$$.err | head -3 >> "$out"
    done
done <<< "$OPTSETS"
rm -f logs/hw_run.$$.err logs/hw_run.$$.out

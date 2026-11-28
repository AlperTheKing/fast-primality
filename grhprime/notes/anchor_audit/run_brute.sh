#!/bin/sh
# run_brute.sh BIN LO HI NCHUNK OUT
# Runs brute over [LO, HI) in NCHUNK pieces of roughly equal work (work ~ N per N),
# at most NPROC (default 4) processes at a time, and concatenates the pieces in order into OUT.
set -e
BIN="$1"; LO="$2"; HI="$3"; NCH="$4"; OUT="$5"
TMP="$OUT.parts"
mkdir -p "$TMP"
python3 - "$LO" "$HI" "$NCH" > "$TMP/ranges" <<'EOF'
import sys
lo, hi, n = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
b = [int((lo * lo + (hi * hi - lo * lo) * i / n) ** 0.5) for i in range(n + 1)]
b[0], b[-1] = lo, hi
for i in range(n):
    print(i, b[i], b[i + 1])
EOF
xargs -P "${NPROC:-4}" -L 1 sh -c 'nice -n 5 "$0" "$2" "$3" > "$4/part.$(printf %03d "$1")"' "$BIN" < "$(awk -v t="$TMP" '{print $1, $2, $3, t}' "$TMP/ranges" > "$TMP/args"; echo "$TMP/args")"
cat "$TMP"/part.* > "$OUT"
rm -rf "$TMP"

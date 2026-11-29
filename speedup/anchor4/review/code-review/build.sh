#!/bin/bash
# Reviewer's build: plain binary, sanitizer binary, white-box harness (plain + sanitizer).
# Writes only into this folder.  a4_copy.c = ../../a4.c with main() renamed, nothing else.
set -e
cd "$(dirname "$0")"
A4DIR=$(cd ../.. && pwd)
GMP=/opt/homebrew/opt/gmp
cc -isystem $GMP/include -O2 -std=c11 "$A4DIR/a4.c" -L$GMP/lib -lgmp -lm -o a4
cc -isystem $GMP/include -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -std=c11 "$A4DIR/a4.c" -L$GMP/lib -lgmp -lm -o a4-asan
sed 's/^int main(int argc, char \*\*argv)$/int a4_original_main(int argc, char **argv)/' "$A4DIR/a4.c" > a4_copy.c
if ! diff <(sed 's/^int a4_original_main(/int main(/' a4_copy.c) "$A4DIR/a4.c" >/dev/null 2>&1; then
    echo "a4_copy.c differs from a4.c in more than the name of main" >&2
fi
grep -c 'a4_original_main' a4_copy.c
cc -isystem $GMP/include -I"$A4DIR" -O2 -std=c11 -Wno-deprecated-declarations harness.c -L$GMP/lib -lgmp -lm -o harness
cc -isystem $GMP/include -I"$A4DIR" -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -std=c11 -Wno-deprecated-declarations harness.c -L$GMP/lib -lgmp -lm -o harness-asan
echo built

#!/bin/sh
# Builds the reviewer binaries from the CURRENT ../../a4.c.  Writes only into this directory.
set -e
cd "$(dirname "$0")"
GMP=${GMP_PREFIX:-/opt/homebrew/opt/gmp}
# 1. the unmodified test
( cd ../.. && cc -isystem $GMP/include -O2 -std=c11 a4.c -L$GMP/lib -lgmp -lm -o review/verify-literature-practice-1/a4 )
# 2. harness: same source, main renamed, kernel include path adjusted for this directory
sed -e 's|"../../grhprime/notes/frobenius/sqft3_fast.c"|"../../../../grhprime/notes/frobenius/sqft3_fast.c"|' \
    -e 's|^int main(int argc, char \*\*argv)$|int a4_cli_main(int argc, char **argv)|' ../../a4.c > a4_lib.c
grep -q 'a4_cli_main' a4_lib.c
cc -isystem $GMP/include -O2 -std=c11 -Wno-unused-function opbench.c -L$GMP/lib -lgmp -lm -o opbench
shasum -a 256 ../../a4.c a4_lib.c | sed 's/^/# /'

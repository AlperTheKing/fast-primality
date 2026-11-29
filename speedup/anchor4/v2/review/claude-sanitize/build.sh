#!/bin/bash
# Builds every binary used by this review into bin/.  Sources: src/a4v2.c is a4v2.c with
# only the kernel include path made absolute; src/a4v2_sep.c and src/a4v2_hw.c are
# instrumented copies made by mk_variants.py (see that file for what they change).
set -e
D=../../../../../speedup/anchor4/v2/review/claude-sanitize
cd "$D"
GMPI="-isystem /opt/homebrew/opt/gmp/include"
GMPL="-L/opt/homebrew/opt/gmp/lib -lgmp -lm"
W="-Wall -Wextra -Wno-unused-function"
what="${1:-all}"

b() { # name, source, flags...
    local name="$1" src="$2"; shift 2
    echo "== $name: cc $* $src"
    cc $GMPI "$@" "$src" $GMPL -o "bin/$name"
}

if [ "$what" = all ] || [ "$what" = base ]; then
    b a4v2-plain src/a4v2.c -O3 -std=c11 $W
    # the flags of the Makefile target target/a4v2-san
    b a4v2-asan src/a4v2.c -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer
    # more checks: unsigned overflow, implicit conversions, float division, local bounds, nullability
    b a4v2-int src/a4v2.c -O1 -g -std=c11 -fsanitize=address,undefined,integer,float-divide-by-zero,local-bounds,nullability -fno-omit-frame-pointer
    # uninitialised automatic variables get a pattern (0xAA.. bytes), no sanitizer
    b a4v2-pattern src/a4v2.c -O3 -std=c11 -ftrivial-auto-var-init=pattern
    b a4v2-zero src/a4v2.c -O3 -std=c11 -ftrivial-auto-var-init=zero
    b a4v2-O0 src/a4v2.c -O0 -g -std=c11
fi
if [ "$what" = all ] || [ "$what" = variants ]; then
    python3 mk_variants.py
    # every pool_get is its own heap block (redzones between the sub-buffers of the pool)
    b a4v2-sep-asan src/a4v2_sep.c -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer
    # the same with the checked mpn wrappers and the contract lines (src/mpn_shim.h)
    b a4v2-shim-asan src/a4v2_sep.c -DA4_MPN_SHIM -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer
    # original pool layout with the checked mpn wrappers
    b a4v2-shim0-asan src/a4v2_shim0.c -DA4_MPN_SHIM -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer
    # scratch scrambled at function entry: original layout without sanitizer, separate blocks with everything
    b a4v2-scr src/a4v2_shim0.c -DA4_SCRAMBLE -O2 -g -std=c11
    b a4v2-shim-scr-asan src/a4v2_sep.c -DA4_MPN_SHIM -DA4_SCRAMBLE -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer
    # the same without sanitizer; A4_FILL=<byte> chooses the fill of fresh pool memory
    b a4v2-sep src/a4v2_sep.c -O2 -g -std=c11
    # pool and slot high-water marks on stderr
    b a4v2-hw src/a4v2_hw.c -O2 -g -std=c11
fi
ls -la bin

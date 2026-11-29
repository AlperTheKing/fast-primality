#!/usr/bin/env python3
"""
make_harness.py -- build a copy of a4v2.c whose "count" command can
  (1) take the ring elements from a list (env A4_ZLIST = file of "x0 x1" lines)
      instead of enumerating all n^2-1 of them, and
  (2) write every element that ring_accept accepts to a file (env A4_ZOUT).
Nothing else is changed: the plan, the anchors, the sampling rule (Jacobi symbol of the
norm) and ring_accept are the code of ../../a4v2.c.  The original file is only read.
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "a4v2.c")
DST = os.path.join(HERE, "a4v2_zlist.c")

src = open(SRC).read()


def replace_once(text, old, new):
    assert text.count(old) == 1, "pattern not found exactly once:\n" + old
    return text.replace(old, new)


src = replace_once(src, '#include "../../../grhprime/notes/frobenius/sqft3_fast.c"',
                   '#include "../../../../../grhprime/notes/frobenius/sqft3_fast.c"')

old_head = """    for (unsigned long x0 = 0; x0 < (a4_probe ? 0 : n); x0++)
        for (unsigned long x1 = 0; x1 < n; x1++) {
            if (!x0 && !x1)
                continue;
"""
new_head = """    FILE *zf = getenv("A4_ZLIST") ? fopen(getenv("A4_ZLIST"), "r") : NULL;
    FILE *zo = getenv("A4_ZOUT") ? fopen(getenv("A4_ZOUT"), "w") : NULL;
    if (getenv("A4_ZLIST") && !zf)
        die("cannot open A4_ZLIST");
    unsigned long x0 = 0, x1 = 0;
    int zfirst = 1;
    for (;;) {
            if (zf) {
                if (fscanf(zf, "%lu %lu", &x0, &x1) != 2)
                    break;
                if (x0 >= n || x1 >= n)
                    die("A4_ZLIST: element out of range");
            } else {
                if (a4_probe)
                    break;
                if (!zfirst && ++x1 == n) {
                    x1 = 0;
                    if (++x0 == n)
                        break;
                }
                zfirst = 0;
            }
            if (!x0 && !x1)
                continue;
"""
src = replace_once(src, old_head, new_head)

old_acc = """            bool later = ring_accept(S);
            if (later)
                racc2++;
"""
new_acc = """            bool later = ring_accept(S);
            if (later)
                racc2++;
            if (later && zo)
                fprintf(zo, "%lu %lu\\n", x0, x1);
"""
src = replace_once(src, old_acc, new_acc)

old_tail = """    S->learn_now = 0;
    mpz_set(S->E, Elater);
    /* scalar rounds after the root g at q has been learnt: the same test with one more anchor */
"""
new_tail = """    if (zf)
        fclose(zf);
    if (zo)
        fclose(zo);
    S->learn_now = 0;
    mpz_set(S->E, Elater);
    /* scalar rounds after the root g at q has been learnt: the same test with one more anchor */
"""
src = replace_once(src, old_tail, new_tail)

open(DST, "w").write(src)
cmd = ["cc", "-isystem", "/opt/homebrew/opt/gmp/include", "-I", os.path.join(HERE, "..", ".."),
       "-O3", "-std=c11", "-Wall", "-Wextra", "-Wno-unused-function", DST,
       "-L/opt/homebrew/opt/gmp/lib", "-lgmp", "-lm", "-o", os.path.join(HERE, "a4v2_zlist")]
print(" ".join(cmd))
sys.exit(subprocess.call(cmd))

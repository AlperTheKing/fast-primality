#!/usr/bin/env python3
"""Make the two copies of ../../a4v2.c that the harnesses #include.

  a4v2_copy.c       verbatim, except: the kernel include path (relative to this directory)
                    and the name of main()
  a4v2_hook_copy.c  the same, plus ONE call site changed: where `a4v2 count` calls
                    a4_count() in place of the random rounds, the copy calls harness_hook()
                    (prototype inserted before a4_decide).  Nothing else differs, so the
                    state that the hook sees is the state a4_decide prepared.

Every substitution must match exactly once; the unified diffs go to logs/copy_*.diff.
"""
import difflib, hashlib, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "a4v2.c")


def sub_once(text, old, new):
    if text.count(old) != 1:
        sys.exit("pattern does not occur exactly once: %r (%d)" % (old, text.count(old)))
    return text.replace(old, new)


def main():
    src = open(SRC).read()
    open(os.path.join(HERE, "a4v2_snapshot.c"), "w").write(src)
    md5 = hashlib.md5(src.encode()).hexdigest()
    base = sub_once(src, '#include "../../../grhprime/notes/frobenius/sqft3_fast.c"',
                    '#include "../../../../../grhprime/notes/frobenius/sqft3_fast.c"')
    base = sub_once(base, "\nint main(int argc, char **argv)\n", "\nint a4v2_main_unused(int argc, char **argv)\n")
    hook = sub_once(base, "\nstatic int a4_decide(const mpz_t n, int k_target, a4_result_t *out)\n",
                    "\nstatic void harness_hook(a4_t *S, int R, int r, int fewer, unsigned q, size_t *slot_used);\n"
                    "static int a4_decide(const mpz_t n, int k_target, a4_result_t *out)\n")
    hook = sub_once(hook, "        a4_count(S, R, r, fewer, q, &slot_used);\n", "        harness_hook(S, R, r, fewer, q, &slot_used);\n")
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    for name, text in (("a4v2_copy.c", base), ("a4v2_hook_copy.c", hook)):
        open(os.path.join(HERE, name), "w").write(text)
        diff = "".join(difflib.unified_diff(src.splitlines(True), text.splitlines(True), "a4v2.c", name, n=0))
        open(os.path.join(HERE, "logs", "copy_" + name + ".diff"), "w").write(diff)
    open(os.path.join(HERE, "logs", "source.md5"), "w").write("a4v2.c md5 %s, %d lines\n" % (md5, src.count("\n")))
    print("a4v2.c md5", md5, "lines", src.count("\n"))


if __name__ == "__main__":
    main()

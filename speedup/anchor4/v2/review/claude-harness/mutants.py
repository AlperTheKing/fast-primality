#!/usr/bin/env python3
"""Do the tests of this directory notice a wrong membership function?

Each mutant is the snapshot of a4v2.c with ONE change of the kind the task asks about
(an early return that accepts on an order test instead of a table hit, a wrong height
bound in the lifted condition, a broken giant step, ...).  The mutated copies are built
in mut/<name>/ and the quick tests run against them.  A mutant is "killed" when a test
reports a disagreement with the definition (or the harness aborts).  Nothing outside
this directory is touched.

usage: mutants.py [name ...]
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
GMP = os.environ.get("GMP_PREFIX", "/opt/homebrew/opt/gmp")
MUTANTS = [
    ("s_member_order_at_last_digit",
     "accept at the last digit of s_member when cur^q = 1, without the table (true for a prime n only)",
     "        long c = s_digit(S, A, e);\n        if (c < 0)\n            return false;\n        if (i == 0 && primitive && c == 0)\n            return false;\n        if (i + 1 == A->kap)\n            return true;\n        if (c) {\n            m_pow_u64(C, e, A->hinv",
     "        if (i + 1 == A->kap && !(i == 0 && primitive)) {\n            m_pow_u64(C, S->s3, e, A->q, S->s4);\n            return mpn_cmp(S->s3, C->one, k) == 0;\n        }\n        long c = s_digit(S, A, e);\n        if (c < 0)\n            return false;\n        if (i == 0 && primitive && c == 0)\n            return false;\n        if (i + 1 == A->kap)\n            return true;\n        if (c) {\n            m_pow_u64(C, e, A->hinv",
     ["member", "ring"]),
    ("t_member_order_at_last_digit",
     "the same in t_member",
     "        long c = t_digit(S, A, &e);\n        if (c < 0)\n            return false;",
     "        if (i + 1 == A->kap && !(i == 0 && primitive)) {\n            elt w = S->tab[0], w2 = S->tab[1];\n            r_pow_u64(C, &w, &e, A->q, &w2);\n            return mpn_cmp(w.e0, C->one, k) == 0 && mpn_zero_p(w.e1, k);\n        }\n        long c = t_digit(S, A, &e);\n        if (c < 0)\n            return false;",
     ["member"]),
    ("lifted_scalar_one_more_height",
     "lifted_scalar allows one more power of q than v - j",
     "        if (height == A->gap)\n            return false;\n        m_pow_u64(C, top, top, A->q, S->s4);",
     "        if (height > A->gap)\n            return false;\n        m_pow_u64(C, top, top, A->q, S->s4);",
     ["lifted"]),
    ("lifted_torus_adjusted_not_raised",
     "lifted_torus tests y instead of y^(q^l)",
     "        r_pow_u64(C, &adjusted, &adjusted, A->q, &S->r3);\n",
     "",
     ["lifted"]),
    ("lifted_scalar_top_from_q",
     "lifted_scalar starts the height count from y^q instead of y^(q^j)",
     "    m_pow_u64(C, top, y, A->Q, S->s4);",
     "    m_pow_u64(C, top, y, A->q, S->s4);",
     ["lifted"]),
    ("torus_giant_not_inverted",
     "anchor_build: the giant step of the torus table is h1^T instead of h1^(-T)",
     "        r_conj(C, &gi, &gi);\n",
     "",
     ["member"]),
    ("s_digit_one_giant_step_less",
     "s_digit stops two giant steps early",
     "    for (uint64_t i = 0; i <= steps; i++) {\n        uint32_t pos = hash_limb(y[0], A->mask);",
     "    for (uint64_t i = 0; i + 1 < steps; i++) {\n        uint32_t pos = hash_limb(y[0], A->mask);",
     ["member"]),
    ("t_digit_first_coordinate_only",
     "t_digit (linear table) compares the first coordinate only",
     "            if (mpn_cmp(A->baby + 2 * (size_t)j * k, e->e0, 2 * k) == 0)\n                return (long)j;",
     "            if (mpn_cmp(A->baby + 2 * (size_t)j * k, e->e0, k) == 0)\n                return (long)j;",
     ["member"]),
    ("joint_member_order_test",
     "joint_member accepts when the scalar has order dividing 2^s (true for a prime n only)",
     "    return s_member(S, &S->sa[0], S->s6, 0);",
     "    for (int i = 0; i < S->sa[0].kap; i++)\n        mmul(C, S->s6, S->s6, S->s6);\n    return mpn_cmp(S->s6, C->one, C->k) == 0;",
     ["ring"]),
    ("joint_member_without_inverse",
     "joint_member forgets the factor a^(-(u-1)/2)",
     "    mmul(C, S->s6, S->s6, S->joint_inverse);\n",
     "",
     ["ring"]),
    ("ring_round_two_part_not_primitive",
     "the ring round does not ask for an odd power at the prime 2 (condition 3)",
     "    if (!scalar_membership(S, S->s6, 1)) {",
     "    if (!scalar_membership(S, S->s6, 0)) {",
     ["ring"]),
    ("joint_member_half_exponent",
     "joint_member uses f/2 rounded up for the norm of z",
     "    m_pow_window(C, &S->W, S->s2, S->s6, S->joint_odd_half);",
     "    mpz_add_ui(S->t1, S->joint_odd_half, 1);\n    m_pow_window(C, &S->W, S->s2, S->s6, S->t1);",
     ["ring"]),
]
# Changes that the reviewer believes do NOT change the accepted set (redundant conditions);
# they are expected to survive.  Run with: mutants.py equivalent
EQUIVALENT = [
    ("lifted_scalar_no_generator_flag",
     "lifted_scalar: no generator condition at positive height (implied by the least height and membership)",
     "    return s_member(S, A, adjusted, primitive || height > 0);",
     "    return s_member(S, A, adjusted, primitive);",
     ["lifted", "ring"]),
    ("lifted_torus_no_generator_flag",
     "lifted_torus: the same",
     "    return t_member(S, A, &adjusted, primitive || height > 0);",
     "    return t_member(S, A, &adjusted, primitive);",
     ["lifted", "ring"]),
    ("joint_member_no_zero_test",
     "joint_member: no test of the first coordinate of U (implied by Frobenius and condition 3 at full level)",
     "    if (!mpn_zero_p(S->U.e0, C->k))\n        return false;\n",
     "",
     ["ring"]),
]
TESTS = {"member": ["test_member.py", "quick", "4"], "lifted": ["test_lifted.py", "quick", "4"], "ring": ["test_ring.py", "all", "quick", "4"]}


def sub_once(text, old, new):
    if text.count(old) != 1:
        sys.exit("pattern does not occur exactly once: %r (%d)" % (old[:60], text.count(old)))
    return text.replace(old, new)


def main():
    only = sys.argv[1:]
    if only == ["equivalent"]:
        only = []
        MUTANTS[:] = EQUIVALENT
    base = open(os.path.join(HERE, "a4v2_copy.c")).read()
    hook = open(os.path.join(HERE, "a4v2_hook_copy.c")).read()
    killed = 0
    todo = [m for m in MUTANTS if not only or m[0] in only]
    for name, what, old, new, tests in todo:
        d = os.path.join(HERE, "mut", name)
        os.makedirs(os.path.join(d, "bin"), exist_ok=True)
        rel = '#include "../../../../../grhprime/notes/frobenius/sqft3_fast.c"'
        absolute = '#include "%s"' % os.path.realpath(os.path.join(HERE, "../../../../../grhprime/notes/frobenius/sqft3_fast.c"))
        for fname, text in (("a4v2_copy.c", base), ("a4v2_hook_copy.c", hook)):
            open(os.path.join(d, fname), "w").write(sub_once(sub_once(text, old, new), rel, absolute))
        for src, out in (("harness_fn.c", "harness_fn"), ("harness_hook.c", "harness_hook")):
            if out == "harness_fn" and tests == ["ring"]:
                continue
            if out == "harness_hook" and "ring" not in tests:
                continue
            # the harness source includes "a4v2_copy.c" by name: the mutant directory comes first on the include path
            cmd = ["cc", "-I", d, "-isystem", GMP + "/include", "-iquote", os.path.join(HERE, "..", ".."), "-O1", "-std=c11", "-w",
                   "-include", os.path.join(d, "a4v2_hook_copy.c" if "hook" in out else "a4v2_copy.c"),
                   "-D", "A4_MUTANT_PREINCLUDED", os.path.join(HERE, src), "-L" + GMP + "/lib", "-lgmp", "-lm", "-o", os.path.join(d, "bin", out)]
            subprocess.run(cmd, check=True)
        verdicts = []
        for t in tests:
            env = dict(os.environ, A4_HARNESS_BIN=os.path.join(d, "bin"))
            r = subprocess.run([sys.executable] + TESTS[t], cwd=HERE, env=env, capture_output=True, text=True)
            lines = [l for l in r.stdout.splitlines() if "disagreements" in l]
            n = sum(int(l.split(":")[1]) for l in lines) if lines else -1
            verdicts.append((t, r.returncode, n))
        # killed = a test reported disagreements; a test that stops without a count is shown as "aborted"
        # (the harness or a Python-side sanity check stopped) and counts as noticed, but is listed as such
        dead = any(rc != 0 for _, rc, _ in verdicts)
        killed += dead
        print("%-34s %-8s %s   [%s]" % (name, "KILLED" if dead else "SURVIVED",
                                        ", ".join("%s: %s" % (t, ("%d disagreements" % n) if n >= 0 else "aborted") for t, rc, n in verdicts), what))
        sys.stdout.flush()
    print("mutants killed: %d of %d" % (killed, len(todo)))
    return 0 if killed == len(todo) else 1


if __name__ == "__main__":
    sys.exit(main())

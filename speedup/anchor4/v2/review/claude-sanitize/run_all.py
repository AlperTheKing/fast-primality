#!/usr/bin/env python3
"""Job matrix of the sanitizer review: at most 4 processes at a time.

usage: run_all.py GROUP...     groups: g1 g2 g3 g3h g4 g5 g6 g7 g9 (see the functions below)
Every job writes logs/runs/<group>/<id>.out and .err and one line of logs/manifest_<group>.tsv:
    id, build, key (what is compared between builds), return code, seconds, command
summarize.py reads the manifests.
"""
import os, shlex, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
V2 = os.path.normpath(os.path.join(HERE, "..", ".."))
IN = os.path.join(HERE, "in")
SAN = {
    "ASAN_OPTIONS": "detect_stack_use_after_return=1:strict_string_checks=1:halt_on_error=1",
    "UBSAN_OPTIONS": "print_stacktrace=1:halt_on_error=0",
}
MALLOC = {"MallocScribble": "1", "MallocPreScribble": "1", "MallocGuardEdges": "1"}
B = lambda name: os.path.join(HERE, "bin", name)
BUILDS = {
    # name: (argv prefix, extra environment)
    "plain": ([B("a4v2-plain")], {}),
    "author": ([os.path.join(V2, "target", "a4v2")], {}),
    "asan": ([B("a4v2-asan")], SAN),
    "int": ([B("a4v2-int")], dict(SAN, UBSAN_OPTIONS="print_stacktrace=0:halt_on_error=0")),
    "sep-asan": ([B("a4v2-sep-asan")], SAN),
    "shim-asan": ([B("a4v2-shim-asan")], SAN),
    "shim0-asan": ([B("a4v2-shim0-asan")], SAN),
    "shim-scr-asan": ([B("a4v2-shim-scr-asan")], SAN),
    "scr": ([B("a4v2-scr")], {}),
    "sep:00": ([B("a4v2-sep")], {"A4_FILL": "00"}),
    "sep:ff": ([B("a4v2-sep")], {"A4_FILL": "ff"}),
    "sep:rand": ([B("a4v2-sep")], {"A4_FILL": "rand"}),
    "pattern": ([B("a4v2-pattern")], {}),
    "zero": ([B("a4v2-zero")], {}),
    "O0": ([B("a4v2-O0")], {}),
    "plain+malloc": ([B("a4v2-plain")], MALLOC),
    "author+malloc": ([os.path.join(V2, "target", "a4v2")], MALLOC),
    "gmalloc-sep": ([os.path.join(HERE, "run_gmalloc.sh"), B("a4v2-sep")], {}),
    "gmalloc-b-sep": ([os.path.join(HERE, "run_gmalloc.sh"), "-b", B("a4v2-sep")], {}),
    "gmalloc-plain": ([os.path.join(HERE, "run_gmalloc.sh"), B("a4v2-plain")], {}),
    "gmalloc-author": ([os.path.join(HERE, "run_gmalloc.sh"), os.path.join(V2, "target", "a4v2")], {}),
}
BASE9 = ["", "-P", "-S", "-J", "-P -J", "-k 256", "-k 256 -J", "-k 64", "--no-ladder -J"]
JOBS = []


def job(group, build, key, opts, stdin=None, args=()):
    JOBS.append((group, build, key, shlex.split(opts) + list(args), stdin))


def numbers(name):
    return open(os.path.join(IN, name)).read().split()


def g1():
    """the option sets of the task, as given (OS coins), sanitizer build of the Makefile flags"""
    for o in BASE9 + ["--seeded"]:
        for f in ("holdout_512", "holdout_1024", "holdout_2048", "holdout_4096", "holdout_8192"):
            job("g1", "asan", "%s|%s" % (o, f), o, stdin=f + ".txt")


def g2():
    """holdouts, seeded and verbose: outputs must be equal in every build"""
    for o in BASE9:
        for f in ("holdout_512", "holdout_1024", "holdout_2048", "holdout_4096_5", "holdout_8192_2"):
            builds = ["plain", "shim-scr-asan", "sep:rand", "int"]
            if f in ("holdout_512", "holdout_1024"):
                builds += ["scr", "sep:ff", "pattern", "O0", "plain+malloc", "author+malloc", "gmalloc-sep", "gmalloc-plain"]
            for b in builds:
                job("g2", b, "%s|%s" % (o, f), "-v --seeded " + o, stdin=f + ".txt")


LIGHT = BASE9 + [
    "--no-lift", "--no-dyadic", "--no-learn", "--no-sqft3", "--no-trial", "--no-fallback", "-S --no-fallback",
    "-J --no-fallback", "-P -J --no-fallback", "--force-dyadic --no-fallback", "--force-dyadic -S --no-fallback -k 40",
    "--no-trial -J --no-fallback -k 40", "-B 1048576 -J", "-B 3 --no-sqft3", "-B 1 --no-sqft3 --no-fallback", "-k 1",
    "-k 1 --no-fallback", "-k 40 --no-fallback --no-lift --no-dyadic --no-learn --no-ladder -J", "-k 256 --no-fallback",
    "-k 256 -S --no-fallback",
]
FEW = ["", "-J", "-P -J --no-fallback", "--force-dyadic --no-fallback"]
G3FILES = ("edge", "pow2", "pow3", "hits", "smooth", "learn", "crlf")


def g3():
    """edge values, powers of 2 and 3, full hit lists, smooth neighbours, learning: seeded, verbose"""
    for o in LIGHT:
        for f in G3FILES:
            builds = ["plain", "asan", "shim-scr-asan", "scr", "sep:rand", "gmalloc-sep"]
            if o in FEW:
                builds += ["int", "shim0-asan", "sep:ff", "pattern", "plain+malloc", "author+malloc", "gmalloc-b-sep", "gmalloc-plain"]
            for b in builds:
                job("g3", b, "%s|%s" % (o, f), "-v --seeded " + o, stdin=f + ".txt")


def g3h():
    """large targets: every anchor of both sides in use (48 + 48)"""
    for o in ("-k 4096 -J --no-fallback", "-k 4096 -P -J --no-fallback", "-k 4096 -S --no-fallback"):
        for f in ("hits", "smooth", "learn"):
            for b in ("plain", "shim-scr-asan", "gmalloc-sep"):
                job("g3h", b, "%s|%s" % (o, f), "-v --seeded " + o, stdin=f + ".txt")


def g4():
    """the constructed composites of version 1, with and without trial division"""
    for o in ("", "--no-trial"):
        job("g4", "asan", "literal %s|constructed" % o, o, stdin="constructed.txt")
    for o in ("", "--no-trial", "--no-trial -J", "--no-trial -P -J", "--no-trial -S", "--no-trial --no-sqft3 --no-fallback -J",
              "--no-trial -k 256 -J", "--no-trial --no-ladder -J"):
        for b in ("plain", "asan", "int", "shim-scr-asan", "sep:rand", "scr", "gmalloc-sep"):
            job("g4", b, "%s|constructed" % o, "-v --seeded " + o, stdin="constructed.txt")


BASEC = "--no-trial --no-fallback -B 64 "


def g5():
    """count mode"""
    comp, prim = numbers("small_composites.txt"), numbers("small_primes.txt")
    # the option sets of the task as given (the small factors are found by trial division)
    for o in ("", "-J", "-J -t 3", "--force-dyadic", "-S", "-k 12", "-k 24"):
        for b in ("plain", "asan"):
            job("g5", b, "literal %s|comp" % o, o + " --all-bases count", args=comp)
            job("g5", b, "nofallback %s|comp" % o, BASEC + o + " --all-bases count", args=comp)
            job("g5", b, "nofallback %s|prim" % o, BASEC + o + " --all-bases count", args=prim)
    heavy = ("", "-J", "-J -t 3", "--force-dyadic", "-S", "-P -J")
    for kk in ("-k 12", "-k 24"):
        for o in ("", "-J", "-J -t 3", "--force-dyadic", "-S", "-P", "-P -J", "--no-ladder -J", "--no-lift", "--no-dyadic", "--no-learn"):
            builds = ["plain", "asan", "int", "scr", "sep:rand"]
            if kk == "-k 12" and o in heavy:
                builds += ["shim-scr-asan", "gmalloc-sep"]
            for b in builds:
                job("g5", b, "%s %s|comp" % (kk, o), BASEC + kk + " " + o + " --all-bases count", args=comp)
                job("g5", b, "%s %s|prim" % (kk, o), BASEC + kk + " " + o + " --all-bases count", args=prim)
    # degenerate moduli
    tiny = ["0", "1", "2", "3", "4", "5", "7", "9", "25", "27", "16777215", "16777213"]
    for o in ("", "--all-bases", "--probe", "--probe --all-bases", "--all-bases --base-limit 0", "--all-bases --base-limit 3"):
        for b in ("plain", "asan", "shim-scr-asan"):
            job("g5", b, "tiny %s" % o, BASEC + "-k 12 --probe " + o + " count", args=tiny)
            job("g5", b, "tiny-noprobe %s" % o, BASEC + "-k 12 " + o + " count", args=tiny[:10])
    # plans of larger moduli (no enumeration), every admissible base
    big = numbers("count_larger.txt")
    for o in ("", "-J", "-S", "-P -J"):
        for b in ("plain", "asan", "shim-scr-asan"):
            job("g5", b, "probe %s|larger" % o, BASEC + "-k 12 " + o + " --probe --all-bases count", args=big)


def g6():
    """self test in the remaining builds"""
    for b in ("pattern", "plain+malloc", "author+malloc"):
        job("g6", b, "selftest", "selftest")


def g7():
    """the numbers of the self test range through Guard Malloc (stdin instead of the selftest loop)"""
    for o in ("", "-J", "-P -J"):
        for b in ("plain", "gmalloc-sep") + (("gmalloc-b-sep", "gmalloc-plain") if o == "-J" else ()):
            job("g7", b, "%s|sweep" % o, "-v --seeded --no-trial -B 64 -k 40 " + o, stdin="small_sweep.txt")


def g9():
    """usage errors and the timing driver (version 1 code, option parsing of version 2)"""
    for b in ("plain", "asan"):
        for i, (o, a) in enumerate((("-k 0", ["7"]), ("-k 4097", ["7"]), ("-k", []), ("", ["-5"]), ("", ["12x"]), ("", ["count"]),
                                     ("", ["count", "-3"]), ("", ["count", "16777216"]), ("", ["count", "abc"]), ("-a 4096", ["1000003"]),
                                     ("-a 1 --no-trial", ["1000003"]), ("-t 4096 -J --no-trial", ["1000003"]), ("-t 0 -J", ["1000003"]),
                                     ("-B 0", ["1000003"]), ("-B 4294967295", ["1000003"]), ("-B 4294967296", ["1000003"]),
                                     ("--base-limit 0 --all-bases --no-trial --no-fallback -k 12", ["count", "97"]),
                                     ("-a 5 -t 2 -J --no-trial --no-fallback -k 12", ["count", "97"]),
                                     ("-k 128", ["bench", os.path.join(IN, "tiny3.txt"), "3", "1"]),
                                     ("--seeded -P -J", ["bench", os.path.join(IN, "tiny3.txt"), "2"]))):
            job("g9", b, "usage%02d" % i, o, args=a)


def run(item):
    idx, (group, build, key, argv, stdin) = item
    prefix, env_extra = BUILDS[build]
    env = dict(os.environ)
    env.update(env_extra)
    d = os.path.join(HERE, "logs", "runs", group)
    base = os.path.join(d, "%04d" % idx)
    cmd = prefix + argv
    t0 = time.time()
    with open(base + ".out", "wb") as fo, open(base + ".err", "wb") as fe:
        fin = open(os.path.join(IN, stdin), "rb") if stdin else subprocess.DEVNULL
        p = subprocess.run(cmd, stdin=fin, stdout=fo, stderr=fe, env=env, cwd=HERE)
        if stdin:
            fin.close()
    shown = " ".join("%s=%s" % kv for kv in sorted(env_extra.items()))
    line = " ".join(shlex.quote(os.path.relpath(c, HERE) if os.path.isabs(c) else c) for c in cmd)
    if stdin:
        line += " < in/" + stdin
    return "%04d\t%s\t%s\t%d\t%.3f\t%s %s\n" % (idx, build, key, p.returncode, time.time() - t0, shown, line)


def main():
    total = 0.0
    for g in sys.argv[1:]:
        JOBS.clear()
        globals()[g]()
        os.makedirs(os.path.join(HERE, "logs", "runs", g), exist_ok=True)
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=4) as ex:
            lines = list(ex.map(run, enumerate(JOBS)))
        with open(os.path.join(HERE, "logs", "manifest_%s.tsv" % g), "w") as f:
            f.writelines(lines)
        cpu = sum(float(l.split("\t")[4]) for l in lines)
        total += cpu
        print("%s: %d jobs, wall %.1f s, sum of job times %.1f s" % (g, len(lines), time.time() - t0, cpu))
    print("sum of job times %.1f s" % total)


if __name__ == "__main__":
    main()

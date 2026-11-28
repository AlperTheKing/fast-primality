#!/usr/bin/env python3
"""Generate crate/tests/thresh/kernel_t65.rs: a textual copy of src/kernel.rs whose only change is
REDC_N_THRESHOLD = 65 (redc_1 up to 64 limbs). Used by tests/review_threshold.rs to time the crate's
pow_limb against the same ladder with the reduction switched later. The diff is written to logs/r3/thresh.diff."""
import difflib, os
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "crate/src/kernel.rs")).read()
old = "const REDC_N_THRESHOLD: usize = 43;"
assert src.count(old) == 1
out = src.replace(old, "const REDC_N_THRESHOLD: usize = 65;")
dst = os.path.join(here, "crate/tests/thresh/kernel_t65.rs")
os.makedirs(os.path.dirname(dst), exist_ok=True)
open(dst, "w").write(out)
d = "".join(difflib.unified_diff(src.splitlines(True), out.splitlines(True), "crate/src/kernel.rs", "crate/tests/thresh/kernel_t65.rs"))
open(os.path.join(here, "logs/r3/thresh.diff"), "w").write(d)
print(d)

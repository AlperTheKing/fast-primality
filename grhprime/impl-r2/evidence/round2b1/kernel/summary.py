"""Print counts from completed tests only."""
import hashlib
import json
from pathlib import Path
import re
here = Path(__file__).resolve().parent
root = here.parents[2]
def h(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
summary = {}
for mode in ["release", "checked"]:
    profile = {"opt-level": 3, "lto": "thin", "codegen-units": 1, "overflow-checks": mode == "checked"}
    matches = []
    for path in sorted(here.glob(f"{mode}-batch-*.json")):
        report = json.loads(path.read_text())
        if report["returncode"]:
            continue
        if not (report["fingerprint"].get("release_profile") == profile and
                report["fingerprint"]["harness_sha256"] == h(root / "tests/kernel.rs") and
                report["fingerprint"]["kernel_sha256"] == h(root / "src/kernel.rs")):
            continue
        hit = re.search(r"batch=(\d+) kernels=neon,ref cases_per_kernel_per_api=(\d+) widths=2\.\.512",report["output"])
        assert hit and "1 passed; 0 failed" in report["output"] and int(hit[1]) == report["batch"]
        matches.append((int(hit[1]),int(hit[2])))
    assert len(matches) == len({b for b,_ in matches})
    per_api = sum(n for _,n in matches)
    part = dict(release_profile=profile, integrated_completed_batches=[b for b,_ in matches],
                integrated_random_comparisons={k:{"pow_limb":per_api,"pow_wide":per_api} for k in ["neon","ref"]})
    for key in ["edge", "large-full"]:
        path = here / f"{mode}-{key}.json"
        item = json.loads(path.read_text()) if path.exists() else {}
        part["integrated_"+key] = (item.get("fingerprint", {}).get("release_profile") == profile and
                                   item.get("returncode") == 0 and "1 passed; 0 failed" in item.get("output",""))
    vendor = []
    for path in sorted(here.glob(f"vendor-{mode}*.log")):
        s = path.read_text()
        tests = re.findall(r"(?:^|\n)test (\w+) \.\.\. (?:Verified [^\n]+\n)?ok",s)
        vendor.append(dict(log=path.name,tests_passed=tests))
    part["vendor"]=vendor
    part["independent"]=[]
    part["independent_counts"] = {}
    for path in sorted(here.glob(f"review-{mode}-*.json")):
        r=json.loads(path.read_text())
        if r.get("returncode") == 0 and r["log_sha256"] == h(path.with_suffix(".log")):
            part["independent"].append(path.stem)
            log = path.with_suffix(".log").read_text()
            matches = (
                ("powm_comparisons", r"^TOTAL (\d+) calls"),
                ("cases", r"^mode=\S+ seed=\d+ threads=\d+ cases=(\d+)"),
                ("cases", r"^edge done: (\d+) cases"),
                ("cases", r"^winexh done unix \d+: (\d+) cases"),
                ("cases", r"^diff done unix .*?: cases (\d+)"),
                ("concurrent_calls", r"^conc done unix \d+: (\d+) calls"),
                ("metamorphic_cases", r"^meta start unix .*? cases (\d+) "),
                ("prime_inputs", r"^corpus done unix \d+: (\d+) primes"),
                ("euler_checks", r"^corpus done unix \d+: \d+ primes, (\d+) Euler checks"),
                ("fermat_checks", r"^corpus done unix \d+: .*? (\d+) Fermat checks"),
                ("prime_inputs", r"^euler done unix .*?: (\d+) primes,"),
                ("identity_pairs", r"^euler done unix .*?: \d+ primes, (\d+) bases"),
            )
            counts = {}
            for key, pattern in matches:
                match = re.search(pattern, log, flags=re.MULTILINE)
                if match:
                    counts[key] = int(match[1])
            if counts:
                part["independent_counts"][path.stem] = counts
    part["private_review"] = []
    part["private_bulk_calls_by_routine"] = {}
    for path in sorted(here.glob(f"private-{mode}-*.json")):
        r = json.loads(path.read_text())
        if r.get("passed", r.get("returncode") == 0) and r["log_sha256"] == h(path.with_suffix(".log")):
            part["private_review"].append(path.stem)
            if re.fullmatch(fr"private-{mode}-small-\w+-\d+-\d+", path.stem):
                record = json.loads(path.with_suffix(".log").read_text().splitlines()[-1])
                assert record["failures"] == 0
                counts = part["private_bulk_calls_by_routine"]
                counts[record["routine"]] = counts.get(record["routine"], 0) + record["calls"]
    if mode == "release":
        part["certified_corpus_full_volume"] = {}
        for seed in (9001, 9002):
            rows = [json.loads(p.read_text()) for p in sorted((here/"public-corpus").glob(f"{seed}-*.json"))]
            passed = [r for r in rows if r["passed"] and r["release_profile"] == profile]
            primes = {r["prime"] for r in passed}
            assert len(primes) == len(passed)
            pairs = sum(r["pairs"] for r in passed)
            part["certified_corpus_full_volume"][seed] = dict(primes=len(primes), euler_checks=pairs, fermat_checks=pairs)
    summary[mode] = part
print(json.dumps(summary,indent=2))

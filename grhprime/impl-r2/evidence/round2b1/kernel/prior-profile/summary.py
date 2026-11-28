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
    matches = []
    for path in sorted(here.glob(f"{mode}-batch-*.json")):
        report = json.loads(path.read_text())
        if report["returncode"]:
            continue
        if not (report["fingerprint"]["harness_sha256"] == h(root / "tests/kernel.rs") and
                report["fingerprint"]["kernel_sha256"] == h(root / "src/kernel.rs")):
            continue
        hit = re.search(r"batch=(\d+) kernels=neon,ref cases_per_kernel_per_api=(\d+) widths=2\.\.512",report["output"])
        assert hit and "1 passed; 0 failed" in report["output"] and int(hit[1]) == report["batch"]
        matches.append((int(hit[1]),int(hit[2])))
    assert len(matches) == len({b for b,_ in matches})
    per_api = sum(n for _,n in matches)
    part = dict(integrated_completed_batches=[b for b,_ in matches],
                integrated_random_comparisons={k:{"pow_limb":per_api,"pow_wide":per_api} for k in ["neon","ref"]})
    for key in ["edge", "large-full"]:
        path = here / f"{mode}-{key}.json"
        item = json.loads(path.read_text()) if path.exists() else {}
        part["integrated_"+key] = item.get("returncode") == 0 and "1 passed; 0 failed" in item.get("output","")
    vendor = []
    for path in sorted(here.glob(f"vendor-{mode}*.log")):
        s = path.read_text()
        tests = re.findall(r"(?:^|\n)test (\w+) \.\.\. (?:Verified [^\n]+\n)?ok",s)
        vendor.append(dict(log=path.name,tests_passed=tests))
    part["vendor"]=vendor
    part["independent"]=[]
    for path in sorted(here.glob(f"review-{mode}-*.json")):
        r=json.loads(path.read_text())
        if r.get("returncode") == 0 and r["log_sha256"] == h(path.with_suffix(".log")):
            part["independent"].append(path.stem)
    summary[mode] = part
print(json.dumps(summary,indent=2))

"""Verify and summarize the two proof methods on identical certified inputs."""
import hashlib
import json
from pathlib import Path

directory = Path(__file__).resolve().parent
root = directory.parents[2]
lines = [
    "# Proof timings under load",
    "",
    "Times are seconds for one complete decision per row. The prime-base scan gives a "
    "deterministic proof under GRH. The native comparator calls `fmpz_is_prime` with one library thread.",
    "",
    "| Bits | Method | Workers | Inclusive cutoff | Bases | CPU s | Wall s | CPU / native |",
    "|---:|---|---:|---:|---:|---:|---:|---:|",
]
for bits, counts in [(1024, (1, 4)), (2048, (4,))]:
    native = json.loads((directory / f"{bits}-flint-k1.json").read_text())
    reference = native["verified"]
    native_cpu = int(reference["cpu_ns"]) / 1e9
    for k in counts:
        manifest = json.loads((directory / f"{bits}-miller-k{k}.json").read_text())
        assert manifest["status"] == 0
        assert manifest["release_profile"] == {"opt-level": 3, "lto": "thin", "codegen-units": 1}
        assert manifest["input_sha256"] == native["input_sha256"]
        assert hashlib.sha256((root / manifest["driver"]).read_bytes()).hexdigest() == manifest["driver_sha256"]
        result = manifest["verified"]
        assert result["verdict"] == "prime" and result["bound_basis"] == "GRH"
        cpu = result["cpu_ns"] / 1e9
        wall = result["elapsed_ns"] / 1e9
        lines.append(f"| {bits} | Prime-base scan | {k} | {result['prime_base_limit']:,} | "
                     f"{result['rounds_run']:,} | {cpu:.6f} | {wall:.6f} | {cpu/native_cpu:.2f} |")
    assert reference["prime"] == "1"
    lines.append(f"| {bits} | Native proof | 1 | — | — | {native_cpu:.6f} | "
                 f"{int(reference['wall_ns'])/1e9:.6f} | 1.00 |")
(directory / "tables.md").write_text("\n".join(lines) + "\n")

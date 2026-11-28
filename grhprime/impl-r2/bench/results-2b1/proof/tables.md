# Proof timings under load

Times are seconds for one complete decision per row. The prime-base scan gives a deterministic proof under GRH. The native comparator calls `fmpz_is_prime` with one library thread.

| Bits | Method | Workers | Inclusive cutoff | Bases | CPU s | Wall s | CPU / native |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1024 | Prime-base scan | 1 | 502,984 | 41,758 | 8.519276 | 23.345506 | 6.71 |
| 1024 | Prime-base scan | 4 | 502,984 | 41,758 | 7.481577 | 1.934790 | 5.90 |
| 1024 | Native proof | 1 | — | — | 1.268834 | 1.943694 | 1.00 |
| 2048 | Prime-base scan | 4 | 2,014,775 | 149,968 | 199.150574 | 50.473507 | 9.18 |
| 2048 | Native proof | 1 | — | — | 21.693671 | 37.697864 | 1.00 |

# Independent checks of the kernel

Written apart from the kernel and from the test crate, so that an error in either is not repeated here.

- `gen_vectors.py`: test vectors for `pow_limb_multi`, `pow_wide_multi`, `lucas_v_q1` and `bpsw_core`. The expected values are computed with Python integers only. Moduli stress carry chains in 16-bit digits and 64-bit limbs (all ones, top limb 1, sparse, alternating `ffff` digits, the band just below half of the limb range, and others); exponents include 1, 2, 3, limb boundaries, N - 1 and (N - 1)/2. The files are not stored (26 MB); they are reproduced exactly by

  ```sh
  python3 gen_vectors.py 2,3,4,8,9,15,16,17 > vectors_small.txt       # 7168 records
  python3 gen_vectors.py 24,31,32,33,48,63,64,65 > vectors_mid.txt    # 2432 records
  python3 gen_vectors.py 96,128,192,256 > vectors_large.txt           # 968 records, about 15 minutes
  ```

  SHA-256 of the three outputs (Python 3.11):

  ```
  67b11a3630164d96a145d348c856eccb3b859c81c456873d45ef5a90fbc9e3a9  vectors_small.txt
  4966e80143db9dae98521f03fbeca04ab1f8de381b34cd734b5238c6a5fe5c5f  vectors_mid.txt
  5dea061c1f4c1df8db445a8111f2c31631971d3790cae16d73578ace3b700256  vectors_large.txt
  ```

- `r3check/`: a Rust program that runs those records against a kernel crate. `r3check/kernel` is a symbolic link to the crate under test.

  | Link target | Build | What runs on the kernel |
  |---|---|---|
  | `../../../grhprime/neon-kernel-r2` | `cargo build --release --features fallback` | nothing new: the six functions are built from the r2 functions (validates the vectors and the checker) |
  | `../../neon-ilp/snapshots/p1` (the published state) | `cargo build --release --features p1` | `pow_limb_multi`, `pow_wide_multi`, and `mont_sqr_multi`, `mont_mul_multi` against the single-stream functions; the two ladders are still built from single-stream functions |
  | a kernel that also has `lucas_v_q1` and `bpsw_core` | `cargo build --release` | all of them |

  Run: `target/release/r3check ../vectors_small.txt ../vectors_mid.txt ../vectors_large.txt`. It prints one line per failing record and exits with status 1 on any failure.

  Results on 27 Nov 2026: r2 with `fallback`: 10568 records, no failure (`large_fallback_r2.txt` is the output for the large file). Snapshot p1 with `p1`: 10568 records, no failure; six copies at once on the mid and large files: 6 x 3400 records, no failure (`r3check_p1.txt` is the output of both runs).

- `r3check/src/bin/time_multi.rs`: wall-clock timing of `pow_limb_multi` for 1, 3, 7 and 8 residues against `mpz_powm`; output for snapshot p1 in `time_multi_p1.txt`.

- `baselines.c`: cycles of one `mpz_powm`, FLINT `fmpz_is_probabprime` and GMP `mpz_probab_prime_p(n, 24)` on corpus inputs. Build and run from this folder:

  ```sh
  cc -O2 baselines.c $(pkg-config --cflags --libs flint gmp) -o baselines
  ./baselines list_quick.txt
  ```

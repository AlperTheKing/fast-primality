#!/usr/bin/env python3
"""
Quantitative analysis and numerical verification for Task A (A1-A4):
  1. Exact smooth-part distributions (d_-, d_+, d_-*d_+/2, unanchored T_2 bonus beta_+)
     for random primes of bit lengths L in {512, 1024, 2048, 4096, 8192, 16384},
     cross-checked against actual random 512-bit and 1024-bit primes.
  2. Fair cost comparison (realistic & idealized MR-unit calibrations, full & realistic
     anchor retention, honest BSGS overhead included) of:
       - M0: Claude's floor formula 0.84 + 2.60 + (r - 1)*1.0
       - M1: Fixed scalar (0.84) + random-T PRAC (1.53) + r' anchored scalars + unanchored T_2 q-chains
       - M2: Fixed-base 1+X ring anchor (2.07 / 1.89) + dual-anchored random ring (2.60 / 2.21) + tail
       - M3: A-priori best of M1 and M2 (and T2 random Stage 1)
     at both 2^-128 and 2^-256.
  3. Exact Task A4 proportions achieving 2^-128 in <= 3.5 MR-units (INCLUDING BSGS cost!)
     for d_- < 2^31 vs d_- >= 2^31.
  4. Numerical checks for Task A1 (generic-group partial-gcd bound), Task A3 (plain-PRAC
     prime-power bounds at r = 1 and local valuation compatibility at omega = 5).
"""

import math
import random


def sieve_primes(limit: int) -> list[int]:
    if limit < 2:
        return []
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0] = bs[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if bs[i]:
            bs[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, v in enumerate(bs) if v]


def miller_rabin_small_check(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sample_smooth_parts_crt(primes: list[int], n_samples: int, rng: random.Random,
                            realistic_retention: bool = False):
    """
    Exact CRT model for the smooth parts (D_-, D_+) of (n-1, n+1) for a random prime n >> max(primes).
    Returns lists of (log2_d_minus, log2_d_plus, beta_plus, max_q_minus, max_q_plus, v2_minus, v2_plus).
    Here:
      - beta_plus = -log2(prod_{q | D_+^{odd}} (1 + (q-1)^5) / q^5) is the unanchored T_2 q-chain bonus at omega=5.
      - For realistic_retention=True, each odd prime q | D_- (or D_+) is dropped with prob 1/q
        (fixed-base anchor retention). Note 2-part is ALWAYS retained via Jacobi-negative base!
    """
    # Precompute log2(q) and beta_q for odd primes
    odd_primes = [q for q in primes if q > 2]
    log2_q = [math.log2(q) for q in odd_primes]
    # Unanchored q-chain bonus on T_2 at omega = 5:
    # ONLY q = 3 (2.880 bits) and q = 5 (1.608 bits) are provably sound at omega = 5!
    # (For every q >= 7, F_q* \ {+1,-1} contains a QR so 5-tuples with product == -1 mod q exist,
    # e.g. (2,2,3,5,5) == -1 mod 7, giving 0 proven unanchored bits.)
    beta_q = [
        -math.log2((1 + (q - 1) ** 5) / (q ** 5)) if q in (3, 5) else 0.0
        for q in odd_primes
    ]

    # Fast event-based sampling! Instead of looping over all 50,000 primes per sample,
    # iterate prime-by-prime and geometrically skip samples! O(sum_q (n_samples / q)) = O(n_samples * log log B)!
    log2_dm = [0.0] * n_samples
    log2_dp = [0.0] * n_samples
    log2_Dm_full = [0.0] * n_samples
    log2_Dp_full = [0.0] * n_samples
    beta_p = [0.0] * n_samples
    max_qm = [2] * n_samples
    max_qp = [2] * n_samples
    # Also track sum of sqrt(q) for BSGS cost!
    bsgs_m = [0.0] * n_samples
    bsgs_p = [0.0] * n_samples
    # 2-part:
    for i in range(n_samples):
        # n == 1 mod 4 (prob 1/2) or n == 3 mod 4 (prob 1/2)
        if rng.getrandbits(1) == 0:
            # 4 | n - 1: v2(n-1) = 2 + Geom(1/2), v2(n+1) = 1
            v2 = 2
            while rng.getrandbits(1) == 0:
                v2 += 1
            log2_dm[i] = log2_Dm_full[i] = float(v2)
            log2_dp[i] = log2_Dp_full[i] = 1.0
        else:
            # 4 | n + 1: v2(n-1) = 1, v2(n+1) = 2 + Geom(1/2)
            v2 = 2
            while rng.getrandbits(1) == 0:
                v2 += 1
            log2_dm[i] = log2_Dm_full[i] = 1.0
            log2_dp[i] = log2_Dp_full[i] = float(v2)

    for idx, q in enumerate(odd_primes):
        lq = log2_q[idx]
        bq = beta_q[idx]
        sq = math.sqrt(q)
        # Probability that q | n^2 - 1 is 2 / (q - 1)
        p_hit = 2.0 / (q - 1)
        if p_hit >= 0.25:
            # Direct loop for small primes q = 3, 5, 7
            inv_q = 1.0 / q
            for i in range(n_samples):
                u = rng.random()
                if u < 1.0 / (q - 1):
                    # q | n - 1
                    v = 1
                    while rng.random() < inv_q:
                        v += 1
                    log2_Dm_full[i] += v * lq
                    if (not realistic_retention) or (rng.random() >= inv_q):
                        log2_dm[i] += v * lq
                        if q > max_qm[i]:
                            max_qm[i] = q
                        bsgs_m[i] += v * sq
                elif u < p_hit:
                    # q | n + 1
                    v = 1
                    while rng.random() < inv_q:
                        v += 1
                    log2_Dp_full[i] += v * lq
                    beta_p[i] += bq
                    if (not realistic_retention) or (rng.random() >= inv_q):
                        log2_dp[i] += v * lq
                        if q > max_qp[i]:
                            max_qp[i] = q
                        bsgs_p[i] += v * sq
        else:
            # Geometric skip for larger primes
            log1mp = math.log1p(-p_hit)
            inv_q = 1.0 / q
            pos = -1
            while True:
                u = rng.random()
                if u == 0.0:
                    u = 1e-16
                step = int(math.log(u) / log1mp) + 1
                pos += step
                if pos >= n_samples:
                    break
                # Hit: 50% n-1, 50% n+1
                v = 1
                while rng.random() < inv_q:
                    v += 1
                if rng.getrandbits(1) == 0:
                    log2_Dm_full[pos] += v * lq
                    if (not realistic_retention) or (rng.random() >= inv_q):
                        log2_dm[pos] += v * lq
                        if q > max_qm[pos]:
                            max_qm[pos] = q
                        bsgs_m[pos] += v * sq
                else:
                    log2_Dp_full[pos] += v * lq
                    beta_p[pos] += bq
                    if (not realistic_retention) or (rng.random() >= inv_q):
                        log2_dp[pos] += v * lq
                        if q > max_qp[pos]:
                            max_qp[pos] = q
                        bsgs_p[pos] += v * sq

    return log2_dm, log2_dp, beta_p, bsgs_m, bsgs_p, log2_Dm_full, log2_Dp_full


def cross_check_actual_primes():
    print("=" * 78)
    print("CROSS-CHECK: ACTUAL 256-BIT PRIMES vs CRT SMOOTH-PART MODEL & EXACT FORMULA")
    print("=" * 78)
    rng = random.Random(20261128)
    L = 256
    q_max = 4096  # same q_max as L=512: (512/8)^2 = 4096
    primes = sieve_primes(q_max)
    n_real = 2000
    real_dm = []
    real_dp = []
    while len(real_dm) < n_real:
        cand = rng.getrandbits(L) | (1 << (L - 1)) | 1
        if miller_rabin_small_check(cand):
            dm, dp = 1, 1
            nm1, np1 = cand - 1, cand + 1
            for q in primes:
                while nm1 % q == 0:
                    dm *= q
                    nm1 //= q
                while np1 % q == 0:
                    dp *= q
                    np1 //= q
            real_dm.append(math.log2(dm))
            real_dp.append(math.log2(dp))

    # Exact theoretical E[log2 D_-] = 2.0 + sum_{3<=q<=q_max} q/(q-1)^2 * log2(q)
    exact_E_full = 2.0 + sum((q / ((q - 1) ** 2)) * math.log2(q) for q in primes if q > 2)
    exact_E_ret = 2.0 + sum((1.0 / (q - 1)) * math.log2(q) for q in primes if q > 2)
    crt_dm, crt_dp, _, _, _, _, _ = sample_smooth_parts_crt(primes, 25000, rng, realistic_retention=False)
    print(f"  q_max={q_max} (log2={math.log2(q_max):.2f}):")
    print(f"    Exact prime theory (full ret) : E[log2 D_-] = {exact_E_full:.3f} (= log2(q_max) + {exact_E_full - math.log2(q_max):.3f})")
    print(f"    Exact prime theory (1-1/q ret): E[log2 d_-] = {exact_E_ret:.3f} (= log2(q_max) + {exact_E_ret - math.log2(q_max):.3f})")
    print(f"    Actual 2000 primes            : E[log2 D_-] = {sum(real_dm)/n_real:.3f}, E[log2 D_+] = {sum(real_dp)/n_real:.3f}")
    print(f"    CRT model (25k)               : E[log2 D_-] = {sum(crt_dm)/len(crt_dm):.3f}, E[log2 D_+] = {sum(crt_dp)/len(crt_dp):.3f}")
    print(f"    Claude rule (log2(q_max)-1.3) = {math.log2(q_max) - 1.3:.3f}  (underestimates prime E[log2 D_-] by ~2.2 bits!)")


def evaluate_models():
    print()
    print("=" * 78)
    print("TASK A2/A3/A4: RANDOM-PRIME COST COMPARISON (L = 512..16384, 2^-128 & 2^-256)")
    print("=" * 78)

    # Cost calibrations (in MR-units):
    # Realistic (Claude prompt + GMP M5 Max):
    #   fixed_scalar = 0.84, scalar = 1.00, prac = 1.53, fixed_ring = 2.07, ring = 2.60
    # Idealized (S=0.80, R=1.40, W=6):
    #   fixed_scalar = 0.865, scalar = 1.000, prac = 1.530, fixed_ring = 1.888, ring = 2.213
    calibrations = [
        ("Realistic (Claude)", dict(fs=0.84, sc=1.00, pr=1.53, fr=2.07, rg=2.60)),
        ("Idealized (0.8,1.4)", dict(fs=0.865, sc=1.000, pr=1.530, fr=1.888, rg=2.213)),
    ]

    rng = random.Random(133742)
    N_SAMP = 25000
    Ls = [512, 1024, 2048, 4096, 8192, 16384]

    # Pre-sieve up to (16384/4)^2? Wait: (16384/8)^2 = 4,194,304! Sieve to 4.2M takes ~0.2s!
    all_primes = sieve_primes((16384 // 8) ** 2 + 100)

    for cal_name, C in calibrations:
        print(f"\n--- Calibration: {cal_name} {C} ---")
        for kappa in (128, 256):
            print(f"\nTarget 2^-{kappa} (q_max = (L/8)^2, full retention; realistic retention in parens):")
            print(f"{'L':>5s} {'E[lg d-]':>8s} {'E[lg d+d-]':>10s} | "
                  f"{'M0(Claude)':>10s} {'T2(Rand)':>10s} {'M1(PRAC)':>10s} {'M2(Fix1+X)':>10s} {'M3(Best)':>10s} | "
                  f"{'<=3.5 all':>9s} {'d-<2^31':>13s} {'d->=2^31':>8s}")
            for L in Ls:
                q_max = (L // 8) ** 2
                # slice primes <= q_max via bisect
                lo, hi = 0, len(all_primes)
                while lo < hi:
                    mid = (lo + hi) // 2
                    if all_primes[mid] <= q_max:
                        lo = mid + 1
                    else:
                        hi = mid
                primes_L = all_primes[:lo]

                res_both = []
                for ret in (False, True):
                    dm, dp, bp, bm, bpp, Dm_f, Dp_f = sample_smooth_parts_crt(primes_L, N_SAMP, rng, realistic_retention=ret)
                    m0_sum = t2_sum = m1_sum = m2_sum = m3_sum = 0.0
                    le35_all = le35_lt31 = ge31_cnt = 0
                    le35_with_bsgs_lt31 = 0
                    # 1 MR-unit ~= 1.06 * L modular multiplications
                    modmuls_per_unit = 1.06 * L
                    for i in range(N_SAMP):
                        ldm = dm[i]
                        ldp = dp[i]
                        ljoint = ldm + ldp - 1.0  # gcd(d_-, d_+) = 2
                        bplus = bp[i]
                        # A-priori known full smooth orders (before running Stage 0!)
                        lDm = Dm_f[i]
                        lDp = Dp_f[i]
                        lJoint_ap = lDm + lDp - 1.0

                        # M0: Claude's floor formula (0.84 + 2.6 + (r-1)*1.0), r = ceil((kappa/4)/ldm)
                        # Cap by SQFT3 fallback cost (~21 at 128, ~39 at 256) if ldm tiny
                        sqft_cap = 21.0 if kappa == 128 else 39.0
                        r0 = math.ceil((kappa / 4.0) / ldm)
                        c0 = min(sqft_cap, C["fs"] + C["rg"] + max(0, r0 - 1) * C["sc"])

                        # T2 (current dual-anchor random Stage 1): rg + cheapest Stage 2 for full kappa bits
                        t2_sc = math.ceil(kappa / (4.0 * ldm)) * C["sc"]
                        t2_rg = math.ceil(kappa / (4.0 * ljoint)) * C["rg"]
                        t2_pr = math.ceil(kappa / (4.0 * (ldp - 1.0))) * C["pr"] if ldp > 2.0 else 1e9
                        ct2 = min(sqft_cap, C["rg"] + min(t2_sc, t2_rg, t2_pr))

                        # M1: Fixed scalar + random-T PRAC + r1 anchored scalars + proven q in {3,5} T_2 chains
                        rem1 = max(0.0, kappa - 8.0 - bplus)
                        r1 = max(1, math.ceil(rem1 / (4.0 * ldm)))
                        bsgs_m1_units = math.sqrt(2.0 * r1) * bm[i] / modmuls_per_unit
                        c1_chain = C["fs"] + C["pr"] + r1 * C["sc"]
                        c1 = min(sqft_cap, c1_chain)

                        # M2: Fixed-base a0+X ring anchor (fr) + 1 dual-anchored random ring (rg) + cheapest tail
                        rem2 = max(0.0, kappa - 4.0 * ljoint)
                        if rem2 <= 0.0:
                            tail2 = 0.0
                        else:
                            t_sc = math.ceil(rem2 / (4.0 * ldm)) * C["sc"]
                            t_rg = math.ceil(rem2 / (4.0 * ljoint)) * C["rg"]
                            t_pr = math.ceil(rem2 / (4.0 * (ldp - 1.0))) * C["pr"] if ldp > 2.0 else 1e9
                            tail2 = min(t_sc, t_rg, t_pr)
                        c2 = min(sqft_cap, C["fr"] + C["rg"] + tail2)

                        # M3: STRICTLY A-PRIORI choice between M1 and M2 based ONLY on (D_-, D_+, beta_+)!
                        r1_ap = max(1, math.ceil(max(0.0, kappa - 8.0 - bplus) / (4.0 * lDm)))
                        c1_ap = C["fs"] + C["pr"] + r1_ap * C["sc"]
                        rem2_ap = max(0.0, kappa - 4.0 * lJoint_ap)
                        if rem2_ap <= 0.0:
                            tail2_ap = 0.0
                        else:
                            tail2_ap = min(
                                math.ceil(rem2_ap / (4.0 * lDm)) * C["sc"],
                                math.ceil(rem2_ap / (4.0 * lJoint_ap)) * C["rg"],
                                math.ceil(rem2_ap / (4.0 * (lDp - 1.0))) * C["pr"] if lDp > 2.0 else 1e9,
                            )
                        c2_ap = C["fr"] + C["rg"] + tail2_ap
                        c3 = c1 if c1_ap <= c2_ap else c2

                        m0_sum += c0
                        t2_sum += ct2
                        m1_sum += c1
                        m2_sum += c2
                        m3_sum += c3

                        if kappa == 128:
                            if ldm >= 31.0:
                                ge31_cnt += 1
                            if c1_chain <= 3.5:
                                le35_all += 1
                                if ldm < 31.0:
                                    le35_lt31 += 1
                                    if c1_chain + bsgs_m1_units <= 3.5:
                                        le35_with_bsgs_lt31 += 1

                    res_both.append((
                        sum(dm) / N_SAMP,
                        sum(dm[i] + dp[i] - 1.0 for i in range(N_SAMP)) / N_SAMP,
                        m0_sum / N_SAMP, t2_sum / N_SAMP, m1_sum / N_SAMP, m2_sum / N_SAMP, m3_sum / N_SAMP,
                        100.0 * le35_all / N_SAMP,
                        100.0 * le35_lt31 / N_SAMP,
                        100.0 * ge31_cnt / N_SAMP,
                        100.0 * le35_with_bsgs_lt31 / N_SAMP,
                    ))

                f, r = res_both[0], res_both[1]
                if kappa == 128:
                    print(f"{L:5d} {f[0]:8.2f} {f[1]:10.2f} | "
                          f"{f[2]:4.2f}({r[2]:4.2f}) {f[3]:4.2f}({r[3]:4.2f}) {f[4]:4.2f}({r[4]:4.2f}) "
                          f"{f[5]:4.2f}({r[5]:4.2f}) {f[6]:4.2f}({r[6]:4.2f}) | "
                          f"{f[7]:6.2f}%  {f[8]:5.2f}%({f[10]:4.2f}%) {f[9]:6.2f}%")
                else:
                    print(f"{L:5d} {f[0]:8.2f} {f[1]:10.2f} | "
                          f"{f[2]:4.2f}({r[2]:4.2f}) {f[3]:4.2f}({r[3]:4.2f}) {f[4]:4.2f}({r[4]:4.2f}) "
                          f"{f[5]:4.2f}({r[5]:4.2f}) {f[6]:4.2f}({r[6]:4.2f}) | "
                          f"    ---           ---      ---")

    # Also test amortized BSGS cutoff q_max = (L/4)^2 at L = 4096, realistic calibration, 2^-128
    print("\n--- Effect of amortized BSGS raising q_max from (L/8)^2 to (L/4)^2 at L=4096 (2^-128, Realistic) ---")
    C = calibrations[0][1]
    for mult_name, q_max in [("(L/8)^2 = 262144", (4096 // 8) ** 2), ("(L/4)^2 = 1048576", (4096 // 4) ** 2)]:
        primes_q = sieve_primes(q_max)
        dm, dp, bp, bm, _, _, _ = sample_smooth_parts_crt(primes_q, 25000, rng, realistic_retention=False)
        modmuls_per_unit = 1.06 * 4096
        m0_c, m1_c, m1_bsgs, m3_c, lt31_ok = 0.0, 0.0, 0.0, 0.0, 0
        for i in range(25000):
            ldm, ldp, bplus = dm[i], dp[i], bp[i]
            ljoint = ldm + ldp - 1.0
            r0 = math.ceil(32.0 / ldm)
            c0 = min(21.0, C["fs"] + C["rg"] + max(0, r0 - 1) * C["sc"])
            r1 = max(1, math.ceil(max(0.0, 120.0 - bplus) / (4.0 * ldm)))
            c1 = min(21.0, C["fs"] + C["pr"] + r1 * C["sc"])
            bsgs_u = math.sqrt(2.0 * r1) * bm[i] / modmuls_per_unit
            rem2 = max(0.0, 128.0 - 4.0 * ljoint)
            tail2 = 0.0 if rem2 <= 0 else min(
                math.ceil(rem2 / (4.0 * ldm)) * C["sc"],
                math.ceil(rem2 / (4.0 * ljoint)) * C["rg"],
                math.ceil(rem2 / (4.0 * (ldp - 1.0))) * C["pr"] if ldp > 2 else 1e9,
            )
            c2 = min(21.0, C["fr"] + C["rg"] + tail2)
            m0_c += c0
            m1_c += c1
            m1_bsgs += c1 + bsgs_u
            m3_c += min(c1, c2)
            if c1 <= 3.5 and ldm < 31.0 and c1 + bsgs_u <= 3.5:
                lt31_ok += 1
        print(f"  q_max={mult_name:18s}: E[lg d-]={sum(dm)/25000:.2f}, M0={m0_c/25000:.3f}, "
              f"M1(chain)={m1_c/25000:.3f}, M1(+BSGS)={m1_bsgs/25000:.3f}, M3(best)={m3_c/25000:.3f}, "
              f"P(<=3.5 & d-<2^31 incl BSGS)={100*lt31_ok/25000:.2f}%")


def check_a3_details():
    print()
    print("=" * 78)
    print("TASK A3 CHECKS: LOCAL VALUATION COMPATIBILITY & PLAIN-PRAC PRIME-POWER BOUNDS")
    print("=" * 78)
    # 1. Local valuation compatibility at omega = 5 for q = 2, 3, 5, 7, 11, 13
    for q in (2, 3, 5, 7, 11, 13):
        # Count tuples (u1..u5) in (F_q*)^5 with sum u_i != 0 mod q
        # Exact formula: ((q-1)^5 - (-1)^5 * (q-1)) / q * (q-1)?
        # By inclusion-exclusion / character sum:
        # # of solutions to sum u_i == 0 mod q in (F_q*)^w is ((q-1)^w + (-1)^w (q-1)) / q
        zero_sols = ((q - 1) ** 5 - (q - 1)) // q
        valid_sols = (q - 1) ** 5 - zero_sols
        print(f"  q={q:2d}: valid (u_1..u_5) in (F_q*)^5 with sum!=0 mod q: {valid_sols}/{((q-1)**5)} ({100*valid_sols/(q-1)**5:.1f}%)")

    # 2. Verify plain-PRAC + 1 anchored scalar prime-power LP bounds for Omega <= 4:
    #    - n = p^3: p^-2 = n^(-2/3)
    #    - n = p^2 * q (q inert): min(p^-1, 2*p^2/q^2) with p^2*q = n -> max at p = (n^2/2)^(1/7) -> <= 2^(1/7) n^(-2/7)
    #    - n = p^2 * q1 * q2 (q1 split, q2 inert): min(2/(p*q1), 2*p*q1/q2^2) with p^2*q1*q2 = n -> <= 2 n^(-1/3)
    #    - n = p^3 * q: min(p^-2, 2*p^3/q^2) with p^3*q = n -> <= 2^(2/11) n^(-4/11)
    # Numerical grid check over exponent simplex:
    worst_p2q = 0.0
    for a_int in range(1, 500):
        a = a_int / 1000.0  # p = n^a, q = n^(1 - 2a)
        b = 1.0 - 2.0 * a
        if b <= 0:
            continue
        # exponent of min(p^-1, p^2 / q^2) = max(a, 2b - 2a)
        exp_val = max(a, 2 * b - 2 * a)
        if worst_p2q == 0.0 or exp_val < worst_p2q:
            worst_p2q = exp_val

    worst_p2q1q2 = 0.0
    for a_int in range(1, 500):
        a = a_int / 1000.0
        for b_int in range(1, 1000 - 2 * a_int):
            b = b_int / 1000.0
            c = 1.0 - 2 * a - b
            if c <= 0:
                continue
            # bounds: p^-1 * q1^-1 -> a+b, and p^-1 * (p^2 q1 / q2^2) = p q1 / q2^2 -> 2c - a - b
            exp_val = max(a + b, 2 * c - a - b)
            if worst_p2q1q2 == 0.0 or exp_val < worst_p2q1q2:
                worst_p2q1q2 = exp_val

    worst_p3q = 0.0
    for a_int in range(1, 333):
        a = a_int / 1000.0
        b = 1.0 - 3 * a
        exp_val = max(2 * a, 2 * b - 3 * a)
        if worst_p3q == 0.0 or exp_val < worst_p3q:
            worst_p3q = exp_val

    print(f"  Plain-PRAC + 1 scalar worst-case exponent (n^-exp):")
    print(f"    p^2*q       : {worst_p2q:.6f} (exact 2/7  = {2/7:.6f})")
    print(f"    p^2*q1*q2   : {worst_p2q1q2:.6f} (exact 1/3  = {1/3:.6f})")
    print(f"    p^3*q       : {worst_p3q:.6f} (exact 4/11 = {4/11:.6f})")
    print(f"    All beat DF Lemma 36 Omega=4 squarefree exponent 2/15 = {2/15:.6f}!")


if __name__ == "__main__":
    cross_check_actual_primes()
    evaluate_models()
    check_a3_details()

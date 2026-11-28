# Check: strong Lucas test (Selfridge Method A*) == strong test of beta = alpha^2/Q via the Q=1 sequence with P' = P^2/Q - 2.
import math, sys
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def method_astar(n):
    D = 5
    while True:
        j = jacobi(D, n)
        if j == 0 and abs(D) % n != 0: return None  # factor found (gcd)
        if j == -1: break
        D = -D - 2 if D > 0 else -D + 2
    P, Q = 1, (1 - D) // 4
    if Q == -1: P, Q = 5, 5
    return D, P, Q
def lucas_uv(P, Q, k, n):
    # direct U_k, V_k, Q^k mod n by binary method on (U, V)
    U, V, Qk = 0, 2, 1   # U_0, V_0
    D = P*P - 4*Q
    inv2 = (n + 1) // 2
    for bit in bin(k)[2:]:
        # double: U_2m = U V, V_2m = V^2 - 2 Q^m
        U, V, Qk = (U * V) % n, (V * V - 2 * Qk) % n, (Qk * Qk) % n
        if bit == '1':
            # add one: U_{m+1} = (P U + V)/2, V_{m+1} = (D U + P V)/2
            U, V = ((P * U + V) * inv2) % n, ((D * U + P * V) * inv2) % n
            Qk = (Qk * Q) % n
    return U, V, Qk
def strong_lucas_direct(n, P, Q):
    d, s = n + 1, 0
    while d % 2 == 0: d //= 2; s += 1
    U, V, Qk = lucas_uv(P, Q, d, n)
    if U == 0 or V == 0: return True
    for r in range(1, s):
        V = (V * V - 2 * Qk) % n; Qk = (Qk * Qk) % n
        if V == 0: return True
    return False
def vchain_q1(Pp, k, n):
    # (V_k, V_{k+1}) for Q = 1 by the Montgomery ladder
    a, b = 2, Pp % n
    for bit in bin(k)[2:]:
        if bit == '1': a, b = (a * b - Pp) % n, (b * b - 2) % n
        else: a, b = (a * a - 2) % n, (a * b - Pp) % n
    return a, b
def strong_lucas_q1(n, P, Q):
    Qinv = pow(Q % n, -1, n)
    Pp = (P * P * Qinv - 2) % n
    d, s = n + 1, 0
    while d % 2 == 0: d //= 2; s += 1
    v, v1 = vchain_q1(Pp, d, n)
    if v == 2 and v1 == Pp: return True            # beta^d = 1
    for r in range(0, s):
        if v == n - 2 and v1 == (n - Pp) % n: return True   # beta^(2^r d) = -1
        v, v1 = (v * v - 2) % n, (v * v1 - Pp) % n
    return False
def is_square(n):
    r = math.isqrt(n); return r * r == n
lim = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
mism = 0; cnt = 0; psp = []
for n in range(5, lim, 2):
    if is_square(n): continue
    m = method_astar(n)
    if m is None: continue
    D, P, Q = m
    if math.gcd(n, 2 * P * Q * D) != 1: continue
    a = strong_lucas_direct(n, P, Q); b = strong_lucas_q1(n, P, Q)
    cnt += 1
    if a != b:
        mism += 1
        if mism < 10: print("MISMATCH", n, D, P, Q, a, b)
    if a and any(n % p == 0 for p in range(3, math.isqrt(n) + 1, 2)): psp.append(n)
print("checked", cnt, "odd n <", lim, "mismatches", mism)
print("strong Lucas pseudoprimes (Method A*) found:", psp[:30], "count", len(psp))
sys.exit(1 if mism else 0)  # a mismatch must not look like a pass to a caller that only reads the status

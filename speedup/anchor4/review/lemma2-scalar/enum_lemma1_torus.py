#!/usr/bin/env python3
"""Exhaustive check of the torus half of PROOF.md Lemma 1 (reviewer's own script).

For odd composite non-square n <= NMAX and several c with Jacobi symbol (c/n) = -1:
T = {x0 + x1 X : x0^2 - c x1^2 = 1 mod n} is listed by brute force over all pairs.
For every prime q | n+1 with q^v || n+1, ALL torus anchors
    g in T,  g^(q^v) = 1,  gcd(x0 - 1, n) = 1  where g^(q^(v-1)) = x0 + x1 X
are listed and compared with the statements of Lemma 1:
  * an anchor exists  iff  v_q(p_i - chi_i) >= v for every prime p_i | n
  * every anchor has order exactly q^v in every T_i (modulo p_i^e_i, and modulo p_i)
  * q^v | p_i - chi_i
  * the q-Sylow subgroup of U_i = {u in T_i : u^(n+1) = 1} is <g> and has order q^v
Also: |T_i| = p_i^(e_i-1) (p_i - chi_i), |U_i| = gcd(n+1, p_i - chi_i), T_i cyclic.
"""
import sys
from math import gcd


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def vq(x, q):
    v = 0
    while x % q == 0:
        x //= q
        v += 1
    return v


def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def rmul(a, b, c, n):
    return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)


def rpow(a, e, c, n):
    r = (1, 0)
    while e:
        if e & 1:
            r = rmul(r, a, c, n)
        a = rmul(a, a, c, n)
        e >>= 1
    return r


def order(a, c, n, cap):
    x = a
    k = 1
    while x != (1, 0):
        x = rmul(x, a, c, n)
        k += 1
        if k > cap:
            return None
    return k


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    nn = pairs = anchored = unanchored = anchors_total = 0
    viol = 0

    def bad(msg):
        nonlocal viol
        viol += 1
        print("VIOLATION:", msg, flush=True)

    for n in range(9, nmax + 1, 2):
        fac = factor(n)
        if len(fac) == 1 and sum(fac.values()) == 1:
            continue
        r = int(n ** 0.5)
        if r * r == n:
            continue
        primes = sorted(fac)
        pes = [p ** fac[p] for p in primes]
        cs = []
        if n % 4 == 3:
            cs.append(n - 1)
        if n % 8 == 5:
            cs.append(2)
        for c in range(2, n):
            if len(cs) >= 4:
                break
            if c not in cs and jacobi(c, n) == -1:
                cs.append(c)
        nn += 1
        for c in cs:
            assert jacobi(c, n) == -1
            chi = [legendre(c, p) for p in primes]
            T = [(x0, x1) for x0 in range(n) for x1 in range(n) if (x0 * x0 - c * x1 * x1) % n == 1]
            # local groups
            Ti = []
            Ui = []
            for p, pe, ch in zip(primes, pes, chi):
                t = [(x0, x1) for x0 in range(pe) for x1 in range(pe) if (x0 * x0 - c * x1 * x1) % pe == 1]
                if len(t) != pe // p * (p - ch):
                    bad(f"n={n} c={c}: |T_i| mod {pe} = {len(t)}, claimed {pe // p * (p - ch)}")
                # cyclic?
                if not any(order(u, c, pe, len(t)) == len(t) for u in t):
                    bad(f"n={n} c={c}: T_i mod {pe} is not cyclic")
                u = [x for x in t if rpow(x, n + 1, c, pe) == (1, 0)]
                if len(u) != gcd(n + 1, p - ch):
                    bad(f"n={n} c={c}: |U_i| mod {pe} = {len(u)}, claimed {gcd(n + 1, p - ch)}")
                Ti.append(t)
                Ui.append(u)
            prodT = 1
            for t in Ti:
                prodT *= len(t)
            if len(T) != prodT:
                bad(f"n={n} c={c}: |T|={len(T)} != prod |T_i|={prodT}")
            for q in sorted(factor(n + 1)):
                v = vq(n + 1, q)
                Q = q ** v
                pairs += 1
                anchors = []
                for g in T:
                    if rpow(g, Q, c, n) != (1, 0):
                        continue
                    x = rpow(g, Q // q, c, n)
                    if gcd(x[0] - 1, n) == 1:
                        anchors.append(g)
                expect = all(vq(p - ch, q) >= v for p, ch in zip(primes, chi))
                if bool(anchors) != expect:
                    bad(f"n={n} c={c} q={q} v={v}: anchors exist={bool(anchors)}, "
                        f"min v_q(p-chi)>=v is {expect}")
                if not anchors:
                    unanchored += 1
                    continue
                anchored += 1
                anchors_total += len(anchors)
                if len(anchors) != (Q // q * (q - 1)) ** len(primes):
                    bad(f"n={n} c={c} q={q}: {len(anchors)} anchors, expected {(Q // q * (q - 1)) ** len(primes)}")
                for i, (p, pe, ch) in enumerate(zip(primes, pes, chi)):
                    if (p - ch) % Q:
                        bad(f"n={n} c={c} q={q} v={v}: q^v does not divide p - chi, p={p} chi={ch}")
                    big = Q
                    while big < pe * pe:
                        big *= q
                    syl = frozenset(u for u in Ui[i] if rpow(u, big, c, pe) == (1, 0))
                    if len(syl) != Q:
                        bad(f"n={n} c={c} q={q} v={v}: q-Sylow of U_i mod {pe} has order {len(syl)}")
                    for g in anchors:
                        for mod in (p, pe):
                            gl = (g[0] % mod, g[1] % mod)
                            o = order(gl, c, mod, mod * mod)
                            if o != Q:
                                bad(f"n={n} c={c} q={q} v={v} g={g}: order mod {mod} is {o}")
                        gl = (g[0] % pe, g[1] % pe)
                        gen = set()
                        x = (1, 0)
                        for _ in range(Q):
                            gen.add(x)
                            x = rmul(x, gl, c, pe)
                        if frozenset(gen) != syl:
                            bad(f"n={n} c={c} q={q} v={v} g={g}: <g> mod {pe} is not the q-Sylow subgroup of U_i")
    print(f"torus Lemma 1: n<={nmax}: moduli={nn}, (n,c,q) triples={pairs}, anchored={anchored}, "
          f"unanchored (confirmed)={unanchored}, anchors={anchors_total}, violations={viol}")
    sys.exit(1 if viol else 0)


if __name__ == "__main__":
    main()

# Referee Report on `speedup/anchor4/PROOF.md` and `a4.c`

**Overall Verdict.** **ACCEPT (with minor editorial notes).** Every mathematical claim in [PROOF.md](file://../../../../speedup/anchor4/PROOF.md) — Lemmas 1–4, completeness for primes (Section 4), soundness for composites (Section 5), and the certified exponent theorem and fallbacks (Section 6) — is **correct**, with **zero counterexamples** found across exhaustive ring enumeration and implementation checks against [a4.c](file://../../../../speedup/anchor4/a4.c). We prove a sharper closed-form **exact formula** for Lemma 3, flag one non-soundness floating-point tie quirk in `a4.c:625`, and note minor editorial omissions in Sections 3, 6.2, 6.3, and 8.

---

## 1. Audit of Lemma 3 (Ring Round) — Verdict: **SOUND (Exact Formula Proved; 0 Counterexamples)**

### Line-by-line proof audit (`PROOF.md` lines 79–96)
Every step of the proof holds without gap:
- **Line 83–84 ($\psi_q, \psi'_q$):** On $H$, $z^n = \bar z \implies z^{n+1} = \mathrm N(z)$ and $z^{n-1} = \bar z/z$, so $\psi_q(z) = z^{(n^2-1)/q^{\kappa_q}}$ and $\psi'_q(z) = z^{(n^2-1)/q^{\kappa'_q}}$ land in $L_i[q^\infty] \to \langle h_q \rangle_i$ and $\{u \in T_i : u^{n+1} = 1\}[q^\infty] \to \langle h'_q \rangle_i$ by Lemma 1.
- **Line 86 (Odd $q$ surjectivity):** Restricting to $L_i \subset H_i$ gives $b \mapsto (b^2)^{(n-1)/q^{\kappa_q}}$, surjective onto $\langle h_q \rangle_i$ since squaring is a bijection on odd-order groups; restricting to $\{u \in T_i : u^{n+1}=1\} \subset H_i$ gives $u \mapsto (u^{-2})^{(n+1)/q^{\kappa'_q}}$, likewise surjective onto $\langle h'_q \rangle_i$.
- **Line 88 (Prime 2 — the key improvement over uniform-$z$ B2):** Requiring an **odd** power $h^j$ ($h = h_2$ or $h'_2$) cleanly removes the index-2 obstruction in $\mathrm N(H_i)[2^\infty]$: if any $z \in H$ achieves an odd power, then $\psi_2(z)$ generates $C_i = \langle h_i \rangle$ at every prime $p_i$, forcing $\psi_2(H_i) = C_i$ for all $i$; otherwise $0$ elements of $H$ pass.
- **Line 90 (Product surjectivity):** Distinct odd primes $q \in Q_-^{\text{odd}}$, $q' \in Q_+^{\text{odd}}$ (disjoint because $\gcd(n-1, n+1) = 2$), and $2$ have pairwise coprime target orders on the cyclic group $H_i$, so their joint map is surjective onto a group of order $D^\omega$. Diagonal odd-prime tuples and odd diagonal $2$-part tuples give at most $\frac{1}{2}|H| D^{1-\omega}$ elements of $H$.
- **Line 92–93 (Sample space size):** Since $n$ is odd and non-square, some $e_i$ is odd; the local norm $\mathrm N : R_i^* \to G_i$ is surjective even for $e_i \ge 2$ (mod $p_i$ onto $\mathbb F_{p_i}^*$; on $1$-units via scalar squaring $a \mapsto a^2$, bijective since $p_i$ is odd). Hence $R^*_- = \{z \in R^* : (\mathrm N(z)/n) = -1\}$ has size exactly $|R^*|/2$, and the rejection-sampler set $S = \{z \in R \setminus \{0\} : (\mathrm N(z)/n) \in \{0, -1\}\}$ has size $|S| = n^2 - 1 - \frac{1}{2}|R^*| \ge \frac{1}{2}|R^*|$, yielding $\Pr[\text{accept}] \le F \cdot D^{1-\omega}$.
- **Line 95 (Second bound $\le D^{1-\Omega}$):** $|H_i|/|R_i^*| \le p_i^{-2(e_i - 1)}$ by Fact (c). Writing $D = S_- S_+ 2^{\kappa^*}$, for inert $p_i$ we in fact have $2D \mid p_i^2 - 1$ (since $2^{\kappa^*}$ divides one of $p_i \mp 1$ and $2$ divides the other), and for split $p_i$ all three pairwise-coprime factors divide $p_i - 1$, so $D \mid p_i - 1$. In both cases $D < p_i^2$, whence $F \le \prod p_i^{-2(e_i - 1)} \le D^{-(\Omega - \omega)}$ and $F D^{1-\omega} \le D^{1-\Omega}$.

### Exact Closed-Form Formula for Lemma 3
We can sharpen Lemma 3's inequality to an exact equality for **every** odd non-square composite $n$, every $c$ with $(c/n) = -1$, every valid anchor tuple on both sides, every $1 \le \kappa_q \le v_q$, and **both** conventions for $\kappa^*$:

**Proposition (Exact acceptance of Lemma 3).** *Let $S = \{z \in R \setminus \{0\} : (\mathrm N(z)/n) \ne +1\}$, so $|S| = n^2 - 1 - \frac{1}{2}|R^*|$. Then:*
$$\Pr_{z \in S}[\text{ring round accepts}] = \begin{cases}
\displaystyle \frac{\frac{1}{2}|H|\,D^{1-\omega}}{n^2 - 1 - \frac{1}{2}|R^*|} & \text{if } v_2(|H_i|) = v_2(n^2 - 1) \text{ for every } i = 1, \dots, \omega, \\[10pt]
0 & \text{otherwise.}
\end{cases}$$

*Proof.* (1) Since $\psi_2(z) = z^{(n^2-1)/2^{\kappa^*}}$ on cyclic $H_i$ (whose exponent divides $n^2-1$), $\psi_2(H_i)$ contains an element of order $2^{\kappa^*}$ iff $v_2(|H_i|) = v_2(n^2-1)$. If $v_2(|H_i|) < v_2(n^2-1)$ for even one $i$, then $z_i^{(n^2-1)/2} = 1$ on all of $H_i$, so neither condition 3 nor condition 5 can ever hold ($\Pr = 0$).
(2) Suppose $v_2(|H_i|) = v_2(n^2-1) = v + b$ ($v = v_2(n-1), b = v_2(n+1)$) for all $i$. Every $z \in H$ passing condition 3 (or 5) generates $H_i[2^\infty] \cong C_{2^{v+b}}$ locally:
- If $p_i$ is **inert**, $v_2(p_i^2 - 1) = v + b$ (both for $n \equiv 1 \bmod 4$, where $v_2(p_i-1) = v$, and $n \equiv 3 \bmod 4$, where $v_2(p_i+1) = b$), so $(\mathrm N(z_i)/p_i) = z_i^{(p_i^2-1)/2} = -1$.
- If $p_i$ is **split**, $v_2(p_i - 1) \ge v + b > v$, so $(\mathrm N(z_i)/p_i) = x_i^{(n+1)(p_i-1)/2} = +1$.

Multiplying over $i$ gives $(\mathrm N(z)/n) = \prod_i \chi_i^{e_i} = (c/n) = -1$ **automatically** for every passing $z \in H$ — zero elements are lost to the Jacobi filter!
(3) When $2 \in Q_+$ is in use ($n \equiv 3 \bmod 4$, $\kappa_2 = 1, h_2 = -1$), condition 5 says $z^{(n^2-1)/2^{\kappa'_2}} = (h'_2)^j$ ($j$ odd); raising to $2^{\kappa'_2 - 1}$ gives $z^{(n^2-1)/2} = (-1)^j = -1$, so condition 3 is **automatically implied** by condition 5. Thus the exact number of accepting $z \in S$ is $\frac{1}{2}|H| D^{1-\omega}$, giving the stated ratio. In particular, conditional on a unit draw in $R^*_-$ (size $\frac{1}{2}|R^*|$), $\Pr[\text{accept} \mid z \in R^*_-] = F \cdot D^{1-\omega}$ with **exact equality** whenever $v_2(|H_i|) = v_2(n^2-1)$ for all $i$; over $S$ itself, $\Pr[\text{accept}] < F \cdot D^{1-\omega}$ strictly because every composite has nonzero non-units. $\square$

### Exhaustive Enumeration Results ([verify_lemma3_exhaustive.py](file://../../../../speedup/anchor4/review/neon2/verify_lemma3_exhaustive.py))
Independently verified from scratch (without consulting `ref/`):
- **31 whole-ring moduli** enumerated over **every nonzero element of $R$** (up to $n = 1155 = 3 \cdot 5 \cdot 7 \cdot 11$, $|R| = 1{,}334{,}025$), covering $\omega \in \{1, 2, 3, 4\}$, non-squarefree $p^3, p^2 q, p^2 q r$, and both $n \equiv 1, 3 \pmod 4$.
- **18 larger moduli** enumerated over **all of $H$ via CRT** (up to $n = 34{,}447$), including non-squarefree $p^3 q$ ($2125$), $\omega = 4$ for $n \equiv 1 \pmod 4$ ($32{,}045$) and $n \equiv 3 \pmod 4$ ($5187$), and rich nonzero two-sided odd-anchor cases ($4579 = 19 \cdot 241$ with scalar $2^1, 3^1$ and torus $2^2, 5^1$; $26{,}269 = 109 \cdot 241$ with scalar $2^2, 3^1$ and torus $5^1$).
- **242** $(n, c, Q_-, Q_+, \kappa)$ configurations (**76** nonzero, **166** zero; **29** two-sided; **82** strict sub-levels $\kappa < v$; **23** $n \equiv 3 \bmod 4$ $\kappa^*$ variants), **2,023 independent valid anchor tuples** across both sides:
  - **Exact closed-form mismatches:** `0`
  - **Claim 1 ($\le F \cdot D^{1-\omega}$) violations:** `0` (max ratio over $S$: `0.986801`; exact equality on $R^*_-$ attained in `814` tuples)
  - **Claim 2 ($\le D^{1-\Omega}$) violations:** `0` (max ratio: `0.158416`)

---

## 2. Audit of Sections 4, 5, 6 and `a4.c` — Verdict: **SOUND (No Uncovered Composite Cases; Minor Notes)**

Verified mathematically and via [audit_sections_4_5_6.py](file://../../../../speedup/anchor4/review/neon2/audit_sections_4_5_6.py):

1. **Section 6 Theorem & `certified_exponent` (`a4.c:550–577`):**
   - All odd composite non-squares $n > 1$ are partitioned with zero gaps: $\Omega = 2, \omega = 1$ ($p^2$) and $\Omega = 4, \omega \in \{1, 2\}$ ($p^4, p_1^2 p_2^2$) are perfect squares rejected in Step 1 (`a4.c:1149`); all remaining seven $(\Omega, \omega)$ pairs with $\Omega \le 4$ match the seven rows of Lemma 4 (independently verified on all 9,679 $(n, \chi)$ pairs with $9 \le n < 10^4, \Omega \le 4$: `0` violations); and $\Omega \ge 5$ (including all non-squarefree prime powers such as $p^5, p^4 q, p^3 q^2, p^3 q^3$) is covered by Lemma 2 ($\le d^{1-\Omega} \le d^{-4}$) and Lemma 3 ($\le D^{1-\Omega} \le D^{-4}$).
   - Integer floor evaluation in `certified_exponent` (`ilog2z` and integer division for $\lfloor \alpha(\ell - 1)\rfloor - \tau$) rounds strictly downward: checked across 4,500 parameter tuples (including tiny $\ell = 4$ and $R = 0$), `0` soundness violations.
   - Because Steps 1–4 are deterministic functions of $(n, k)$, there is **no** adaptive conditioning issue when selecting $(R, r)$, anchors, or fallback branches.
2. **Prime completeness (Section 4) and `a4.c` edge cases:**
   - **Tiny $n$ ($n \le 200$):** In normal operation, Step 1 trial-divides up to $B \ge 2048$ and deterministically proves primality for all $n < B^2 = 4{,}194{,}304$ (`a4.c:1134, 1142–1148`). If trial division is suppressed (`--no-trial` or tiny `-B`), `a4.c:1628` guards `sqft3_os` with `n > 200` and routes $n \le 200$ fallbacks to Miller–Rabin (`mr_rounds`, error $\le 4^{-\lceil k/2\rceil}$ for all odd composites $n \ge 9$, including $n = 9$ where $2/8 = 1/4$). Moreover, we checked all odd non-squares $n < 4096$: `0` have $a \ge n$ or $t \ge n$, so `mod_mul_small` never overflows its shift `hi << s` even under `--no-trial` (and in normal mode $n > 4{,}194{,}304 \gg 4096$).
   - **No small non-residue ($a \ge 4096$) or no small $t < 4096$:** If no prime $< 4096$ has $(a/n) = -1$, `a4.c:1161` cleanly runs $\lceil k/2 \rceil$ uniform Miller–Rabin rounds ($e = 2\lceil k/2 \rceil \ge k$). If no $t \in [1, 4095]$ has $((t^2-c)/n) = -1$, `a4.c:1323` disables the torus chain and proceeds safely on the scalar chain.
   - **SQFT3 fallback (`a4.c:718–749, 1628–1635`):** `sqft3_rounds(k)` and `floor(tt * log2(331776.0) - 4.0)` satisfy exact integer $331776^{tt} \ge 16 \cdot 2^e$ and $e \ge k$ for **every** $k \in [1, 4096]$ (`0` violations). Also `sqft3_os` is only called after `a < 4096` was found, so `choose_c` terminates with $c \le a < 4096$ (or hits a factor and rejects).
   - **$Q$-split when $F F_p > n$ or $d_m d_p > n$, and $\gcd(F, F_p) = 2$ ($n \equiv 3 \bmod 4$):** Verified algebraically that $1 \le \rho = n \bmod (F F_p) \le F F_p - 1$, $(\rho - 1)/F \ge 0$, $(\rho + 1)/F_p \ge 1$, and `r_pow_window` handles $E = 0$ cleanly (`sqft3_fast.c:660`).
3. **Minor non-soundness findings / editorial notes:**
   - **Non-soundness performance quirk in `a4.c:625`:** `best_plan` checks `approx_exponent(...) >= k_target + 1e-6` before calling `certified_exponent`. When $D$ and $d$ are exact powers of 2 hitting `k_target` exactly (e.g., $\ell = 2048, D = d = 2^{16}, R = 1, r = 1, k = 128$: `certified_exponent = 128`, `approx_exponent = 128.0`), line 625 skips the valid optimal plan and adds 1 unnecessary scalar round. Changing `+ 1e-6` to `- 1e-6` fixes this without affecting soundness (line 626 still checks exact `certified_exponent >= k_target`).
   - **Minor `PROOF.md` editorial notes:**
     1. *Line 41:* "$u$ is obtained from a separate power $z_0^{(n+1)/F_+}$" should say $B_0 = z_0^{(n+1)/F_+}$ and $u = \bar B_0 / B_0$ (as implemented in `a4.c:1438–1454`).
     2. *Lines 35–36 & 129:* Mention accepting primes $n \le B$ (and $n < B^2$) in Step 1, the $t < 4096$ cap for $z_0 = t + X$ (falling back to scalar-only), and clarify that the $n \le 200$ MR fallback applies only when fallback is reached (in default mode Step 1 decides all $n < 2048^2$ deterministically).
     3. *Line 109:* Specify that "Lemma 36" is the numbering in the BRICS RS-03-9 technical report (the 2006 *J. Cryptology* paper renumbers it).
     4. *Line 125:* "and Lemma 3 is an equality" is exact conditional on $z \in R^*_-$; over the actual sampler domain $S$, acceptance is $D^{-4}(1 - O(1/p_{\min}))$ (asymptotic equality).

---

## 3. Audit of Section 8 (Relation to Published Work) — Verdict: **MOSTLY ACCURATE (Two Missing Clarifications)**

1. **Berrizbeitia–Berry (2000, *J. Symbolic Comput.* 30(2), 151–160) & Damgård–Frandsen (2006, *J. Cryptology* 19(4), §3.1, pp. 501–502):**
   - Section 8 accurately credits BB 2000 for the generalized strong test with verified $r$-th roots of unity and notes that Lemma 2 adds choosing tested levels $\kappa_q \le v_q$ below the full prime power.
   - **Omission:** Section 8 should also cite **Damgård–Frandsen (2006, §3.1, pp. 501–502)** on the scalar bullet, as DF explicitly analyzed applying precomputed root-of-unity subgroup membership (contrasted with cyclotomic-polynomial evaluation $\Phi_r$) to Miller–Rabin / smooth divisors of $n - 1$. (Neither BB 2000 nor DF 2006 §3.1 used Pohlig–Hellman + BSGS for large trial-division primes $q \sim 2^{20}$; that engineering step is standard and already present in `speedup/odd-order`.)
2. **Damgård–Frandsen (2003/2006, EQFT & Lemma 36) & Seysen (2005, IACR ePrint 2005/462, SQFT3):**
   - Attribution of EQFT (order-24 roots reused across quadratic rounds) and Lemma 4 (= BRICS RS-03-9 Lemma 36) is accurate.
   - **Minor nuance on Seysen (2005):** In SQFT3, only the $2$-part root comes from the deterministic startup (`MR2` / free $i$); the cubic root of unity is learned dynamically from the first random round and linked via the state `st` across rounds, rather than fixed deterministically upfront.
3. **Comparison with Couveignes–Ezome–Lercier (2012, arXiv:1204.1657; *Rend. Circ. Mat. Palermo* 61(2), 261–278):**
   - Not mentioned in Section 8, and clearly distinct: CEL 2012 uses cyclic degree-$d$ Kummer extensions ($d$ growing as $\sim \sqrt{k}$) without smooth factors of $n \pm 1$, proving explicit Frobenius-kernel bounds for $\omega < d/2$ (Theorem 3) and pairing with Miller–Rabin (Theorem 4) for asymptotic cost $k^{1/2+o(1)}$ MR-units as $k \to \infty$. For fixed practical targets ($k = 128, 256$), A4's $d = 2$ anchored test is substantially faster on random primes, whereas CEL wins asymptotically as $k \to \infty$.
4. **What in A4 is NOT already in BB 2000, DF 2006, Seysen 2005, or CEL 2012?**
   - **Honest assessment:** All core mathematical pillars are published (verified root-of-unity subgroup membership, DF Lemma 36 for $\Omega \le 4$, deterministic startup + linked quadratic rounds) or already prototyped in this repository (`speedup/odd-order`, `t2`). The specific pieces in A4 not present in those four papers are incremental and clean:
     1. **Lemma 3's odd-power-at-2 condition inside $R^*_-$ with independent fixed two-sided anchors and truncated tested levels $\kappa_q \le v_q$:** eliminates any factor-of-2 loss at $q = 2$ without requiring both anchors to come from the same element of $H$, while keeping BSGS tables bounded when $v_q$ is large.
     2. **Fixed small dual-anchor startup $z_0 = t + X$ (`((t^2-c)/n) = -1`):** extracts both $n - 1$ and $n + 1$ anchors in one `~2.1`-unit chain (`0M+0R` per multiply by $t + X$) with guaranteed full 2-part retention on both $n \equiv 1, 3 \pmod 4$, enabling dual anchoring already on the first random ring round.
     3. **Unified certified-exponent theorem (Section 6) & exact integer planner:** combines DF Lemma 36's seven $(\Omega, \omega)$ bounds multiplicatively with $D^{1-\omega}$ and $d^{1-\Omega}$ across arbitrary $(R, r)$ plans, with deterministic fallback to SQFT3 / Miller–Rabin.

---

## Scripts Under `speedup/anchor4/review/neon2/`
- [verify_lemma3_exhaustive.py](file://../../../../speedup/anchor4/review/neon2/verify_lemma3_exhaustive.py) — Whole-ring (31 moduli up to $|R| = 1{,}334{,}025$) and exact-CRT (18 moduli up to $n = 34{,}447$) exhaustive verification of Lemma 3 and our exact closed-form formula across 2,023 independent valid anchor tuples.
- [audit_sections_4_5_6.py](file://../../../../speedup/anchor4/review/neon2/audit_sections_4_5_6.py) — Exact verification of SQFT3 fallback ($k = 1..4096$), Section 6 `certified_exponent` (4,500 tuples) and the `a4.c:625` tie quirk, DF Lemma 4 on tiny composites ($n < 10^4$), and `mod_mul_small` bounds for $n < 4096$.

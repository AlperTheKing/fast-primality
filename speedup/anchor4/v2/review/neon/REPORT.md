# Independent Referee Report: `PROOF-v2.md` (Sections 3–8) and `a4v2.c`

## Summary Table

### Mathematical claims (`PROOF-v2.md`, Sections 3–8)

| Claim / Section | Status |
|---|---|
| §3 — One terminal test (scalar and torus sides) | Correct and proved (minor wording slip; see Details §1) |
| §3 — The component of 2 first | Correct and proved |
| §3 — Last digit of the membership test | Correct and proved |
| §4 — Trace expression $u=(h-2tX)/d$, $P=2h/d$, and ladder identities ($V_{2i},V_{2i+2},V_{2i+1}$) | Correct and proved |
| §4 — Recovery formulas $\alpha=V_m/2$, $\beta=(hV_m-dV_{m+1})/(4ct)$ | Correct and proved |
| §4 — Unit criterion $\gcd(ht,n)=1$ and non-unit exit ($n>2^{64}$ composite, $n\le2^{64}$ fallback) | Correct and proved |
| §5 — Lemma 1′ (order $q^j$, divisibility $q^j\mid p_i-1$ or $p_i-\chi_i$, Sylow subgroup $S_i,S_i'$) | Correct and proved |
| §5 — Lifted condition: primes pass | Correct and proved |
| §5 — Lemma C (exact count $A$ and bound $A/|S|\le q^{j(1-\omega)}$) | Correct and proved |
| §5 — Lemma 2′ (scalar round with partial-order anchors, both bounds) | Correct and proved |
| §5 — Lemma 3′, first part (ring round with partial-order anchors, both bounds) | Correct and proved |
| §6 — $G=a^{(u-1)/2}X$ has order $2^{s+1}$ in $R$ and every $R_i$; odd powers $=G\langle g\rangle$ | Correct and proved |
| §6 — Condition 3⁺ implies condition 3 for $z\in H$, and primes pass | Correct and proved |
| §6 — Lemma 3′, second part, first bound ($\le F\,D^{1-\omega}$) | Correct and proved |
| §6 — Lemma 3′, second part, second bound ($\le D^{1-\Omega}$) | **Correct, proof has a gap** (see Details §2) |
| §6 — Identity $\mathrm N(W)^f\mathrm N(z)^{(f-1)/2}U=z^m$ and equivalence of program's test with 3⁺ for $z\in H$ | Correct and proved |
| §7 — Learning one scalar anchor: primes pass | Correct and proved |
| §7 — Proposition ($\Pr[\text{probable prime}]\le2^{-\min(e_0,e_1)}$) | Correct and proved |
| §8 — Theorem′ (combined error bound for `a4v2`) | Correct and proved (once §6 gap is closed; `a4v2` itself never mixes 3⁺ with torus anchors) |

### Code conformance (`a4v2.c` vs. `PROOF-v2.md`)

| Code item (`a4v2.c`) | Status |
|---|---|
| `lifted_scalar` (L700–L717) | Conforms |
| `lifted_torus` (L724–L742) | Conforms |
| `setup_joint_root` (L1248–L1272) | Conforms |
| `joint_member` (L1277–L1292) | Conforms |
| `select_learning_axis` (L1082–L1105) | Conforms (slightly stricter precondition; see Details §3) |
| `learned_order` (L1108–L1120) | Conforms |
| `ring_accept` (L1295–L1395) | Conforms |
| `scalar_accept` (L1407–L1417) | Conforms |
| `ring_credit` (L1580–L1606) | Conforms |
| `a4_decide`, scalar anchors through scalar rounds (L1973–L2329; also ring chain L1927–L1972) | Conforms |

No case was found where `a4v2.c` accepts an input outside the proof's conditions, credits more than the note proves, or can reject a prime.

---

## Details (Gaps, Errors, and Discrepancies)

### 1. Minor wording slip in §3 ("One terminal test", `PROOF-v2.md` L30)
- **Issue:** On the scalar side, L30 states "All these values are equal to $a^{n-1}$." Under `-P` (ring chain first), the scalar chain uses base $\mathrm N(z_0)$ instead of $a$, so the values are $\mathrm N(z_0)^{n-1}$.
- **Fix:** Write "$w^{F_-}$ (that is, $a^{n-1}$, or $\mathrm N(z_0)^{n-1}$ after a ring chain)", since $g_2^{2^{s-1}}=w^{F_-/2}=-1\implies g_q^{q^v}=w^{F_-}=(-1)^2=1$ holds identically in both cases.

### 2. Gap in the proof of Lemma 3′, second part — second bound (`PROOF-v2.md` L95–L99)
- **Gap (primary — unstated "no torus anchors" restriction):** Neither the §6 setup (L85) nor the statement of Lemma 3′, second part (L95) assumes that no torus anchors are in use (that restriction appears only in §1 L15 and after the proof in L105). Yet the proof of the second bound (L99) asserts:
  > "the odd part of $D$ divides $p_i-1$ and is prime to $2^{s+1}$."
  
  If odd torus anchors are present and $\chi_i=-1$ (inert), the odd torus factor $S_+$ of $D$ divides $p_i+1$, not $p_i-1$; hence the odd part $S_-S_+$ of $D$ divides $p_i^2-1$ rather than $p_i-1$.
- **Gap (secondary — incomplete citation on L99):** L99 cites only fact (d) of `../PROOF.md` for "$|H_i|$ divides $p_i-1$ in the split case." Fact (d) alone embeds $H_i$ into $G_i=(\mathbb Z/p_i^{e_i})^*$ (of order $p_i^{e_i-1}(p_i-1)$); eliminating the $p_i^{e_i-1}$ factor when $e_i>1$ also uses fact (b) ($|H_i|$ is coprime to $p_i$) or fact (c) (reduction modulo $p_i$ is injective on $H_i$).
- **How to close:** The claim of Lemma 3′, second part is true even with odd torus anchors (for $n\equiv1\bmod4$, $2\notin Q_+$ so torus anchors are odd and coprime to $S_-$ and $2^{s+1}$). Close both gaps either by:
  1. Adding "without torus anchors" to the statement of Lemma 3′, second part (matching L15 and L105) and citing facts (b)/(c) alongside (d); or
  2. Keeping the general statement and replacing the L99 argument with: by facts (b)–(d), $|H_i|$ divides $p_i-1$ (split) or $p_i^2-1$ (inert), so $2^{s+1}$ divides $p_i-1$ (split) or $p_i^2-1$ (inert); by Lemmas 1 and 1′, the odd part $S_-S_+$ of $D$ is coprime to $2^{s+1}$ and divides $p_i-1$ (split, since $S_-,S_+$ are coprime divisors of $p_i-1$) or $(p_i-1)(p_i+1)=p_i^2-1$ (inert). Hence $D\mid p_i-1$ in the split case and $D\mid p_i^2-1$ in the inert case.

### 3. Minor conservative discrepancy in `select_learning_axis` (`a4v2.c` L1085 vs. `PROOF-v2.md` L109)
- **Discrepancy:** §7 (L109) states the precondition "no torus anchors and no condition 3⁺." `select_learning_axis` (L1085) checks `S->chain != 0` instead of `S->nt != 0`. If a ring chain (`-P`) or separate torus chain ran, `S->chain` is `1` or `2`; even if every torus prime failed to yield an anchor or was later dropped so `S->nt == 0`, learning is not activated.
- **Impact:** Strictly conservative — it only omits an optional optimization and cannot accept extra composites, over-credit, or reject a prime.

---

## Independent Brute-Force Verification (scripts in `review/neon/`)

All scripts ran cleanly with zero mismatches or bound violations:
- `check_lemma_c.py`: verified Lemma C's exact count $A$ and bound $A/|S|\le q^{j(1-\omega)}$ over 69 $(q,(b_i),j)$ configurations (including unequal $b_i$ and $b>j$) and all 376 cyclic subgroups $\Gamma$ with injective projections.
- `check_sec6_and_lemmas.py`, `check_exhaustive.py`, `check_adversarial.py`, `check_diff_sylow_and_sec7.py`: verified §4 ladder identities on 504 $(n,c,t,m)$ cases; §6 identity, program-test equivalence, exact $H$-count, and Lemma 3′ second-part bounds on full $n^2$-element enumerations of $(\mathbb Z/n)[X]/(X^2-a)$ ($n\le600$) plus CRT-exact $H$ enumerations up to $n\le32005$ (covering $\omega=2,3$, non-squarefree $p^2q$ and $p^3$, partial-order odd anchors, and added torus anchors); Lemmas 2′ and 3′ (first part) on composites with unequal local Sylow sizes $b_i$ and $b>j$ on both sides; and §7 exact adaptive probability against $2^{-\min(e_0,e_1)}$ on 13 small composites.
- `check_c_conformance.py`: cross-checked `target/a4v2-san count` outputs (`sacc`, `racc`, `racc2`, `lacq`, `lnot`, `lrej`, `roots`, `D`, `dm`, `em`, `exponent`) against an independent Python implementation of `PROOF-v2.md` on 32 `(n, a, opts)` instances exercising partial-order scalar/torus anchors, `J2=1`, and learning with `lacq > 0` (0 discrepancies). Also verified `target/a4v2-san selftest` and edge-case primes ($E=1\Rightarrow\texttt{S->E}=0$, Fermat/Mersenne primes, and $v_2>62$ `big`/`bigp` paths).

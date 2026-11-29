# A4, version 2: what changes and why the bound still holds

Version 2 (`a4v2.c`) is the test of [`../PROOF.md`](../PROOF.md) with a different order of work, less repeated arithmetic, and three refinements that give a ring round or a scalar round more credit. The statement is unchanged: a prime is never rejected, and for every fixed odd composite $n$ the answer "probable prime" has probability at most $2^{-e}$, where $e\ge k$ is printed with the verdict.

This note lists every change and proves what it needs. Notation, Lemmas 1–4 and the Theorem are those of `PROOF.md`; a primed number (Lemma 2′) replaces the statement with the same number. Sections 2–4 change nothing in the set of accepted inputs or only move work; Sections 5–7 change acceptance conditions and are the ones that need a proof.

The refinements of Sections 3 (one terminal test, last digit), 5, 6 and 7 and the ladder of Section 4 were found and first implemented by Codex in the studies under `speedup/odd-order/comparison/fable-a4/` (`early-components`, `partial`, `dyadic`, `partial/learn`, `joint-ladder`). The proofs below were written independently of those notes and then compared with them; the checks of Section 9 were run on this program.

## 1. Summary of the algorithm

Steps 1 and 2 of `PROOF.md` (screen, parameters) are unchanged. The rest reads as follows; $F_-$, $F_+$, $Q_-$, $Q_+$ as before, $s=v_2(n-1)$.

3. **Scalar chain.** $w=a^{(n-1)/F_-}$ and $g_q=w^{F_-/q^v}$ for $q\in Q_-$. The component of 2 is computed first; reject unless $g_2^{2^{s-1}}=-1$. For odd $q$ let $j\ge0$ be least with $g_q^{q^j}=1$ (so $j\le v$). If $j=0$, drop $q$. If $j=v$, $g_q$ is an anchor as before. If $0<j<v$ and $q^v\le2^{20}$, $g_q$ is kept as an *anchor of partial order* $q^j$ (Section 5); if $q^v>2^{20}$, drop $q$. Reject unless $\gcd(\prod(g_q^{q^{j-1}}-1),n)=1$, the product over the kept odd $q$.
4. **Torus chain** (only if the plan with torus anchors is estimated to be cheaper). $u=(\bar z_0/z_0)^{(n+1)/F_+}$ by the ladder of Section 4, then the same treatment of $g'_q=u^{F_+/q^v}$, $q\in Q_+$, in $T$; here the test at 2 is $g_2'^{\,2^{v-1}}=-1$, and if $2\notin Q_+$ reject unless $g_q'^{\,q^v}=1$ for the first listed $q$.
5. **Plan.** As before, with the credits of Sections 5–7. For $n\equiv1\bmod4$ without torus anchors the ring credit may contain $2^{s+1}$ instead of $2^{s}$ (Section 6). One more scalar anchor may be planned for (Section 7).
6. **Ring rounds and scalar rounds** as before, with the lifted condition of Section 5 at anchors of partial order, the condition of Section 6 when the ring credit contains $2^{s+1}$, and the learning step of Section 7 after the first ring round.

With the option `-P` step 3 may instead start with the ring chain of version 1 (one power of $z_0$ giving the scalar chain with base $\mathrm N(z_0)$ and the torus chain at once). The treatment of the components is the same.

Every choice in steps 1–5 is a function of $n$, the target and the options.

## 2. Order of work

Version 1 chose between the scalar chain and the ring chain before either was run and started with the ring chain when its estimate was lower. A composite without small factors was then rejected only after a power in $R$, about 2.6 times the cost of the scalar chain. Version 2 always starts with the scalar chain, whose first value is $a^{(n-1)/2}$; the torus chain is decided afterwards, with the anchors that the scalar chain gave. `-P` restores the old order for inputs that are expected to be prime.

This changes which anchors are found, not the test. The Theorem holds for whatever anchors and round counts are used.

## 3. Repeated arithmetic that was removed

**One terminal test.** Let $\beta$ be the base of the scalar chain: $a$, or $\mathrm N(z_0)$ after the ring chain of `-P`. Version 1 rejected unless $g_q^{q^v}=1$ for every $q\in Q_-$. All these values are equal to $\beta^{n-1}$. The test $g_2^{2^{s-1}}=\beta^{(n-1)/2}=-1$, which both versions make, implies $\beta^{n-1}=1$. So the other tests can never fail after it, and version 2 omits them. On the torus side all the values $g_q'^{\,q^v}$ are equal to $u_0^{\,n+1}$ with $u_0=\bar z_0/z_0$. After a ring chain, $z_0^n=\bar z_0$ gives $u_0=z_0^{n-1}$ and $u_0^{\,n+1}=z_0^{n^2-1}=\overline{z_0^{\,n}}/z_0=1$. After a separate torus chain, $g_2'^{\,2^{v-1}}=-1$ implies it when $2\in Q_+$, and otherwise one test $g_q'^{\,q^v}=1$ is kept.

**The component of 2 first.** The components $g_q$ come from a product tree. Version 2 walks the tree to the leaf of 2 first and compares before computing the other leaves. Only the order of the operations changes.

**Last digit of the membership test.** To test $t\in\langle h\rangle$ for $h$ of order $q^\kappa$, the program finds digits $c_0,\dots,c_{\kappa-1}$: with $h_1=h^{q^{\kappa-1}}$, step $i$ needs $c_i$ with $t_i^{\,q^{\kappa-1-i}}=h_1^{c_i}$ and sets $t_{i+1}=t_i\,h^{-c_iq^i}$, $t_0=t$; a missing digit rejects. Version 1 accepted iff $t_\kappa=1$. At the last step the equation is $t_{\kappa-1}=h_1^{c}$ itself, an equality of residues modulo $n$ (found in a table of the powers of $h_1$, or by a baby-step table and multiplications by the unit $h_1^{-T}$, which also gives an equality of residues). Then $t_\kappa=t_{\kappa-1}h^{-cq^{\kappa-1}}=t_{\kappa-1}h_1^{-c}=1$. So the last correction and the last comparison are implied, and version 2 accepts as soon as the last digit is found. The accepted set is the same.

## 4. The torus chain as a ladder on traces

Let $z_0=t+X$, $d=t^2-c=\mathrm N(z_0)$, $h=t^2+c$ and $u=\bar z_0/z_0=(h-2tX)/d$. The choice of $t$ makes $(d/n)=-1$, so $d$ is a unit, and $c$ is a unit because $(c/n)=-1$. Put $V_i=u^i+u^{-i}=u^i+\bar u^{\,i}\in\mathbb Z/n$ and $P=V_1=2h/d$. From $V_{i+1}=PV_i-V_{i-1}$,
$$V_{2i}=V_i^2-2,\qquad V_{2i+2}=V_{i+1}^2-2,\qquad V_{2i+1}=\frac{V_{2i}+V_{2i+2}}{P}.$$
The program carries $(V_i,V_{i+1})$ through the bits of the exponent $m=(n+1)/F_+$ with two squares per bit. Writing $P=p/q'$ in lowest terms with $q'>0$, the division by $P$ is a product by the word $q'$, an exact division by the word $|p|$ and a change of sign if $p<0$; the division by $4ct$ is treated in the same way. If $u^m=\alpha+\beta X$ then $V_m=2\alpha$, and the coefficient of $1$ in $u^{m+1}=u^m\cdot u$ is $(\alpha h-2tc\beta)/d=V_{m+1}/2$, hence
$$\alpha=\frac{V_m}{2},\qquad\beta=\frac{hV_m-dV_{m+1}}{4ct}.$$
All of this holds in $R$ for every odd $n$ for which the words $q'$, $p$ and $4ct$ are units modulo $n$; $q'$ always is, the other two are units exactly when $\gcd(ht,n)=1$. The result is then the element $u^m$ of $T$ itself, the same that the chain in $R$ of version 1 computes, so nothing after this step changes. `a4v2 selftest` compares the two computations on random moduli of 8 to 2048 bits.

If one of the words is not a unit, $n$ has a common factor with a positive integer below $2^{32}$. For $n>2^{64}$ that is a proper factor and the program answers "composite"; a prime $n>2^{64}$ never takes this exit. For $n\le2^{64}$ the program falls back to the chain in $R$.

## 5. Anchors of partial order

Let $q$ be an odd prime with $q^v\,\|\,n-1$ and $1\le j\le v$.

**Definition.** $g\in G$ is an *anchor of order $q^j$* if $g^{q^j}=1$ and $\gcd(g^{q^{j-1}}-1,n)=1$. For $j=v$ this is the anchor of `PROOF.md`. In $T$, for $q^v\,\|\,n+1$, the definition is the same with the first coordinate of $g^{q^{j-1}}$ in the gcd.

**Lemma 1′.** A scalar anchor $g$ of order $q^j$ has order exactly $q^j$ modulo every $p_i$ and every $p_i^{e_i}$, and $q^j\mid p_i-1$. The $q$-Sylow subgroup $S_i$ of $L_i$ is cyclic of order $q^{b_i}$ with $j\le b_i\le v$, and the image of $\langle g\rangle$ in $G_i$ is the subgroup of order $q^j$ of $S_i$. The same holds for a torus anchor, with $p_i-\chi_i$ and the $q$-Sylow subgroup $S_i'$ of $\{u\in T_i:u^{n+1}=1\}$.

*Proof.* As for Lemma 1: $g^{q^{j-1}}\ne1$ modulo $p_i$ and $g^{q^j}=1$. $L_i$ is cyclic of order $\gcd(n-1,p_i-1)$ and contains the image of $g$, so $b_i=\min(v,v_q(p_i-1))\ge j$. A cyclic group has one subgroup of each order. In $T_i$ the elements of order prime to $p_i$ form a cyclic group (proof of Lemma 1). $\square$

Unlike a full anchor, an anchor of order $q^j$ with $j<v$ does not determine $b_i$: the Sylow subgroups $S_i$ may be larger than the image of $\langle g\rangle$ and of different sizes for different $i$.

**Lifted condition** for an element $y$ with $y^{q^v}=1$ (the program applies it to $y=b^{(n-1)/q^v}$ in a scalar round, $y=\mathrm N(z)^{(n-1)/q^v}$ and $y=(\bar z/z)^{(n+1)/q^v}$ in a ring round): let $\ell\ge0$ be least with $y^{q^{j+\ell}}=1$. Accept iff $y^{q^\ell}\in\langle g\rangle$ and, when $\ell\ge1$, $y^{q^\ell}$ generates $\langle g\rangle$. An element with $y^{q^v}\ne1$ is rejected.

*Primes pass.* For prime $n$ the $q$-Sylow subgroup $S$ of $\mathbb F_n^*$ (or of $T$) is cyclic of order $q^v$ and $\langle g\rangle$ is its subgroup of order $q^j$. If $y\in S$ has order $q^m$ with $m\le j$, then $\ell=0$ and $y\in\langle g\rangle$. If $m>j$, then $\ell=m-j\ge1$ and $y^{q^\ell}$ has order exactly $q^j$. $\square$

**Lemma C (count).** Let $S=\prod_{i=1}^{\omega}S_i$ with $S_i$ cyclic of order $q^{b_i}$, $1\le j\le b_i\le v$ (so every $y\in S$ has $y^{q^v}=1$, as Lemma 1′ gives in both applications), $b=\min b_i$, and let $\Gamma\subset S$ be cyclic of order $q^j$ with injective projection to every $S_i$. The number of $y\in S$ that satisfy the lifted condition for $\Gamma$ is
$$A=q^j+\varphi(q^j)\sum_{\ell=1}^{b-j}q^{\omega\ell},\qquad\text{and}\qquad\frac{A}{|S|}\le q^{\,j(1-\omega)}.$$

*Proof.* $\ell=0$: all $y_i^{q^j}=1$ and $y\in\Gamma$: $q^j$ elements. $\ell\ge1$: $y^{q^\ell}=\gamma$ for a generator $\gamma$ of $\Gamma$. Each coordinate $\gamma_i$ has order $q^j$, so $y_i$ has order exactly $q^{j+\ell}$; this needs $b_i\ge j+\ell$ for all $i$, i.e. $\ell\le b-j$, and then $\ell$ is indeed the least exponent. In the cyclic group $S_i$ the $q^\ell$-th powers form the subgroup of order $q^{b_i-\ell}\ge q^j$, which contains $\gamma_i$, so $y_i^{q^\ell}=\gamma_i$ has exactly $q^\ell$ solutions. That gives $q^{\omega\ell}$ elements for each of the $\varphi(q^j)$ generators and each $\ell$. For the inequality, $|S|\ge q^{\omega b}$. With $X=q^{\omega(b-j)}\ge1$,
$$A=q^j\Bigl(1+\frac{(q-1)q^{\omega-1}}{q^\omega-1}(X-1)\Bigr)\le q^jX,$$
because $(q-1)q^{\omega-1}=q^\omega-q^{\omega-1}\le q^\omega-1$. Hence $A/|S|\le q^jX/q^{\omega b}=q^{j(1-\omega)}$. $\square$

For $b_1=\dots=b_\omega=j$ the fraction is $q^{j(1-\omega)}$ exactly, the value of a full anchor.

**Lemma 2′ (scalar round).** Let the anchors in use be full anchors at tested levels $\kappa_q$ and anchors of partial order $q^{j_q}$, and $d=\prod q^{\kappa_q}\prod q^{j_q}$. Then
$$\Pr[\text{round accepts}]\le d^{\,1-\omega}\,\frac{|L|}{n-1}\le d^{\,1-\Omega},$$
with equality on the left when no anchor of partial order is in use.

*Proof.* Each condition implies $b^{n-1}=1$, and 2 is always in use, so accepted bases lie in $L$. $L_i$ is cyclic, so for $b$ uniform in $L$ the projections $b^{(n-1)/q^v}$ to the Sylow subgroups $\prod_iS_i^{(q)}$ are uniform and independent over the primes $q$. For a full anchor the count is that of Lemma 2: $q^{\kappa(1-\omega)}$. For an anchor of partial order, Lemma 1′ gives the hypotheses of Lemma C with $\Gamma=\langle g\rangle$: at most $q^{j(1-\omega)}$. The second inequality is as in Lemma 2, since $d\mid p_i-1$ for every $i$ (Lemma 1′; the factors are prime powers of distinct primes). $\square$

**Lemma 3′, first part (ring round with anchors of partial order).** With $D$ formed as in step 4 of `PROOF.md` and $q^{j_q}$ as the contribution of an anchor of partial order, both bounds of Lemma 3 hold.

*Proof.* For $z\in H$, fact (f) gives $\mathrm N(z)^{n-1}=1$ and $(\bar z/z)^{n+1}=1$, so $y=\mathrm N(z)^{(n-1)/q^v}$ lies in $S_i$ locally and $y'=(\bar z/z)^{(n+1)/q^v}$ in $S_i'$. Restricted to $L_i\subset H_i$ the first map is $b\mapsto(b^2)^{(n-1)/q^v}$, onto $S_i$ because $q$ is odd; restricted to $\{u\in T_i:u^{n+1}=1\}\subset H_i$ the second is $u\mapsto(u^{-2})^{(n+1)/q^v}$, onto $S_i'$. So both are onto on the cyclic group $H_i$, and for $z$ uniform in $H$ the values are uniform on $\prod_iS_i$, $\prod_iS_i'$, independently of the labels at the other primes. Lemma C bounds the accepted fraction by $q^{j(1-\omega)}$. For the second bound, $q^{j}\mid p_i-1$ (respectively $p_i-\chi_i$) by Lemma 1′, which is all that the proof of $D\mid p_i^2-1$ or $D\mid p_i-1$ uses. $\square$

*What the program does.* An anchor of partial order is used only when $q^v\le2^{20}$, and then at its full order ($\kappa=j$). The power $y$ is taken from the same long power as before; the program raises $y$ to $q^j$, then to $q$ until the result is $1$ (at most $v-j$ times, else reject), and tests the corresponding power of $y$ for membership, with a non-zero lowest digit when at least one extra power was needed. The 2-anchors are never of partial order: both sides require $g_2^{2^{v-1}}=-1$.

## 6. The 2-part of $n^2-1$ for $n\equiv1\bmod4$

Let $n\equiv1\bmod4$, $n-1=2^su$ with $u$ odd. With the parameters of step 2, $c=a$ (for $n\equiv5\bmod8$ both are 2), so $X^2=a$; and $v_2(n^2-1)=s+1$. Assume the scalar chain was run with base $a$, so $g=g_2=a^u$ with $g^{2^{s-1}}=-1$, and that 2 is tested at its full level $\kappa_2=s$. (The program checks $c=a$ before it uses this section; the experiment option `-a` can make them differ.)

**The element $G$.** $G=a^{(u-1)/2}X\in R$ satisfies $G^2=a^{u-1}X^2=g$ and $G^{2^s}=-1$. So $G$ has order exactly $2^{s+1}$ in $R$ and in every $R_i$; its odd powers are the coset $G\langle g\rangle$.

**Condition 3⁺.** $z^{(n^2-1)/2^{s+1}}=G^{\,j}$ for some odd $j$.

It implies condition 3 for $z\in H$: $\mathrm N(z)^{(n-1)/2^s}=z^{(n^2-1)/2^s}=G^{2j}=g^{\,j}$.

*Primes pass.* For prime $n$ and $z$ with non-residue norm, $z^{(n^2-1)/2}=\mathrm N(z)^{(n-1)/2}=-1$, so $z$ is a non-square in the cyclic group $\mathbb F_{n^2}^*$ and $z^{(n^2-1)/2^{s+1}}$ has order exactly $2^{s+1}$. The elements of that order are the odd powers of any one of them, and $G$ is one. $\square$

**Lemma 3′, second part.** If condition 3⁺ is added to the ring round, both bounds of Lemma 3 hold with $2^{s+1}$ in place of $2^{\kappa^*}$ in $D$.

*Proof.* Put $m=(n^2-1)/2^{s+1}$, an odd integer, and let $P_i$ be the 2-Sylow subgroup of the cyclic group $H_i$, of order $2^{\beta_i}$. The exponent of $H_i$ divides $n^2-1$, so $\beta_i\le s+1$ and the odd part of $|H_i|$ divides $m$. Hence $\Lambda:z\mapsto z^m$ maps $H_i$ onto $P_i$. If some $z\in H$ satisfies 3⁺, then $\Lambda(z)$ has order $2^{s+1}$ in every $R_i$, so $\beta_i=s+1$ and $P_i$ is generated by the image of $G^{\,j}$, hence by the image of $G$, for every $i$. For $z$ uniform in $H$ the tuple $(\Lambda(z)\bmod p_i^{e_i})_i$ is uniform on $\prod P_i$, of order $2^{(s+1)\omega}$, and independent of the labels at the odd primes. The accepted tuples are the $2^s$ diagonal ones with odd exponent. The fraction is $2^s/2^{(s+1)\omega}=\tfrac12(2^{s+1})^{1-\omega}$, which replaces the factor $\tfrac12(2^{\kappa^*})^{1-\omega}$ in the proof of Lemma 3. The rest of that proof is unchanged and gives $F\,D^{1-\omega}$.

For the second bound it remains to see $D\mid p_i^2-1$ or $D\mid p_i-1$ when the round can accept at all. Then $2^{s+1}$ divides $|H_i|$, which divides $p_i-1$ in the split case and $p_i^2-1$ in the inert case (facts (b) to (d): $H_i$ embeds in a group of order $p_i^{e_i-1}(p_i-1)$, respectively $p_i^2-1$, and its order is prime to $p_i$). The odd factors of $D$ from the scalar side divide $p_i-1$, those from the torus side (if any are in use) divide $p_i-\chi_i$; the three parts are pairwise coprime. So $D\mid p_i-1$ in the split case and $D\mid p_i^2-1$ in the inert case. If the round cannot accept, every bound holds. $\square$

*What the program computes.* Let $e_m=2^sf$ be the product of the prime powers by which the scalar projections are separated ($f$ odd), $E=(n-1)/e_m$ (odd), and $W=z^{(E-1)/2}$, the long power of the round. Then $A=W^2z=z^{(n-1)/e_m}$, $B=A^{e_m/2}=z^{(n-1)/2}$, and the Frobenius test is $B^2z=\bar z$. Put $U=Bz=z^{(n+1)/2}$. For $z\in H$ and $x$ a power of $z$, $\mathrm N(x)=x^{n+1}$, so
$$\mathrm N(W)^f\,\mathrm N(z)^{(f-1)/2}\,U=z^{\frac{n+1}2\left(f(E-1)+(f-1)+1\right)}=z^{\frac{n+1}2fE}=z^{\,m}.$$
With $\sigma=\mathrm N(W)^f\mathrm N(z)^{(f-1)/2}$, a scalar unit, condition 3⁺ says $\sigma U\in a^{(u-1)/2}X\langle g\rangle$. That holds iff $U=yX$ with $y\in\mathbb Z/n$ and $\sigma y\,a^{-(u-1)/2}\in\langle g\rangle$. The program tests exactly this: the first coordinate of $U$ is zero, and the scalar is in $\langle g\rangle$ (membership at level $s$). $a^{(u-1)/2}$ is taken from the scalar chain, and the program checks $(a^{(u-1)/2})^2a=g$ before using it.

The program uses 3⁺ only after a scalar chain with base $a$, with $s\le16$, and when no torus anchor is in use (its formula for $z^m$ is the one above, for a round without torus projections).

## 7. One more scalar anchor from the first ring round

Let the plan have $R\ge1$ ring rounds and $r\ge1$ scalar rounds, no torus anchor in use and no condition 3⁺, and let $q\le47$ be an odd prime of the list $Q_-$ with $q\,\|\,n-1$ at which the fixed base gave no anchor. The first ring round, with witness $z$, also computes $\gamma=\mathrm N(z)^{(n-1)/q}$ (its long power has exponent $(n-1)/(e_mq)$ and is raised to $q$ afterwards; the conditions of the round itself are the same, and the second case below is one more way to reject). After that round has accepted:

- if $\gamma=1$, the plan continues unchanged: $r$ scalar rounds with tested order $d$;
- if $\gamma\ne1$ and ($\gamma^q\ne1$ or $\gcd(\gamma-1,n)\ne1$), the answer is "composite";
- otherwise $\gamma$ is an anchor at $q$ (Lemma 1 with $v=1$) and the scalar rounds test the order $dq$; there are $r'\le r$ of them, the least number with $e(n;D,R,dq,r')\ge k$.

The printed exponent is $e=\min(e_0,e_1)$ with $e_0=e(n;D,R,d,r)$ and $e_1=e(n;D,R,dq,r')$. The prime $q$ is the one that maximizes $(r-r')(1-1/q)$; if no prime gives $r'<r$, nothing is learnt.

*Primes pass.* For prime $n$, $\gamma^q=\mathrm N(z)^{n-1}=1$, and $\gamma\ne1$ gives $\gamma-1\ne0$. A scalar round with the new anchor is passed because $b^{(n-1)/q}$ lies in the subgroup of order $q$, which is $\langle\gamma\rangle$. $\square$

**Proposition.** For composite $n$, $\Pr[\text{probable prime}]\le2^{-\min(e_0,e_1)}$.

*Proof.* Let $Z_1$ be the first ring witness. Whether the first round accepts, and which of the three cases occurs, is a function of $Z_1$. Conditionally on $Z_1$ the other $R-1$ ring rounds and the scalar rounds use fresh independent coins. In the first case each scalar round accepts with probability at most $\sigma_0=d^{1-\Omega}$, in the third with probability at most $\sigma_1=(dq)^{1-\Omega}$ (Lemma 2′ for the anchor set of that case; for $\Omega\ge5$ use $d^{-4}$, $(dq)^{-4}$). Let $\rho$ bound the acceptance probability of one ring round as in the Theorem. Then
$$\Pr[\text{probable prime}]\le\Pr[\text{first round accepts}]\cdot\rho^{R-1}\cdot\max(\sigma_0^{\,r},\sigma_1^{\,r'})\le\rho^{R}\max(\sigma_0^{\,r},\sigma_1^{\,r'}).$$
Taking logarithms with the roundings of the Theorem gives $\min(e_0,e_1)$. $\square$

The ring credit $D$ is not changed by learning: the first round has no anchor at $q$ yet, and later ring rounds are not given one. Only the tested scalar order and the number of scalar rounds change.

## 8. The theorem for version 2

**Theorem′.** Let a composite $n\ge2^{\ell-1}$ reach the random rounds of `a4v2`. Then $\Pr[\text{probable prime}]\le2^{-e}$ for the printed exponent $e$, which is $e(n;D,R,d,r)$ of the Theorem with the credits of Lemmas 2′ and 3′, or the minimum of Section 7.

*Proof.* The anchors, the credits and $(R,r)$ are functions of $n$, except for the branch of Section 7, treated there. Lemmas 2′ and 3′ replace Lemmas 2 and 3 in the proof of the Theorem; Lemma 4 is used as before. The refinements act on different parts: Section 5 on the odd primary components, Section 6 on the 2-primary component of $H_i$; Section 7 changes the tested order and the number of the scalar rounds and adds one rejection after the first ring round, and the program does not combine it with Section 6. $\square$

`certified_exponent` is the function of version 1; only its arguments $D$, $d$ and $r$ change. The theorem concerns the anchored rounds. The fallback branches of `PROOF.md`, Section 6.3 (SQFT3, Miller–Rabin) are unchanged and print their own exponents; with seeded coins the program prints the exponent of the plan and says that no bound is certified.

## 9. Checks

| Check | What it covers | Result |
|---|---|---|
| `a4v2 selftest`, part 1 | the compile-time prime table against a sieve | see `ref/logs` |
| `a4v2 selftest`, part 2 | the trace ladder against the chain in $R$ on random moduli of 8 to 2048 bits, prime or not | see `ref/logs` |
| `a4v2 selftest`, part 3 | every odd $n<10^5$ without trial division in ten option sets: primes accepted with $e\ge40$, no composite accepted | see `ref/logs` |
| `ref/check_counts.py` | exact acceptance counts of the program itself: for every odd composite non-square $n$ in a range, every admissible base and 17 option sets, **every** scalar base and **every** element of $R$ goes through the acceptance code; compared with Lemmas 2′ and 3′, with the classification of Section 7, and the exact $\Pr[\text{probable prime}]$ with $2^{-e}$ | see `ref/logs` |
| `ref/primes_check.py` | 848 certified primes (512 to 8192 bits), ten option sets, two targets; plans and operation counts against the build of the same refinements on version 1 | see `ref/logs` |

The exact numbers of the last runs are in `README.md` and `ref/logs/`.

# Bias of the base law mu: derivation B

Route: Mellin transform of the weight (kernel $2/(s(s+1)(s+2))$, i.e. a Riesz mean of order 2), with the partial-fraction formula for $L'/L$ integrated term by term, then an exact Taylor kernel to remove $\log p$.

Companion script: `notes/sampler_bound_B_check.py` (its full output is section 11).

Conventions: $\log$ is the natural logarithm; $p$ always denotes a prime; $\Lambda$ is the von Mangoldt function; $\psi=\Gamma'/\Gamma$ is the digamma function (the Chebyshev function is never used, so there is no clash); $\omega(n)$ is the number of distinct primes dividing $n$. Numerical constants are rounded in the safe direction and were computed with 30 digits (script, section 0).

## 0. Result

**For $T=2^{64}$.** Let $q\ge 3$ be an integer with $\log q\le 2^{25}\log 2$, and let $\chi$ be any nonprincipal Dirichlet character modulo $q$ (primitive or not). Assume GRH for the primitive character inducing $\chi$. Then

$$ b(\chi)\;\le\;\frac{1.3023\,\log q+10.9}{2^{32}} . $$

- On the domain of the program, $\log q<131072\log 2=90852.19$: $\;b(\chi)<2.7551\cdot 10^{-5}$. The target $4\cdot10^{-4}$ is met with a factor 14.5 to spare.
- The bound is below $4\cdot10^{-4}$ for $\log q\le 1.3191\cdot10^{6}$ (that is $q<2^{1903183}$), and below $5\cdot10^{-3}$ for $\log q\le 1.6489\cdot10^{7}$ ($q<2^{23789930}$).

**For general $T\ge 2^{16}$:** Lemma B in section 1, with every term explicit. There is no assumption relating $q$ and $T$; the bound is nontrivial as long as $\log q$ is small compared with $\sqrt T$.

**Where GRH is used:** in exactly two places, both for the primitive character $\chi^*$ of conductor $f$ inducing $\chi$: Corollary 4.2 ($|x^{\rho}|=x^{1/2}$ and $|2-\rho|=|\rho+1|$) and Corollary 5.3 ($\operatorname{Re}\frac1{\sigma-\rho}=\frac{t}{t^2+\gamma^2}$ with $t=\sigma-\frac12$). Everything else is unconditional.

**Sanity experiment** (section 11): the true $b(\chi)$ was computed for 19 420 606 triples $(T',q',\chi)$, $\chi$ nonprincipal modulo $q'$, with $T'\in\{2^{16},2^{20},2^{22},2^{24},2^{26}\}$ and $3\le q'\le4194319$ (all $q'$ in an initial range, prime powers, moduli with up to seven prime factors, primes larger than $T'$; imprimitive characters included). The ratio true/bound never exceeds 1; **the largest ratio is 0.3897**, at $T'=2^{26}$, $q'=4194319$ (prime), for a primitive odd character ($b=1.6437\cdot10^{-3}$, bound $4.2176\cdot10^{-3}$).

## 1. Setting and statement

$T\ge 2^{16}$ is an integer, $\lambda=\log T$. For integers $0\le m<T$,

$$ w(m)=(T-m)^3-(T-m-1)^3=3(T-m)^2-3(T-m)+1 . $$

$q\ge3$ is an integer, $\chi$ a nonprincipal character modulo $q$, $\chi^*$ the primitive character inducing it, $f\mid q$ its conductor. Since $\chi$ is nonprincipal, $f>1$, and there is no primitive character of conductor 2, so $f\ge3$. Let $a\in\{0,1\}$ with $\chi(-1)=\chi^*(-1)=(-1)^a$. Put

$$ \mathcal P=\{p:\ 3\le p<T,\ p\nmid q\},\qquad N(\chi)=\sum_{p\in\mathcal P}\chi(p)w(p),\qquad D=\sum_{p\in\mathcal P}w(p),\qquad b(\chi)=\frac{|N(\chi)|}{D}. $$

**Quantities entering the bound.**

1. Constants. With $\ell_2=\log 2$:
 $c_{H2}=\frac1{4\ell_2^2}+\frac1{2\ell_2^3}=2.02173259\ldots$, $\;c_{H1}=\frac1{2\ell_2^2}+c_{H2}=3.06241708\ldots$, $\;c_{H0}=\frac1{\ell_2}+\frac1{2\ell_2^2}+\frac{c_{H2}}2=3.49424583\ldots$;
 $|\zeta'/\zeta(5/4)|=3.46665448\ldots$, $|\zeta'/\zeta(3/2)|=1.50523535\ldots$, $|\zeta'/\zeta(2)|=0.56996099\ldots$.
2. Zero-sum majorants. For $\sigma\in\{\frac54,\frac32,2\}$ let
 $$F_a(\sigma;f)=\tfrac12\log\frac f\pi+\tfrac12\psi\!\Big(\frac{\sigma+a}2\Big)+\Big|\frac{\zeta'}{\zeta}(\sigma)\Big| ,$$
 $$A_3^{(a)}(f)=\min\Big\{\tfrac25F_a(\tfrac54;f),\ \tfrac8{15}F_a(\tfrac32;f),\ \tfrac45F_a(2;f)\Big\},\qquad A_2^{(a)}(f)=\min\Big\{\tfrac43F_a(\tfrac32;f),\ 2F_a(2;f)\Big\}.$$
 Numerically
 $A_3^{(1)}(f)=\min\{\tfrac15\log f+1.0800173,\ \tfrac4{15}\log f+0.4368767,\ \tfrac25\log f+0.0126729\}$,
 $A_2^{(1)}(f)=\min\{\tfrac23\log f+1.0921916,\ \log f+0.0316821\}$,
 $A_3^{(0)}(f)=\min\{\tfrac15\log f+0.8671741,\ \tfrac4{15}\log f+0.2079680,\ \tfrac25\log f-0.2328094\}$,
 $A_2^{(0)}(f)=\min\{\tfrac23\log f+0.5199200,\ \log f-0.5820235\}$.
 They are increasing in $f$, and $A^{(0)}\le A^{(1)}$ because $\psi$ is increasing on $(0,\infty)$.
3. The integral $J(T)$. With $h_0=\frac{(T-2)^2}{\ell_2}$, $h_1=\frac{2(T-2)}{\ell_2}+\frac{(T-2)^2}{2\ell_2^2}$, $h_2=\frac2{\ell_2}+\frac{2(T-2)}{\ell_2^2}+(T-2)^2c_{H2}$,
 $$ J(T)=\frac{15}{16}\Big[\int_2^T\frac{(T-u)^2}{\sqrt u\,\log u}\,du+\sqrt2\Big(2h_0+\tfrac83h_1+\tfrac{32}{15}h_2\Big)\Big]. $$
 Closed form (Lemma 7.1): $J(T)\le J^*(T)=\frac{T^{5/2}}{\lambda}\Big(1+\frac{46}{15\lambda}+\frac{6304}{225\lambda^2}\Big)+\frac{15}{8\log2}T^{9/4}+13.2233\,T^2$.
4. Prime powers. $PP(T)=\sum_{k\ge2}\frac1k\sum_{p:\,p^k<T}(T-p^k)^2$.
 Closed form (Lemma 7.2): $PP(T)\le PP^*(T)=T^2\Big[\frac{1.25506\sqrt T}{\lambda}+\frac{T^{1/3}}3+T^{1/4}\log\frac{\lambda}{3\log2}\Big]$.
5. Trivial zeros. $V_1(T)=c_{H0}$ and $V_0(T)=c_{H0}\log2+\log\frac{\lambda}{\log2}$. For $T\ge2^{16}$, $V_1<V_0$.

**Lemma B.** Let $T\ge2^{16}$ be an integer, $q\ge3$, $\chi$ nonprincipal modulo $q$ with $f$, $a$, $\chi^*$ as above, and $\omega=\omega(2q)$. Assume that every zero of $L(s,\chi^*)$ with $0<\operatorname{Re}s<1$ has real part $\frac12$. If

$$ \mathrm{Den}(\omega,T)=\frac{(T-2)(T^2-T-816)}{\lambda}-3\,\omega\,T^2>0 , $$

then $\mathcal P\ne\emptyset$ and

$$ b(\chi)\ \le\ \delta_a(f,\omega,T)=\frac{6A_3^{(a)}(f)J(T)+3PP(T)+T^2\big[c_1A_3^{(a)}(f)+c_2A_2^{(a)}(f)+c_3+3V_a(T)+3\omega+\tfrac34\big]}{\mathrm{Den}(\omega,T)}, $$

with $c_1=3c_{H2}\le6.0652$, $c_2=3(c_{H1}+2c_{H0})\le30.1528$, $c_3=3c_{H0}|\zeta'/\zeta(2)|\le5.9748$.

**Corollary B1 (dependence on $q$ and $T$ only).** Define $\delta(q,T)$ by the same formula with $f$ replaced by $q$, $A^{(a)}$ by $A^{(1)}$, $V_a$ by $V_0$, and $\omega$ by $1+\log q/\log 3$. Then under GRH, for every nonprincipal $\chi$ modulo $q$, $b(\chi)\le\delta(q,T)$ (when the denominator is positive). The same holds with $J,PP$ replaced by $J^*,PP^*$.

*Proof of B1 from B.* $f\le q$; $A_3,A_2$ increase with $f$; $A^{(0)}\le A^{(1)}$; $V_1\le V_0$; and the right side of Lemma B increases with $\omega$. Finally $\omega(2q)\le1+\log q/\log3$: if $p_1<\dots<p_r$ are the odd primes dividing $q$ then $q\ge3^r$, and $\omega(2q)=r+1$. $\square$

**Corollary B2 ($T=2^{64}$).** For $T=2^{64}$ and $\log q\le2^{25}\log2$: $\delta(q,T)\le(1.3023\log q+10.9)/2^{32}$. (Proof in section 7.)

**Corollary B3 (the statement needed by SPEC 2.5).** Assume GRH for Dirichlet $L$-functions. Let $N$ be an odd integer with $2^{64}<N<2^{131072}$ and let $\mu$ be the base law of SPEC 2.3 ($T=2^{64}$). Then for every nonprincipal character $\chi$ modulo $N$,
$$ \big|\mathbb E_\mu[\chi(p)\mid p\nmid N]\big|=b(\chi)\le\frac{1.3023\log N+10.9}{2^{32}}<2.7551\cdot10^{-5} . $$
(This is B1 and B2 with $q=N$; $\mathbb E_\mu[\chi(p)\mid p\nmid N]=N(\chi)/D$ because $\mu(p)\propto w(p)$ on the odd primes $p<T$.)

Sections 2 to 6 prove Lemma B. The seven points of the task are treated in: prime powers 2.4; removal of $\log p$ and boundary terms section 3; explicit formula section 4; zero sums section 5; imprimitive characters 2.2; the prime 2 and the discrete weight 2.1 and 2.2; denominator 2.3.

## 2. Reductions

### 2.1 The discrete weight

$w(m)=3(T-m)^2-r(m)$ with $r(m)=3(T-m)-1$, and $2\le r(m)\le 3T$ for $0\le m<T$. Also $w(m)=\int_m^{m+1}3(T-u)^2du>0$, and $w$ is decreasing.

### 2.2 The numerator: primes dividing $q$, the prime 2, the linear part of the weight

For $p\nmid q$ we have $\chi(p)=\chi^*(p)$. Hence

$$ N(\chi)=3\sum_{p\in\mathcal P}\chi^*(p)(T-p)^2-\sum_{p\in\mathcal P}\chi^*(p)\,r(p). $$

(i) Every $p\in\mathcal P$ is an odd integer in $[3,T)$ and $r>0$, so $\big|\sum_{p\in\mathcal P}\chi^*(p)r(p)\big|\le\sum_{3\le m<T,\ m\ \mathrm{odd}}(3(T-m)-1)$. If $T$ is even the numbers $j=T-m$ are the odd $j\le T-3$, there are $n=(T-2)/2$ of them and $\sum j=n^2$, so the sum is $\frac34(T-2)^2-\frac{T-2}2$. If $T$ is odd, $j$ runs over the even numbers $2,\dots,T-3$, $n=(T-3)/2$, $\sum j=n(n+1)$, and the sum is $\frac{(T-3)(3T-5)}4$. In both cases it is at most $\frac34T^2$.

(ii) A prime $p<T$ is outside $\mathcal P$ exactly when $p\mid 2q$. So, with

$$ S(\chi^*)=\sum_{p<T}\chi^*(p)(T-p)^2\qquad(\text{all primes }p<T,\ \text{including }2), $$

$\sum_{p\in\mathcal P}\chi^*(p)(T-p)^2=S(\chi^*)-\sum_{p<T,\ p\mid2q}\chi^*(p)(T-p)^2$, and the last sum has at most $\omega(2q)$ terms, each of modulus at most $(T-2)^2$. (Only the $p\mid2q$ with $p\nmid f$ contribute, since $\chi^*(p)=0$ for $p\mid f$.)

Therefore

$$ |N(\chi)|\le3|S(\chi^*)|+3\,\omega(2q)\,T^2+\tfrac34T^2. \tag{2.1}$$

### 2.3 The denominator

Let $D_0=\sum_{p<T}w(p)$ over all primes $p<T$. Set $w(T)=0$. By partial summation, with $\pi(1)=0$ and $w(T-1)=1$,

$$ D_0=\sum_{m=2}^{T-1}\big(\pi(m)-\pi(m-1)\big)w(m)=\sum_{m=2}^{T-1}\pi(m)\big(w(m)-w(m+1)\big)=\pi(T-1)+\sum_{m=2}^{T-2}6(T-1-m)\,\pi(m), $$

because $w(m)-w(m+1)=3[(T-m)^2-(T-m-1)^2]-3=6(T-1-m)$ for $m\le T-2$. All terms are nonnegative. By Rosser and Schoenfeld (E1, inequality (3.5)), $\pi(m)>m/\log m\ge m/\lambda$ for $17\le m\le T$. Hence

$$ D_0\ge\frac6\lambda\sum_{m=17}^{T-2}(T-1-m)m=\frac1\lambda\Big[T(T-1)(T-2)-6\sum_{m=1}^{16}(T-1-m)m\Big]\ge\frac{(T-2)(T^2-T-816)}{\lambda}, $$

using $\sum_{m=0}^{T-1}(T-1-m)m=\frac{(T-1)T(T-2)}6$ and $\sum_{m=1}^{16}(T-1-m)m\le(T-2)\cdot136$.

The primes $p<T$ outside $\mathcal P$ are those dividing $2q$; there are at most $\omega(2q)$ of them and $w(p)\le w(2)\le3(T-2)^2$. So

$$ D\ \ge\ \frac{(T-2)(T^2-T-816)}{\lambda}-3\,\omega(2q)\,T^2=\mathrm{Den}(\omega(2q),T). \tag{2.2}$$

### 2.4 Prime powers

Let

$$ S_\Lambda(\chi^*)=\sum_{2\le n<T}\Lambda(n)\chi^*(n)\frac{(T-n)^2}{\log n}. $$

For $n=p^k$ we have $\Lambda(n)/\log n=1/k$, so $S_\Lambda(\chi^*)=S(\chi^*)+\sum_{k\ge2}\frac1k\sum_{p^k<T}\chi^*(p)^k(T-p^k)^2$ and

$$ |S(\chi^*)|\le|S_\Lambda(\chi^*)|+PP(T),\qquad PP(T)=\sum_{k\ge2}\frac1k\sum_{p:\,p^k<T}(T-p^k)^2. \tag{2.3}$$

This term is genuine: for a real character $\chi^*(p)^2=1$ for $p\nmid f$, and the prime squares shift $N(\chi)$ by about $-\frac32\sum_{p<\sqrt T}(T-p^2)^2$, a bias of relative size $\frac{8}{5\sqrt T}(1+o(1))$ (Chebyshev's bias; for the real character of conductor 5 the experiment of section 11 gives $b\sqrt T=2.03$ at $T=2^{16}$ and $1.83$ at $T=2^{24}$). For characters of small conductor it is the dominant part of $b(\chi)$, and it accounts for $3.8$ of the constant $c=10.9$ in section 0 (a sharper treatment would give about $1.7$).

What remains is to bound $S_\Lambda(\chi^*)$. From here on $\chi$ denotes a **primitive** character of conductor $f\ge3$ and parity $a$.

## 3. Removing $\log p$: an exact Taylor kernel

Let $h(u)=(T-u)^2/\log u$ for $2\le u\le T$, and write $\ell=\log u$. Then

$$ h'(u)=-\frac{2(T-u)}{\ell}-\frac{(T-u)^2}{u\ell^2},\qquad h''(u)=\frac2\ell+\frac{4(T-u)}{u\ell^2}+(T-u)^2\Big(\frac1{u^2\ell^2}+\frac2{u^2\ell^3}\Big), $$

$$ g(u):=-\tfrac12h'''(u)=(T-u)^2\Big(\frac1{u^3\ell^2}+\frac3{u^3\ell^3}+\frac3{u^3\ell^4}\Big)+3(T-u)\Big(\frac1{u^2\ell^2}+\frac2{u^2\ell^3}\Big)+\frac3{u\ell^2}. $$

So $h\ge0$, $h'\le0$, $h''>0$ and $g>0$ on $[2,T]$, and $h(T)=h'(T)=0$, $h''(T)=2/\lambda$.

**Lemma 3.1 (Taylor kernel).** For real $n\in[2,T]$,
$$ \frac{(T-n)^2}{\log n}=\frac{(T-n)^2}{\lambda}+\int_n^T(x-n)^2g(x)\,dx . $$
Consequently, with the positive measure $\nu_T=\lambda^{-1}\delta_T+g(x)\,dx$ on $[2,T]$ and any complex numbers $a(n)$, $2\le n<T$,
$$ \sum_{2\le n<T}a(n)\frac{(T-n)^2}{\log n}=\int_{[2,T]}A_2(x)\,d\nu_T(x),\qquad A_2(x)=\sum_{2\le n\le x}a(n)(x-n)^2. $$

*Proof.* Taylor's formula with integral remainder for $h\in C^3[2,T]$ at the point $T$: $h(n)=h(T)+h'(T)(n-T)+\frac12h''(T)(n-T)^2+\int_T^n\frac{(n-x)^2}2h'''(x)dx$. The second statement is a finite sum of the first. $\square$

*The boundary terms.* At the upper end, $h$ and $h'$ vanish at $u=T$ because the weight $(T-u)^2$ vanishes to second order; the only boundary contribution is $\frac12h''(T)A_2(T)=A_2(T)/\lambda$, which is the main term and is part of $\nu_T$. (The discrete correction $w(p)-3(T-p)^2$ does not vanish at $T$; it was removed beforehand in 2.2(i) at the cost $\frac34T^2$.) At the lower end there is no boundary term at all: the representation is exact for every $n\ge2$ and $\nu_T$ lives on $[2,T]$. The price of the lower end is the mass of $\nu_T$ near $x=2$, which enters only through the three moments in Lemma 3.2 and through the term with $h_0,h_1,h_2$ in $J(T)$; all of these are $O(T^2)$.

**Lemma 3.2 (moments).** Define $H(y)=h(y)$ for $2\le y\le T$ and $H(y)=h(2)+|h'(2)|(2-y)+\frac12h''(2)(2-y)^2$ for $y<2$. Then $H\in C^2(-\infty,T]$ and for every real $y\le T$
$$ \int_{[2,T]}(x-y)_+^2\,d\nu_T(x)=H(y). $$
In particular $\int d\nu_T=\frac12h''(2)$, $\int(x-1)\,d\nu_T=\frac12|H'(1)|$, $\int(x-1)^2d\nu_T=H(1)$, where
$$ H(1)=h(2)+|h'(2)|+\tfrac12h''(2)\le c_{H0}T^2,\qquad|H'(1)|=|h'(2)|+h''(2)\le c_{H1}T^2,\qquad H''(1)=h''(2)\le c_{H2}T^2 . $$
On $[1,T]$: $H\ge0$, $H'\le0$, $H''\ge0$; hence $0\le H(y)\le H(1)$ and $|H'(y)|\le|H'(1)|$. Moreover $|H'(1)|\le H(1)$.

*Proof.* For $2\le y\le T$ this is Lemma 3.1. Differentiating Lemma 3.1 in $n$ gives $h'(n)=-2\int(x-n)_+d\nu_T$ and $h''(n)=2\nu_T([n,T])$; at $n=2$: $\int(x-2)^2d\nu_T=h(2)$, $2\int(x-2)d\nu_T=|h'(2)|$, $2\int d\nu_T=h''(2)$. For $y<2$ expand $(x-y)^2=(x-2)^2+2(x-2)(2-y)+(2-y)^2$. The values at $u=2$ are $h(2)=h_0$, $|h'(2)|=h_1$, $h''(2)=h_2$ (notation of section 1). With $U=T-2$: $h_0\le T^2/\ell_2$; $h_1\le T^2/(2\ell_2^2)$ because $T^2-U^2=4U+4$ and $2U/\ell_2\le(2U+2)/\ell_2^2$; $h_2\le c_{H2}T^2$ because $2/\ell_2+2U/\ell_2^2\le c_{H2}(4U+4)$ ($4c_{H2}=8.08>4.17>2.89$). The signs of $H,H',H''$ on $[2,T]$ are read off the formulas for $h,h',h''$; on $[1,2]$, $H''=h''(2)>0$, $H'(y)=h'(2)-h''(2)(2-y)<0$. Finally $H(1)-|H'(1)|=h_0-\frac12h_2=U^2\big(\frac1{\ell_2}-\frac1{8\ell_2^2}-\frac1{4\ell_2^3}\big)-\frac U{\ell_2^2}-\frac1{\ell_2}=0.4318\,U^2-2.0814\,U-1.4427>0$ for $U\ge6$. $\square$

**Lemma 3.3 (the integral $J$).** $J(T):=\int_{[2,T]}x^{5/2}d\nu_T(x)=\frac{T^{5/2}}\lambda+\int_2^Tx^{5/2}g(x)dx$ equals the expression of section 1:
$$ J(T)=\frac{15}{16}\Big[\int_2^T\frac{(T-u)^2}{\sqrt u\log u}du+\sqrt2\Big(2h_0+\tfrac83h_1+\tfrac{32}{15}h_2\Big)\Big]. $$

*Proof.* For $x\ge0$, $\int_0^xu^{-1/2}(x-u)^2du=x^{5/2}B(\frac12,3)=\frac{16}{15}x^{5/2}$. By Tonelli and Lemma 3.2, $J(T)=\frac{15}{16}\int_0^Tu^{-1/2}H(u)\,du$. On $[0,2]$, $H$ is the quadratic of Lemma 3.2 and $\int_0^2u^{-1/2}du=2\sqrt2$, $\int_0^2u^{-1/2}(2-u)du=\frac83\sqrt2$, $\int_0^2u^{-1/2}(2-u)^2du=\frac{64}{15}\sqrt2$. $\square$

(The script checks Lemma 3.1, the moments and the two expressions for $J$ numerically: section 3 of the output, agreement to more than 12 digits.)

## 4. The explicit formula

Let $\chi$ be primitive modulo $f\ge3$ with parity $a$, and $m_k=a+2k$ ($k\ge0$), so that the trivial zeros of $L(s,\chi)$ are the points $-m_k$. For real $x\ge1$ let

$$ \Psi_2(x,\chi)=\sum_{n\le x}\Lambda(n)\chi(n)(x-n)^2 . $$

**Facts quoted** (statements and references in section 9):

- (H1) $\displaystyle\frac{L'}{L}(s,\chi)=-\frac12\log\frac f\pi-\frac12\psi\Big(\frac{s+a}2\Big)+B(\chi)+\sum_\rho\Big(\frac1{s-\rho}+\frac1\rho\Big)$, where $\rho$ runs over the zeros of $\xi(s,\chi)=(f/\pi)^{(s+a)/2}\Gamma(\frac{s+a}2)L(s,\chi)$ with multiplicity; these are the zeros of $L(s,\chi)$ in $0<\operatorname{Re}s<1$ (the nontrivial zeros). The series converges absolutely.
- (H2) $\operatorname{Re}B(\chi)=-\sum_\rho\operatorname{Re}\frac1\rho$ (absolutely convergent).
- (H3) $\sum_\rho|\rho|^{-1-\varepsilon}<\infty$ for every $\varepsilon>0$ ($\xi(s,\chi)$ has order 1).
- (H4) $\psi(z)=-\gamma+\sum_{k\ge0}\big(\frac1{k+1}-\frac1{k+z}\big)$ for $z\ne0,-1,-2,\dots$

**Lemma 4.0 (kernel).** Let $K(s)=\frac2{s(s+1)(s+2)}$. For $y>0$ and $c>0$,
$$ \frac1{2\pi i}\int_{c-i\infty}^{c+i\infty}K(s)\,y^s\,ds=\begin{cases}(1-1/y)^2,&y\ge1,\\0,&0<y\le1.\end{cases} $$

*Proof.* The integral converges absolutely since $|K(s)|\le2|s|^{-3}$ for $\operatorname{Re}s\ge0$. For $0<y\le1$ close the contour by the arc $|s|=R$, $\operatorname{Re}s\ge c$: there $|y^s|\le y^c$, $|K|\le2R^{-3}$, the arc has length at most $\pi R$, and there are no poles; let $R\to\infty$. For $y\ge1$ close it by the arc $|s|=R$, $\operatorname{Re}s\le c$ ($R>c+3$): there $|y^s|\le y^c$ and $|K|\le2/((R-2)^3)$, length at most $2\pi R$; the residues at $s=0,-1,-2$ are $1$, $-2/y$, $1/y^2$. $\square$

**Proposition 4.1 (explicit formula; unconditional).** For primitive $\chi$ modulo $f\ge3$ and real $x\ge1$,

$$ \Psi_2(x,\chi)=-(x-1)^2\frac{L'}{L}(2,\chi)-\sum_\rho\Big[\frac{2(x^{\rho+2}-1)}{\rho(\rho+1)(\rho+2)}-\frac{2(x-1)}{\rho(\rho+1)}-\frac{2(x-1)^2}{\rho(2-\rho)}\Big]-\sum_{k\ge0}\Big[\int_1^x\frac{(x-y)^2}{y^{m_k+1}}dy-\frac{(x-1)^2}{m_k+2}\Big]. \tag{4.1}$$

The sum over $\rho$ is over the nontrivial zeros with multiplicity. Both series converge absolutely, uniformly for $x$ in compact subsets of $[1,\infty)$. The first sum comes from the nontrivial zeros, the second from the Gamma factor (trivial zeros; it contains the term $x^2\log x$ when $a=0$, from $m_0=0$), and the constant is $\frac{L'}L(2,\chi)$. Both parities are covered through $m_k=a+2k$.

*Proof.* Step 1 (partial fractions with base point 2). Subtract (H1) at $s=2$ from (H1) at $s$; $B(\chi)$ and the terms $1/\rho$ cancel. By (H4), $-\frac12\big[\psi(\frac{s+a}2)-\psi(\frac{2+a}2)\big]=\sum_{k\ge0}\big[\frac1{s+m_k}-\frac1{2+m_k}\big]$. Let $Z$ be the multiset of all zeros of $L(s,\chi)$: the nontrivial $\rho$ and the points $-m_k$. Then, for $s\notin Z$,
$$ -\frac{L'}L(s,\chi)=-\frac{L'}L(2,\chi)-\sum_{z\in Z}\Big[\frac1{s-z}-\frac1{2-z}\Big]. \tag{4.2}$$

Step 2 (Mellin representation). By Lemma 4.0 with $c=2$ and $y=x/n$: $(x-n)_+^2=\frac1{2\pi i}\int_{(2)}K(s)x^{s+2}n^{-s}ds$ for $n\ge1$. Multiply by $\Lambda(n)\chi(n)$ and sum over $n$. Since $\sum_n\Lambda(n)n^{-2}<\infty$ and $\int_{(2)}|K(s)||ds|<\infty$, Fubini gives
$$ \Psi_2(x,\chi)=\frac1{2\pi i}\int_{(2)}\Big(-\frac{L'}L(s,\chi)\Big)K(s)\,x^{s+2}\,ds . $$

Step 3 (one term). For $\operatorname{Re}z<2$ and $\operatorname{Re}s=2$, $\frac1{s-z}=\int_1^\infty y^{z-s-1}dy$. By Fubini (the double integral of $|K(s)|x^4y^{\operatorname{Re}z-3}$ is finite) and Lemma 4.0,
$$ \frac1{2\pi i}\int_{(2)}\frac{K(s)x^{s+2}}{s-z}ds=\int_1^\infty y^{z-1}\,(x-y)_+^2\,dy=\int_1^xy^{z-1}(x-y)^2dy,\qquad\frac1{2\pi i}\int_{(2)}K(s)x^{s+2}ds=(x-1)^2 . $$

Step 4 (interchange of $\sum_{z\in Z}$ and $\int_{(2)}$). For $s=2+it$: $\big|\frac1{s-z}-\frac1{2-z}\big|=\frac{|t|}{|s-z||2-z|}$. For $z=-m_k$: $|s-z|\ge2+m_k$, so the term is at most $|t|(2+m_k)^{-2}$ and $\sum_k(2+m_k)^{-2}<1$. For $z=\rho$: $|s-\rho|\ge1$ and $|2-\rho|\le|t|+|s-\rho|\le(1+|t|)|s-\rho|$, so $\frac1{|s-\rho|}\le\min\big(1,\frac{1+|t|}{|2-\rho|}\big)\le\frac{(1+|t|)^{1/2}}{|2-\rho|^{1/2}}$ and the term is at most $|t|(1+|t|)^{1/2}|2-\rho|^{-3/2}$; and $|\rho|\le2+|2-\rho|\le3|2-\rho|$, so $\sum_\rho|2-\rho|^{-3/2}\le3^{3/2}\sum_\rho|\rho|^{-3/2}<\infty$ by (H3). Hence $\sum_{z\in Z}\big|\frac1{s-z}-\frac1{2-z}\big|\le C_\chi(1+|t|)^{3/2}$, while $|K(s)x^{s+2}|\le2x^4|s|^{-3}$. The product is integrable over the line, so (4.2) may be integrated term by term:
$$ \Psi_2(x,\chi)=-(x-1)^2\frac{L'}L(2,\chi)-\sum_{z\in Z}\Big[\int_1^xy^{z-1}(x-y)^2dy-\frac{(x-1)^2}{2-z}\Big]. $$

Step 5 (evaluation for the nontrivial zeros). For $\rho\notin\{0,-1,-2\}$,
$$ \int_1^xy^{\rho-1}(x-y)^2dy=\frac{2(x^{\rho+2}-1)}{\rho(\rho+1)(\rho+2)}-\frac{2(x-1)}{\rho(\rho+1)}-\frac{(x-1)^2}{\rho}: $$
both sides vanish at $x=1$ together with their first derivatives, and both have second derivative $2(x^\rho-1)/\rho$. Finally $\frac1\rho+\frac1{2-\rho}=\frac2{\rho(2-\rho)}$. Absolute and locally uniform convergence of the $\rho$-series follows from $\sum|\rho|^{-2}<\infty$ and $|x^{\rho+2}|\le x^3$; for the $k$-series see (6.2) below. $\square$

**Corollary 4.2 (under GRH for $L(s,\chi)$).** Put
$$ Z_3=\sum_\rho\frac1{|\rho(\rho+1)(\rho+2)|},\qquad Z_2=\sum_\rho\frac1{|\rho(\rho+1)|}. $$
If all $\rho$ have real part $\frac12$, then for $x\ge1$
$$ \Big|\Psi_2(x,\chi)+(x-1)^2\frac{L'}L(2,\chi)+\sum_{k\ge0}\Big[\int_1^x\frac{(x-y)^2}{y^{m_k+1}}dy-\frac{(x-1)^2}{m_k+2}\Big]\Big|\le2Z_3\,(x^{5/2}+1)+2Z_2\,(x-1)+2Z_2\,(x-1)^2 . $$

*Proof.* **GRH is used here:** $|x^{\rho+2}|=x^{5/2}$, and $|2-\rho|=|\tfrac32-i\gamma|=|\rho+1|$ for $\rho=\frac12+i\gamma$. $\square$

*Remarks.* (1) Formula (4.1) is the order-2 Riesz-mean analogue of Lemma 2.2 of Lamzouri, Li and Soundararajan (E6), whose kernel is $x^s/s^2$ (weight $\log(x/n)$); they shift contours, here the partial fractions are integrated term by term, which avoids bounds for $L'/L$ inside the critical strip and treats the poles of the kernel at $0,-1,-2$ and the trivial zeros (including the double poles) uniformly through the integrals $\int_1^xy^{z-1}(x-y)^2dy$. (2) The script verifies (4.1) for six characters (conductors 3, 4, 5, 8, 5, 7; both parities; real and complex) at five values of $x$ between 2.5 and 200, with the zeros up to height 80 computed numerically and the three slowly convergent constant sums $\sum_\rho\frac2{\rho(2-\rho)}$, $\sum_\rho\frac2{\rho(\rho+1)}$, $\sum_\rho\frac2{\rho(\rho+1)(\rho+2)}$ evaluated in closed form from $\xi'/\xi$ at $0,-1,-2$. The residuals are between $10^{-5}$ and $5\cdot10^{-4}$ of $|\Psi_2|$, and at least 8 times below the allowance for the truncation of the zero sum (section 11, part 4). A missing or wrong term of size $0.01\,x^2$, $0.1\,x$ or $0.01$ would be visible.

## 5. Zero sums

**Lemma 5.1 (unconditional).** For primitive $\chi$ modulo $f\ge3$ and real $\sigma>1$,
$$ \sum_\rho\operatorname{Re}\frac1{\sigma-\rho}=\frac12\log\frac f\pi+\frac12\psi\Big(\frac{\sigma+a}2\Big)+\operatorname{Re}\frac{L'}L(\sigma,\chi)\ \le\ F_a(\sigma;f). $$

*Proof.* Take real parts in (H1) at $s=\sigma$ and use (H2); all the series of real parts converge absolutely because $|\operatorname{Re}\frac1\rho|\le|\rho|^{-2}$ and $|\frac1{\sigma-\rho}+\frac1\rho|\le\sigma|\rho|^{-1}|\sigma-\rho|^{-1}$. The inequality is $|\frac{L'}L(\sigma,\chi)|\le\sum_n\Lambda(n)n^{-\sigma}=-\frac{\zeta'}\zeta(\sigma)$. $\square$

**Lemma 5.2 (kernel comparison).** Let $\gamma$ be real, $\rho=\frac12+i\gamma$, $u=\gamma^2$. Then

$$ \frac1{|\rho(\rho+1)(\rho+2)|}\le\kappa\,\frac t{t^2+\gamma^2}\quad\text{for }(t,\kappa)\in\{(\tfrac34,\tfrac25),\ (1,\tfrac8{15}),\ (\tfrac32,\tfrac45)\}, $$
$$ \frac1{|\rho(\rho+1)|}\le\kappa\,\frac t{t^2+\gamma^2}\quad\text{for }(t,\kappa)\in\{(1,\tfrac43),\ (\tfrac32,2)\}. $$

*Proof.* $|\rho|^2=\frac14+u$, $|\rho+1|^2=\frac94+u$, $|\rho+2|^2=\frac{25}4+u$. Squaring, the first family is $(t^2+u)^2\le\kappa^2t^2(\frac14+u)(\frac94+u)(\frac{25}4+u)$ and the second is $(t^2+u)^2\le\kappa^2t^2(\frac14+u)(\frac94+u)$, for $u\ge0$. These follow from the polynomial identities
- $9(\frac14+u)(\frac94+u)(\frac{25}4+u)-100(\frac9{16}+u)^2=u\,(9u^2-\frac{85}4u+\frac{531}{16})$, and the quadratic has discriminant $-\frac{11891}{16}<0$;
- $64(\frac14+u)(\frac94+u)(\frac{25}4+u)-225(1+u)^2=64u^3+335u^2+586u$;
- $36(\frac14+u)(\frac{25}4+u)-25(\frac94+u)=36u^2+209u$ (after dividing the case $t=\frac32$ by $\frac94+u$);
- $16(\frac14+u)(\frac94+u)-9(1+u)^2=7u^2+22u$;
- $9(\frac14+u)-(\frac94+u)=8u$ (after dividing by $\frac94+u$).

(The script checks the five identities in exact rational arithmetic.) Each constant is sharp: equality holds at $\gamma=0$. $\square$

**Corollary 5.3 (under GRH for $L(s,\chi)$).** $Z_3\le A_3^{(a)}(f)$ and $Z_2\le A_2^{(a)}(f)$.

*Proof.* **GRH is used here:** every $\rho$ equals $\frac12+i\gamma$ with $\gamma$ real, so $\operatorname{Re}\frac1{\sigma-\rho}=\frac t{t^2+\gamma^2}$ with $t=\sigma-\frac12$. Sum Lemma 5.2 over the zeros and apply Lemma 5.1 with $\sigma=t+\frac12\in\{\frac54,\frac32,2\}$. $\square$

*Remark (how sharp this is).* The coefficient of $\log f$ in $A_3$ is $\kappa/2=\frac15$ at $\sigma=\frac54$. The smallest value of $\sup_\gamma\frac{t^2+\gamma^2}{t|\rho(\rho+1)(\rho+2)|}$ over $t$ is $0.3904$ (at $t=0.732$), so $\frac25$ is within 3 per cent of what one value of $\sigma$ can give. On the other hand the zeros of $L(s,\chi)$ have density $\frac1{2\pi}\log\frac{f|\gamma|}{2\pi}$, so $Z_3=\big(c_\infty+o(1)\big)\log f$ as $f\to\infty$ with $c_\infty=\frac1{2\pi}\int_{\mathbb R}\frac{d\gamma}{|\rho(\rho+1)(\rho+2)|}=0.17599$. Any correct bound of the form $Z_3\le c\log f+O(1)$ must therefore have $c\ge0.176$; the value $\frac15$ respects this with 14 per cent to spare. This is a consistency check of Corollary 5.3 that does not depend on the experiment, and it shows that the slope $a$ of section 0 cannot be lowered by more than about 14 per cent through a better bound for $Z_3$.

## 6. The integrated formula and the proof of Lemma B

**Proposition 6.1 (under GRH for $L(s,\chi)$, $\chi$ primitive modulo $f\ge3$, $T\ge2^{16}$).**
$$ |S_\Lambda(\chi)|\le2Z_3J(T)+T^2\Big[c_{H2}Z_3+(c_{H1}+2c_{H0})Z_2+c_{H0}\Big|\frac{\zeta'}\zeta(2)\Big|+V_a(T)\Big]. $$

*Proof.* By Lemma 3.1 with $a(n)=\Lambda(n)\chi(n)$, $S_\Lambda(\chi)=\int_{[2,T]}\Psi_2(x,\chi)\,d\nu_T(x)$. Insert Proposition 4.1; the series converge uniformly on $[2,T]$, so the integration is term by term. Since $\nu_T\ge0$, Corollary 4.2 and Lemma 3.2 give
$$ \Big|S_\Lambda(\chi)+\frac{L'}L(2,\chi)H(1)+\sum_{k\ge0}U_{m_k}\Big|\le2Z_3\Big(J(T)+\tfrac12h''(2)\Big)+Z_2|H'(1)|+2Z_2H(1), \tag{6.1}$$
where, by Tonelli and Lemma 3.2,
$$ U_m:=\int_{[2,T]}\Big[\int_1^x\frac{(x-y)^2}{y^{m+1}}dy-\frac{(x-1)^2}{m+2}\Big]d\nu_T(x)=\int_1^T\frac{H(y)}{y^{m+1}}dy-\frac{H(1)}{m+2}. $$
Further $|\frac{L'}L(2,\chi)|\le|\frac{\zeta'}\zeta(2)|$, and $H(1)\le c_{H0}T^2$, $|H'(1)|\le c_{H1}T^2$, $h''(2)\le c_{H2}T^2$. It remains to show $|\sum_kU_{m_k}|\le V_a(T)T^2$.

*Bounds for $U_m$.* By Lemma 3.2, $0\le H\le H(1)$ and $|H'|\le|H'(1)|\le H(1)$ on $[1,T]$.
- $m\ge1$: $0\le\int_1^TH(y)y^{-m-1}dy\le H(1)/m$, so $-\frac{H(1)}{m+2}\le U_m\le H(1)\big(\frac1m-\frac1{m+2}\big)$.
- $m\ge2$: integrating by parts ($H(T)=0$), $\int_1^TH(y)y^{-m-1}dy=\frac{H(1)}m-\frac1m\int_1^T|H'(y)|y^{-m}dy\ge\frac{H(1)}m-\frac{|H'(1)|}{m(m-1)}$, so
$$ U_m\ \ge\ \frac{2H(1)}{m(m+2)}-\frac{|H'(1)|}{m(m-1)}\ \ge\ -\frac{|H'(1)|}{m(m-1)} . \tag{6.2}$$
(Together with the upper bound this shows $|U_m|=O(T^2/m^2)$; the same computation with $\nu_T$ replaced by a point mass at $x$ gives the uniform convergence claimed in Proposition 4.1.)
- $m=0$: $\int_1^T\frac{H(y)}ydy\le H(1)\log2+\int_2^T\frac{(T-y)^2}{y\log y}dy\le H(1)\log2+(T-2)^2\log\frac\lambda{\log2}$, so $-\frac{H(1)}2\le U_0\le H(1)(\log2-\frac12)+T^2\log\frac\lambda{\log2}$.

*Odd characters ($a=1$, $m=1,3,5,\dots$).* $\sum U_m\le H(1)\sum_{m\ \mathrm{odd}}\big(\frac1m-\frac1{m+2}\big)=H(1)$, and $\sum U_m\ge-\frac{H(1)}3-|H'(1)|\sum_{j\ge1}\frac1{(2j+1)2j}=-\frac{H(1)}3-(1-\log2)|H'(1)|\ge-H(1)$. So $|\sum U_m|\le H(1)\le c_{H0}T^2=V_1T^2$.

*Even characters ($a=0$, $m=0,2,4,\dots$).* $\sum U_m\le H(1)(\log2-\frac12)+T^2\log\frac\lambda{\log2}+H(1)\sum_{m\ge2\ \mathrm{even}}\big(\frac1m-\frac1{m+2}\big)=H(1)\log2+T^2\log\frac\lambda{\log2}\le V_0T^2$, and $\sum U_m\ge-\frac{H(1)}2-|H'(1)|\sum_{j\ge1}\frac1{2j(2j-1)}=-\frac{H(1)}2-|H'(1)|\log2\ge-(\tfrac12+\log2)H(1)\ge-\big(c_{H0}\log2+\tfrac{c_{H0}}2\big)T^2$. Since $\log\frac\lambda{\log2}\ge2.77>1.75>\frac{c_{H0}}2$ for $T\ge2^{16}$, this is $\ge-V_0T^2$. So $|\sum U_m|\le V_0T^2$. $\square$

(The script evaluates both sides of the identity behind (6.1) for the six characters at $T'=2^{20}$, with $S_\Lambda$ computed by a sieve and the right side from the zeros; they agree within the truncation allowance, and each inequality of the proof is checked separately: section 11, part 4b.)

**Proof of Lemma B.** Apply Proposition 6.1 and Corollary 5.3 to $\chi^*$ (primitive, conductor $f\ge3$, parity $a$; GRH is assumed for it):
$$ |S_\Lambda(\chi^*)|\le2A_3^{(a)}(f)J(T)+T^2\Big[c_{H2}A_3^{(a)}(f)+(c_{H1}+2c_{H0})A_2^{(a)}(f)+c_{H0}\Big|\frac{\zeta'}\zeta(2)\Big|+V_a(T)\Big]. $$
By (2.1) and (2.3), $|N(\chi)|\le3|S_\Lambda(\chi^*)|+3PP(T)+3\omega(2q)T^2+\frac34T^2$, which is the numerator of $\delta_a$. By (2.2), $D\ge\mathrm{Den}(\omega(2q),T)>0$. $\square$

## 7. Closed forms, and the case $T=2^{64}$

**Lemma 7.1.** For $T\ge16$:
$$ J(T)\le J^*(T)=\frac{T^{5/2}}\lambda\Big(1+\frac{46}{15\lambda}+\frac{6304}{225\lambda^2}\Big)+\frac{15}{8\log2}T^{9/4}+c_{BDY}T^2,\qquad c_{BDY}=\frac{15\sqrt2}{16}\Big(\frac2{\ell_2}+\frac4{3\ell_2^2}+\frac{32}{15}c_{H2}\Big)\le13.2233 . $$

*Proof.* In Lemma 3.3, $\sqrt2(2h_0+\frac83h_1+\frac{32}{15}h_2)\le\sqrt2\big(\frac2{\ell_2}+\frac4{3\ell_2^2}+\frac{32}{15}c_{H2}\big)T^2$ by the bounds in Lemma 3.2. For $I_1=\int_2^T\frac{(T-u)^2}{\sqrt u\log u}du$ split at $\sqrt T$. On $[2,\sqrt T]$: $\frac1{\log u}\le\frac1{\log2}$, $(T-u)^2\le T^2$, $\int_2^{\sqrt T}u^{-1/2}du\le2T^{1/4}$; contribution at most $\frac2{\log2}T^{9/4}$. On $[\sqrt T,T]$ use the identity
$$ \frac1\ell=\frac1\lambda+\frac{\lambda-\ell}{\lambda^2}+\frac{(\lambda-\ell)^2}{\lambda^2\ell}\qquad(\ell=\log u) $$
and $\ell\ge\lambda/2$: $\frac1{\log u}\le\frac1\lambda+\frac{\log(T/u)}{\lambda^2}+\frac{2\log^2(T/u)}{\lambda^3}$. Extending the integrals to $[0,T]$ (the integrands are nonnegative) and substituting $u=Tv$: $\int_0^T\frac{(T-u)^2}{\sqrt u}\log^j\frac Tu\,du=T^{5/2}b_j$ with $b_j=\int_0^1v^{-1/2}(1-v)^2(-\log v)^jdv$. From $\int_0^1v^{\alpha-1}(-\log v)^jdv=j!\,\alpha^{-j-1}$: $b_0=2-\frac43+\frac25=\frac{16}{15}$, $b_1=4-\frac89+\frac4{25}=\frac{736}{225}$, $b_2=16-\frac{32}{27}+\frac{16}{125}=\frac{50432}{3375}$. So $I_1\le T^{5/2}\big(\frac{b_0}\lambda+\frac{b_1}{\lambda^2}+\frac{2b_2}{\lambda^3}\big)+\frac2{\log2}T^{9/4}$, and $\frac{15}{16}b_0=1$, $\frac{15}{16}b_1=\frac{46}{15}$, $\frac{15}{16}\cdot2b_2=\frac{6304}{225}$. $\square$

**Lemma 7.2.** For $T\ge2^{16}$: $PP(T)\le PP^*(T)=T^2\Big[\frac{1.25506\sqrt T}\lambda+\frac{T^{1/3}}3+T^{1/4}\log\frac\lambda{3\log2}\Big]$.

*Proof.* $PP(T)\le T^2\sum_{k=2}^K\frac1k\pi(T^{1/k})$, where $K$ is the largest $k$ with $2^k<T$, so $4\le K\le\lambda/\log2$. For $k=2$ use (E1, inequality (3.6)): $\frac12\pi(\sqrt T)<\frac12\cdot\frac{1.25506\sqrt T}{\lambda/2}$. For $k=3$: $\pi(y)\le y$. For $k\ge4$: $\pi(T^{1/k})\le T^{1/4}$ and $\sum_{k=4}^K\frac1k\le\log\frac K3$. $\square$

This bound is crude (it drops the factor $(1-p^2/T)^2$, whose average is about $\frac8{15}$): $PP^*/PP$ is between 2.7 and 3.1 for $2^{16}\le T\le2^{26}$ (section 11, part 3). It only affects the constant $c$.

**Proof of Corollary B2.** $T=2^{64}$, $\lambda=64\log2=44.3614\ldots$, $L=\log q\le L_{\max}=2^{25}\log2$. Put $M=T^{5/2}/\lambda$. Lemmas 7.1 and 7.2 give $J^*=1.08519748\,M$ (the four contributions are $1+0.0691291+0.0142371+0.0018311$, plus $1.4\cdot10^{-7}$) and $PP^*=1.26622849\,M$. Next $A_3^{(1)}(q)\le\frac L5+1.0800173$, $A_2^{(1)}(q)\le\frac{2L}3+1.0921916$, $\omega\le1+L/\log3$, and $V_0=c_{H0}\log2+\log\frac\lambda{\log2}\le6.5810$. The denominator satisfies $\mathrm{Den}\ge\frac{T^3}\lambda(1-4/T)-3(1+L_{\max}/\log3)T^2\ge\frac{T^3}\lambda(1-1.6\cdot10^{-10})$ (indeed $3(1+L_{\max}/\log3)\lambda/T=1.53\cdot10^{-10}$). Since $M/(T^3/\lambda)=2^{-32}$, Corollary B1 gives $\delta(q,T)\le(a_0L+c_0)/2^{32}$ with
$$ a_0=\frac{\frac65\cdot1.08519748+\frac\lambda{2^{32}}\big(\frac{c_1}5+\frac{2c_2}3+\frac3{\log3}\big)}{1-1.6\cdot10^{-10}}=1.3022373,\qquad c_0=\frac{6\cdot1.0800173\cdot1.08519748+3\cdot1.26622849+7.2\cdot10^{-7}}{1-1.6\cdot10^{-10}}=10.83088 . $$
(The terms with $\lambda/2^{32}=1.03\cdot10^{-8}$ are the $T^2$-terms of Lemma B; they contribute $2.5\cdot10^{-7}$ to $a_0$ and $7.2\cdot10^{-7}$ to $c_0$.) The script recomputes $a_0=1.30223721331$ and $c_0=10.8308783203$ with 30 digits and checks $\delta(q,T)\le(1.3023L+10.9)/2^{32}$ on a grid of 4001 values of $L$. $\square$

The proof of Corollary B2 uses only the closed forms $J^*$, $PP^*$; no numerical quadrature enters. (With the integral $J(2^{64})=1.07749846\,M$ evaluated numerically instead of $J^*$ the slope would be $1.2930$.)

**Size of the terms at $T=2^{64}$, $\log q=90852.19$.** Main zero term $6A_3J^*/\mathrm{Den}=2.7548\cdot10^{-5}$; prime powers $3PP^*/\mathrm{Den}=8.8\cdot10^{-10}$; all $T^2$-terms together $5.3\cdot10^{-12}$.

## 8. Table for $T=2^{64}$

$\delta_{\rm lin}=(1.3023\log q+10.9)/2^{32}$ (Corollary B2); $\delta^*$: Corollary B1 with $J^*,PP^*$; $\delta_{\rm int}$: Corollary B1 with the integral $J$ evaluated numerically and $PP^*$.

| $\log_2 q$ | $\log q$ | $\delta_{\rm lin}$ | $\delta^*$ | $\delta_{\rm int}$ |
|---:|---:|---:|---:|---:|
| 1024 | 709.78 | 2.1776e-07 | 2.1773e-07 | 2.1619e-07 |
| 4096 | 2839.13 | 8.6341e-07 | 8.6335e-07 | 8.5723e-07 |
| 16384 | 11356.52 | 3.4461e-06 | 3.4459e-06 | 3.4214e-06 |
| 65536 | 45426.09 | 1.3777e-05 | 1.3776e-05 | 1.3679e-05 |
| 131072 | 90852.19 | 2.7551e-05 | 2.7549e-05 | 2.7354e-05 |
| $2^{20}$ | 726817.50 | 2.2039e-04 | 2.2038e-04 | 2.1882e-04 |
| $2^{24}$ | 11629079.97 | 3.5262e-03 | 3.5260e-03 | 3.5010e-03 |

Largest $\log q$ for which the bound is below a threshold:

| threshold | $\delta_{\rm lin}$ | $\delta^*$ | $\delta_{\rm int}$ |
|---:|---:|---:|---:|
| $4\cdot10^{-4}$ | $1.319186\cdot10^6$ ($\log_2q=1.903183\cdot10^6$) | $1.319250\cdot10^6$ | $1.328676\cdot10^6$ ($\log_2q=1.916875\cdot10^6$) |
| $5\cdot10^{-3}$ | $1.648992\cdot10^7$ ($\log_2q=2.378993\cdot10^7$) | $1.649072\cdot10^7$ | $1.660855\cdot10^7$ ($\log_2q=2.396107\cdot10^7$) |

The first two columns are fully proved; the third relies on a numerical quadrature (two independent formulas for $J$ agree to 12 digits, but no interval arithmetic was used).

## 9. External results used

**E1. Rosser and Schoenfeld.** J. Barkley Rosser and Lowell Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64-94, DOI 10.1215/ijm/1255631807. Corollary 1 (after Theorem 2): "(3.5) $x/\log x<\pi(x)$ for $17\le x$, (3.6) $\pi(x)<1.25506\,x/\log x$ for $1<x$." Checked against the scanned paper (Project Euclid PDF via web.archive.org, OCR text of page 69). Used: (3.5) at the integers $17\le m\le T-2$ in 2.3; (3.6) at $x=\sqrt T$ in Lemma 7.2. The script confirms both for all integers $17\le m<2^{22}$.

**E2. Hadamard product for $\xi(s,\chi)$ and the formulas (H1), (H2).** H. Davenport, *Multiplicative Number Theory*, 3rd ed. (revised by H. L. Montgomery), Graduate Texts in Mathematics 74, Springer 2000, Chapter 12: for a primitive character $\chi$ modulo $q$, $\xi(s,\chi)=(q/\pi)^{(s+a)/2}\Gamma(\frac{s+a}2)L(s,\chi)$ is an entire function of order 1, $\xi(s,\chi)=e^{A+Bs}\prod_\rho(1-s/\rho)e^{s/\rho}$, hence $\frac{L'(s,\chi)}{L(s,\chi)}=-\frac12\log\frac q\pi-\frac12\frac{\Gamma'(\frac s2+\frac a2)}{\Gamma(\frac s2+\frac a2)}+B(\chi)+\sum_\rho\big(\frac1{s-\rho}+\frac1\rho\big)$ [equation (17) of that chapter] and $\operatorname{Re}B(\chi)=-\sum_\rho\operatorname{Re}\frac1\rho$ [equation (18)]. **I could not open the book: the equation numbers (17), (18) are from memory and are UNVERIFIED.** The statements themselves I checked in the arXiv source of E6, which recalls them "from Chapter 12 of [Davenport]": its equation (2.3) reads "$\xi(s,\chi)=\exp(A(\chi)+sB(\chi))\prod_{\rho_\chi}\big(1-\frac s{\rho_\chi}\big)e^{s/\rho_\chi}$" and its equation (2.4) reads "$\operatorname{Re}(B(\chi))=\operatorname{Re}(B(\overline\chi))=\operatorname{Re}\frac{\xi'}\xi(0,\chi)=-\sum_{\rho_\chi}\operatorname{Re}\frac1{\rho_\chi}$", with "$\xi(s,\chi)=(\frac q\pi)^{s/2}\Gamma(\frac{s+\mathfrak a}2)L(s,\chi)$" (their normalisation differs from Davenport's by the constant factor $(q/\pi)^{a/2}$, which does not change $\xi'/\xi$). (H1) is the logarithmic derivative of (2.3). Numerical confirmation: section 11, part 4 (the identity of Lemma 5.1 holds to between $4\cdot10^{-6}$ and $9\cdot10^{-4}$ relative accuracy, which is the accuracy of the tail estimate used there, for six characters and three values of $\sigma$; a wrong constant such as $\frac12\log\frac f{2\pi}$ in place of $\frac12\log\frac f\pi$ would change the right side by $0.35$, that is by 100 to 400 per cent).

**E3. (H3).** Same chapter of Davenport (with Chapter 11): $\xi(s,\chi)$ has order 1, so $\sum_\rho|\rho|^{-1-\varepsilon}$ converges for every $\varepsilon>0$. UNVERIFIED against the book (standard; it also follows from the classical bound "the number of zeros with $|\gamma-t|\le1$ is $O(\log(f(|t|+2)))$", Davenport, Chapter 16). Used only to justify the interchange in Step 4 of Proposition 4.1.

**E4. (H4).** NIST Digital Library of Mathematical Functions, equation 5.7.6, https://dlmf.nist.gov/5.7.E6 : "When $z\ne0,-1,-2,\dots$, $\psi(z)=-\gamma-\frac1z+\sum_{k=1}^\infty\frac z{k(k+z)}=-\gamma+\sum_{k=0}^\infty\big(\frac1{k+1}-\frac1{k+z}\big)$." Checked on the DLMF page.

**E5. Location of the zeros of $\xi(s,\chi)$.** For primitive $\chi$ modulo $f\ge3$ the zeros of $\xi(s,\chi)$ are the zeros of $L(s,\chi)$ with $0<\operatorname{Re}s<1$: $L(s,\chi)\ne0$ for $\operatorname{Re}s\ge1$ (Euler product; non-vanishing on the line $\operatorname{Re}s=1$, Davenport, Chapters 4 and 14) and the functional equation $\xi(s,\chi)=\epsilon_\chi\xi(1-s,\overline\chi)$, $|\epsilon_\chi|=1$ (Davenport, Chapter 9; quoted in E6 before its (2.3)). Classical; not re-checked against the book. This is what makes the hypothesis "zeros with $0<\operatorname{Re}s<1$ lie on the line" cover every $\rho$ in (H1).

**E6. Lamzouri, Li and Soundararajan.** Y. Lamzouri, X. Li, K. Soundararajan, *Conditional bounds for the least quadratic non-residue and related problems*, Math. Comp. 84 (2015), 2391-2412; arXiv:1309.3595 (I read the TeX source of version 3 of 8 December 2016). Used as the source of (2.3), (2.4) above. Its Lemma 2.2, the model for Proposition 4.1, reads: "Assume GRH. Let $q\ge3$ and let $\chi\pmod q$ be a primitive Dirichlet character. Define $S(x,\chi):=\sum_{n\le x}\Lambda(n)\chi(n)\log(x/n)$. For $x>1$, there exists some $|\theta|\le1$ such that $S(x,\chi)=|\operatorname{Re}(B(\chi))|(2\theta\sqrt x+2\theta)-\frac{\xi'}\xi(0,\chi)\log x+\frac12\big(\log\frac q\pi\big)\log x+\widetilde E_{\mathfrak a}(x)$, where $\widetilde E_0(x)=\frac{\pi^2}{24}-\frac\gamma2\log x-\frac12(\log x)^2-\sum_{k=1}^\infty\frac{x^{-2k}}{(2k)^2}$ and $\widetilde E_1(x)=\frac{\pi^2}8-(\log2+\gamma/2)\log x-\sum_{k=0}^\infty\frac{x^{-2k-1}}{(2k+1)^2}$." Lemma 2.2 is **not** used in the proof above (its error term involves $\sum_\rho|\rho|^{-2}=2|\operatorname{Re}B(\chi)|$ and the kernel $x^s/s^2$; the cubic weight needs the kernel $2/(s(s+1)(s+2))$, for which Proposition 4.1 is proved directly). The journal reference (volume, pages) is from memory and UNVERIFIED; the arXiv identifier is verified.

**E7. The hypothesis.** `DirichletLZerosOnLine` in `sources/lean_src/lean/src/Statements.lean` (path relative to the Riemann project directory):
```
def DirichletLZerosOnLine : Prop :=
  ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N) (s : ℂ),
    0 < s.re → s.re < 1 → DirichletCharacter.LFunction χ s = 0 → s.re = 1 / 2
```
It is applied with $N=f$ and $\chi=\chi^*$ (the weaker `PrimitiveDirichletLZerosOnLine` of the same file suffices). I take for granted that Mathlib's `DirichletCharacter.LFunction` is the classical analytic continuation of $\sum\chi(n)n^{-s}$.

**Elementary facts used without reference:** $-L'/L(s,\chi)=\sum_n\Lambda(n)\chi(n)n^{-s}$ for $\operatorname{Re}s>1$; Taylor's formula; the Beta integral; Fubini and Tonelli; the residue theorem.

## 10. Weakest steps

1. **Quoted analytic input.** (H1), (H2), (H3) are textbook statements that I could not read in the book itself (E2, E3); the proof stands or falls with them. They are confirmed numerically for six small conductors only. A referee should compare (H1), (H2) with Davenport, Chapter 12, in particular the constant $\frac12\log\frac f\pi$ and the sign of $B(\chi)$.
2. **The interchange in Proposition 4.1, Step 4.** It is the only analytic subtlety of the explicit formula. It needs $\sum_\rho|\rho|^{-3/2}<\infty$; with only $\sum|\rho|^{-2}<\infty$ the majorant would be $O(1/|t|)$ and the argument would fail. I did not shift any contour, so no bound for $L'/L$ in the strip is needed, but the price is this convergence statement.
3. **Power of the sanity experiment.** The largest ratio true/bound is 0.39. So the experiment by itself would not detect an error smaller than a factor of about 2.5 in the constant of the main term. The reasons are structural: (a) $A_3$ is a worst case over all conceivable zero configurations (by the density heuristic of the remark after Corollary 5.3 it is about 1.9 times the true $Z_3$ for $\log f=14$; for the six conductors below 10 for which the zeros were computed it is 25 to 65 times the true $Z_3$, because $|\operatorname{Re}\frac{L'}L(\sigma,\chi)|\le|\frac{\zeta'}\zeta(\sigma)|$ is very wasteful there); (b) the phases $T^{i\gamma}$ do not all align; (c) $D$ is 12 to 21 per cent larger than its lower bound for $T'\le2^{26}$; (d) at these $T'$ the $T^2$-terms are between a tenth and a quarter of the bound. To compensate, the script checks the exact identities separately and much more sharply (parts 1, 3, 4, 4b): the explicit formula to a relative accuracy of $5\cdot10^{-4}$ or better, the integrated formula at $T'=2^{20}$ to $2\cdot10^{-3}\,T'^2$, the kernel inequalities exactly. What is **not** tested sharply by any experiment is the inequality $Z_3\le A_3$ for large conductors; it rests on the short proofs of Lemmas 5.1 and 5.2 and on the consistency check $0.176\le0.2$ of the remark after Corollary 5.3.
 **The observed ratio grows with $T'$ and $q'$** (largest values 0.19, 0.28, 0.33, 0.34, 0.39 at $T'=2^{16},2^{20},2^{22},2^{24},2^{26}$). This is expected and is not a sign of trouble: the $T^2$-terms and the slack in $D$ shrink, and $Z_3/A_3$ grows with the conductor. The ratio cannot exceed $Z_3/A_3$, which is $<1$ by Corollary 5.3; by the density heuristic $Z_3/A_3$ is about 0.55 for $\log f=15$, 0.74 for $\log f=44$ and tends to $0.176/0.2=0.88$. So at $T=2^{64}$ the true $\sup_\chi b(\chi)$ may well be more than half of the bound: the Lemma has little slack in its leading constant, and an error of 15 per cent in that constant (in the favourable direction) would already make it false for large moduli. This is why the identities behind the main term were checked to three or four digits.
4. **Constants are not optimised.** Slope $a=1.3023$ is made of $6\cdot\frac15\cdot1.0852$. Possible gains: the denominator bound $\pi(m)>m/\log m$ loses about 4 per cent at $T=2^{64}$ (true $D\approx\frac{T^3}\lambda(1+\frac{11}{6\lambda})$); $J^*$ versus $J$, 0.7 per cent; $\kappa=0.4$ versus $0.39$; using several $\sigma$ at once could approach the density value $0.176$ instead of $0.2$. None of this is needed for the target.
5. **Small $T$ and small $f$.** The Lemma is valid for all $T\ge2^{16}$ but it is designed for large $T$: the closed forms $J^*$ and $PP^*$ lose factors between 1.4 and 3.1 for $T\le2^{26}$ (section 11, parts 3 and 5), and for $f<20$ the main term is dominated by the crude bound for $\frac{L'}L(\sigma,\chi)$.
6. **Scope.** The Lemma bounds the conditional mean of $\chi(p)$ under the law $\mu$ exactly as defined in SPEC section 2.3 (minimum of three independent uniform integers in $[0,T)$, accepted if it is an odd prime, conditioned on $p\nmid q$). It says nothing if the sampler differs from this law in any way (for example a biased random source, or a different rejection rule), and nothing about anything other than the first moment of $\chi(p)$.
7. **Arithmetic.** The constants $a$, $c$ and the table were computed in 30-digit floating point and rounded up at the fifth significant digit; no interval arithmetic. The margins (for example $1.30223721$ against $1.3023$) are far larger than any rounding error. The experiment uses double precision (relative error about $10^{-13}$ on $b(\chi)$).
8. **A point a referee may want to recheck by hand:** the trivial-zero bound $V_a$ (proof of Proposition 6.1). It only matters at the level of $T^2$-terms; numerically $|\sum_kU_{m_k}|/T^2$ is 0.96 (odd) and 3.43 (even) at $T=2^{20}$ against $V_1=3.49$, $V_0=5.42$.

**Errors found in the given material.** None in SPEC sections 1 and 2 as far as this lemma is concerned. One numerical slip in the task text: $131072\log2=90852.19$, not "about 90852.5". The target $\delta\le4\cdot10^{-4}$ of SPEC 2.5 holds with a large margin ($\delta\le2.7551\cdot10^{-5}$), so the three bounds of SPEC 2.5 can be evaluated with this smaller $\delta$.

## 11. Output of `sampler_bound_B_check.py`

What the script does. Part 0: constants. Part 1: the five polynomial identities of Lemma 5.2 in exact arithmetic. Part 2: evaluation at $T=2^{64}$. Part 3: Lemma 3.1, Lemma 3.2, Lemma 3.3, Lemma 7.1, Lemma 7.2, inequality (2.2) and E1 against direct computation. Part 4: Proposition 4.1 and Lemma 5.1 against numerically computed zeros. Part 4b: the identity behind (6.1) and each inequality in the proof of Proposition 6.1, at $T'=2^{20}$. Part 5: the sanity experiment at $T'=2^{16},2^{20},2^{22},2^{24},2^{26}$. In part 5 the true $b(\chi)$ is computed for **every** nonprincipal character modulo $q'$ (by a fast Fourier transform over the group $(\mathbb Z/q'\mathbb Z)^*$, so imprimitive characters are included automatically; the conductor and parity of each character are computed from its index and the code was validated by brute force for $q'\le64$), and compared with (i) Lemma B with the conductor and parity of that character, $\omega(2q')$, the integral $J(T')$ and the exact $PP(T')$; (ii) Corollary B1 ($q'$ and $T'$ only); (iii) Lemma B with the closed forms $J^*$, $PP^*$.

Run on the project machine (load average between 120 and 160 during the run), single process, `python3.11 sampler_bound_B_check.py`, 530 seconds; nothing was cut short. The option `--quick` runs a reduced version in about two minutes. (After this run one line was added to the docstring of the script; the code is unchanged.) An earlier complete run without $T'=2^{26}$ gave the same numbers for the other $T'$ (largest ratio 0.3436 there). Two values of the experiment were also recomputed by an independent brute-force computation with exact integers and no Fourier transform (not part of the delivered script): $b=7.942770\cdot10^{-3}$ for the character of conductor 5 modulo $q'=55$ at $T'=2^{16}$, and $\max_\chi b(\chi)=2.812971\cdot10^{-2}$ for $q'=1009$ at $T'=2^{16}$; both agree with the output below to all printed digits.

```
sampler_bound_B_check.py   python 3.11.16, numpy 2.4.6, mpmath 1.3.0, sympy 1.14.0
====================================================================================================
0. constants
   -zeta'/zeta(1.25) = 3.46665448124476    psi(0.625) = -1.45270876457657    psi(1.125) = -0.388492663295855
   -zeta'/zeta(1.5) = 1.50523535578827    psi(0.75) = -1.08586087978647    psi(1.25) = -0.227453533376265
   -zeta'/zeta(2.0) = 0.569960993094533    psi(1.0) = -0.577215664901533    psi(1.5) = 0.0364899739785765
   cH0 = 3.49424583081   cH1 = 3.06241708933   cH2 = 2.02173259883   cBDY = 13.2232215478
   3 cH2 = 6.065197796   3(cH1 + 2 cH0) = 30.15272625   3 cH0 (|zeta'/zeta(2)| + log 2) + 3/4 = 13.99083141
   parity a=0:  A_3(f) = min( log f/5 + 0.8671740624 , 4 log f/15 + 0.2079679856 , 2 log f/5 + -0.2328094258 )
                A_2(f) = min( 2 log f/3 + 0.519919964 , log f + -0.5820235646 )
   parity a=1:  A_3(f) = min( log f/5 + 1.080017283 , 4 log f/15 + 0.4368766113 , 2 log f/5 + 0.01267282973 )
                A_2(f) = min( 2 log f/3 + 1.092191528 , log f + 0.03168207432 )
====================================================================================================
1. kernel constants of Lemma 5.2: exact polynomial identities (sympy, rational arithmetic)
   kappa_3(3/4)=2/5: 9*cubic-100(9/16+u)^2 = u(9u^2-(85/4)u+531/16) identity OK
      discriminant of 9u^2-(85/4)u+531/16 = -11891/16 (negative: True)
   kappa_3(1)=8/15:  64*cubic-225(1+u)^2 = 64u^3+335u^2+586u    identity OK
   kappa_3(3/2)=4/5: 36(1/4+u)(25/4+u)-25(9/4+u) = 36u^2+209u   identity OK
   kappa_2(1)=4/3:   16(1/4+u)(9/4+u)-9(1+u)^2 = 7u^2+22u       identity OK
   kappa_2(3/2)=2:   9(1/4+u)-(9/4+u) = 8u                      identity OK
      grid sup of (t^2+g^2)/(t|rho(rho+1)(rho+2)|), t=0.75: 0.400000000000   claimed kappa_3 = 0.400000000000
      grid sup of (t^2+g^2)/(t|rho(rho+1)(rho+2)|), t=1.00: 0.533333333333   claimed kappa_3 = 0.533333333333
      grid sup of (t^2+g^2)/(t|rho(rho+1)(rho+2)|), t=1.50: 0.800000000000   claimed kappa_3 = 0.800000000000
      grid sup of (t^2+g^2)/(t|rho(rho+1)|),        t=1.00: 1.333333333333   claimed kappa_2 = 1.333333333333
      grid sup of (t^2+g^2)/(t|rho(rho+1)|),        t=1.50: 2.000000000000   claimed kappa_2 = 2.000000000000
      (informative) min over t of kappa_3(t) = 0.3904 at t = 0.732 ;  (1/2pi) int dgamma/|rho(rho+1)(rho+2)| = 0.17598828  (must be <= kappa_3/2 = 0.2)
   kernel identities: ALL OK
[    0.3s]
====================================================================================================
2. evaluation of the bound for T = 2^64
   J(T)/(T^2.5/log T)  = 1.07749845566   (integral, tanh-sinh quadrature)
   J*(T)/(T^2.5/log T) = 1.08519747063   (closed form, proved in the note)
   PP*(T)/(T^2.5/log T) = 1.26622848873
   D_low0(T)/(T^3/log T) = 0.9999999999999999998373697
   linear closed form, valid for 3 <= q, log q <= 2^25 log 2:
        delta(q, 2^64) <= (a log q + c) / 2^32   with   a = 1.30223721331 ,  c = 10.8308783203
        rounded up:  a = 1.3023 , c = 10.9   (a_exact <= a: True, c_exact <= c: True)

   table  (delta_lin = (1.3023 log q + 10.9)/2^32 ; delta_closed: Lemma B with J*, PP* ; delta_int: with the integral J)
        log2(q)          log q      delta_lin   delta_closed      delta_int
           1024         709.78   2.177549e-07   2.177284e-07   2.161900e-07
           4096        2839.13   8.634059e-07   8.633483e-07   8.572295e-07
          16384       11356.52   3.446010e-06   3.445828e-06   3.421388e-06
          65536       45426.09   1.377643e-05   1.377575e-05   1.367802e-05
         131072       90852.19   2.755032e-05   2.754897e-05   2.735353e-05
        1048576      726817.50   2.203848e-04   2.203741e-04   2.188107e-04
       16777216    11629079.97   3.526118e-03   3.525948e-03   3.500933e-03

   largest log q with bound < 4e-04 :  linear form 1.319186e+06 (log2 q = 1.903183e+06) ; closed form 1.319250e+06 ; integral form 1.328676e+06 (log2 q = 1.916875e+06)
   largest log q with bound < 5e-03 :  linear form 1.648992e+07 (log2 q = 2.378993e+07) ; closed form 1.649072e+07 ; integral form 1.660855e+07 (log2 q = 2.396107e+07)
   on the program domain log q < 131072 log 2 = 90852.19 :  delta < 2.755032e-05 (linear form), 2.754897e-05 (closed form)
       breakdown there: zero term 6 A_3 J*/Den = 2.754808e-05 ; prime powers 3 PP*/Den = 8.845e-10 ; all T^2-terms = 5.254e-12
   grid check on log 3 <= log q <= 2^25 log 2 (4001 points): delta_closed increasing: True ; delta_closed <= delta_lin: True ; max ratio 0.999952
   section 2: OK
[    4.9s]
====================================================================================================
3. Lemmas 3.1, 3.2, 3.3, 7.1, 7.2, inequality (2.2) and E1 against direct computation
   (a) Taylor kernel identity at T=1000, six values of n: max relative error 1.7026e-31
       moments of nu_T: int (x-1)^2 = H(1), int 2(x-1) = |H'(1)|, int 2 = H''(1): max relative error 1.1867e-31
       H(1)/T^2 = 3.4852411 <= cH0 = 3.4942458 ;  |H'(1)|/T^2 = 3.0572166 <= cH1 = 3.0624171 ;  H''(1)/T^2 = 2.0178111 <= cH2 = 2.0217326
   (b) J(T): definition vs (15/16)-form vs closed form J*  (unit T^2.5/log T)
       T=2^16   J_def=2.0879461384  J_(15/16)=2.0879461384  J*=3.95216324217   OK
       T=2^20   J_def=1.54811439803  J_(15/16)=1.54811439803  J*=2.71789295508   OK
       T=2^22   J_def=1.41593768753  J_(15/16)=1.41593768753  J*=2.33155301646   OK
       T=2^32   J_def=1.18555091587  J_(15/16)=1.18555091587  J*=1.43405725224   OK
   (c) PP(T) exact vs PP*(T);  sum of w(p) vs D_low0(T);  Rosser-Schoenfeld (3.5),(3.6) for integers 17 <= m < min(T,2^22)
       T=2^16  PP/T^2=22.5236 PP*/T^2=69.1935 | sum_w/D_low0=1.213341 | pi(m)>m/log m: True, pi(m)<1.25506 m/log m: True   OK
       T=2^20  PP/T^2=61.6087 PP*/T^2=187.2786 | sum_w/D_low0=1.163583 | pi(m)>m/log m: True, pi(m)<1.25506 m/log m: True   OK
       T=2^22  PP/T^2=105.2297 PP*/T^2=312.4805 | sum_w/D_low0=1.145924 | pi(m)>m/log m: True, pi(m)<1.25506 m/log m: True   OK
       T=2^24  PP/T^2=182.8437 PP*/T^2=527.4384 | sum_w/D_low0=1.131549 | pi(m)>m/log m: True, pi(m)<1.25506 m/log m: True   OK
       T=2^26  PP/T^2=323.2343 PP*/T^2=901.4124 | sum_w/D_low0=1.119674 | pi(m)>m/log m: True, pi(m)<1.25506 m/log m: True   OK
   section 3: OK
[   28.8s]
====================================================================================================
4. explicit formula (4.1) of Proposition 4.1 [EF] and the identity of Lemma 5.1 [ZS] against actual zeros of L(s,chi)
   chi_-3 (mod 3, real, odd): 68 zeros with |gamma| <= 80.0 (main term of the counting formula: 67.3)   [18.3s]
          x=2.5    Psi_2=(-0.1732867951 + 0.0j)       |EF residual|=1.96e-5    allowed (truncation of the zero sum) 0.00305
          x=7.0    Psi_2=(-17.52810654 + 0.0j)        |EF residual|=0.000333   allowed (truncation of the zero sum) 0.0401
          x=19.3   Psi_2=(-238.9808636 + 0.0j)        |EF residual|=0.0455     allowed (truncation of the zero sum) 0.506
          x=60.0   Psi_2=(-2642.869984 + 0.0j)        |EF residual|=0.662      allowed (truncation of the zero sum) 8.62
          x=200.0  Psi_2=(-38219.08303 + 0.0j)        |EF residual|=8.86       allowed (truncation of the zero sum) 175.0
          ZS  sigma=1.25: zeros 0.0709603 + tail 0.01385 = 0.0848151 vs formula 0.0847622 (rel.diff 0.00062)
          ZS  sigma=1.5: zeros 0.0943177 + tail 0.01847 = 0.112791 vs formula 0.11272 (rel.diff 0.00063)
          ZS  sigma=2.0: zeros 0.140233 + tail 0.02771 = 0.167943 vs formula 0.167835 (rel.diff 0.00064)
          Z_3 = 0.00692605 <= A_3 = 0.4521 ;  Z_2 = 0.112627 <= A_2 = 1.1303     OK
   chi_-4 (mod 4, real, odd): 74 zeros with |gamma| <= 80.0 (main term of the counting formula: 74.6)   [13.2s]
          x=2.5    Psi_2=(0.0 + 0.0j)                 |EF residual|=4.97e-5    allowed (truncation of the zero sum) 0.00327
          x=7.0    Psi_2=(-11.14004497 + 0.0j)        |EF residual|=0.000146   allowed (truncation of the zero sum) 0.0429
          x=19.3   Psi_2=(-189.2867753 + 0.0j)        |EF residual|=0.0352     allowed (truncation of the zero sum) 0.541
          x=60.0   Psi_2=(-2342.072216 + 0.0j)        |EF residual|=1.14       allowed (truncation of the zero sum) 9.22
          x=200.0  Psi_2=(-23039.55476 + 0.0j)        |EF residual|=3.46       allowed (truncation of the zero sum) 187.0
          ZS  sigma=1.25: zeros 0.101432 + tail 0.01471 = 0.116146 vs formula 0.116249 (rel.diff 0.00089)
          ZS  sigma=1.5: zeros 0.13446 + tail 0.01962 = 0.154078 vs formula 0.154215 (rel.diff 0.00089)
          ZS  sigma=2.0: zeros 0.198462 + tail 0.02943 = 0.227888 vs formula 0.228093 (rel.diff 0.00089)
          Z_3 = 0.0128368 <= A_3 = 0.5672 ;  Z_2 = 0.153658 <= A_2 = 1.4180     OK
   chi_5  (mod 5, real, even): 80 zeros with |gamma| <= 80.0 (main term of the counting formula: 80.3)   [43.3s]
          x=2.5    Psi_2=(-0.1732867951 + 0.0j)       |EF residual|=4.21e-6    allowed (truncation of the zero sum) 0.00343
          x=7.0    Psi_2=(-28.66815151 + 0.0j)        |EF residual|=0.000604   allowed (truncation of the zero sum) 0.045
          x=19.3   Psi_2=(-547.2225883 + 0.0j)        |EF residual|=0.0394     allowed (truncation of the zero sum) 0.568
          x=60.0   Psi_2=(-9236.575791 + 0.0j)        |EF residual|=0.178      allowed (truncation of the zero sum) 9.68
          x=200.0  Psi_2=(-156057.9773 + 0.0j)        |EF residual|=1.63       allowed (truncation of the zero sum) 196.0
          ZS  sigma=1.25: zeros 0.101699 + tail 0.01538 = 0.117078 vs formula 0.117086 (rel.diff 7.1e-5)
          ZS  sigma=1.5: zeros 0.134988 + tail 0.02051 = 0.155494 vs formula 0.155504 (rel.diff 6.9e-5)
          ZS  sigma=2.0: zeros 0.199945 + tail 0.03076 = 0.230703 vs formula 0.230717 (rel.diff 6.2e-5)
          Z_3 = 0.0116237 <= A_3 = 0.4110 ;  Z_2 = 0.155162 <= A_2 = 1.0274     OK
   chi_8  (mod 8, real, even): 92 zeros with |gamma| <= 80.0 (main term of the counting formula: 92.3)   [47.9s]
          x=2.5    Psi_2=(0.0 + 0.0j)                 |EF residual|=3.06e-5    allowed (truncation of the zero sum) 0.00378
          x=7.0    Psi_2=(-24.01554827 + 0.0j)        |EF residual|=0.000137   allowed (truncation of the zero sum) 0.0496
          x=19.3   Psi_2=(-462.3268798 + 0.0j)        |EF residual|=0.0506     allowed (truncation of the zero sum) 0.626
          x=60.0   Psi_2=(-7498.077444 + 0.0j)        |EF residual|=0.105      allowed (truncation of the zero sum) 10.7
          x=200.0  Psi_2=(-123822.2392 + 0.0j)        |EF residual|=13.2       allowed (truncation of the zero sum) 216.0
          ZS  sigma=1.25: zeros 0.158784 + tail 0.01678 = 0.175565 vs formula 0.175567 (rel.diff 1.2e-5)
          ZS  sigma=1.5: zeros 0.209882 + tail 0.02238 = 0.232257 vs formula 0.232259 (rel.diff 9.7e-6)
          ZS  sigma=2.0: zeros 0.307408 + tail 0.03356 = 0.340972 vs formula 0.340973 (rel.diff 4.3e-6)
          Z_3 = 0.0238933 <= A_3 = 0.5990 ;  Z_2 = 0.231303 <= A_2 = 1.4974     OK
   chi mod 5 with chi(2)=i (complex, odd): 80 zeros with |gamma| <= 80.0 (main term of the counting formula: 80.3)   [133.9s]
          x=2.5    Psi_2=(0.0 + 0.1732867951j)        |EF residual|=5.21e-5    allowed (truncation of the zero sum) 0.00343
          x=7.0    Psi_2=(-6.238324625 - 0.2491171047j) |EF residual|=0.000395   allowed (truncation of the zero sum) 0.045
          x=19.3   Psi_2=(-106.3362226 + 34.63536225j) |EF residual|=0.0316     allowed (truncation of the zero sum) 0.568
          x=60.0   Psi_2=(-2128.443757 + 653.4297381j) |EF residual|=1.15       allowed (truncation of the zero sum) 9.68
          x=200.0  Psi_2=(-29388.17856 - 1592.526914j) |EF residual|=14.8       allowed (truncation of the zero sum) 196.0
          ZS  sigma=1.25: zeros 0.135923 + tail 0.01538 = 0.151302 vs formula 0.151366 (rel.diff 0.00043)
          ZS  sigma=1.5: zeros 0.179338 + tail 0.02051 = 0.199843 vs formula 0.199929 (rel.diff 0.00043)
          ZS  sigma=2.0: zeros 0.261477 + tail 0.03076 = 0.292235 vs formula 0.292362 (rel.diff 0.00043)
          Z_3 = 0.0214924 <= A_3 = 0.6564 ;  Z_2 = 0.198887 <= A_2 = 1.6411     OK
   chi mod 7 with chi(3)=e(1/3) (complex, even): 88 zeros with |gamma| <= 80.0 (main term of the counting formula: 88.9)   [165.7s]
          x=2.5    Psi_2=(-0.08664339757 - 0.1500707667j) |EF residual|=4.35e-5    allowed (truncation of the zero sum) 0.00368
          x=7.0    Psi_2=(-23.7912762 + 0.04303287159j) |EF residual|=0.000239   allowed (truncation of the zero sum) 0.0483
          x=19.3   Psi_2=(-457.3186739 - 23.03913534j) |EF residual|=0.0413     allowed (truncation of the zero sum) 0.609
          x=60.0   Psi_2=(-8371.469044 - 746.5238671j) |EF residual|=0.854      allowed (truncation of the zero sum) 10.4
          x=200.0  Psi_2=(-150880.8787 - 9583.362115j) |EF residual|=16.5       allowed (truncation of the zero sum) 211.0
          ZS  sigma=1.25: zeros 0.145802 + tail 0.01638 = 0.162185 vs formula 0.162258 (rel.diff 0.00045)
          ZS  sigma=1.5: zeros 0.192681 + tail 0.02184 = 0.214525 vs formula 0.214622 (rel.diff 0.00045)
          ZS  sigma=2.0: zeros 0.282101 + tail 0.03277 = 0.314867 vs formula 0.315011 (rel.diff 0.00046)
          Z_3 = 0.0216786 <= A_3 = 0.5456 ;  Z_2 = 0.21364 <= A_2 = 1.3639     OK
   EF residuals: at most 0.00052 of |Psi_2| ; the truncation allowance exceeds the residual by a factor >= 8.08 in all 30 cases
   section 4: OK
[  451.2s]
====================================================================================================
4b. explicit formula integrated against nu_T (identity behind (6.1), Proposition 6.1) at T' = 2^20, and the inequalities of its proof
   J(T') by Gauss-Legendre 1.2573244943e+14, by tanh-sinh 1.2573244943e+14 (relative difference 0.0e+00)
   chi_-3 (mod 3, real, odd)
        S_Lambda/T^2: direct -1.717981+0.000000i ; from zeros -1.716938-0.000000i ; |difference| 1.04e-03 (allowed by truncation at |gamma|<=80: 3.53e-02)
        zero part |ZP|/T^2 = 0.59598 <= 2 Z_3 J/T^2 = 1.58403 ; lower-order part 1.12096 <= 5.24353 ; trivial zeros |sum U|/T^2 = 0.95574 <= V_a/T^2 = 3.49425   OK
   chi_-4 (mod 4, real, odd)
        S_Lambda/T^2: direct -0.215550+0.000000i ; from zeros -0.216875+0.000000i ; |difference| 1.32e-03 (allowed by truncation at |gamma|<=80: 3.78e-02)
        zero part |ZP|/T^2 = 0.45536 <= 2 Z_3 J/T^2 = 2.93586 ; lower-order part 0.67224 <= 5.37581 ; trivial zeros |sum U|/T^2 = 0.95574 <= V_a/T^2 = 3.49425   OK
   chi_5  (mod 5, real, even)
        S_Lambda/T^2: direct -4.934616+0.000000i ; from zeros -4.932536+0.000000i ; |difference| 2.08e-03 (allowed by truncation at |gamma|<=80: 3.97e-02)
        zero part |ZP|/T^2 = 1.10196 <= 2 Z_3 J/T^2 = 2.65842 ; lower-order part 3.83057 <= 8.00352 ; trivial zeros |sum U|/T^2 = 3.42956 <= V_a/T^2 = 5.41776   OK
   chi_8  (mod 8, real, even)
        S_Lambda/T^2: direct -4.374118+0.000000i ; from zeros -4.374103+0.000000i ; |difference| 1.56e-05 (allowed by truncation at |gamma|<=80: 4.37e-02)
        zero part |ZP|/T^2 = 1.26679 <= 2 Z_3 J/T^2 = 5.46454 ; lower-order part 3.10732 <= 8.35773 ; trivial zeros |sum U|/T^2 = 3.42956 <= V_a/T^2 = 5.41776   OK
   chi mod 5 with chi(2)=i (complex, odd)
        S_Lambda/T^2: direct 0.306917+0.209803i ; from zeros 0.306140+0.209762i ; |difference| 7.79e-04 (allowed by truncation at |gamma|<=80: 3.97e-02)
        zero part |ZP|/T^2 = 0.65992 <= 2 Z_3 J/T^2 = 4.91545 ; lower-order part 0.48867 <= 5.82733 ; trivial zeros |sum U|/T^2 = 0.95574 <= V_a/T^2 = 3.49425   OK
   chi mod 7 with chi(3)=e(1/3) (complex, even)
        S_Lambda/T^2: direct -5.549672-0.410933i ; from zeros -5.548304-0.411885i ; |difference| 1.67e-03 (allowed by truncation at |gamma|<=80: 4.26e-02)
        zero part |ZP|/T^2 = 2.23485 <= 2 Z_3 J/T^2 = 4.95803 ; lower-order part 3.32933 <= 8.34799 ; trivial zeros |sum U|/T^2 = 3.42956 <= V_a/T^2 = 5.41776   OK
   section 4b: OK
[  459.7s]
====================================================================================================
5. SANITY EXPERIMENT: true b(chi) for all nonprincipal characters modulo q' at scaled-down T'
   self-test of the character-group code (conductor, parity, FFT convention; brute force for q=3..64): OK
   T'=2^16: J/T^2=48.1963, PP/T^2=22.5236, D_low0/T^2=5909.01 ; closed forms: J*/T^2=91.2283, PP*/T^2=69.1935   [  460.4s]
   all q' in [3,1000]: T'=2^16, 998 moduli, 303192 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.1866 at q'=55, conductor 5, parity a=0: b=7.942770e-03, delta=4.257510e-02
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.1689 at q'=677: max b=2.630347e-02, delta=1.556938e-01
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.0971
        largest ratios: 0.187 (q'=880,f=5,a=0); 0.187 (q'=605,f=5,a=0); 0.187 (q'=550,f=5,a=0); 0.187 (q'=440,f=5,a=0); 0.187 (q'=275,f=5,a=0)
   special and large q': T'=2^16, 14 moduli, 1319556 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.1934 at q'=1000003, conductor 1000003, parity a=0: b=4.786556e-02, delta=2.475158e-01
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.1805 at q'=1000003: max b=4.846875e-02, delta=2.685471e-01
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1113
        largest ratios: 0.193 (q'=1000003,f=1000003,a=0); 0.186 (q'=131071,f=131071,a=0); 0.179 (q'=3125,f=5,a=0); 0.177 (q'=1009,f=1009,a=1); 0.173 (q'=65537,f=65537,a=1)
        time for this T': 2.8s
   T'=2^20: J/T^2=114.3530, PP/T^2=61.6087, D_low0/T^2=75638.55 ; closed forms: J*/T^2=200.7598, PP*/T^2=187.2786   [  464.2s]
   all q' in [3,3000]: T'=2^20, 2998 moduli, 2733188 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.2809 at q'=2201, conductor 2201, parity a=1: b=7.879334e-03, delta=2.805450e-02
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.2781 at q'=2201: max b=7.879334e-03, delta=2.833499e-02
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1573
        largest ratios: 0.281 (q'=2201,f=2201,a=1); 0.279 (q'=586,f=293,a=0); 0.279 (q'=293,f=293,a=0); 0.279 (q'=1172,f=293,a=0); 0.279 (q'=2344,f=293,a=0)
   special and large q': T'=2^20, 16 moduli, 2907994 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.2783 at q'=1048583, conductor 1048583, parity a=1: b=1.172469e-02, delta=4.212930e-02
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.2747 at q'=1048583: max b=1.172469e-02, delta=4.268613e-02
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1595
        largest ratios: 0.278 (q'=1048583,f=1048583,a=1); 0.276 (q'=1000003,f=1000003,a=1); 0.270 (q'=131071,f=131071,a=0); 0.265 (q'=65537,f=65537,a=0); 0.263 (q'=15625,f=5,a=0)
        time for this T': 16.0s
   T'=2^22: J/T^2=190.1630, PP/T^2=105.2297, D_low0/T^2=275049.88 ; closed forms: J*/T^2=313.1318, PP*/T^2=312.4805   [  482.4s]
   all q' in [3,1200]: T'=2^22, 1198 moduli, 436586 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3128 at q'=763, conductor 763, parity a=1: b=3.456379e-03, delta=1.105130e-02
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3109 at q'=763: max b=3.456379e-03, delta=1.111789e-02
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1797
        largest ratios: 0.313 (q'=763,f=763,a=1); 0.310 (q'=1184,f=148,a=1); 0.310 (q'=592,f=148,a=1); 0.310 (q'=296,f=148,a=1); 0.310 (q'=148,f=148,a=1)
   special and large q': T'=2^22, 12 moduli, 5371328 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3306 at q'=4194319, conductor 4194319, parity a=1: b=6.509036e-03, delta=1.968959e-02
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3278 at q'=4194319: max b=6.509036e-03, delta=1.985489e-02
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1971
        largest ratios: 0.331 (q'=4194319,f=4194319,a=1); 0.320 (q'=1000003,f=1000003,a=0); 0.298 (q'=65537,f=65537,a=1); 0.282 (q'=3125,f=5,a=0); 0.280 (q'=510510,f=85085,a=1)
        time for this T': 15.9s
   T'=2^24: J/T^2=327.6123, PP/T^2=182.8437, D_low0/T^2=1008516.75 ; closed forms: J*/T^2=502.8836, PP*/T^2=527.4384   [  500.7s]
   all q' in [3,200]: T'=2^24, 198 moduli, 12032 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3167 at q'=55, conductor 5, parity a=0: b=4.466612e-04, delta=1.410354e-03
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3124 at q'=157: max b=1.314665e-03, delta=4.207637e-03
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1858
        largest ratios: 0.317 (q'=110,f=5,a=0); 0.317 (q'=55,f=5,a=0); 0.317 (q'=190,f=5,a=0); 0.317 (q'=95,f=5,a=0); 0.317 (q'=145,f=5,a=0)
   special and large q': T'=2^24, 6 moduli, 1074828 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3436 at q'=1000003, conductor 1000003, parity a=0: b=2.735529e-03, delta=7.961649e-03
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3417 at q'=1000003: max b=2.880204e-03, delta=8.429612e-03
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.2146
        largest ratios: 0.344 (q'=1000003,f=1000003,a=0); 0.338 (q'=65537,f=65537,a=1); 0.312 (q'=2310,f=5,a=0); 0.309 (q'=30030,f=5,a=0); 0.284 (q'=4096,f=4096,a=1)
        time for this T': 15.7s
   T'=2^26: J/T^2=579.0329, PP/T^2=323.2343, D_low0/T^2=3723754.65 ; closed forms: J*/T^2=829.1791, PP*/T^2=901.4124   [  516.6s]
   all q' in [3,60]: T'=2^26, 58 moduli, 1042 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3188 at q'=55, conductor 5, parity a=0: b=2.108947e-04, delta=6.616231e-04
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3126 at q'=43: max b=5.142762e-04, delta=1.645222e-03
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.1913
        largest ratios: 0.319 (q'=55,f=5,a=0); 0.318 (q'=20,f=5,a=0); 0.318 (q'=40,f=5,a=0); 0.318 (q'=50,f=5,a=0); 0.318 (q'=25,f=5,a=0)
   special and large q': T'=2^26, 4 moduli, 5260860 nonprincipal characters
        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = 0.3897 at q'=4194319, conductor 4194319, parity a=1: b=1.643693e-03, delta=4.217631e-03
        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = 0.3886 at q'=4194319: max b=1.643693e-03, delta=4.229813e-03
        max true/bound (closed forms J*, PP* instead of J, PP)                        = 0.2589
        largest ratios: 0.390 (q'=4194319,f=4194319,a=1); 0.376 (q'=1000003,f=1000003,a=1); 0.349 (q'=65537,f=65537,a=0); 0.307 (q'=1009,f=1009,a=1)
        time for this T': 19.2s
   summary (maximal ratio true/bound):
       T' moduli                    #moduli  #characters      Lemma B      Cor. B1 closed forms
     2^16 all q' in [3,1000]            998       303192       0.1866       0.1689       0.0971
     2^16 special and large q'           14      1319556       0.1934       0.1805       0.1113
     2^20 all q' in [3,3000]           2998      2733188       0.2809       0.2781       0.1573
     2^20 special and large q'           16      2907994       0.2783       0.2747       0.1595
     2^22 all q' in [3,1200]           1198       436586       0.3128       0.3109       0.1797
     2^22 special and large q'           12      5371328       0.3306       0.3278       0.1971
     2^24 all q' in [3,200]             198        12032       0.3167       0.3124       0.1858
     2^24 special and large q'            6      1074828       0.3436       0.3417       0.2146
     2^26 all q' in [3,60]               58         1042       0.3188       0.3126       0.1913
     2^26 special and large q'            4      5260860       0.3897       0.3886       0.2589
   total number of (T', q', chi) tested: 19420606
   LARGEST RATIO true/bound over the whole experiment: 0.3897 at T'=2^26, (q', conductor, parity, b, delta) = (4194319, 4194319, 1, 0.0016436927237702098, 0.004217631070109175)
   section 5: OK (ratio never exceeds 1)
[  529.6s]
====================================================================================================
SUMMARY: kernel: OK, T64: OK, aux: OK, EF: OK, EF-integrated: OK, sanity: OK
exit code 0
```

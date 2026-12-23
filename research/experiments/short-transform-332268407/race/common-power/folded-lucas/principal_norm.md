# Conductors and generators for a cyclotomic prime search

For a prime \(N<10^{100001000}\) coprime to \(m\), an algebraic integer of absolute norm \(N\) in \(\mathbf Q(\zeta_m)\) requires

\[
                 m\le 17\,092\,950\,879<2^{34}.
\]

This covers **all integral generators**, with arbitrary coefficients and degree. The earlier [linear-generator bound](proth_eta_linear_norm.md) also treats the least common multiple of many conductors. The bound here treats one conductor at a time.

The motivation is to reuse the verified prime \(P=2^{136279841}-1\). In the target interval \(P^2<N<P^3\). Every prime power exactly dividing a cyclotomic norm coprime to \(P\) is one modulo \(P\), because the residue degrees are orders modulo \(P\). Two coprime factors could then be recovered by a single quadratic discriminant as in the linear-generator argument. The bound rules out producing a prime this way as a principal norm. The maximal real subfield permits signs \(\pm1\) instead. A separate argument below excludes real generators of degree through \(2^{11350000}\) in a single primitive trace. [Verified Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)

## Full field

Write \(d=\varphi(m)\), \(K=\mathbf Q(\zeta_m)\) and let \(\alpha\) have absolute norm \(N\). Take \(m>2\), since the two smaller cases satisfy the bound immediately. The ideal \((\alpha)\) is prime, unramified and of residue degree one. Its decomposition group is trivial, so conjugation takes it to a distinct ideal.

For any prime \(\ell\ge5\) coprime to \(m\), let \(\sigma(\zeta_m)=\zeta_m^\ell\). Form

\[
 Z=\alpha^\ell\sigma(\bar\alpha)-\bar\alpha^\ell\sigma(\alpha).
\]

In \(\mathbf Z[\zeta_m]\) the congruence \(\alpha^\ell\equiv\sigma(\alpha)\pmod\ell\) gives \(Z\in\ell\mathcal O_K\). If \(Z=0\), the quotient \(u=\alpha/\bar\alpha\) satisfies \(u^\ell=\sigma(u)\). Iterating to the order of \(\sigma\) makes \(u\) a root of unity, contradicting the distinct ideals. Each embedding bounds the difference by twice the magnitude of either term. Multiplication gives

\[
             \ell^d\le |\operatorname{Norm} Z|\le 2^d N^{\ell+1}.
\]

Let \(B=332200000\), so \(N<2^B\). Choose the least available prime \(\ell\ge5\). For \(\ell\ge37\), the inequality requires \(d<(\ell+1)B/4\). But every prime \(5\le q<\ell\) divides \(m\), forcing \(d\ge\prod_{5\le q<\ell}(q-1)\). At 37 the product is 15,328,051,200. At each next prime the product grows by at least 36 while the upper bound less than doubles by Bertrand's postulate.

For \(5\le\ell\le31\), let \(j=\lfloor\log_2(\ell^{48})\rfloor-48\). The integer comparisons \(dj<48(\ell+1)B\) give \(d\le2699784126\) for every choice. Eleven distinct primes would force \(d\ge30656102400\). Thus \(m/d\) is bounded by the product of \(q/(q-1)\) over the ten smallest primes, giving the claimed result.

## A consequence for the grouped Proth test

Use the [single-base ideal construction](proth_divisor_norm.md) in \(K=\mathbf Q(\zeta_{2^m})\), \(m=332192816\). A prime hit \(n_j\) gives a degree-one ideal \(\mathfrak p_j\) by substituting a primitive \(2^m\)-th root modulo \(n_j\). Its conjugate uses the inverse root and is distinct. Different hits lie over different rational primes.

For any nonempty set of hits, the class of their product ideal has order **greater than \(2^{332192757}\)**. In fact, even allowing negative exponents and an arbitrary conjugation-invariant fractional ideal \(\mathfrak a\), a principal relation

\[
              (\alpha)=\mathfrak a\prod_j\mathfrak p_j^{e_j}
\]

with some \(e_j\ne0\) requires \(H=\max_j |e_j|>2^{332192757}\). This includes arbitrary powers of the unique prime over 2.

Indeed \(u=\alpha/\bar\alpha\) has modulus one at every embedding. Its ideal is nontrivial and its denominator ideal \(\mathfrak b\) has norm \(V=\prod_j n_j^{|e_j|}\). Use \(\ell=7\), a unit at every hit. Then \(u^7-\sigma(u)\ne0\) by the finite-order argument. It vanishes modulo 7 in the localization away from denominators since Frobenius acts by \(\sigma\). Its denominator divides \(\mathfrak b^7\sigma(\mathfrak b)\), so

\[
    7^d\le |\operatorname{Norm}(u^7-\sigma(u))|V^8
              \le 2^d V^8,\qquad d=2^{m-1}.
\]

The archived pool has \(\log_2\prod_j n_j<(m+3225)2^{26}<2^{55}\). Consequently \(2^{m-1}<8H\,2^{55}\). This closes the dense principal-generator route to that product. A computation on nonprincipal ideals remains possible in principle.

## Real subfield at the record prime

Let \(s=136279841\), \(P=2^s-1\), and let \(z\) be any primitive \(P\)-th root of unity. Consider

\[
 \beta=g(z+z^{-1}),\qquad g\in\mathbf Z[X],\quad
 0\le\deg g\le2^{11350000}.
\]

The absolute norm in \(\mathbf Q(z+z^{-1})\) cannot be a prime below \(2^B\) coprime to \(P\). This applies also after multiplication by any real unit. Arbitrary exponents spread across the full field, rational functions with nonunit denominators and nonprincipal ideals are outside this degree argument.

Put \(k=\deg g\), \(F(X)=X^k g(X+X^{-1})\). Its degree is at most \(2^{11350001}<P-1\), and

\[
 |\operatorname{Res}(\Phi_P,F)|=|\operatorname{Norm}_{K^+/\mathbf Q}\beta|^2,
 \qquad K^+=\mathbf Q(z+z^{-1}).
\]

An integer content of magnitude at least two already gives a resultant at least \(2^{P-1}\). A monomial contributes one. A cyclotomic factor \(\Phi_t\) contributes \(P\) for \(t=1\) and one otherwise. Indeed \(P\nmid t\) by degree, and for \(t>1\) raising primitive \(t\)-th roots to \(P\) permutes them in the product of \((w^P-1)/(w-1)\).

It remains to bound any primitive, noncyclotomic irreducible factor \(f\ne\pm X\) of degree \(n\). Write

\[
 f(X)=a\prod_{i=1}^n(X-\alpha_i),\qquad
 \mu=\log |a|+\sum_i\log\max(1,|\alpha_i|),
\]

using natural logarithms. The next two estimates give a lower bound uniform in all coefficients.

### An elementary Mahler measure estimate

We have \(\mu>1/(40n^2)\). This follows immediately if \(|a|\ge2\). Otherwise make \(f\) monic and take a prime \(4n^2<q<8n^2\) by Bertrand's postulate. The \(2n\) numbers \(\alpha_i,\alpha_i^q\) are distinct. An equality \(\alpha_i^q=\alpha_j\) would make \(\alpha_i\) torsion by iterating a Galois automorphism. Equality between powers of distinct roots would place a primitive \(q\)-th root in a compositum of degree at most \(n^2<q-1\).

The absolute Vandermonde determinant of these \(2n\) numbers is at least \(q^n\). Each of the two blocks has squared determinant a nonzero integer discriminant. Their cross product is the absolute norm of \(f(\alpha_1^q)\), divisible by \(q^n\) since \(f(\alpha_1^q)\equiv f(\alpha_1)^q=0\bmod q\). Hadamard's inequality on the rows bounds the determinant above by

\[
          (2n)^n \exp((2n-1)(q+1)\mu).
\]

Hence \(\mu\ge n\log(q/(2n))/((2n-1)(q+1))>\log(2)/(18n^2)>1/(40n^2)\).

### Distances from the \(P\)-th roots

For each root use \(w=\alpha_i\) when \(|\alpha_i|\le1\) and \(w=1/\alpha_i\) otherwise. The maximum coefficient of its primitive minimal polynomial is at most \(2^n e^\mu\), by expanding \(f\) or its reciprocal. Choose \(j\) nearest to \(P\arg(w)/(2\pi)\). For principal logarithms,

\[
 \Lambda=P\log w-2j\log(-1),\qquad
 |\operatorname{Im}\Lambda|\le\pi,\quad \operatorname{Re}\Lambda\le0.
\]

This linear form is nonzero since \(w\) is not torsion. Apply the two-logarithm Baker–Wüstholz bound with degree \(n\), height bounds \(\exp(\mu+n),e\) and coefficient bound \(2P\). It gives
\(\log|\Lambda|>-(32n)^8(\mu+n)\log(2P)\).
[Ouaknine and Worrell, Appendix A, Theorem 7](https://arxiv.org/pdf/1309.1550v3#page=16)

For \(\Lambda=-x+iy\), \(x\ge0\), the identity
\(|1-e^\Lambda|^2=(1-e^{-x})^2+4e^{-x}\sin^2(y/2)\)
gives \(|1-e^\Lambda|\ge\min(1,|\Lambda|)/4\). For \(x\ge1\) use the first term. For \(0\le x\le1\) use \(1-e^{-x}\ge x/2\) and \(|\sin(y/2)|\ge |y|/\pi\).

In the resultant, bound \(|\alpha_i-1|\le2\max(1,|\alpha_i|)\) and extract \(\max(1,|\alpha_i|)^P\) from each numerator. This gives

\[
\begin{aligned}
\log|\operatorname{Res}(\Phi_P,f)|
 &>(P-1)\mu-3n-2^{40}n^9(\mu+n)\log(2P)\\
 &>\big(P-1-2^{47}n^{12}\log(2P)\big)\mu .
\end{aligned}
\]

The last step uses \(1<40n^2\mu\). For \(n\le2^{11350001}\), the subtracted term is below \(2^{136200087}<2^{s-3}\). Thus the logarithm of the resultant exceeds \(2^{s-1}/(40n^2)>2^{113579832}\), well above \(2B\). All other factors have nonzero integer resultants. This proves the exclusion.

## Offline replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B principal_norm.py
~~~

The [replay](principal_norm.py) checks the numerical exponents using small integers. It verified 414 nonzero Frobenius differences, including 306 unramified prime inputs, and 497 zero differences. It checked 35 Proth substitutions, six distinct conjugate pairs, three Vandermonde identities and 350 real norms by two resultant formulas, including 132 unramified prime examples.

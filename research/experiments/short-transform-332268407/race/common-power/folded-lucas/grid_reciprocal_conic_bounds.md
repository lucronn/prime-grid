# Counting surviving coordinates in a quadratic grid

For every progression and every subset of the odd wheel factors described
below, testing all local square conditions leaves **more than
\(2^{157248091}\) positions**. The relative error in multiplying the
individual densities is below \(2^{-21000000}\). This counts the positions
that admit a second coordinate modulo the wheel. The second coordinate
may still miss its required interval. An algorithm enumerating each
surviving first coordinate has to account for this list size.
[Numerical replay](grid_reciprocal_conic_bounds.py)

## Uniform count

Use the [flat progression](grid_reciprocal_flat.md) with
\(N=332192810,\ X=2^N,\ W=\prod_{p\le y}p\), and q a product of
216,697 distinct 512-bit primes. Put \(P=qW/2\). Here
\(y\le153530000,\ X\le 2P<2^{28}X\).
Choose any \(D\mid P\), write \(r=\omega(D)\), and take
\[
 x_j=x_0+hj,\quad 0\le j<L,\quad (h,D)=1,\qquad
 2^{166096400}\le L\le 2^{166096430}.
\]
The start is arbitrary. For instance, the positive odd integers through
\(\sqrt X/4\) have \(L=2^{166096402}\).

At each \(p\mid D\) choose units \(a,b\) modulo p, independently of
the other primes. Write \(f(x)=a-bx^2\), using CRT for the coefficients.
A unit multiplier of the whole expression can be absorbed in both
coefficients. With \(\chi_p(0)=0\) and \(\chi_p\) the Legendre symbol,
let \(B\) count those j for which every \(f(x_j)\) is a square,
including zero. Then
\[
 C_p=\frac{p-\chi_p(-b)+1+\chi_p(a/b)}2,\qquad
 B=L\prod_{p\mid D}\frac{C_p}{p}\,(1+\varepsilon),
 \qquad |\varepsilon|<2^{-21000000}.
\]
For \(x^2+c z^2=n\) use \(a=n/c,\ b=1/c\) at primes where \(cn\)
is a unit. For \(x^2+p_0 z^2=4Kn\) use \(a=4Kn/p_0,\ b=1/p_0\)
away from \(p_0Kn\). Exceptional factors may be handled by first
restricting x to progressions and applying the bound to the remaining
factors, subject to the length and stride conditions.

The formula for \(C_p\) follows by summing
\((1+\chi_p(f)+[p\mid f])/2\).
The character sums to \(-\chi_p(-b)\) because
\(\sum_x\chi_p(x^2-u)=-1\) for \(u\ne0\), by counting the
factorizations \((x-z)(x+z)=u\). The zero term counts
\(1+\chi_p(a/b)\) roots. Set \(F=8850000\). The exact prime count gives
\(r\le8631583-1+216697=8848279<F\). Since \(2C_p\ge p-1\), the
unnormalized main term satisfies
\[
 M=2^r L\prod_{p\mid D}C_p/p\ \ge L\prod_{p\mid D}(1-1/p)>L2^{-29}.
\]
Indeed the primes through y cost at most the factor y by comparison
with all integers from 2 to y. The larger factors cost less than two.

## Expansion and complete sums

Expand \(2^r B\) using the three local terms. Let m collect the zero
conditions and d the character terms, so \(md\mid D\). Each of at most
\(2^{\omega(m)}\) roots modulo m gives a progression in j whose length
H differs from \(L/m\) by at most one. Along this progression let
\(Q(u)=f(x_0+h(j_0+mu))\) and \(S=\sum_{0\le u<H}\chi_d(Q(u))\),
where \(\chi_d\) is the product character. The two geometric roots
of Q are simple at each prime of d. Its character has period mean
\(\mu_d=\prod_{p\mid d}(-\chi_p(-b)/p)\) with \(\mu_1=1\).
The contributions \((L/m)\mu_d\) summed over all terms and roots
give M exactly.

For each p of d, complete additive twists of \(\chi_p(Q(u))\) have
absolute value at most \(4\sqrt p\). The same bound holds for
\(\chi_p(Q(u)Q(u+v))\) when \(p\nmid v\). Indeed a nonzero translation
cannot preserve the unordered pair of roots, since it changes their
sum by \(-2v\). There can be one shared root. Removing the resulting
square factor costs at most one summand.

For detail, the squarefree part R has degree \(e=2\) or 4. On the
smooth projective curve \(z^2=R(u)\) the genus is \((e-2)/2\), and
u has two simple geometric poles above infinity. At zero frequency
Hasse–Weil bounds the character sum by \((e-2)\sqrt p+1\).
At nonzero frequency the twisted sum equals the additive sum on the
affine curve, since the additive sum over the full u-line vanishes.
The additive Weil bound on curves gives
\((2g-2+2(1+1))\sqrt p=e\sqrt p\), with the simple poles ruling
out an Artin–Schreier phase. Only \(e=2\) can incur the extra summand.
When \(p\mid v\) use the trivial bound p.

CRT multiplies the local bounds. For an interval of length at most the
modulus t, completion costs at most \(2+\log t<2^{28}\), where logs
are natural. The normalized Fourier coefficients of the interval are
at most 1 at zero and \(1/(2|j|)\) at each centered nonzero frequency
j, by the geometric sum. For longer intervals subtract the period mean
and complete only the remainder.

Thus if \(d<L\) the discrepancy from \(H\mu_d\) is at most
\(2^{28}4^{\omega(d)}\sqrt L\). The adjustment to \((L/m)\mu_d\)
costs at most one. If \(m>L\), directly bound the discrepancy by two.

## Long moduli

For \(d\ge L,\ m\le L\) write \(k=\omega(d)\),
\(c=2^{2/3}\). Choose \(d=st\) with
\[
 U=\max(L,d^{2/3}2^{-4k/3}),\qquad U\le t<2^{512}U.
\]
Multiplying factors until reaching U suffices. In particular
\(H\le L\le t\) and \(s\le d^{1/3}c^{2k}\). Also
\(|(L/m)\mu_d|\le1\).

Group S by residue modulo s and apply Cauchy–Schwarz, using
\(|\chi_s|\le1\). Expansion inside each class yields
\[
 |S|^2\le s\left(H+2\sum_{1\le j<H/s}
 \left|\sum_{0\le u<H-js}\chi_t(Q(u)Q(u+js))\right|\right).
\]
Each inner sum costs at most
\(2^{28}4^k\sqrt{t}\sqrt{(j,t)}\), since \((s,t)=1\).
Writing \(p_i\ge i\) for the ordered prime factors and expanding in
divisors gives
\[
 \sum_{1\le j<H/s}\sqrt{(j,t)}
 \le\frac Hs\prod_{p\mid t}\left(1+\frac{\sqrt p-1}{p}\right)
 \le\frac Hs\exp(2\sqrt F)<\frac Hs2^{9000}.
\]
Consequently \(|S|^2\le H(s+2^{9029}4^k\sqrt t)\).
Use \(\sqrt t<2^{256}(\sqrt L+d^{1/3}2^{-2k/3})\) to get
\[
 |S|\le 2^{5000}\sqrt{2L/m}\left(c^k d^{1/6}+2^k L^{1/4}\right).
\]
Here \(H\le2L/m\). The choice of t balances the diagonal term s
against the twisted complete sums while retaining room for the interval.

## Adding all errors

Rounding and the short progressions with \(m>L\) together cost at
most \(2\cdot4^F\), since each prime has weight 1 when unused, at
most 2 in m and 1 in d. The completion error for \(d<L\) costs at
most \(2^{28}\sqrt L\,7^F\) by replacing the last weight by 4.
The two remaining terms cost at most
\[
 2^{5000}\sqrt{2L}
 \left(D^{1/6}E_1+L^{1/4}E_2\right),
\quad
 E_1=\prod_{p\mid D}(c+p^{-1/6}+2p^{-2/3}),\qquad
 E_2=\prod_{p\mid D}(3+2p^{-1/2}).
\]
Indeed the m weight is \(2/\sqrt p\), and the d weights are
\(c p^{1/6}\) and 2, respectively. Bounding
\(\sum_{i\le F}i^{-\alpha}\le F^{1-\alpha}/(1-\alpha)\)
for \(0<\alpha<1\) gives
\[
 \log E_1\le F\log c+\frac{6F^{5/6}/5+6F^{1/3}}c,\qquad
 \log E_2\le F\log3+4\sqrt F/3 .
\]
Using \(D<2^{N+27}\) and both length endpoints gives the following
rounded-down lower bounds for the log base two of M divided by each
error allowance.

| Term | Bits |
|---|---:|
| Rounding and short progressions | 148,396,370 |
| Completion | 58,203,036 |
| Shifted sum with \(E_1\) | 21,105,452 |
| Shifted sum with \(E_2\) | 27,486,407 |

Summing proves the relative error claim. In particular
\(B>L2^{-r-30}\), which gives the stated count.
The replay uses interval arithmetic for the exponents. It also checks
the expansion on 5,340 scaled labels, 2,266 local shifts including
118 one-root intersections, and a Cauchy expansion with shifts divisible
by individual factors of the correlation modulus.

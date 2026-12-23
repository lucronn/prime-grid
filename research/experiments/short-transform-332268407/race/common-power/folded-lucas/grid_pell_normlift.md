# How many matching digits certify a prime?

The [Pell grid](grid_pell_six.md) admits an exact test using a real cyclotomic norm. I inverted a low-bit version across all **33,554,432** positions. Two degree-19 polynomials produced the matching exponents. A forward check recovered every input, including **25,196,912 proven composites**. Preparing the polynomials took 0.094 CPU seconds. Applying both directions and hashing the resulting words took 1.071 CPU seconds. [Replay](grid_pell_normlift.py)

The replay matches 110,730,942 bits, including 71 bits above the shared power of two. The argument below guarantees matches through **221,461,721 bits** for every label. Up to 121,803,871 bits we can even force a match while proving the full norm too large. For exact equality the search over exponents in this formula reduces to at most **207,055,339,859,548 possibilities per target**. This counts possible locations, with no efficient proof yet that any contains a hit.

## The trial screen

The [viewer](<../../../../../../Explore Prime Grid.html>) supplied 295,947 primes through \(2^{22}\). The prime pixels agreed with a byte sieve. The six residue classes at represented primes exactly reproduced the [mask checked by independent sextic roots](grid_pell_collective.md). The new cutoff removed **834,189** of the previous 9,191,709 survivors, a 9.08% reduction in remaining tests. It left **8,357,520** candidates of 100,000,001 digits.

Using the same Bateman–Horn model, divide the multiplier by
\(\log(10^{100000001})\prod_p(1-6/p)\), taking represented primes through the new cutoff. Using 6.76698265 and 6.76702005 for the multiplier gives 5,875,393 to 5,875,425 independent trials for 50%, about **5.37 seconds per candidate** over one year. The model puts the chance for the whole fixed grid near 62.69% at either cutoff. The spread in the trial counts reflects rounding the multiplier. The actual prime count in this fixed set remains unknown.

Two related checks cover [adaptive spot and strip selections on random translations](grid_pell_condition.md) and [reciprocity for the six oriented roots](grid_pell_orientation.md). The 110,663 T4-year estimate uses a different prime family and GPU benchmark.

## What exact equality would prove

Write
\[
 m=110730871,\quad R=2^m,\quad L=R/2,\quad u=10^9+1+10i,\quad
 h=11u^2,\quad r=8h,\quad C=r^3/4,\quad N=1-Rr+R^3 C.
\]
Here \(0\le i<2^{25}\). The exponent m in this note is three below the exponent in the [original criterion](grid_pell_six.md). Let \(\zeta\) be a primitive R-th root of unity and write \(T_j=\zeta^j+\zeta^{-j},\ K=\mathbf Q(T_1)\). The real cyclotomic extension is cyclic of degree \(R/4\).

**N is prime if and only if it is the norm of a nonzero element of K**, allowing rational denominators. Indeed a prime N splits completely because \(N=1\bmod R\). It is then a local norm at N and at infinity, and a unit norm at every other odd prime by unramifiedness. Reciprocity gives the local norm at two. The cyclic Hasse norm theorem gives the global norm.

Conversely \(N=3\bmod5\) is nonsquare, so some odd prime q occurs with odd valuation. The residue degree of q in K divides that valuation even for fractional ideals. This degree is the order of q modulo R up to sign, a power of two. Hence \(q=\pm1\bmod R\). A split with a proper divisor of the positive sign is impossible by the [order exclusion](grid_pell_jump.md) since \(12r^6<R\).

For the negative sign write \(N=(RA-1)(RB-1)\) with \(1\le A\le B\). Then
\[
 A+B=r+Rv,\qquad AB=RC+v .
\]
We have \(v\ge0\), and \(v=0\) would force \(AB\le r^2/4<RC\). Since \(B\ge Rv/2\), one gets \(A\le2C/v+2/R,\ v\le 2C/(1-2/R)\). Thus both A and v are below \(r^3\). The relation
\[
 R(Av-C)=A^2-rA+v
\]
has right side of magnitude below R. Its vanishing requires \(A^2(r-A)=r^3/4\), yet the maximum for positive A is \(4r^3/27\). This proves the converse. The proof also works for absolute norms.

## A two-frequency search

Restrict to
\[
  U=1+T_1,\qquad
  Z_d(j)=\operatorname{Norm}_{K/\mathbf Q}(1+16dT_j/U),\qquad
  d\in\{3,11\},\quad 1<j<L/2 .
\]
The norm of U is \(-1\) by evaluating the monic trace polynomial \(2\cos((R/4)\arccos(X/2))\) at \(X=-1\). Thus \(Z_d(j)\) is minus the signed norm of \(1+T_1+16dT_j\), and is one modulo 16. An absolute match therefore has sign \(Z_d(j)=N\). The equivalence above allows all rational elements. This restricted family supplies a sufficient test only. A [separate calculation with even coefficients](grid_norm_twopair.md) treats a different case.

### Exact reduction to short polynomials

For \(8\le P\le m-1\), put \(D=\lfloor(P+1)/3\rfloor\). Using normalized trace \(\langle\cdot\rangle\), the 2-adic logarithm gives
\[
 \frac{Z_d(j)-1}{R}\equiv
 \frac{\log Z_d(j)}{R}\equiv
 \sum_{n=1}^D\frac{(-1)^{n+1}(16d)^n}{4n}
 \left\langle(T_j/U)^n\right\rangle\pmod{2^P}.
\]
Indeed \(T_j/U\) is integral. The normalized trace on the power basis takes \(\zeta^b\) to zero unless \(b=tL\), when it gives \((-1)^t\). For elements of K one may use the average over all odd conjugates in the full field. Thus the normalized moments are integers. The valuation of each term is at least \(4n-2-\nu_2(n)\), which justifies truncation. Since \(Z_d(j)=1\bmod16\), the logarithm gives \(Z_d(j)=1\bmod R\), and its terms beyond the linear one disappear after division by R at this precision.

Expand \(U^{-1}=\zeta(1-\zeta)/(1-\zeta^3)\). For \(0\le k,a\le n\), each term has multiplier \((-1)^a\binom nk\binom na\) and requires the constant term of
\[
 \zeta^E(1-\zeta^3)^{-n},\qquad E=n+a+(n-2k)j ,
\]
with exponents reduced by \(\zeta^L=-1\). Choose the unique integer t giving \(0\le tL-E<3L,\ tL=E\bmod3\). Put \(b=(tL-E)/3\). The constant term equals
\[
 \frac{(-1)^t}{2^n}\sum_{v=0}^{n-1}\sum_{z=0}^v
 (-1)^{v+z}\binom nz\binom{b+(v-z)L+n-1}{n-1}.
\]
Indeed \((1-\zeta^3)^{-1}=\tfrac12\sum_{\ell=0}^{L-1}\zeta^{3\ell}\). Extracting the coefficient at \(b+vL\) from the nth power of the finite sum gives the formula.

Set L to zero inside the binomial polynomial, including in b. The discarded part has valuation at least \(m-1-n-\nu_2((n-1)!)\) including the outer denominator. The log multiplier raises this to at least \(m+3n-3-\nu_2(n!)\ge m\). The remaining signed weights sum to \(2^{n-1}\) by alternating the inner tails. Thus the replacement inside the log sum is
\[
                  \frac{(-1)^t}{2}\binom{-E/3+n-1}{n-1}.
\]
With \(j=3x+s,\ 0\le s\le2\), the sign is constant wherever \(\lceil E/L\rceil\) is fixed, since \(L=1\bmod3\). This gives a polynomial in x. The contribution of order n has coefficient valuations at least \(4n-3-\nu_2(n!)\), hence at least eight from \(n=3\) onward.

### Inverting the first interval

For \(2D<j,\ D(j+2)<L\), the sign decisions use only the sign of \(n-2k\) and E modulo three. For \(j=3x\), the first two moments in the reduced formula equal \(-2\) and \(4/3-4x\). Thus
\[
 \frac{Z_d(3x)-1}{R}\equiv
 -8d+128d^2(x-1/3)+256F_d(x)\pmod{2^P},
\]
where \(F_d\) has 2-adically integral coefficients. Take \(d=h\bmod16\), either 3 or 11. Matching N is now the equation
\[
 d^2(x-1/3)+2F_d(x)=(d-h)/16\bmod 2^{P-7}.
\]
The difference between outputs at x and y is \(x-y\) times an odd 2-adic integer. This gives a bijection at every binary precision. Lift one bit at a time or use Newton iteration.

For \(P=m-21\) there is room for a full residue system in this interval. Take \(x=D+1+w,\ 0\le w<2^{P-7}\). The inequalities follow from \(3D+1<2^{m+6-P}\) and \(D(3D+2)<2^{P-7}\). Hence every target can match the low \(m+P=221461721\) bits. This is an existence calculation at the stated precision.

The actual screen used \(P=71\) and \(x=2^{64}+w\). Both the forward and inverse polynomials have degree 19 modulo \(2^{64}\). The replay verified both polynomial compositions exactly, then evaluated them with unsigned 64-bit arithmetic on the grid.

| d | Proven composite | Unresolved |
|---:|---:|---:|
|3|12,599,511|4,177,705|
|11|12,597,401|4,179,815|

Examples include \(i=1,\ d=3,\ j=90425700681364147728\) for a composite and \(i=0,\ d=11,\ j=64083278150850165873\) for a survivor. At smaller scales, 48 independent modular norm computations checked the first interval. At \(m=11\) the replay checked all 1,020 pairs of d and j by successive relative norms, including 24 near an interval boundary.

## Why short relations force an oversized norm

This argument eliminates entire bands before the search for exact equality. Suppose there is a nonzero relation
\[
 i+kj=tL,\qquad |i|+|k|\le B,\qquad B=2^\ell,\quad \ell=8500000 .
\]
Here i denotes a relation coefficient. Put \(q=2^{\nu_2(k)},\ r_0=2q,\ Q=R/r_0,\ \xi=\zeta^Q,\ a=k/q,\ b=-i/q\). We have \(k\ne0,\ q\mid i\). Under the automorphism with exponent a, the numerator of the norm becomes \(\zeta^{-A}F(\zeta)\) with
\[
 A=\max(|a|,|b|),\qquad
 F(X)=X^A[1+X^a+X^{-a}+16d(\xi^t X^b+\xi^{-t}X^{-b})].
\]
Neither endpoint cancels. Let \(H=\prod_\sigma F^\sigma\) over the q automorphisms of \(\mathbf Q(\xi)\). It is integral, has degree \(2Aq\le2B\) and coefficient sum in absolute value at most \(355^B\).

At a torsion root \(\omega\), the algebraic integer \(\xi^t\omega^b+\xi^{-t}\omega^{-b}\) has absolute value at most \(3/(16d)\) under every embedding, hence vanishes. Thus \(\omega^a\) is a primitive cube root and \(\xi^t\omega^b\) a primitive fourth root. Such roots are simple by the logarithmic derivative of the Laurent expression, with imaginary parts \(\pm a\sqrt3\pm32db\). If all roots were torsion, degree would force \(A=|a|\) and F proportional to \(X^{2A}+X^A+1\). For nonzero b the middle coefficient fixes the proportionality to one, contradicting the extra terms. For zero b the fourth-root condition would give \(j=L/2\bmod L\), excluded here. Therefore H has a noncyclotomic factor and the [elementary Mahler measure estimate](principal_norm.md#an-elementary-mahler-measure-estimate) gives \(\log M(H)>1/(160B^2)\).

Group the absolute norm by the q embeddings as in the [twisted resultant calculation](grid_norm_twopair.md). Each group evaluates \(F^\sigma\) at the Q roots of \(X^Q=\sigma(\xi)\). For each root \(\beta\) of \(F^\sigma\) extract \(\max(1,|\beta|)^Q\), then put \(w=\beta\) or \(\beta^{-1}\) inside the unit disk. The remaining factor is at least \(|1-w^R|/r_0\) by the geometric sum. Together with the leading coefficients this yields
\[
 \log |Z_d(j)|^2\ge Q\log M(H)+\sum_w\log(|1-w^R|/r_0).
\]
Use natural logs here. The positive term exceeds \(2^{m-3\ell-9}\). Torsion orders divide \(3|a|\) and are multiples of three, so \(|1-w^R|\ge4/(3B)\) there. For other w the primitive minimal polynomial divides H or its reciprocal, and the log of the maximum coefficient is below \(8B\). Applying the two-logarithm Baker–Wüstholz bound to \(R\log w-2v\log(-1)\) with v nearest to \(R\arg(w)/(2\pi)\) costs at most
\[
 (64B)^8(8B)\log(2R)<2^{78}B^9
\]
in log magnitude. Passing to \(|1-w^R|/r_0\) costs at most another \(\log(4r_0)\) when the linear form is small, by the elementary exponential bound in the twisted calculation. The total negative contribution in magnitude is below \(2^{10\ell+82}\), smaller than the positive term by over 230,000 binary exponents. These norms exceed every label in the grid. [Two-logarithm estimate, Appendix A, Theorem 7](https://arxiv.org/pdf/1309.1550v3#page=16)

For \(j<2^{11073000}\) use the unrotated polynomial with \(B=2^{11073000}\). Its leading coefficient is \(16d\), and all embeddings together give at least \((R/2)\log(16d)\) in the positive term. The same loss bound is still smaller. In the first interval at \(P=11073000\) the constructed \(j=3(D+1+w)\) is below this B. Thus a match through **121,803,871 bits** can always coexist with a provably wrong full norm.

## Bounding the remaining exponents

Set \(P=m-1,\ D=\lfloor m/3\rfloor=36910290\). If
\[
                     |qj-tL|\le2D,\qquad 1\le q\le D ,
\]
there is a relation of length at most \(3D\), already excluded. The other positions lie in intervals between consecutive reduced fractions of denominator at most D in \(0<j/L<1/2\), with the boundary neighborhoods removed. In each interval \(\lceil E/L\rceil\) is fixed for every term, since \(|n-2k|\le D\) and \(0<n+a\le2D\).

For the two lowest orders the sign decisions throughout the interior agree with those at the first interval for each residue of j. At \(j=1\bmod3\) the normalized result is \(8d\bmod64\), and at \(j=2\bmod3\) it is zero modulo 64. The required \(-8h\) is 40 modulo 64, excluding both. At \(j=3x\) the two terms force \(d=h\bmod16\). Every higher term remains divisible by 256 coefficientwise. Thus the one admissible d yields at most one x modulo \(2^{P-7}=L/128\) on each interval. Its width in x is at most \(L/(3D)\), since all multiples of \(1/D\) are Farey boundaries.

The number of possible exponents for a fixed target is consequently at most
\[
 \frac12\sum_{q=1}^D\varphi(q)=207055339859548.
\]
The replay evaluates this by grouping equal quotients in \(\sum_{k=1}^D\sum_{q\le D/k}\varphi(q)=D(D+1)/2\). The count is an upper bound. Even one full-precision lift per interval would exceed the affordable search plan.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_normlift.py
~~~

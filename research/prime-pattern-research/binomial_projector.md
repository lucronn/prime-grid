# A binary cutoff on additive orders

## Protocol · 2026-12-16

Try replacing the [integer coefficient](binomial_probe.md)
by an exact Boolean function of divisors in a small
characteristic. In the binary group algebra \(X^N=1\)
put
\[
 F(y)=\prod_{j=0}^{N-1}(1+yX^j),\qquad
 D_r=[y^r]\frac{F(y)}{1+y}\ \cdot\
     [y^r]\frac{1}{(1+y)F(y)} .
\]
The second factor is a formal power series coefficient.
This product asks for two coefficients at the same
index. It extends the central elementary symmetric
slice in [the earlier subset experiment](subset.md).

* For a root of odd order \(d\mid N\), test whether
  \(D_r\) equals the indicator \(d>r\). Put
  \(q=N/d,\ J=\lfloor r/d\rfloor\). Prove the
  claim or find a counterexample using the two
  binomial parities at \(J\). Check the endpoints
  \(r=0,N-1,N\). Express the whole sequence by
  successive differences and identify exactly which
  singularities are lost by cancelling a quotient
  of Gaussian polynomials.
* Compute \([X]D_r\) in terms of squarefree divisors
  by Ramanujan sums. At \(r=\lfloor\sqrt N\rfloor\)
  pair complementary divisors on squarefree inputs.
  Check whether the product of this bit with the
  \(r=N-1\) bit gives exact primality including
  all repeated factors. Compare the threshold alone
  to the [TF28 model](eta.md) and earlier estimates
  of contamination from squares.
* Seek a direct scalar evaluator via the generating
  series in \(r\). Try the constant term of the
  ratio \(F(y)/F(z/y)\) and its reciprocal symmetry.
  Also try a short product representing the projector
  or a trace of the kernel of multiplication by
  \(\prod_{j=1}^r(1+X^j)\). Account for construction,
  extraction and any hidden factorization. Explore
  a shared threshold on the earlier near-square
  family \(N=D^2-Dr+1\) where the cutoff can be
  fixed. Price the complete scalar, proof and replay.
* For all odd \(3\le N<96\), form the binary ring
  products by cyclic shifts and the reciprocal by
  a different rule. Check every index through \(N\)
  and every coefficient against a divisor-based
  implementation. Test the scalar parity at both
  thresholds for all odd \(3\le N<65536\) using a
  divisor sieve and independent primality labels.
  Compare the two methods, uniform and TF997 on
  the previous deduplicated TF64 grid of odd
  \(7\le n\le23,\ k=1\bmod3,\ k\le64\). Charge
  any factor-assisted diagnostic. Include Lucas
  proof and U replay. Report any repeated-factor
  passes. Avoid enumerating any target ring or
  new large sieve.

A cheap numerical evaluation of just the required
scalar would be decisive. A formula requiring the
divisors themselves receives no search credit.

### Additional checks before the run

* Differentiate the reversed series at one. Compare
  with the parity of the count of even units. Test the
  proposed shorter coefficient prefix through
  \(\lfloor\sqrt{N/p_{\min}}\rfloor\) on every small
  composite in the scalar sieve. Compare the full binary
  kernel gcd and its trace to the direct products. Check
  the fixed cutoff on every raw position in
  [the earlier strip](reciprocal.md).
* Apply the [sparse-product argument](primitive.md)
  on TF28 with 2,700,000 terms per factor when every
  prime divisor is at most the square root. On a random
  near-square block seek obstructions on over 94% and
  65% of positions for 1,000 and 10,000 terms per
  factor, respectively, with failure below 0.0001 in
  each case. Use the prime bands with binary log
  endpoints (41,000, 820,000) and (410,000, 1,230,000).
  Use one and two position inclusion-exclusion through
  orders 33 and 21. Compare adaptive expressions with
  a prechosen common product. Test the second moment
  calculation on tiny complete periods. No candidate
  labels enter these bounds.

## An exact cutoff

Assume \(N>1\) is odd. The group algebra is reduced
since the derivative of \(X^N-1\) is coprime to it.
At a root of order \(d\mid N\), write \(q=N/d\),
\(J=\lfloor r/d\rfloor\). The factors of \(F\) repeat
each \(d\)-th root \(q\) times, giving
\(F=(1+y^d)^q\). The two coefficients there are
\[
 \sum_{i=0}^J\binom qi=\binom{q-1}J,\qquad
 \sum_{i=0}^J\binom{q+i-1}i=\binom{q+J}J
 \quad\bmod2.
\]
The first identity is Pascal cancellation and the
second is the hockey-stick sum. By binary binomial
parity, the first bit requires every set bit of \(J\)
in \(q-1\), the second requires none in \(q\).
Since \(q\) is odd, both hold exactly at \(J=0\).
Thus \(D_r\) is the idempotent selecting orders \(d>r\).

For \(0\le r<N\) the two Gaussian product formulas
before specialization are
\[
 X^{r(r+1)/2}\prod_{i=1}^r
 \frac{1+X^{N-i}}{1+X^i},\qquad
 \prod_{i=1}^r\frac{1+X^{N+i}}{1+X^i}.
\]
They follow by taking elementary functions on
\(X,\ldots,X^{N-1}\) and complete homogeneous functions
on \(1,X,\ldots,X^N\). Setting \(X^N=1\) and cancelling
to ones is legal exactly on orders \(d>r\). At every
other root some denominator vanishes and the actual
product of the polynomial values is zero.

Let \(E_d\) indicate order \(d\) inside the length-\(N\)
ring. Then \(D_0=1,\ D_{N-1}=E_N,\ D_N=0\).
The difference \(D_{r-1}+D_r\) is \(E_r\) on divisors
and zero elsewhere. Put \(S(z)=\sum_{r=0}^{N-1}D_r z^r\).
The elementary polynomial is reciprocal in \(y\)
because its total exponent is divisible by \(N\) and
inverting \(X\) permutes the factors. Hence
\[
 \begin{aligned}
 S(z)&=\operatorname{CT}_y
 \frac{F(y)}{(1+y)(1+z/y)F(z/y)}\\
 &= [y^{N-1}]\frac{F(y)}{(1+y)(1+zy)F(zy)},\\
 (1+z)S(z)&=1+\sum_{d\mid N} E_d z^d.
 \end{aligned}
\]
The first expansion takes coefficients in \(z\) first.
At \(z=X^a\) the two \(F\) factors cancel **legally**,
leaving the geometric sum of \(X^{ar}\) for \(0\le r<N\).
It is the sum over multiples of \(\gcd(a,N)\) in the
group, since each occurs an odd number of times.
A nontrivial proper gcd here already detects a composite.

### Two exact scalar reductions

The [Ramanujan calculation](primitive.md) gives
\([X^j]E_d=[\gcd(j,d)=d/\operatorname{rad}(d)]\) by
periodic extension. In particular
\[
 s_r=[X]D_r=\#\{d\mid\operatorname{rad}(N):d>r\}\bmod2.
\]
Thus \(s_{N-1}\) tests squarefreeness. For squarefree
\(N\), complementary divisors pair across \(r=\lfloor
\sqrt N\rfloor\), giving \(s_r=2^{\omega(N)-1}\bmod2\).
**The product of the two bits is exactly primality.**
On a composite with a prime \(P>\sqrt N\), all qualifying
divisors are \(P\) times the squarefree divisors of \(N/P\),
an even number even if there are repeats. But for
\(N=p^2q\) with distinct odd primes and \(q<p^2\),
only \(pq\) qualifies. This includes 45 and 63.

The derivative of the reversed series offers a single
scalar on the TF28 family. In characteristic two
\[
 S'(1)=[y^{N-1}]\left(
 \frac{y}{(1+y)^3}+
 \frac1{(1+y)^2}\sum_{j=0}^{N-1}\frac{yX^j}{1+yX^j}\right).
\]
At \(X^1\) the first term disappears. The second counts
\(1\le i<N\) even and \(ij=1\bmod N\), giving
\(\varphi(N)/2\bmod2\), one exactly on powers of primes
three modulo four. Here \(N=k2^n-1=7\bmod8\) and
[proper powers are impossible](dyadic.md) since \(k\)
is at most \(2^{28}\). This yields another derivation
of the [cyclotomic bit](primitive.md). Direct inspection
of all these units still requires exponential work.

### Repeats from the first projector alone

For \(r=\lfloor\sqrt N\rfloor\) and \(1\le j<N\), write
\(A_j=[X^j]D_r\). The complement adds the same coefficient
since \([X^j]1=0\). The Ramanujan formula rearranges to
\[
 A_j=\sum_{d\mid j}g(d),\qquad
 g(d)=\sum_{d\mid e,\ e\mid N,\ e\le r}\mu(e/d)\pmod2.
\]
A prime has every \(A_j=1\). If a composite passes at one,
let \(c\) be the largest divisor of \(N\) through \(r\),
so \(c>1,\ g(c)=1\). Now
\[
 \sum_{(d,c)=1} g(d)=
 \sum_{e\mid N,\ e\le r}\sum_{d\mid e,\ (d,c)=1}\mu(e/d)
 =\sum_{e\mid\operatorname{rad}(c)}1=0\bmod2 .
\]
The inner sum vanishes if a prime of \(e\) is absent
from \(c\), and otherwise equals \(\mu(e)\).
As \(g(1)=1\), there must be another \(d>1\) coprime
to \(c\) with \(g(d)=1\). Their product is a proper
divisor of \(N\) because they are distinct and at most
\(\sqrt N\). The smallest \(m>1\) with \(g(m)=1\)
therefore gives \(A_m=0,\ m^2\le N/p_{\min}\).
The prefix through \(\lfloor\sqrt{N/2^{28}}\rfloor\)
suffices on TF28. It is still enormous.

This bound has the right exponent on general odd inputs.
Take \(N=p^{b+1}q\), \(b\ge1\), odd primes \(p^b<q<2p^b\).
For \(m<p^b\) the contributing orders before imposing
the cutoff are \(1,p^{v_p(m)+1},q\) and their product
\(p^{v_p(m)+1}q\). Only the last exceeds \(\sqrt N\).
At \(m=p^b\), both \(p^{b+1}\) and \(p^{b+1}q\) do.
The first failure is at least \(\sqrt{N/p}/\sqrt2\).

## Cost of computing the projector

The binary gcd
\[
 G_r=\gcd\left(X^N-1,\prod_{i=1}^r(1+X^i)\right)
     =\prod_{d\mid N,\ d\le r}\Phi_d(X)
\]
is the characteristic polynomial of multiplication by
\(X\) on the kernel of multiplication by the product.
The trace is the sum of the removed roots, which equals
\(s_r\) by inversion and the zero total root sum.
Reciprocity gives the same bit as \([X]G_r\).
Over the integers the corresponding determinant on
the augmentation ideal, using factors \(1-X^i\),
is \(N^r\) if \(\gcd(r!,N)=1\) and zero otherwise.
Each unit exponent permutes the nonidentity roots
and each nonunit kills some such root. The binary
determinant at the square root is itself primality.
The explicit product repeats the factorial gcd test.

A scalar recurrence also has a limitation. On a composite
let \(d_*\) be the largest squarefree divisor strictly
below \(N\). Set \(t_j=s_j+s_{j-1}\). The matrix
\((t_{i+j+1})_{0\le i,j<d_*}\) is anti-triangular with
ones on the anti-diagonal, since \(2d_*-1<N\).
Its rank is \(d_*\). It is the sum of two consecutive
Hankel matrices of \(s\). A common linear recurrence
of order \(h\) starting at index \(h\) through \(N-1\)
puts both column sets in the span of the first \(h\)
unshifted columns. Thus \(h\ge d_*\), at least \(\sqrt N\)
on squarefree composites. Even through the square-root
cutoff, \(s_1,\ldots,s_{p_{\min}-1}=1,\ s_{p_{\min}}=0\)
forces \(h\ge p_{\min}-1\). A single evaluation need
not produce this sequence.

## When a sparse factor must expose a divisor

Allow products and quotients of up to \(2^{40}\)
nonzero Laurent polynomials in characteristic two,
with arbitrary multiplicities, representing the zero
set of the cutoff on the \(N\)-th roots. A pair of
exponents in one factor **exposes** a divisor if its
difference has gcd strictly between one and \(N\)
with \(N\). This is a necessary condition on such
representations. Locating the pair can itself be costly.

Apply the [Hasse derivative and dilation lemma](primitive.md).
In the absence of any exposed divisor, normalize each
factor at its minimum multiplicity on the \(N\)-th roots.
For every \(d\mid N,\ d>1\), the fraction of \(d\)-th
roots exceptional for at least one factor is strictly
below \(2^{41}/H\) when \(H^{s-1}<d\) and there are at
most \(s\) terms per factor. All other roots have the
same signed vanishing order in the quotient, including
after cancellations.

For the TF28 square-root cutoff on a composite with
all primes at most \(\sqrt N\), some divisor \(d\) lies
in \([N^{1/3},\sqrt N]\). Take a prime there if possible.
Otherwise multiply primes with multiplicity to first
cross \(N^{1/3}\), staying below \(N^{2/3}\), and take
the smaller of this divisor and its complement.
At \(s=2700000,\ H=2^{41}\) we have
\(41(s-1)<(n-1)/3\). Thus some \(d\)-th root is regular.
For all \(N\)-th roots take \(H=2^{43}\), giving less
than one quarter exceptional. At most \(r(r+1)/2<3N/4\)
have order through \(r\). Thus some retained root has
the same vanishing order as the removed regular root,
a contradiction. This covers every threshold false pass.

### A random screened block with one common cutoff

Use [the near-square strip](reciprocal.md) with
\(D=2^{166096404},\ N_i=D^2-D(2i+1)+1,\ r=D-1\).
The same root count holds since \(N_i>D^2-D^{7/4}\).
Write \(B=11184811\), \(P\) for the odd TF26 primorial,
\(L\) for its rounded stride, and \(u\) for a uniform
screened start below \(L\). In the block \(i=u+jL\),
\(0\le j<B\), the following two bounds hold separately.

| Terms per factor | Band \(2^a<p<2^b\) | Fraction forced to expose a divisor | Failure probability below |
| ---: | ---: | ---: | ---: |
| 1,000 | \(a=41000,\ b=820000\) | 94% | 0.00004256 |
| 10,000 | \(a=410000,\ b=1230000\) | 65% | 0.00007155 |

Indeed any such \(p\) dividing an entry can replace
\(d\) in the previous argument, since \(41(s-1)<a\).
Expressions may depend on the whole observed block.
The probability only concerns the uniform start.

For the count, condition on any allowed \(u\bmod P\).
The remaining variable is uniform over \(W=L/P>
2^{27572276}\) consecutive integers. Every band prime
is coprime to \(L\), since the odd part of \(W\) is
below \(2^{26}\). It hits a prescribed position in
one residue class, distinct across positions since
\(p>B\). For one or two fixed positions, intersections
on \(t\) distinct primes therefore have the independent
CRT rate up to relative error \(2^{bt}/W\).

Let \(A=\prod_{p}(1-1/p)\) over the band. From the
two-sided partial summation error in [the finite
product estimates](probe.md),
\[
 A\le(a/b)e^{E(a)+E(b)},\qquad
 \sum_p1/p\le-\log A\le\lambda=\log(b/a)+E(a)+E(b).
\]
Use the adjacent Bonferroni truncations at \(h-1,h\)
with \(h=33,21\), respectively. Either the one-position
or two-position avoidance probability differs from its
independent value by at most
\[
 \epsilon=(2\lambda)^h/h!+2^{-100}.
\]
The gap is bounded by the order-\(h\) elementary sum.
The summed CRT error is below \(e^{2\lambda}2^{bh}/W
<2^{-100}\). The independent probability for a pair is
\(\prod_p(1-2/p)\le A^2\). For the count \(Y\) of
positions with no such divisor,
\[
 \mathbb E(Y/B-A)^2 \le A(1-A)/B+(1+2A)\epsilon.
\]
Bounding \(A\) above by 0.050002605 and 0.333335539
and applying the second moment inequality gives the
table. The [rational calculations](projector_bounds.py)
include both truncations and complete-period checks.

For a prechosen common expression, even allowing
exponents of absolute value through \(2^{2^{80}}\),
the product of its nonzero within-factor differences
has fewer than \(2^{150}\) bits. The chance that **any**
band prime dividing that product hits **any** entry
is below \(2^{-100}\), by summing at most \(2^{150}\)
terms bounded by \(B(2^{-a}+1/W)\). At an entry
hit by a different band prime \(p\), all original
differences are units modulo \(p\). Already on the
\(p\)-th roots the unnormalized factors cannot cover
the whole set by dilation. Hence this common product
cannot work throughout the block except within the
stated failure bound plus \(2^{-100}\). These arguments
allow arbitrary cancellations in a rational product.
They leave sums of products and direct scalars open.

## Measurements and estimates

Run [python3 -B binomial_projector.py](binomial_projector.py)
and [python3 -B projector_bounds.py](projector_bounds.py).
On Apple M4, Python 3.14.6, these took 1.01 and 0.27 s
wall, 0.91 and 0.24 s CPU, 23.85 and 22.61 MiB peak RSS.
No GPU or Colab use.

* All 149,742 coefficients of 2,350 vectors on 47 odd
  rings matched the divisor calculation. The kernel
  gcd, trace, derivative and geometric fold also matched.
* Among 32,767 odd integers from 3 through 65,535,
  6,541 were prime and 26,564 squarefree. The threshold
  alone passed 2,182 composites. Both bits together had
  zero errors. All false passes failed in the shorter
  prefix, latest at index 103 for 64,375. Labels came
  from a separate Eratosthenes sieve.
* The deduplicated 150-value grid had 63 TF64 survivors
  and 38 primes. Uniform and TF997 sent 63 and 42 for
  proof. Both factor-assisted variants and factoring
  alone sent 38 each, a test-count ratio of 1.658.
  Every method recovered all 38. Including generation,
  Lucas proofs and U replays, the respective times
  were 0.595, 1.056, 2.694, 2.711 and 2.637 ms in one
  run. These are identity checks with reused inputs.
  Run-to-run noise can exceed the smaller differences.
* The earlier 1,276 raw strip positions included 143
  primes. The fixed cutoff alone admitted 67 composites
  and the corrected one 11. There were 16 divisor pairs
  with both factors below \(D\). On squarefree inputs
  exactly the parity of these extra pairs changes the
  answer. All nonsquarefree inputs fail the correction.
  The [previous counting bound](reciprocal.md) gives
  probability below \(2^{-25762817}\) of any double-small
  pair in a uniform screened target block. Twelve tiny
  complete-period checks confirmed the avoidance moments.

For the [7,766,338 ordinary TF28 entries](eta.md)
the [20-moment, first-hit calculation](binomial_probe.md)
gives a conditional floor of **68.83614%** with an exact
selector. With only the threshold and the extra
[square-divisibility assumption](pell.md), subtract
0.77152 percentage points, leaving **68.06462%**.
The former model drops to 63.39% or 45.14% for its
half-width 50% and 100% common-rate stress tests under
conditional independence. With one setup day and a
75-day reserve, proof and independent replay at 25.72
projected days each leave 2.64558 seconds per position,
or 1.32279 seconds per bit at equal cost.

For the near-square strip a **single weighted sum of
the products** of the two bits could use the earlier
order-\(B\) decoder. The product of separate weighted
sums would mix positions. With at most two hits,
charging oversized blocks as lost, the same moment
assumptions and witness allowance give above 58.35430%.
The half-width 50% stress case gives 49.31%. After
75 reserve days and 26.11 days each for a Proth proof
and replay, the entire weighted selection and decoding
must take under 20,565,792 seconds, averaging under
1.83873 seconds per position. Cost and prime rate
at target remain projections. No tested implementation
earns a speedup over the TF28 325,150 T4-year model.

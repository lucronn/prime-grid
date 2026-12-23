# Can a cheap cyclotomic power shorten the Euler proof?

## Protocol · December 21, 2026

In the [fixed clipped family](gfn_clipped.md)
write \(N=B^L+1,\ L=2^{22},\ B=2^{48}D\).
A primitive \(2L\)-th root \(\zeta\) maps
to B modulo N. Look for a fixed exact identity
\(P(\zeta)=\zeta^a\alpha^{2^r}\) where
\(\alpha\in\mathbb Q(\zeta)\) becomes a
quadratic nonresidue at a prime N and P has
degree below L with integral coefficients of
magnitude below \(2^{80}\). This allows all
L digits, even though dense multiplication
could be very expensive. A sufficiently small
r makes the rotation vanish at exponent
\((N-1)/2^{r+1}\) and saves r binary squarings.
Test a ratio of two such polynomials too.
Bound the saving generously with free witness
generation and multiplication at the old rate.

* Prove or disprove the proposed sharp direct
  limit r = 6 by averaging over conjugates,
  testing the remaining two-term witnesses and
  constructing a nonresidue at equality. Check
  the sign by reciprocity, the order guarantee
  and the coefficient bound. Use independent
  integer powering and folded polynomial
  squaring. Check the rational height argument
  and the scope of any candidate-specific
  consequence separately.
* For a small control take every multiple of
  eight through 512 coprime to three and
  L = 8, 16, 32, 64. Verify the sign symbol
  on all, the two short order-four alternatives,
  the compressed power on each, and primality
  agreement with FLINT wherever the two-adic
  order alone exceeds the square root. Check
  every prime even outside that range. Preserve
  a counterexample to lifting an identity
  modulo N to the global field.
* Compare the ceiling with the 157/256
  [partial-band plan](gfn_partial_band.md).
  Reject this route to a material reduction
  if even the optimistic saved primary time
  is under one projected T4-year. No change
  to any quota, screening, proof or retry
  charges. Use only local small integers.

## Sharp direct bound

Let \(M=2^r\), \(K=\mathbb Q(\zeta)\). Here
nonresidue means a negative symbol at a prime
N, or a negative Jacobi symbol when selecting a
witness before testing. Since \(\alpha^M\) is
integral, \(\alpha\) is integral. Use
\(\mathcal O_K=\mathbb Z[\zeta]\) and write
\(\alpha=\sum_{j<L}c_j\zeta^j\) in the power
basis. Its squared coefficient norm T equals
the mean of \(|\sigma\alpha|^2\) over embeddings.
Indeed the odd powers of \(\zeta\) form a
rotated L-point Fourier grid. Orthogonality
for P and convexity give
\[
 T^M\le\operatorname{mean}_{\sigma}|\sigma\alpha|^{2M}
 =\sum_{j<L}p_j^2<2^{182}.
\]
For \(r\ge7\) the positive integer T is at most
two. A signed rotation has positive symbol since
\(B^L=-1\), and B is a square at prime N by
its order \(2L\mid(N-1)/2\). The same Jacobi
sign follows directly from reciprocity for
the odd part of B and \(N=1\bmod 8\).

For T = 2, remove a signed rotation to get
\(1+\eta\) with \(\eta\) a root of unity of
order at least four. For order at least eight
some embedding gives
\(|1+\sigma\eta|^2\ge2+\sqrt2\). Then
\(|\sigma P|\ge(2+\sqrt2)^{64}>2^{113}\)
contradicts the coefficient sum bound \(2^{102}\).
At order four write \(v=B^{L/2}\). Reciprocity
gives \((1+v\mid N)=(2\mid1+v)=1\). Multiplying
by \(-v\) gives the other sign. Thus **r is
at most six**.

In fact all binomials \(1\pm B^j,\ 0<j<L\)
have positive Jacobi symbol. The order of B
at every prime divisor of N is \(2L\), so both
binomials are coprime to N. Apply the Euclidean
algorithm to exponents in the pair
\(B^L+1,B^j\pm1\). Each pair includes a plus
form, so reciprocity has positive sign. Modulo
a minus form a plus form stays plus. Modulo a
plus form either sign can arise, with any
overall minus harmless. A zero exponent leaves
two by coprimality. Its symbol is one against
either kind of denominator, each \(1\) or
\(-1\bmod8\).

For a single nonzero coefficient p of P this
can be strengthened to **r at most five**.
If \(M\ge64\), every conjugate of \(\alpha\)
has squared magnitude \(T=|p|^{2/M}<6\).
The relation \(\alpha^M=p\zeta^j\) shows that
\(\alpha/\sqrt T\) is a root of unity of
power-of-two order. Thus \(\sqrt T\) lies in
a power-of-two cyclotomic extension. Exclude
3 and 5 since the corresponding quadratic
fields ramify at an odd prime. The preceding
argument eliminates 1 and 2, and at T = 4 the
witness is twice a rotation with positive symbol.
The upper bound is attained by \(\alpha=3\),
\(P=3^{32}\). This coefficient fits 51 bits.

## A three-term witness at equality

Take the orientation \(\zeta\mapsto B\).
With \(X=\zeta^{L/4}\) put
\(\alpha=1+X+X^3\). Since \((X+X^3)^2=-2\),
six squarings in the quadratic ring give
\[
 \alpha^{64}=-223288285122943
 -1300735592274496(X+X^3).
\]
The [driver](gfn_cyclotomic_power.py) matches
these coefficients at each step by convolution
modulo \(X^4+1\). Their quadratic norm is
\(3^{64}\). All three fit 51 magnitude bits.

Write \(x=B^{L/4},\ w=1+x+x^3,\ u=x^2+x-1\).
Here x is a square with \(x=16\bmod24\).
Consequently \(w=1\bmod8,\ u=7\bmod12\).
Using \(N-xw=-u,\ w-(x-1)u=3x\) gives
\[
 (w\mid N)=(N\mid w)=(-u\mid w)=(w\mid u)
 =(3x\mid u)=(3\mid u)=-1.
\]
The conjugate has positive symbol because
the product reduces to three with negative
symbol. Reversing the orientation to
\(\zeta\mapsto B^{-1}\) exchanges the two.

With \(P(B)=w^{64}\bmod N\), a prime must give
\(P(B)^{(N-1)/128}=-1\bmod N\). The exponent
is divisible by \(2L\), so any signed rotation
of P gives the same test. At every prime factor
the sign forces order divisible by
\(2^{48L-6}>\sqrt N\), proving sufficiency
on the shift-48 strip. This identity changes
the multiplier on the mixed steps. A coefficient
bound alone does not establish a fast carry.

## Allowing a denominator

Suppose \(P(\zeta)/Q(\zeta)=\zeta^a\alpha^M\)
with both arrays in the same box, Q nonzero,
and with valid reduction at the candidate.
Put \(E=\sum(p_i^2+q_i^2)<2^{183}\). For
absolute logarithmic height, the nonarchimedean
terms for the integral pair are nonpositive.
Averaging the archimedean maximum using
concavity of log and orthogonality gives
\(M h(\alpha)\le\frac12\log E\).

The automorphism \(\sigma:\zeta\mapsto\zeta^7\)
is Frobenius at every place above seven, which
is unramified. For nontorsion nonzero \(\alpha\),
\(\delta=\alpha^7-\sigma\alpha\ne0\), since
iteration of an equality around the finite
orbit would make it torsion. Divide its local
absolute value by
\(\max(1,|\alpha|)^7\max(1,|\sigma\alpha|)\).
At infinity this ratio is at most two. At
finite places it is at most one, improving
to \(1/7\) above seven by Frobenius for
\(\alpha\) or its inverse. The automorphism
fixes those places. The product formula yields
\(h(\alpha)\ge\log(7/2)/8\). Hence
\[
 M\le 4\log E/\log(7/2)<406,
 \qquad r\le8 .
\]
Torsion in K consists of signed rotations.
The ratio ceiling allows the denominator and
its inversion for free. Sharpness is open.

## Candidate-specific identities

A global equality is a real restriction.
At \(B=16,L=4,N=65537\), three has negative
symbol, yet \(3^{2^{13}}=B^3\bmod N\).
Absolute values rule out that same identity
in the cyclotomic field. Also, a nonsquare at
a composite differs from a negative Jacobi
symbol. For \(B=2^{48}\cdot2564471957\) at
the actual L, the prime 167,772,161 divides N
and \(B^{L/2}=65249968\) modulo this prime.
Adding one gives a nonsquare there, despite
the positive Jacobi symbol at N. This example
is removed by the shallow sieve.

One local consequence survives. For \(m=2^d\),
\(d\ge1\), odd a and a nonzero integral pair,
suppose \(P(B)^m=B^aQ(B)^m\bmod N\). Exponents
a may be reduced modulo \(2L\). Let \(\eta\)
have order \(2Lm\) with \(\eta^m=\zeta\).
The relative norm of
\(P(\zeta)-\eta^a Q(\zeta)\) is
\(P(\zeta)^m-\zeta^a Q(\zeta)^m\), nonzero
since \(\eta^a\notin K\). Its image modulo
\((\zeta-B)\) vanishes. This ideal has norm N
by evaluation of \(X^L+1\), so the nonzero
absolute norm is divisible by N. In the larger
field the two coefficient supports are disjoint
modulo m. Orthogonality and AM–GM give
\[
 N\le |\operatorname{Norm}(P(\zeta)-\eta^a Q(\zeta))|
 \le E^{mL/2},\qquad E>B^{2/m}.
\]
This also works for adaptive coefficients.
At m = 2 the combined energy must exceed B.
Even two dense arrays with coefficients bounded
by 287,795,426 cannot represent this first
square root anywhere in the clipped range.
The bound weakens at larger m.

## Controls and cost

All 172 small moduli gave the expected witness
and conjugate signs and the compressed power
matched the direct one. All 9,976 binomial
checks passed. FLINT proved eight primes and
the sign passed exactly those eight. Of the
64 moduli also covered by the shortened order
bound, two were prime. An independent calculation
reproduced both coefficients, checked the
reciprocity identities on 344 inputs through
B = 1,024 with 19,952 binomial signs, and
confirmed the norm bound. The order guarantee
on the physical strip is algebraic.

Use the [archived two-term rates](gfn_tail.md)
and the same 1,689,053 nominal and 1,706,901
stressed jobs. Even granting free preparation,
no extra multiplication cost, and the slower
6.067557 ms step price for every skipped
square, six steps save .03640535 seconds per
job. That is .00194852 nominal T4-years
(.0000017281%, 1.0000000173×) or .00196911
under stress. The ratio bound of eight saves
at most .00259803 years nominally and .00262548
under stress. Retire this global power shortcut
for timing. No reduction to the full proof,
replay, retry or screening prices and no new
target labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cyclotomic_power.py
~~~

Two low-priority M4 runs including the composite
control used 1.26 CPU / 1.47 wall seconds, peak
RSS 69,812,224 bytes. The independent small
checks used .114 CPU seconds. No accelerator
work or target-sized exponentiation.

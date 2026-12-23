# Polynomial maps onto the five-factor grid

## Claim and rejection tests · 2026-12-21

This test requires **actual distinct grid outputs**. The
[interval-only analysis](polynomial_panel.md) allows arbitrary
values between the endpoints. Here each output S belongs to the
[fixed grid](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys),
so \(S=XY\) is the product of five distinct variable primes.

Let \(G\) have degree \(k\ge1\). Suppose \(M\ge53{,}601\) distinct
integer inputs yield M distinct such outputs. Predict that G must be
affine in either of these cases.

* G has integer coefficients and \(M\ge k+1\).
* G takes integer values on all integers and \(M\ge3k+1\).

Verify the axis factors, distinctness within every selected product,
canonical population, coordinate bounds, spacing inequalities and
polynomial degree limits with integer arithmetic. Reject if any
nonlinear case can reach 53,601 by the upper counts below. Compare
the residue-class bounds with small exhaustive checks including
fixed factors. Check the need for the degree conditions by varying
coefficients of a polynomial away from its sampled nodes and by
integer-valued interpolation of deliberately reordered values.

## From small values to a degree bound

Write \(L,U\) for the [canonical S endpoints](gfn_aligned_octet_quota.md#proof-and-survivor-checks),
\(W=U-L\), and \(p_*=663{,}224{,}321\). The 121 transform primes
comprise 115 variable grid factors, each at least \(p_*\), and six
fixed primes used only in the other transform modulus. We will use
\[
  L>2W,\qquad 2p_*^5>W .
\]

For any degree k polynomial P with integral coefficients, take
\(k+1\) ordered integer arguments with successive gaps at least A,
whose images lie in an interval of width V. Subtract the midpoint
and take the leading coefficient in Lagrange interpolation. With
indices starting at zero the absolute denominator of term i is at
least \(A^k i!(k-i)!\). Consequently
\[
  1\le |[X^k]P| \le \frac{2^{k-1}V}{A^k k!}.
\]
For integral G this excludes all \(k\ge47\) already with \(A=1\)
since \(47!>2^{197}\), \(W<2^{150}\) and factorial growth exceeds
doubling thereafter. If G is globally integer-valued then \(k!G\)
is integral by the Newton expansion in binomial polynomials.
Take every \(h=\lfloor(M-1)/k\rfloor\)-th input beginning with the
least. The inequality for \(k!G\) implies \(h^k\le2^{k-1}W\).
For the second case \(h\ge3\), so \(3^{256}>2^{255}W\)
excludes \(k\ge256\). In both cases the finite check of this
spacing condition at \(M=53{,}601\) gives \(k\le13\).

## Fixed factors and congruence classes

Let H be the product of the t variable grid primes dividing every
coefficient of \(k!G\). They all exceed k, so each divides every
sampled S. Three such primes permit at most
\(\binom{112}{2}=6{,}216\) distinct products. Thus \(t\le2\).
The integral polynomial \(P=k!G/H\) has image width at most
\(k!W/H\) on the samples. Each value S contains \(5-t\) nonfixed
primes. For any product R of r of these, the arguments of values
containing R lie in at most \(k^r\) classes modulo R. Each prime
divides the sampled value of P and the reduction of P is nonzero
as a polynomial, so this follows from the root bound over fields
and the Chinese remainder theorem.

If \(H(mR)^k>2^{k-1}W\), no such class can hold more than mk
arguments. Otherwise taking every m-th one yields \(k+1\)
arguments at spacings at least mR, contradicting the preceding
leading coefficient bound. In the following counts each R covers
at most \(mk^{r+1}\) samples.

* For \(k\ge3,\ t+k\ge5\), take single primes and \(m=2\).
  The required inequality follows from \(2p_*^5>W\).
  Each value contributes at least three primes, giving
  \(M\le 115\cdot2\cdot13^2/3\).
* For \(k\ge3,\ t+k<5\), take pairs and \(m=1\).
  Here \(k=3\) or 4 and \(p_*^6>8W\). Counting all pairs gives
  \(M\le k^3\binom{115-t}{2}/\binom{5-t}{2}\).
* For \(k=2,\ t>0\), choose the largest two nonfixed primes in
  each value. There are three or four nonfixed primes, so the
  product R of the chosen pair satisfies \(HR^2\ge S\ge L>2W\).
  Use \(m=1\). There are at most \(\binom{114}{2}\) such pairs.
* For \(k=2,\ t=0\), take the grid triple X in each canonical
  representation, with \(m=1\). Its square is at least \(p_*^6\).
  Each of the 3,350 triples permits at most \(2^4=16\) arguments.
  This gives \(M\le53{,}600\).

## Residual root counts

For affine G write \(G(x)=ax+b\). Even in the integer-valued
case a and b are integers by evaluation at 0 and 1. Put
\(B=234858361249\cdot2^{44}\), the [common screening cutoff](gfn_aligned_octet_quota.md#quota-at-81773-bits).
If any prime \(q>B\) divides a, all outputs agree modulo q. No
variable prime is that large and every pair product Y is smaller
than q. At each X the congruence \(XY\equiv b\bmod q\) therefore
admits at most one Y. This contradicts \(M>3{,}350\). Hence
substitution by G permutes all residues at every such q.

For \(f_0(X)=1+(512X)^{2^{21}}\), the residual root counts of
\(f_0\circ G\) and \(f_0\) agree term by term. The ratio of their
residual Bateman–Horn factors is **exactly one**, already for
every finite truncation. This uses neither GRH nor a density
model. The reference factors are nonzero since \(2^{21}<B\).

The conclusion applies to every sufficiently large subset selected
after the same screening, including either [fourth-moment quota](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
if supplied. There is no assumption about which values survive.
The result concerns a single univariate map. It gives no bound for
the yield of an arbitrary ranked subset, a union of many small
parametrizations, the ratio of realized to complete-period survival,
or a change in true prime density.

## Arbitrary degrees and a counterexample

Suppose only that G has integral coefficients. Divide by the monic
polynomial \(\prod_{i=1}^M(X-x_i)\) of its sampled arguments. The
remainder is integral of degree below M and agrees with every sampled
output. Consequently the unique interpolant of degree below M is
affine for **every** integral G with these M distinct grid outputs.
An unrestricted polynomial can still change off-panel root counts.
For a globally integer-valued G, division need not give an integral
remainder. Indeed, arbitrary integer values at \(0,\ldots,M-1\) can
be interpolated by the Newton binomial expansion, including
nonmonotone orderings of distinct grid values.

Even an irreducible composition can change the apparent local
score. Use the actual \(M=5{,}312{,}089\) grid values \(S_i\)
as arguments. For any finite \(T>B\), take D a positive common
multiple of 6 and all \(q-1\) for primes \(B<q\le T\). Put
\[
 W_0(X)=\prod_i(X-S_i),\qquad G_T(X)=X(1-W_0(X)^D).
\]
This integral polynomial has degree \(d=1+MD\) and leading
coefficient \(-1\). At each sample it gives \(G_T(S_i)=S_i\).
Modulo each such q, it gives x at the sampled residues and zero
elsewhere. Since \(f_0(0)=1\), the only roots of \(f_0\circ G_T\)
in the interval are the mandatory ones. The [finite numerator
bound](polynomial_panel.md#counterexample-when-the-panel-is-too-short)
therefore gives a loss less than \(5.346\cdot10^{-12}\).
The finite reciprocal denominator grows without bound with T,
despite every candidate being identical. The construction changes
G with T. This says nothing about the full infinite product for a
fixed G. Building D explicitly requires processing the primes in
the interval.

To verify irreducibility let \(n=2^{21}\) and take a root
\(\alpha\) of \(f_0\circ G_T\). Put
\(\zeta=512G_T(\alpha)\), so \(\zeta^n=-1\). Extend the 2-adic
valuation, normalized by \(v(2)=1\), to this number field.
Then \(v(G_T(\alpha))=-9\). Since the leading coefficient is a
unit, \(v(\alpha)<0\) and \(v(\alpha)=-9/d\).
Also \(v(\zeta-1)=1/n\). Indeed \((1+X)^n+1\) has constant term
2 and all interior coefficients even. A root has positive valuation
and its leading term must balance the constant term. The \(dn\)
elements
\[
  \alpha^i(\zeta-1)^j,\qquad 0\le i<d,\quad 0\le j<n
\]
have distinct valuations modulo one because \(\gcd(d,9n)=1\).
Thus no nonzero rational linear combination can vanish, as the
least valuation term would be unique. The degree is at least dn,
which is the degree of the composition.

## Checks and cost

The [driver](polynomial_grid.py) checked the axis products, the
canonical count in both orientations, the width
\(193263484521465499454584851349182261698756608\), all field
primes by trial division and disjointness in every grid cell by
bitsets. It obtained maximum counts 12,731, 41,952, 51,528 and
53,600 in the four cases above. The first uses the tighter
\((115-t)2k^2/(5-t)\) for each individual choice of t and k.
These are upper bounds, with no claim of attainment.

Small controls enumerated 234 integer-valued polynomials of
degrees 1 through 3 with zero, one or two fixed primes. All 3,476
root classes respected the bound, with equality 70 times. On
twelve actual grid values, adding a monic vanishing polynomial
gave a degree-12 map preserving every value. Reordering the
values and using Newton interpolation gave a globally integer-valued
degree-11 map with nonintegral leading coefficient. For the
independent sparse composition check, use \(1+(2X)^4\) and
inputs 1 through 5. On the 25 primes in \((13,127]\) the
exponent \(D=532748591575200\) reduced 24 roots to exactly the
three mandatory ones.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u polynomial_grid.py
~~~

The final low-priority M4 run used .22 CPU / .24 wall seconds,
peak RSS 44,924,928 bytes. Including the earlier certificate,
grid probe and two numerical checks on the interval bound gave
.74 CPU / .90 wall seconds. A separate check of
[Grenié and Molteni, Corollary 1.2](https://arxiv.org/pdf/1312.4463#page=3)
for the interval estimate used .11 CPU / .55 wall seconds.
No GPU, cloud compute, target testing or
label fitting. Under a model changing only the residual product,
the affine map saves zero tests and zero proof work, a 1× speedup
before any overhead for generating it. The
[provisional full price](gfn_aligned_octet_ring.md#required-native-improvement)
is still 114,975.848 T4-years with the .62 late screening assumption,
recovery and replay. A predictor based on input ordering or finite
sieve discrepancies would require a separate matched yield test.

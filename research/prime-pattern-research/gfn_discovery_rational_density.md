# Later divisor densities for rational inputs

## Protocol before the local and smoothed checks · December 21, 2026

Compare two complete-period models after the same sieve through B.
The native base is uniform affine modulo each later prime. A competing
base comes from a fixed rational function \(A/C\) of degree 1 through 5
given by relatively prime integral binary forms of height at most
\(2^{159}\). Its input is uniform affine or uniform projective at each
later prime, with independent CRT coordinates. Also allow conditioning
on a nonzero denominator at a good prime. The primary metric is the
largest possible ratio of survival products on one contiguous band
\(B<q\le Y\), uniformly in the upper limit and map. No prime labels,
training, ranking or fitted coefficients enter. This model needs a
separate transfer and supply argument to apply to the finite grids.

Preliminary sharp-cut estimates using Grenié–Molteni gave roughly
0.1362%, 0.7008% and 0.0661% uplift ceilings respectively for

* \(D=2^{23},\ B=2^{24}(13\cdot2^{56}-70383)\),
* \(D=2^{23},\ B=2^{79}\) as a deliberately shorter cut,
* \(D=2^{21},\ B=234858361249\cdot2^{44}\).

Test whether smoothing with a fixed log width \(h=1/512\) rules out
uplifts of 0.05%, 0.25% and 0.03% respectively under Dedekind GRH.
Require outward-rounded arithmetic and a bound covering all maps at
once. Reject the proposed ceilings if the inequalities fail or if an
exact local check contradicts the counting argument.

Use \(D=4,8\) for development and \(D=16,32\) for the separate check.
At every odd prime through 257 compare direct homogeneous powering
with the fibers above the native roots on the whole projective line.
Use the identity, inversion, a fifth power, a mixed quintic with a
pole, and a map with a common zero on reduction. Require cases of
both increased and decreased local survival, an exceptional reduction,
and a root at infinity. Check both short and long bands against the
ramp inequalities. Keep 64 and larger toy powers unused. Only the
uniform bound can refute the proposed product gain. None of these
local comparisons uses primality labels or estimates a discovery rate.

## Result for one complete period

Each number below bounds \(100(S_f/S_0-1)\) from above. Here \(S_f\)
is the product of later survival fractions for the map and \(S_0\)
uses the native affine base. Assume GRH for the two Dedekind zeta
functions specified below. The long-band column includes
\(Y=\sqrt N\) for the target sizes.

| Exponent and cut | Sharp cut | Smoothed, any Y | Smoothed, \(Y\ge 2^{256}\) |
| --- | ---: | ---: | ---: |
| \(2^{23}\), [wider](gfn_suffix_units.md#checks-and-conditional-costs) | 0.136130395% | 0.040053285% | 0.021125666% |
| \(2^{23}\), 79 bits | 0.700746704% | 0.187275364% | 0.094696505% |
| \(2^{21}\), [parity](gfn_discovery_parity_grid.md#census-and-candidate-supply) | 0.066017483% | 0.023384192% | 0.012792310% |

The inequalities are uniform over coefficients. Selecting the best
fixed map from a search or mixing whole products with fixed weights
preserves them, provided GRH holds for the fields used. Switching
maps at individual primes or applying the bound to handpicked primes
would lose the cancellation. Conditioning on having an integer output
can also change the law. For instance, \(C(u,v)=1\) restricts both
coordinates and need not induce the uniform projective distribution.
An encoding of an individual grid row by a map gives no automatic
information about the distribution of other rows.

## Comparing degree-one primes

Write \(d=\deg f,\ H=2^{159},\ \zeta=\zeta_{2D}\), and
\(K=\mathbb Q(\zeta)\). At an odd prime q the native strike count for
\(b^D+1\) is \(m_K(q)\), the number of residue-degree-one primes of K
above q. A strike is a primitive \(2D\)-th root. Let
\[
 g(X)=A(X,1)-\zeta C(X,1),\quad a=\operatorname{lc}(g),\quad
 \delta=\operatorname{disc}(g),\qquad R=\operatorname{Res}(A,C)
\]
with binary resultant R. The leading coefficient is nonzero because
A and C cannot both vanish at infinity and \(\zeta\) is irrational.
The branch form is a nonzero rational binary form of degree
\(2d-2<D\), since the map is separable in characteristic zero.
Thus \(\delta\ne0\), with the degree-one discriminant equal to one.
Pick **any one field factor** L of \(K[X]/(g)\). Write \(e=[L:K]\le5\).
This choice covers reducible fibers as well.

The [binary discriminant estimate](gfn_discovery_grid_fivecycle.md#transferring-the-bound-to-characteristic-zero)
gives, at each complex embedding and for the resultant,
\[
 \log|\delta|\le J=\log(220^4H^8/125),\quad
 \log|a|\le\log(2H),\quad \log|R|\le V=\log(6^5H^{10}).
\]
For \(2\le d<5\) the derivative determinant bound
\((2H\sqrt{\sum_{i=1}^d i^2})^{2d-2}/d^{d-2}\) is smaller.
In the full product of fields the [integral lattice](polynomial.md#conditional-bound)
works over \(\mathcal O_K\). With \(\alpha=X\bmod g\), take 1 and
\(a\alpha^i+g_{d-1}\alpha^{i-1}+\cdots+g_{d-i+1}\alpha\)
for \(1\le i<d\). In each component at a finite place with
\(|\alpha|>1\), divide the polynomial relation by \(\alpha^{d-i}\)
to express this element as an integral sum of nonpositive powers.
At all other finite places use the original expression. The power
basis determinant changes by \(a^{d-1}\), so the lattice discriminant
is \(\delta\). Locally at every prime the maximal order contains this
lattice, and its discriminant is the product of the field-factor
discriminants. Hence the relative discriminant of L divides
\((\delta)\). Since \(|\Delta_K|=D^D\),
\[
 \log|\Delta_K|+\log|\Delta_L|\le E=6D\log D+DJ,\qquad
 [K:\mathbb Q]+[L:\mathbb Q]\le n=6D.
\]

For \(q\nmid R\), a degree-one prime of K away from \(a\delta\)
has split linear factors of g in bijection with the degree-one
primes above it in the full product. Indeed the local power basis
is maximal and the reduction is separable. Those from L give
distinct affine roots of \(A^D+C^D\). At these roots C is nonzero,
so \(A/C\) recovers the reduction of \(\zeta\), distinguishing
different primes of K. The same roots are strikes after primitive
normalization since A and C have no common projective zero modulo q.
Their probability per point is at least \(1/(q+1)\) in either input
law. Conditioning on \(C\ne0\) only raises it.

Drop all roots above \(q\mid R\) and at most five per bad degree-one
prime of K dividing \(a\delta\). At resultant primes allow any local
survival up to one. The norm of \(a\delta\) charges at least \(\log q\)
for every such bad prime of K. With \(m_L\) defined as for K,
\[
 \log(S_f/S_0)\le
 \sum_{B<q\le Y}\frac{m_K(q)-m_L(q)}q+W,\quad
 W=\frac{5D(J+\log(2H)+V)}{B\log B}+\frac{5D}{B}
     +\frac{D^2}{2(B-D)} .
\]
The last two terms cover replacing \(1/(q+1)\) by \(1/q\) and the
native remainder \(-\log(1-t)-t\le t^2/[2(1-t)]\).
Use \(\sum_{j>B}j^{-2}\le1/B\) for integral B. If a local map
survival vanishes the upper bound on the product is immediate.

## Two bounds on the band

Assume Dedekind GRH for K and L. For the sharp cut use the
[Grenié–Molteni calculation](polynomial.md#conditional-bound)
for the difference of the two ideal sums, with \(\ell=\log B\),
\[
 c=(1/(2\pi)+2/\ell)E+5D,\qquad b=n(1/(8\pi)+2/\ell^2).
\]
For prime powers of exponent at least two, the absolute difference of
the nonnegative coefficients of \(\log q\) is at most \(5D\). Thus
the prime-only Chebyshev difference is bounded by
\(G(x)=\sqrt x\log x(c+b\log x)\) for \(x\ge B\). Partial summation
gives a bound on the prime sum of
\[
 \big[c+b\ell+2(1+1/\ell)(c+b(\ell+2))\big]/\sqrt B.
\]
For a finite Y the upper boundary term is already covered by the
integral from Y to infinity against \(-d(1/(x\log x))\), because
G increases.

For the sharper result write \(R_Z\) for the ramp rising from zero at
\(\log Z\) to one at \(\log Z+h\), linear in the log coordinate.
Put \(X=Be^{-h}\). Majorize the K prime weights by \(R_X-R_Y\)
and minorize the L weights by \(R_B-R_{Ye^{-h}}\) if \(Y\ge Be^h\).
For a shorter band use zero for the lower weights. These comparisons
hold pointwise, including both endpoints. Apply the
[smooth explicit formula](gfn_sign_tail.md#smooth-explicit-formula)
with the [totally complex gamma factors](gfn_lift_profile.md#grh-and-endpoint-accounting).
Each zeta function has one simple pole. With \(Z=Ye^{-h}\) the two
pole integrals differ by at most
\[
 h/\log X+h/\log Z.
\]
Indeed each difference between ramps shifted by h is a triangle
of area h in log coordinates and the integrand has the additional
weight \(1/\log t\). On a shorter band the single upper weight has
area at most \(2h\), giving \(2h/\log X\).

For clarity the entire zero charge follows from the two completed
zeta functions multiplied by \(s(s-1)\). On the real axis \(s\ge2\),
the sum of their logarithmic derivatives is bounded by
\[
 M+\tfrac n2\max(0,\log(s/(2\pi))),\qquad M=E/2+3.
\]
Both Euler logarithmic derivatives are nonpositive there, the two
rational factors contribute at most 3 together and the digamma
function is at most \(\log s\). At \(s=2\) this gives M. At
\(s=1/2+\sqrt{1/4+u^2}\) for \(u\ge\sqrt2\) use
\(M+(n/2)\log(2u)\). By the
[integrated kernel](gfn_sign_tail.md#bounding-the-zeros-with-a-finite-integral),
with \(T=40/h\), the sum of \(\min(1/r,2/(hr^2))\) over the two
zero lists, \(r=|1-\rho|\), is bounded by
\[
 C_*=\frac{3M\arctan(2\sqrt2)+(M+n\log(2)/2)\log T+
              n(\log T)^2/4}{\arctan 20}.
\]
Including trivial zeros, a pair of endpoints each starting at least
at x therefore costs
\[
 F(x)=\big(C_*/\sqrt{x}+n/(x-1)\big)/\log x.
\]
The left endpoints cost \(F(X)\), the right endpoints \(F(Z)\).
One may replace Z by X for every band, including short ones, or
by \(2^{256}e^{-h}\) for the long-band column.

The upper sum can retain all positive prime powers. In the lower sum
each \(p^j\) contributes at most \(5D/(jp^j)\) and only powers above B
occur. For squares the residue degree in K divides two, so
\(p^2\equiv1\bmod 2D\) for odd p, even if L ramifies. Also \(2^2<B\).
Each of the four classes contributes at most \(1/B+1/(2D\sqrt B)\)
before the factor \(5D/2\), by spacing. The
[higher power estimate](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
adds at most \(15D/B^{2/3}\). The reported smoothed log ceiling is
\[
 W+5D\left(2/B+1/(D\sqrt B)+3/B^{2/3}\right)
   +F(X)+F(Z)+h/\log X+h/\log Z.
\]

## Reproduction and physical interpretation

The [192-bit ball computation](gfn_discovery_rational_density.py)
rounds each uplift ceiling upward. For each of the two exponent pairs
it checked 756 map/prime/exponent panels and 89,460 projective inputs
by direct powers and separate polynomial gcds with \(x^q-x\).
Each suite had six panels with a common zero. Two development panels
and one held-out panel had a strike at infinity. Among panels without
a common zero the affine strike count improved in 13 and worsened in
eight development panels. The held-out counts were three each.
For \(D=16\), the map \((x^5+x+1)/(x^2+1)\) gives ten strikes at
97 and 23 at 193, against 16 native strikes in each case. Local
improvement alone can reverse sign in the next band. All 326
pointwise ramp checks passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_rational_density.py
~~~

The final M4 replay used .15 CPU / .16 elapsed seconds and peak RSS
31,588,352 bytes. Total including the first successful run and an
early tuple-to-list constructor correction was .40 CPU / .47 elapsed.
No GPU, cloud, target power, training or inference was used.

The uncertainty is mathematical and distributional. The uniform
inequalities assume GRH, and the finite grid could have a biased
input law after selection. No physical gain has been measured.
Even granting free feature generation, the [50% campaign](gfn_discovery_survival.md#joint-support-and-revised-50-price)
retains 112,524.691365 / 113,642.000729 T4-years at nominal / .99
density, including screening, transfers, full tests, retries,
recovery, deterministic proof, independent replay and audit.
Credit 0% saving and 1× speed. A decision on physical candidates
requires both enough distinct integer outputs and a justified law
for those outputs after the common sieve.

## Fixed integral denominator protocol before testing

Extend the calculation to a local model conditioned on a fixed raw
denominator. Write \(C=a_0 F^k\) where F is primitive and is not
a proper power over the algebraic closure up to a scalar. Fix
\(w=F(u,v)\ne0\) from a primitive integral presentation of an integer
output. Compare uniform pairs on \(F(u,v)=w\) at each good prime,
with the same independent coordinates and native reference as before.
A whole-product mixture may select different w, including both signs
when the original denominator equation splits. Use a fixed ramp
width \(1/64\). Estimated maximum gains are about 1%, 5%, 0.6%.
Require 192-bit outward bounds below these respective thresholds.

Use direct pair enumeration at 17 and 41 for development, then 97,
193 and 257. Compare strikes on each component with projective
directions and an independent power-residue count of the lifts.
Use the line, \(F=Y^3(X^2+Y^2)\), \(F=XY\) with \(k=2\),
\(F=X^5+Y^5\), and \(F=X^5+41Y^5\), at both signs of w of magnitude
one. Include \(D=4,8\) in development and \(D=16,32\) in the
second suite. Require the point bound at each good prime and a
counterexample both when pooling the split components and when
ignoring the bad reduction at 41. These are algebraic controls,
without candidate labels or statistical model fitting.

## A fixed integer component

Write \(r=\deg F=d/k\). Take k to be the gcd of the multiplicities
of the distinct geometric factors of C. Gauss's lemma gives
\(C=a_0 F^k\) with integral \(a_0\) and F as above. For a primitive
pair \((u,v)\) with \(A(u,v)/C(u,v)\) integral, \(w=F(u,v)\) divides
both A and F evaluated at the pair, hence divides
\(R_F=\operatorname{Res}(A,F)\). Indeed at each prime at least one
coordinate is a unit. Dehomogenize in that chart and evaluate the
resultant Bézout identity. Also \(R=a_0^d R_F^k\).

Let P be the primitive square-free part of C. Exclude primes
dividing R or \(\operatorname{disc}(P)\). The latter log budget is
\(V'=20\log2+8\log(\sqrt6 H)\) by the
[Mahler measure bound](gfn_discovery_grid_fivecycle.md#transferring-the-bound-to-characteristic-zero)
and \(M(P)\le M(C)\le\sqrt6 H\). At the remaining primes the distinct
factors retain their multiplicities. The curve
\(F(U,V)=wW^r\) is geometrically integral by the binomial criterion
over the algebraic closure's rational function field. Indeed the
orders of the zeros of F have gcd one, and removing a factor at
infinity in a chart preserves their joint gcd with r. Euler's
identity gives smoothness at every affine point since \(q>r\).
The normalization has genus at most \((r-1)(r-2)/2\), so Hasse–Weil
bounds the affine count by \(q+1+12\sqrt q\). Each signed integer w
chooses one component even if \(C=c\) is geometrically disconnected.

For the selected root \(\alpha\in L\) adjoin any one root
\(\beta^r=w/F(\alpha,1)\), giving a field M. Away from primes of K
over divisors of \(R\operatorname{disc}(P)\) or dividing \(a\delta\),
the right side is a local unit and the binomial has
separable reduction. Degree-one primes of M therefore inject into
strikes \((\alpha\beta,\beta)\) on \(F=w\). The second coordinate
recovers \(\beta\), the ratio recovers \(\alpha\), and the map gives
the reduction of \(\zeta\).

At any finite place of K normalize all roots \((x_i:y_i)\) of g to
have maximum coordinate absolute value one. In the factorization
\(g=\eta\prod_i(y_i X-x_i Y)\) the Gauss norm gives \(v(\eta)\ge0\).
As \(\operatorname{Res}(g,F)=R_F\), each \(v(F(x_i,y_i))\) lies
between zero and \(v(R_F)\), as does \(v(w)\). At a place of L
choose the corresponding local coordinates in L's completion.
Then \((\beta/y_i)^r=w/F(x_i,y_i)\). Use this element or its inverse
so that its r-th power is integral. The monic binomial discriminant
and the same product-of-fields argument show that the relative
discriminant of M over L divides \((r^r R_F^{r-1})\).

Use GRH for K and M and replace L by M in the two band calculations.
The tower formula allows
\[
 n=26D,\qquad E=D(26\log D+5J+25\log5+20V).
\]
Replace \(5D\) by \(25D\) in the prime-power and exceptional charges,
adding \(V'\) to the bad-prime log budget. Replace the projective
correction by
\[
 25D\big[1/B+12(1/B+1/D)/\sqrt B\big].
\]
Indeed \(m_M(q)\) vanishes off \(q\equiv1\bmod 2D\), and the sum of
\(q^{-3/2}\) in this progression is at most \(B^{-3/2}+1/(D\sqrt B)\).

| Exponent and cut | Sharp cut | Smoothed, any Y | Smoothed, \(Y\ge2^{256}\) |
| --- | ---: | ---: | ---: |
| \(2^{23}\), wider | 3.493469827% | 0.817502697% | 0.416762464% |
| \(2^{23}\), 79 bits | 19.354430933% | 4.252545907% | 2.113132509% |
| \(2^{21}\), parity | 1.693194450% | 0.435040490% | 0.226110308% |

The same command checked 20 development components with 866 points
and 30 later components with 5,452 points. The two counts agreed
for all 384 and 1,236 respective point/exponent strikes. At 41,
\(X^5+41Y^5=1\) has 205 points, exceeding the good-prime bound.
Pooling \(XY=1\) with \(XY=-1\) as one degree-four curve violated
its irreducible point bound at all three later primes. The complete
replay with this extension took .22 M4 CPU / .24 elapsed seconds,
peak RSS 31,981,568 bytes. Cumulative timed checks used .62 CPU /
.71 elapsed seconds. The product model still requires uniform local
points on each fixed component. Neither its population of integer
points nor its transfer to the sieved grid follows from the bound.

An independent calculation using 65-digit decimals, a series for
the arctangents and log-coordinate endpoints reproduced all 18
rounded percentages in the two tables. Tabulating squares and
fifth powers at each second coordinate reproduced the two suites'
point and strike totals and both exceptional counts at 41. The
audit used .07 CPU / .10 elapsed seconds, peak 18,186,240 bytes.

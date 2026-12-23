# Affine preconditioning after a common cyclotomic sieve

## Protocol · December 21, 2026

For each fixed \(m>2\), compare the complete-period local
survival factors of primitive affine lattice points in
\(\Phi_m(X,Y)\) to the same factors for \(\Phi_m(t,1)\).
Condition both sides on the same trial division through \(Q=2^b\).
Allow any affine line with two distinct target values at
primitive integer points or any affine plane with three
noncollinear primitive target points.
Use \(\max(|X|,|Y|)\ge2\) and values at most \(2^{340000000}\).
Also check scalar progressions, including primorial strides.

Test whether any such restriction can increase the product of
local survival ratios above the cutoff by 1% for \(b\ge32\).
Reject this route to a 1% residual gain if an exact uniform
bound is below 1.01. Report the bound also at 38, 40, 46, 61,
81 and 83 bits. Allow preconditioning for free. A gain from
cheaper screening itself is a separate question.

Cross-check the order-based formulas against direct evaluation
on every prime through 97 coprime to the index. Use both
\(m=2^{i+1}\) and \(m=3\cdot2^i\) at matched degree \(2^i\),
first \(i=1,2\), then \(i=3,4,5\). Include slopes at infinity,
planes, rank drops, radial lines and images supported at zero.
Check the norm bounds on the signed square through 8. Require
exact agreement throughout. Use \(m=4,q=5\) as a positive
control for each source of lift and check a short interval
for failure of the complete-period interpretation. No prime
labels, fit, ranking, or selection of the best index enter
the bound. The replay checks identities across degrees.

## Result and scope

The residual multiplier is at most **1.00979761** past 32
bits and **\(1+6.12727\cdot10^{-18}\)** past 81 bits.
This rules out a 1% increase from this mechanism in the
complete-period model. The bound holds simultaneously in
the index and the lattice, without a prime distribution
conjecture. Interpreting the multiplier as prime enrichment
would itself require a density model.

For each prime \(q>Q\), use the uniform measure on the affine
image modulo \(q\) conditional on \((X,Y)\ne(0,0)\).
Conditioning is appropriate because nonprimitive pairs give
a power divisor, and it grants this filter for free. The
control \((t,1)\) always meets this condition. Compare the
products of the fractions escaping divisibility over the
same finite range of primes beyond \(Q\). All bounds below
are uniform in its endpoint, so also hold for the tail.
The Chinese remainder theorem separates these factors over
complete periods of the integer parameters. A family with
an empty admissible local image cannot supply a prime of
the target size.

Actual finite parameter windows, a change of index or degree
between arms, nonlinear maps, correlations in survivor supply
and savings from generating already screened inputs require
separate comparisons. A union of progressions selected by
extra sieve information must pay for that information. For
example, \(t^2+1\) survives at 0 and 1 modulo 5 and fails at
2 and 3, although both two-point windows have the same
stride. The bound gives no deterministic prime frequency in
either window.

## Degree and height

Write \(F(X,Y)=\Phi_m(X,Y)\) for the homogeneous form,
\(d=\varphi(m)\), \(h=340000000\), and
\(K=\max(|X|,|Y|)\). For \(m>2\),
\[
 (\sqrt{3}K/2)^d\le F(X,Y)\le(\sqrt{3}K)^d.
\]
Indeed, pair complex conjugate roots. After exchanging
coordinates if necessary, take \(x=K,\ y=\min(|X|,|Y|)\).
The squared distances to the primitive roots have the form
\((x-y)^2+xy|1\pm\zeta|^2\), with one common choice of sign.
Their geometric mean equals \(F^{2/d}\). The product of
\(|1\pm\zeta|\) is a nonzero integer in absolute value by
evaluation at \(1\) or \(-1\). Convexity of
\(\log((x-y)^2+xy\exp(t))\) and Jensen's inequality thus
give a lower bound of \((x-y)^2+xy\ge3x^2/4\) for that
geometric mean. For the upper bound use the arithmetic
mean, at most \((2+2/d)K^2\le3K^2\) since the primitive
roots sum to \(\mu(m)\) by Möbius inversion. At the origin
the displayed inequality holds directly.

Let \(K\) now denote the maximum over the chosen target
points. Then \(K\le(2/\sqrt3)2^{h/d}\), and \(K\ge2\)
implies \(3^{d/2}\le2^h\). Since \(3^{43}>2^{68}\),
\(d<430000000\). Thus no \(q>Q\) divides \(m\), as that
would imply \(d\ge q-1\). The roots in projective space
are exactly the elements of order \(m\) in the field,
by the squarefree factorization of \(t^m-1\) there.
The direction at infinity is never a root. Only primes
\(q\equiv1\bmod m\) contribute, each with \(d\) roots,
so the reference hit rate is \(d/q\) there.

## Exceptional determinants

At any contributing prime, even eliminating all hits gives
log survival gain at most
\(-\log(1-d/q)\le d/(q-d)\), using natural logarithms.
For a nonzero determinant \(D\) with \(|D|\le8K^2\),
at most \(\log_2|D|/b\) distinct primes above the cutoff
divide \(D\). If even one does, \(8K^2>2^{32}\) forces
\(K>2^{14.5}\), hence \(\sqrt3 K/2>2^{14}\) and
\(d<h/14<25000000\). In the following formulas use this
smaller degree cap when there is such a divisor.

### Lines

Write \((X,Y)=(x_0,y_0)+t(a,c)\) with nonzero integer
step. Let \(D=x_0c-y_0a\). A radial line \(D=0\)
contains at most a single primitive point up to simultaneous
sign, hence at most one distinct primitive value. Otherwise
the determinant of two target points is \(D\) times their
nonzero parameter difference, so \(|D|\le2K^2\) and
\(\max(|a|,|c|)\le2K\).

For \(q\nmid D\) the image misses just the projective
direction \([a:c]\). All its other directions occur once.
The hit probability is
\((d-\mathbf{1}_{q\mid F(a,c)})/q\) at a contributing
prime. The log gain here is at most \(1/(q-d)\) on the
prime support of \(F(a,c)\) and zero elsewhere. The height
bound gives \(0<F(a,c)\le(2\sqrt3 K)^d\le2^{h+2d}\).
Thus the total log gain is at most
\[
 \frac{h+2d}{b(Q-d)}
\]
if \(D\) has no prime divisor above the cutoff. Otherwise
grant complete avoidance at its large prime divisors and
add \(d\log_2|D|\le2h+3d\) to the numerator, giving
\((3h+5d)/(b(Q-d))\) with the smaller degree cap.

For the base progression \((u+wt,1)\), the only possible
gain comes from primes dividing \(w\). If \(S\) different
bases lie in a width \(W\) then \(|w|\le W/(S-1)\).
Even \(W=2^{41}\), \(S\ge2^{20}+1\) gives \(|w|\le2^{21}\)
and exactly unit residual multiplier above \(2^{32}\).
This statement covers preconditioning by a single
progression within such an interval.

### Planes

Use any three noncollinear points. The determinant of their
two difference vectors is nonzero and \(|D|\le8K^2\).
At every prime where the lattice image loses rank,
\(q\mid D\). Grant full avoidance at those primes, at
log cost at most \((2h+5d)/(b(Q-d))\) in total since
\(\log_2 K<h/d+1\).

At full rank all \(q+1\) directions have the same nonzero
multiplicity. The hit probability is \(d/(q+1)\) at a
contributing prime, giving log gain at most
\(d/((q+1)(q-d))\). Those primes have spacing at least
\(m\). Bound the first term and the remaining decreasing
sum by an integral, to obtain
\[
 \frac{d}{1-d/Q}\left(\frac1{Q^2}+\frac1{mQ}\right)
 \le\frac{1+d/Q}{Q-d}
\]
using \(m\ge d\). Add this tail to the exceptional cost
if present. Otherwise use the tail alone at the larger
degree cap.

### Scalar progressions

For positive candidate integers \(A+Wt\le2^h\), two
distinct values imply \(|W|\le2^h\). Against uniform
integers only primes dividing \(W\) can help. Even with
all such hits avoided, the log gain past the cutoff is
at most \(h/(b(Q-1))\). This includes primorial and
factorial shifts with a common stride.

## Exact replay and cost sensitivity

The [replay](gfn_discovery_family_gap.py) uses the maximum
log bound \(z\) over the five cases and the rational upper
bound \(e^z\le 1/(1-z)\). All five bounds decrease with
\(b\). The line with no large determinant divisor has the
largest upper bound at every listed cutoff. Upper bounds
on the excess over 1 below are rounded upward. The last
column is a sensitivity calculation. Assume independent
trials with the [provisional](AGENTS.md) probability
\(1/2231746\), multiply it by the unrounded rational upper
bound, and require a 50% chance. The script brackets both
logarithms by rational series to certify the integer counts.

| Cutoff bits | Maximum excess, fraction | Minimum trials in sensitivity |
| ---: | ---: | ---: |
| 32 | 9.79761e−3 | 1,531,919 |
| 38 | 1.15077e−4 | 1,546,751 |
| 40 | 2.72963e−5 | 1,546,886 |
| 46 | 3.70721e−7 | 1,546,928 |
| 61 | 8.53143e−12 | 1,546,929 |
| 81 | 6.12727e−18 | 1,546,929 |
| 83 | 1.49491e−18 | 1,546,929 |

The original probability needs 1,546,929 trials. At 26.11
T4-days each and 365.25 days per year this gives 110,582.659
T4-years for tests alone. Even granting all of the 32-bit
bound in this illustration would save at most 15,010 jobs,
0.97031% or 1.009799×. The illustration assumes sufficient
supply and equal test cost. The actual families have
different odds, proof methods and screening charges. No
training, inference or additional production filtering is
proposed. Keep the [bounded-retry estimates](gfn_wave_grant_limit.md#result)
including screening, setup, retries, proof, independent
replay and audit at 112,535.807783 / 113,653.136004 T4-years
for nominal / .99 density, 0% saving and 1×.

Run the following from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_family_gap.py
~~~

Direct polynomial enumeration agreed with the projective
order formulas on 94 small and 141 higher-degree index and
field pairs. Their 2,585 affine images included 470 with
no nonzero points. The 2,115 scalar checks and 2,890 signed
norm checks also passed. These are deterministic checks
with overlapping scalar cases across indices. For \(m=4\)
at \(q=5\), \((t,2t+1)\) omits a root and gives \(4/3\),
\((1,5t)\) avoids both roots and gives \(5/3\), and the
primitive plane gives \(10/9\). The short-interval example
also reproduced. No empirical prime labels or statistical
intervals are involved. A second agent checked the proof
and separately formed the cyclotomic polynomials by long
division for 14 indices from 3 to 30. Enumeration agreed on
4,046 signed heights, 103 index and field pairs and all
28,988 affine lines in those fields. An 85-digit calculation
agreed on the seven job counts and both endpoint bounds.
That review took .07 CPU / .09 elapsed seconds at peak
19,333,120 bytes.

The final single-thread Apple M4 replay used 0.57 CPU and
0.58 elapsed seconds at 18,055,168 bytes maximum RSS.
Including the first equivalent run, total CPU and summed
elapsed time were 1.15 and 1.18 seconds, peak 18,448,384
bytes. No GPU, cloud run or candidate discovery. A further
test would need a source of enrichment outside this bound,
for example a finite-window effect replicated at fresh
degrees under the same sieve and a charged window-selection
procedure.

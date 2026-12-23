# Sharing a rational scale across primitive Gaussian directions

## Protocol before the scale grid · December 21, 2026

A prime-researcher proposed replacing part of the
[dyadic scale](gfn_gaussian_norm.md#certificate-and-distinctness)
by an odd prime power, sharing a base-three witness.
The pilot on small primes p saw a required fallback
at m=8, h=3, p=5, \(\gamma=2+i\) with the minus sign.
Generalize the scale to a smooth positive integer D
coprime to three. For \(\gamma=a+bi,\ G=a^2+b^2\)
primitive and of odd squarefree norm, put
\[
 F=2^{hm/2}D^m,\quad \gamma^m=A+iT,\quad
 K=2^h D^2G,\quad N_\sigma=K^m+2\sigma FT+1.
\]
Use both signs with open octant representatives. Test
the order of three at two and at every odd prime
factor of D using one common power and short tails.
Keep a deterministic alternate witness procedure for
inconclusive odd primes. Require the previous sufficient
shift inequality on F on the entire grid.

* Independently test all labels for m=8 at \(11\le
  a\le14\), m=16 at \(15\le a\le17\), \(0<b<a\)
  with primitive odd squarefree norm, D=10, 25, 35,
  49, 55, 70, 77, 125, 175 and the least h at least
  one satisfying the shift. Include the pilot
  counterexample. Require agreement with FLINT,
  the order tests with alternate witnesses, the
  two-projection rule and the exact inert check via
  gcd with \(K^2-1\). Check all small prime divisors
  through 4,096 for the inert and split order rules.
  Measure alternate-witness cases separately and
  keep duplicate labels separate from unique counts.
* At \(m=2^{22}\) take 2,400 orientations in
  conjugate pairs and 2,400 scales. Build the
  Gaussian norms from distinct primes congruent
  to one modulo four through 113, 149, 197, 257,
  337 and 449. Enumerate descending G between
  95% and 100% of \(\lfloor 2^{332192808/(3m)}\rfloor\),
  then lexicographic signs for prime orientations,
  fixing the first and pairing by conjugation.
  Choose the smallest feasible prime cutoff.
  For h=1,5,9,13,17,21 choose the first 2,400 smooth
  D with all prime factors except three up to each
  of the same six cutoffs. Require
  \(2^hD^2G_{\min}\ge2^{332192808/m}\) and
  \(2^h D^2G_{\max}<2^{333192838/m}\).
* Select by the worst of the two [transferred
  prices](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
  relative to its reference. Estimate a common power
  plan using the existing frequent-pair heuristic,
  the [13,246-product transfer](gfn_gaussian_pivots.md#inverse-price-test)
  and conservative upper width, minimum suffix and
  a 128-step mixed allowance for the shared tail.
  Keep 1,570,382 jobs and the existing overheads.
  Report the most favorable prices, even on a miss.
  Explicitly price a positive-test reserve before
  any claim of savings. The arithmetic rates, density,
  survival and verification costs need their own
  checks. A real screen will be fixed separately
  after selecting the grid, before inspecting strikes.

## Accounting conventions before the grid

Use one distinct seed for each oriented Gaussian
prime and one inverse seed for each rational prime,
even if a norm prime also occurs in the scale graph.
Charge 23 modular products per seed (one setup and
22 squares), 192 products for a supplied quadratic
nonresidue, building j and the common shift including
one sign, and one product per node of the existing
[frequent-pair plan](gfn_seed_join.py). Insert the
common shift as a dummy prime in each rational row.
Count no savings for conjugate keys. Finding the
nonresidue, lookup, storage and composite handling
need measurement. These are transfer estimates.

For the shared power include a 128-step mixed
allowance on every initial job as a price proxy,
plus 20 additional maximum-width mixed jobs per
campaign for alternate witnesses and an extra replay.
Show the effect of the allowance on rare positives.
Skip no prime for an inconclusive odd witness.
No credit for the short prefix saved by dividing the
Euler exponent by the odd radical. Use the guaranteed
\(hm/2\) plain suffix. Break ties by smaller h, then
smaller rational prime cutoff.

## A scale with odd prime factors

Let \(m\ge8\) be a power of two and \(h\ge1\). Write
\(\pi=(1+i)^hD\gamma\) with \(3\nmid DG\).
Since \(8\mid m\), \(\pi^m=F\gamma^m\) and
\(N_\sigma={\rm N}(\pi^m+\sigma i)\). In the field
of nine elements \(\pi^m=1\), hence \(N_\sigma=2\bmod3\),
and the shift gives \(N_\sigma=1\bmod4\). A prime
therefore has \(3^{(N_\sigma-1)/2}=-1\bmod N_\sigma\).

Write N for the candidate. Let r be the product of
the distinct odd primes of D and put
\(Y=3^{(N-1)/(2r)}\bmod N\). Check \(Y^r=-1\bmod N\).
For each \(p\mid r\) require
\(\gcd(Y^{2r/p}-1,N)=1\), or an alternate a with
\[
 a^{N-1}=1\bmod N,\qquad
 \gcd(a^{(N-1)/p}-1,N)=1.
\]
For every prime \(q\mid N\), the order of three modulo
q contains the full two-part of \(N-1\). The p-test
gives an order containing the full p-part, possibly
at a different base. Since all orders divide \(q-1\)
and \(F\mid N-1\), every such q is one modulo F.
Every prime N admits the required witnesses by
cyclicity. A failed Euler identity proves compositeness.
A gcd strictly between one and N gives a factor.
A gcd of N can require another witness, and running
out of a search budget leaves the label unresolved.

Suppose \(F>(1+G^{m/2})^2\). A composite N would
equal \((1+Fu)(1+Fv)\) with positive integers u,v,
including when a factor repeats. Comparing coefficients,
\[
 F(uv-G^m)=2\sigma T-u-v.
\]
The right side is less than F, so \(uv\le G^m\) and
\(u+v\le G^m+1\). Now its absolute value is strictly
below F. This forces \(uv=G^m\) and
\(u+v=2\sigma T<2G^{m/2}\), contradicting AM–GM.
Here \(A\ne0\) because \((\gamma/\bar\gamma)^m=-1\)
would give an impossible root of unity in the
Gaussian field. Thus the joint pass is a deterministic
primality certificate. The [relaxed version](gfn_gaussian_scale_price.md)
uses the large margin in this inequality.

## Small tests and a failed single base

The [independent panel](gfn_gaussian_scale.py) used
integer Gaussian squaring, compared the shared powers
to direct modular powers, and checked every primality
conclusion with FLINT. The least h can absorb a power
of two from D. This explains duplicate labels across
different choices of h and D. All counts of primes
below are row counts, without treating duplicates as
independent observations.

| m | Rows | Unique N | Prime rows | Alternate witnesses | Split / inert divisor incidences |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 342 | 304 | 21 | 5 | 234 / 3 |
| 16 | 306 | 272 | 8 | 0 | 215 / 4 |

All five fresh alternate cases were settled by two.
The separate \(m=8,h=3,D=5,\gamma=2+i,\sigma=-1\)
control is prime, and three alone fails its odd test.
The prime-researcher's additional prime-scale panels
covered 1,800 rows and recovered 16 alternates. A
model that drops failures of this odd test risks
excluding actual primes.

## Why the grid is large and distinct

For odd squarefree G take the product of distinct
rational primes congruent to one modulo four.
For each prime select either Gaussian prime above it.
The [generator](gfn_gaussian_scale.py) uses the least
positive x with \(p=x^2+y^2\) and takes \(x\pm iy\).
The choices give \(2^{\omega(G)}\) distinct orientations
modulo units by unique factorization. Pair each with
its conjugate. All m-th powers absorb units. In the
open first quadrant the two orientations in a pair
are related by swapping coordinates. A plus label
on the conjugate is the minus label on the original.

Since \(K/2^h=D^2G\), the squarefree kernel recovers
G exactly, including when D shares factors with G
or is even. Then D is fixed. Distinct K have disjoint
intervals \([(K^{m/2}-1)^2,(K^{m/2}+1)^2]\) because
the consecutive centers in square-root coordinates
differ by more than two. For a fixed K, equal imaginary
parts of two m-th powers on the same circle give equal
powers or negative conjugate powers. The latter would
require an m-th root of −1 in the Gaussian field.
Equal powers mean the inputs differ by a unit, which
has already been removed. This proves distinctness.
The exponent difference at any split factor of G
is ±1 even with shared rational factors, ruling out a
nontrivial Gaussian perfect power of the scaled base.

At the cutoff norms 113, 149 and 197 there were 688,
1,184 and 3,120 possible orientations. The last count
was obtained independently by subset enumeration. Keep
the first 2,400 at 197. The 22 feasible scale designs
covered h=1,5,9,13. No rational cutoff through 449
supplied 2,400 entries in the required strip at h=17
or 21. The best tested cost ratio at each feasible h
was as follows. These are the preliminary fixed-job
proxies with a short tail and a 20-job reserve.

| h | D prime cutoff | Products | Maximum bits | Earlier / slower T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 113 | 9,684 | 332,537,593 | 112,019.818 / 125,400.200 |
| 5 | 113 | 9,247 | 332,656,737 | 111,936.426 / 125,355.977 |
| 9 | 113 | 8,681 | 332,911,991 | 111,877.695 / 125,341.852 |
| 13 | 197 | 9,089 | 333,013,769 | 111,913.359 / 125,415.991 |

At h=9 the permitted scale interval is 3,990,074 to
4,251,909. The independent count gave 3,820 smooth
scales at cutoff 113. Keep 3,990,142 through 4,154,375
in ascending admissible order, 2,400 entries. The
Gaussian side spans 100 norms from 85,236,581 through
88,550,909. In total this gives **5,760,000 distinct
qualifying-size labels**. The axes SHA-256, first all
D as little-endian uint32 and then the oriented
coordinate pairs in the same format, is

~~~text
b606b9866f5be056cb0787913889253b3a85057194113b0e9b0db25e95d08628
~~~

Outward logarithms with 160-bit precision put
\(\log_2 K^m\) between 332,193,015.34936 and
332,911,990.81989. The relative change on adding
the two lower terms is below \(3/K^{m/2}\), so a
\(2^{-90}\) allowance in log base two covers either
sign. Widths are 332,193,016 to 332,911,991 bits.
An independent 88-decimal-digit calculation found
at least 209.18 bits above \(\log_2(10^{99999999})\)
and \(\log_2(F/G^m)>117460.97\). Discovery priority
is unknown for these unresolved inputs.

## Why the screen can share powers

At split primes \(q=1+4mk\), choose \(j^2=-1\).
Use inverse powers of rational seeds to form
\(-j2^{-hm/2}D^{-m}\) and projected Gaussian seeds
to form \((a+bj)^m\). Match both target signs and
recover the conjugate label for the second sign.
The rational product graph has 29 inverse seeds
and one common target, represented internally by
the otherwise unused symbol three. The other graph
has 42 signed Gaussian seeds. The planner encodes
each distinct seed by a separate prime to use the
existing product scheduler. Unique factorization
preserves every word in this encoding.

The two graphs require 3,864 and 2,992 products.
Adding \(71\cdot23+192\) makes 8,681, a **34.46%**
reduction against the 13,246-product proxy. Given
a quadratic nonresidue, a binary power to \((q-1)/4\)
costs fewer than 164 multiplications at these widths.
The shift for h=9 uses powers of the supplied inverse
of two and fits the remaining 28. Rational inverse
starts can use the [small modulus tables](gfn_anchor_screen.md#product-construction-and-costs).
A projected small Gaussian factor requires one
scalar multiplication and an addition. The count
does not measure nonresidue search, additions, accesses,
composite positions, or a device implementation.
The [physical screen](gfn_gaussian_scale_screen.md)
checks every key at the first 313 split primes. The
[full price](gfn_gaussian_scale_price.md) supersedes
the initial proxies above.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_scale.py
~~~

The first local run stopped on a missing FLINT
squarefree helper after 1.60 CPU / 8.35 wall seconds.
The corrected check uses prime multiplicities and the
complete pilot took 5.79 CPU / 11.19 wall seconds,
peak RSS 85,966,848 bytes. The independent small
witness and prime-scale width runs used 1.08 CPU /
1.84 wall seconds, peak 34,013,184 bytes. No GPU,
cloud or full-width primality tests.

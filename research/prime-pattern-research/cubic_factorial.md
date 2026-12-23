# Translating a cubic factorial

## Protocol · 2026-12-16

For the [cubic parity](cubic_unit.md) set
\(F_m(X)=\prod_{j=0}^{m-1}(X-j)\). In the algebra
\((\mathbb Z/N\mathbb Z)[X]/(X^3-c)\) its norm is
\(\prod_{j=0}^{m-1}(c-j^3)\). At \(m=N\) it is a unit
exactly when the proposed parity is one. Try the identity
\(F_{2m}(X)=F_m(X)F_m(X-m)\), plus an extra factor
for odd lengths. The desired bit costs at most 0.86179
seconds in the single-anchor scenario. Charge all
translations, the norm and final gcd.

* Test ordinary doubling with the remainder taken after
  every step, compared to exact unreduced translation.
  Try keeping the remainder modulo \((X^3-c)^h\)
  through \(h=1,2,4,8\). Check whether the final unit
  bit survives even when the polynomial is wrong.
  Separate noncubes on prime inputs, local cubes,
  ramification, nonunits and composites. A selector
  needs to behave correctly on its successful anchors
  and every twist used after them. Track both spurious
  passes and lost prime paths. Verify the closed
  determinant for the norm against direct multiplication
  and against the product of the scalar values.
* Can a finite linear translation table evaluate the bit?
  For prime \(p=1\bmod3\) and nonzero cube \(c\), set
  \(H_m(t)=1\) when the product of \((t+j)^3-c\)
  for \(0\le j<m\) is nonzero modulo \(p\). At
  \(m<p/3\) there are between \(m\) and \(3m\) zero sites.
  Try proving full rank over \(\mathbb F_p\) for
  \(H_m(i+j)\) on all translates, and at least
  \(p/(3m)-1\) over the binary field. Test also the
  smaller set of translates actually needed by a single
  doubling computation. A rank bound on arbitrary shifts
  alone cannot settle a single scalar evaluation.
* Use all odd \(5\le N<128\), \(0\le c<N\), all
  lengths used by binary doubling to \(N\), plus
  \(m=1,\ldots,8\) as exact controls. For the rank
  test take every prime \(7\le p<128,\ p=1\bmod3\),
  every nonzero cube and \(m=1,2,4,8,16,32\)
  below \(p/3\). Compare the circulant gcd formula with
  literal elimination on a small subset. Test explicit
  translation failures and characterize their cause.
  For the 25 reused TF64 inputs, compare the corrected
  cubic selector at seed 20261216 with a reduced-state
  attempt, uniform and TF997, including V proof and
  U replay. Count any incorrect signs and measure all
  setup and wasted calls. Preserve the reserved sets.
* If early reduction fails, seek an exact method using
  the special \(N+1=k2^n\) rather than enlarging the
  scan. Investigate shifts preserving the cubic ideal,
  compression by affine symmetries and interval coverage
  by all three roots. Reject any input-only speed claim
  that still presupposes the local roots or factors.

### Refinement before measurement

* Define the recurrence precisely. Start with \(F_1=X\)
  (also support the empty product), take successive binary
  prefixes of \(N\), reduce after every doubling in the
  monic ideal \((X^3-c)^h\), and if needed append the last
  linear factor \(X-2m\). Compare the complete remainders
  to literal multiplication and the final unit status to
  direct products. On the small grid implement \(h=1\)
  separately with three coefficients and compare signs
  on every actually requested query, including spurious
  anchor successes, using the existing zero correction.
  Also recompute the grid's complete exact selector for
  the unmodified unit parity. Charge factor-based diagnostics
  separately from the candidate-only approximation.
* For the \(i\)-th level of a prime \(p=k2^n-1\) binary
  schedule, study offsets \((m+1)a-\operatorname{popcount}(a)\)
  for \(m=\lfloor p/2^i\rfloor,\ i\le n\).
  Compare matrices on pairwise sums of offsets, the actual
  single-run offsets split into two disjoint sets of bits,
  and a common table of the actual offsets against all
  cube arguments. Prove or refute the proposed rank gap
  using the vanishing sets of translated products. On
  all \(7\le p<128,\ p=1\bmod3\) test every
  \(1\le i\le v_2(p+1)\) with \(m\ge1\).
* For a fixed prime, challenge the one-bit obstruction
  with rational circuits on a fresh uniform \(c\), allowing
  arbitrary preprocessing independent of \(c\), adaptive
  zero tests and Jacobi observations. Bound the degree
  and number of paths needed for an advantage over the
  constant noncube guess. Test the mixed-character bound
  on tiny primes at powers, products and degenerate roots.
  Include the one-sided nature of missing a cube and
  whether an approximate word can pass all challenges
  on a genuinely prime input. Keep the result separate
  from the performance of a selector on composites.

### Extensions after the first remainder controls

The four truncated lengths all gave spurious unit answers,
but none lost a true unit at the final length below 128.
Try to prove this one-sided property for \(h=1\). In the
other direction, bound the number of missed cubes at the
first inaccurate doubling on every target prime for every
\(h\le750000\). Check the degree argument on integer
polynomials for the first few \(h\), including all possible
first crossing lengths. Inspect whether those early misses
can be repaired later. Keep the constant answer one as a
negative control for the short-circuited selector.

For an exact shortening test the product of \(x^6-c^2\)
for \(1\le x\le\lfloor N/3\rfloor\), guarded by \((c,N)=1\).
Also try restricting the original product to \(x=1\)
or \(((x^2+x+1)/N)=1\). Test all \(N=7\bmod24\) through
1,023 and all \(c\) including nonunits. For every prime
in that class below 128 check whether any nonsplit
quadratic-sign half-orbit meets all nonzero cubic fibers,
and verify the projective stabilizer of \(X^3-c\) on a
small exhaustive modulus. Require a quantitative bound
for large primes before retiring these fixed covers.

The prime-only circuit experiment will also allow interval
and ordinary binary digit observations on field registers.
Count the whole product of Fourier norms before expanding
a path, using a mixed additive and multiplicative character
sum. Test the Fourier bounds for all 1-bit and threshold
queries through prime 127. Include exact rational checks
of the exponent losses at the original target. The desired
result concerns computing the parity on fresh arguments.
It cannot by itself rule out an unrelated prime selector.

### Further checks after the seeded reduced run

At \(h=1\) the shortened decision rule kept 18 primes and
lost 127. Inspect its first bad challenge. Try also requiring
the actual sum of all three answers to be two, on the same
seeded grid, using the reduced evaluator and the constant
control. Check the correction of an early missed cube at
\(p=13,c=12\) through the last extra factor.

For projective transformations enumerate both fields
7 and 13. Include the subgroup condition \(S^3=(\mathbb
F_p^*)^3\) for every multiplicative subgroup in the
small split-prime range. Check the easily computed
quadratic signs and the signed interval separately.
In the circuit comparison include register-to-register
comparisons, using the exact carry identity for their
Fourier expansion. Test every pair through 127 and
include mixed rational phases \(0,x,1/x,1/(x-1)\)
against \(1,x^j,(x-1)^j,x(x-1),(x-1)(x-2)\)
for \(j=1,\ldots,6\) on each split prime.

## Remainders and the failed control

The multiplication matrix of \(a+bX+dX^2\) has columns
\((a,b,d),(cd,a,b),(cb,cd,a)\), hence determinant
\(a^3+cb^3+c^2d^3-3cabd\). Multiplicativity proves the
norm formula for \(F_m\) over any of the rings here.
Reduction commutes with multiplication. Translating a
discarded multiple of \(X^3-c\) introduces the different
factor \((X-m)^3-c\).

**One direction survives at \(h=1\).** At a true unit
each \(p\mid N\) gives a field since \(X^3-c\) is
irreducible there. A nonzero polynomial of degree below
three stays nonzero after any translation and is a unit
in that field. Induction through all multiplications
and linear factors therefore preserves a true final
unit. On prime inputs a genuine noncube anchor with
a nonzero challenge has two true ones. Adding a third
one still passes the shortened rule, which trusts an
initial pair of ones. A spurious anchor breaks this
argument. A literal sum-of-three check also fails in
the presence of a third one.

[Polynomial controls](cubic_factorial.cpp) used all
4,092 final arguments, including 568 true units on
primes and 60 on composites. Both determinants matched
direct scalar products on all 47,403 lengths for each
\(h\) with exact translation. The two middle error
columns below concern the final unit bit.

| \(h\) | Wrong final remainder | Wrong final norm | Spurious unit on prime | On composite | Lost final unit | Spurious / lost across lengths |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3,992 | 2,805 | 897 | 81 | 0 | 3,254 / 178 |
| 2 | 4,038 | 2,469 | 850 | 46 | 0 | 1,752 / 28 |
| 4 | 3,952 | 2,116 | 705 | 8 | 0 | 1,103 / 11 |
| 8 | 3,520 | 1,591 | 472 | 0 | 0 | 593 / 7 |

First spurious units \((N,c,\text{computed norm})\)
were \((11,2,3),(13,5,5),(29,2,4),(53,3,48)\), all
with true norm zero. No final bit errors occurred for
nonunit arguments or \(3\mid N\) here. The intermediate
unit losses include incomplete intervals with roots
outside the interval. The field argument need not apply
to those. At \(p=13,c=12\) the reduced length six misses
the root 4, then the last factor at 12 restores zero.

**First inaccurate doubling.** Here is a uniform
counterexample to preserving *every prefix* at the
target, developed with the independent binary review.
Fix \(1\le h\le750000\), let \(m\) be the first
prefix at least \(3h\), so \(m<6h\). Its remainder
\(R(Y,c)\) is exact. Put
\(g(X)=R(X-m,X^3)\). Write \(F_m=R+(Y^3-c)^h Q\).
After the substitution \(Q\) has degree \(m-3h\)
and leading coefficient \(\binom{\lfloor m/3\rfloor}h\).
Indeed expand each \(Y^{3q+b}\) as
\(Y^b\sum_j\binom qj c^{q-j}(Y^3-c)^j\). Only
\(j=h\) from the leading monomial contributes at
that degree after dividing, as the substituted cubic
difference has degree two. Thus \(F_m(X-m)-g(X)\)
has degree \(m-h\) and \(g\) is monic of degree \(m\).

Among integers \(m\le r<2m\) at most \(m-h\) are
real zeros of \(g\). An additional vanishing norm at
\(c=r^3\) costs two nonreal conjugate roots of \(g\)
at \(\omega r,\omega^2 r\), where \(\omega^3=1\)
and \(\omega\ne1\). At least \(\lceil h/2\rceil\)
cubes therefore have a nonzero integer norm. At any
of the three arguments the truncated monomial is
bounded by \((3m)^b(43m^3)^q\le(4m)^{3q+b}\)
by the binomial expansion. Summing absolute coefficients
gives at most \(\prod_{j<m}(4m+j)<(5m)^m\). The norm
is smaller than \(2^{330750000}\) in absolute value
since \(5m<2^{24.5}\). Every nonzero such norm remains
nonzero at every target prime. The unshifted block
and optional last factor also miss these cubes since
their nonzero differences are at most \((2m)^3\).
The true next prefix vanishes. This result concerns a
fixed \(h\) before choosing \(c\). Later steps can
repair a miss.

[Independent arithmetic](cubic_factorial.py) found all
1,197 prescribed cubes missed over the integers at
63 crossing lengths with \(1\le h\le6\). Direct
three-coefficient updates reproduced the 978 spurious
units at \(h=1\).

### Reused TF64 grid

The corrected [decision rule](cubic_unit.py) used the
original words, replacing zero challenges by one.
All selected primes had a V proof and U replay. Times
in ms include shared preparation and downstream work.
Separate labels and transcript diagnostics cost 0.043
and 2.479 ms. The small timings vary between runs.

| Method | Calls | Twist products | Tests | Primes | Recall | Lift | ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 0 | 0 | 25 | 19 | 100% | 1 | 0.120 |
| TF997 | 0 | 0 | 19 | 19 | 100% | 1.316 | 0.207 |
| Exact with factors | 1,074 | 631 | 19 | 19 | 100% | 1.316 | 0.755 |
| Reduced | 902 | 450 | 18 | 18 | 94.74% | 1.316 | 5.543 |
| Constant one | 1,025 | 500 | 25 | 19 | 100% | 1 | 0.505 |
| Reduced, all three | 138 | 72 | 0 | 0 | 0% | undefined | 0.893 |
| Constant, all three | 100 | 50 | 0 | 0 | 0% | undefined | 0.078 |

The reduced rule had 322 spurious ones including 240
on primes and ten false anchors across all inputs.
At 127 it accepted the cube 33 as an anchor and later
rejected the two zeros at 20 and 25. These are diagnostic
results on a reused finite grid. No sampling interval or
transfer claim follows. Even one product per binary step
would consume about 25.72 modeled T4-days per query.

## Which translation tables are large?

Fix a split prime and a nonzero cube. For \(m<p/3\)
the stated circulant has full rank in characteristic
\(p\). Its polynomial is nonzero at one and
\(X^p-1=(X-1)^p\). Over any field the complement has
at most \(3m\) ones per column and no empty rows. A
basis of columns must cover every active row, giving
rank at least \(\lceil p/(3m)\rceil-1\) for the original
matrix after subtracting the all-ones matrix.

At depth \(i\le v_2(p+1)\), write \(M=2^i\),
\(D=(p+1)/M,\ m=D-1>0\). Successive right branches
add \(\lfloor p/2^j\rfloor\) at depth \(j\). Thus
\(s_a=Da-\operatorname{popcount}(a)\), \(0\le a<M\).
The length-\(m\) blocks are disjoint. Three distinctions
matter for a lower bound.

* Across all cube arguments the table \(H_m(s_a,c)\)
  has complement weight at most three per column. All
  rows contain a nonzero site in their block except
  possibly the singleton at zero. Hence its rank is
  at least \(\lceil(M-1)/3\rceil-1\).
* For a fixed cube the same sparsity holds for each
  row and column at pairwise sums \(s_a+s_b\). If
  \(D>6i+2\), every row of the complement is active.
  Indeed the gaps after consecutive blocks, including
  the final gap, are of the form \(Dj-q\) with
  \(1\le j\le M,\ 2\le q\le i+1\), by subtracting
  adjacent starts. After any row shift all gaps lie in
  \(Dj'-q'\) with \(1\le q'\le2i+1\). Wrapping
  modulo \(p=DM-1\) reduces \(q'\) by one. The three
  positive roots sum to \(\ell p,\ \ell=1,2\). All
  three being in this envelope would make
  \(\sum q'-\ell\) a multiple of \(D\) in
  \([1,6i+2]\), impossible. Thus rank is at least
  \(\lceil M/3\rceil-1\). The hypothesis holds at
  \(i=n-31=332192776\) even for \(k=1\).
* Those pairwise sums extend beyond one schedule.
  Splitting a single run's branch indices into disjoint
  sets of bits gives at most three zeros **in total**,
  hence rank at most four. On the finite starts a
  polynomial of degree at most three could even encode
  the zero locations if they were known. The rank result
  limits linear tables, leaving nonlinear zero tests open.

In a different model hiding \(c\) and exposing only
interval-unit answers, the all-unit path must inspect
a union of at least \((p-1)/3\) sites for an exact
answer. Otherwise an unvisited cubic fiber produces
the same answers as a noncube. This holds for adaptive
intervals. [Rank checks](cubic_translation.py) covered
1,502 circulants with 850 full binary ranks and 34 literal
eliminations over both fields. There were 714 pairs
of schedule tests, including 402 covered by the gap
bound, and 31 common tables with 24 of full row rank.

## Exact covers and symmetries

**Signed intervals.** For a unit \(c\), testing the
product of \(x^6-c^2\) for \(1\le x\le\lfloor N/3\rfloor\)
is sufficient. A composite's prime divisors are each
at most \(N/3\). On a prime, if there are roots, their
sum is a multiple of \(p\), so they cannot all be strictly
between \(p/3\) and \(2p/3\). The guard handles nonunits.

This length is sharp to \(O(\sqrt p)\) for signed initial
intervals. Take a primitive cube root \(\omega\bmod p\).
The determinant-\(p\) lattice \(v=\omega u\bmod p\)
has a nonzero vector with \(|u|,|v|\le\sqrt p\) by the
planar lattice box theorem. Put \(w=-u-v\). The vector
\((u,v,w)\) and its cyclic shift are independent over
the reals in the sum-zero plane, since a real eigenvalue
of the shift would have to be one. Starting at
\((0,0,p)\), round both coefficients for the displacement
to \((p/3,p/3,p/3)\) in this basis. Each coordinate of
the resulting integer point differs from \(p/3\) by at
most \(3\sqrt p/2\). The three coordinates form one
orbit modulo \(p\), positive and below \(p/2\) for
large \(p\). A shorter signed scan can miss the orbit.

**Jacobi cover.** Use \(Q(x)=x^2+x+1\) and all
\(x\) with \((Q(x)/N)=1\), adjoining \(x=1\).
For \(c=0\bmod p\) use zero and for \(c=1\bmod p\)
use one. At any split prime with other roots, the
three values of \(Q\) multiply to \((c-1)^2\), so
at least one has positive sign. Lift that root with
zero at all other primes. At an inert prime the unique
root has \(Q\ne0\). If its sign contributes a minus
after exponentiation there must be another inert prime
of odd valuation since \(N=1\bmod3\). Tune that sign
using \(\sum_x(Q(x)/p)=-1\) for an odd prime away from
three. CRT supplies the required site. This is a cover
of *local* roots, sufficient for the gcd.

**Projective maps.** Over a field of characteristic
above three with \(c\ne0\), clearing denominators for
\((aX+b)/(dX+e)\) to preserve the cubic ideal gives
\(a^2b=cd^2e,\ ab^2=cde^2\). Invertibility forces
\(ab=de=0\). The only maps are \(uX,\ u^3=1\) and
\(u/X,\ u^3=c^2\). The latter supplies the root \(c/u\).
A multiplicative subgroup of index \(r\) can cover all
nonzero cube values only if \(\operatorname{lcm}(3,r)=3\)
and the cubing map on that subgroup reaches all cubes,
equivalently \(r=1\) or \(r=3,\ 9\nmid p-1\).
At the optimal size its product gives, up to sign,
\(c^{(p-1)/3}-1\), still a long exponent.

The nonsplit projective torus acts regularly on
\(\mathbb P^1(\mathbb F_p)\) by multiplication in
\(\mathbb F_{p^2}^*/\mathbb F_p^*\). A proper subgroup
orbit covering all nonzero cubes needs at least
\((p-1)/3\) points. For large \(p=7\bmod24\), only
index two fits since \(3\nmid p+1\). Its two cosets
are the two quadratic signs of a nonsplit quadratic
form, by the norm to \(\mathbb F_p^*\). In particular
the pure two-part for odd part at least five is too small.

For any such form, the projective quadratics at
\(x,\omega x,\omega^2x\) have disjoint root pairs.
A rotation taking one root to its conjugate would
square to a stabilizer, impossible for a nonzero
point of order-three orbit. The three single sign sums
on the projective line vanish. Pair products have
absolute sum at most \(2\sqrt p\) and the triple at
most \(4\sqrt p\), by the genus-one and genus-two
double covers. Expanding the three sign indicators
therefore gives at least \((p+1-10\sqrt p)/8-2\)
nonzero affine starting points with all three signs
opposite to either specified half. Thus even this
index cannot suffice at the target.

[Cover controls](cubic_cover.py) found agreement on
21,973 arguments over 43 moduli including 22 composites,
2,093 nonunit arguments and 7,832 true units. The
two tests used 7,310 signed pairs and 10,135 Jacobi
sites across moduli. Among 125 multiplicative subgroups
nine proper ones covered. Of 33,642 nonsplit halves,
the numbers covering all cubes at 7, 31, 79, 103 and
127 were respectively 36, 240, 0, 51 and 0. In 28,224
projective checks there were exactly 72 preserving actions.
Listing even the minimum \((p-1)/3\) individual sites is
infeasible. These arguments still allow other implicit
products or a cover chosen from the argument itself.

## Fresh-argument circuit bound

Fix a prime \(p=1\bmod3\) and take a fresh uniform
\(c\in\mathbb F_p^*\). Allow arbitrary preprocessing
independent of \(c\), path-dependent field constants,
free linear operations and a bounded adaptive procedure.
Freeze any external coins. Charge at most \(M\)
multiplications or divisions, \(Q\) Legendre tests,
\(Z\) zero tests, \(I\) fixed interval queries, \(B\)
individual ordinary bits and \(J\) comparisons of
canonical field representatives on each path. The
output decision must be determined by those observations.
Let
\[
\begin{aligned}
D&=2^M,\quad P=2^{Q+I+B+J},\\
L&=(2+\log p)^I(3+\log(2p))^{2B}
       (4+1.5\log p)^J,\\
\epsilon&=\frac{P}{p-1}\big(2(M+Q+Z+1)D+
                   4(Q+2)DL\sqrt p\big).
\end{aligned}
\]
For either cubic character \(\chi\) and any output event
\(A\), \(|\mathbb E\,\chi(c)1_A|\le\epsilon\).

**Paths.** Keep all saved field expressions over a common
denominator including the observed registers. A product
squares that denominator and a quotient multiplies it
by the divisor numerator. Update the other numerators
accordingly. All degrees at most double per gate.
Identically zero tests are deterministic, and any
specified division-by-zero convention can use its
fixed exceptional output in that case. Otherwise remove
the roots of tested nonzero polynomials, divisor
numerators and denominators. On a generic path they
cost at most \((M+Q+Z+1)D\) sites. There are at most
\(P\) such paths. Charge all inputs taking a nongeneric
branch at their first exception, then charge each
generic leaf's exceptional sites once more when
extending its indicator. A sign factor extended to a
zero takes value \(1/2\), so the unexpanded indicator
is bounded by one. The bound allows adaptively chosen
registers, constants and query types.

**Fourier costs.** For the normalized discrete Fourier
transform the absolute sum of coefficients of an
interval modulo \(r\) is at most \(2+\log r\). This
follows by summing the geometric bound
\(1/(2\min(j,r-j))\) away from zero. A nonconstant
bit is an interval modulo \(2^{b+1}\le2p\).
Each of its Fourier exponentials on the \(p\) canonical
representatives has absolute coefficient sum at most
\(3+\log p\) on the field. The two nearest frequencies
cost at most two combined, and the two at each further
distance \(k\ge1\) cost at most \(1/k\). This gives
the bit term, including complements. For two field
values let \(\rho(u)=[u]_p/p\). Then
\(1_{[u]_p>[v]_p}=\rho(v-u)-\rho(v)+\rho(u)\).
The nonconstant Fourier coefficients of \(\rho\) have
size at most \(1/(4\min(j,p-j))\), giving the stated
comparison cost including complements. Each Legendre
sign indicator has expansion of absolute weight one.

**Mixed sums.** On one expanded path each term, away
from the removed poles, has the form
\[
 \chi_6(c^e F(c)^3)\exp(2\pi i G(c)/p),\qquad e=2,4 .
\]
Here \(\chi_6\) has order six. A quadratic sign of
a fraction uses the product of its numerator and
denominator, so \(\deg F\le2QD\). The linear combination
of register phases \(G\) has one common denominator
and rational-map degree at most \(D\). The multiplicative
character has nontrivial tame ramification at zero
since \(e+3v_0(F)\) is nonzero modulo six. The additive
factor cannot cancel this tame character. In particular
even a degenerate additive phase is allowed.

For clarity, apply the Weil bound for a rank-one
character sum on the projective line with zero, infinity,
the zeros of \(F\) and all common denominator roots
deleted. There are at most \(2QD+D+2\) punctures and
the total Swan conductor is at most the pole degree
\(D\) of \(G\). Geometric nontriviality kills the
degree-two compactly supported cohomology. The Euler
characteristic formula bounds the remaining dimension
by the number of punctures minus two plus the Swan
conductor. Thus \(4(Q+2)D\sqrt p\) is conservative.
At zeros of \(F\) each corresponding term already
vanishes. Summing with the Fourier weights and adding
the exceptional sites proves the estimate. The
prime-researcher agent independently checked the
ramification, path and comparison arguments.

**Decision consequence.** For \(A\) meaning “cube”,
the success probability equals
\(2/3-\Pr(A)/3+(4/3)\Re\mathbb E[\chi(c)1_A]\).
If the detector never declares a noncube to be a cube,
it catches at most \(3\epsilon\) of actual cubes.
With a fixed genuine anchor, identifying which of
the three twists is a cube succeeds with probability
at most \(1/3+2\epsilon\), by applying the bound to
the three output events of the whole procedure.

On a TF28 prime, \(Z\le2^{64}\) and
\(M+Q+29I+57B+30J\le166096192\) give
\(\epsilon\le2^{-179}\). The historical price for
that many full products alone is 12.86 T4-days.
Only 128 such products fit 0.86179 seconds. The bound
charges information from observations separately, so
it supplies no universal time lower bound for arbitrary
integer code, uncharged lookups, known arguments,
or a composite selector that guesses consistent triples.
[Finite checks](cubic_circuit.py) tested 1,751 thresholds,
176 bits, 138,834 comparisons and 840 mixed sums. The
small sums are numerical consistency checks. The
target exponent losses use rational inequalities.

## Reproduction

~~~sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror cubic_factorial.cpp -o /tmp/prime-cubic-factorial-332192807
/usr/bin/time -l nice -n 15 /tmp/prime-cubic-factorial-332192807
/usr/bin/time -l nice -n 15 python3 -B cubic_factorial.py
/usr/bin/time -l nice -n 15 python3 -B cubic_unit.py
/usr/bin/time -l nice -n 15 python3 -B cubic_translation.py
/usr/bin/time -l nice -n 15 python3 -B cubic_cover.py
/usr/bin/time -l nice -n 15 python3 -B cubic_circuit.py
~~~

Apple M4, Apple clang 21, Python 3.14.6. The six
recorded runs took about 1.34 CPU seconds and 1.57
seconds summed wall time, excluding compilation.
Peak RSS was 22.7 MiB or less per process. A preliminary
Python selector run added 0.24 CPU seconds. No target
tests, GPU time or Colab resources were used.





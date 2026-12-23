# Capped interval checks and a sharper occupancy bound

## Protocol · 2026-12-19

Replay the [capped interval readers](prime_norm_saturated.md)
under the original accepted guard law and on reduced examples.
For the stated \(.00109,\ .0002872\) check the skip
and both-child schedules by rational arithmetic with
3 through 12 reads. Check all dyadic widths through
\(2^{21}\) and all potentially feasible integer skip
widths. Charge the ceiling of the actual number of
blocks and only one successful bisection. Test a
variant with the stronger occupancy bound below,
requiring all losses and proof costs to stay in the
same calendar.

Try the converse convolution to the initial half-sieve
argument, using the harmonic sum over products of two
inert-supported integers and the signed character
on the remaining factor. Average the cutoff over a
logarithmic interval of length 10,000. Compare the
whole square of the harmonic sum with the part below
the product cutoff using logarithmic differentiation.
The prime-researcher review suggests a shifted square
root bound on the cumulative mass. Check the resulting
disk area with \(C=50\), shift 75,000, the
[sharper norm mean](prime_norm_wheel.md) and the
actual wheel ratio. Test the original constants and
both refinements separately.

* Check the local coefficient identity on every integer
  through 4,096 for the wheels 6, 30 and 330. Test
  the logarithmic derivative identity and the
  rounded cumulative comparison on the same panels.
  Verify the integrated harmonic tail estimate,
  including cutoffs below one. Test the squarefree
  weights at sieve cutoff 55 for inert primes 5, 11
  and 17. Check the quadratic form of the weights,
  every divisibility majorant and the CRT progression
  remainders with two guard classes on each of two
  guard primes. Include duplicate and incompatible
  exclusions, and a negative control without squares.
* On the [old norm panels](prime_norm_tree.py) use
  disjoint bands of maximum label bit length at
  most 16, 17 through 22 and above 22. Include
  the first passing anchors of the
  [two-band examples](prime_norm_wheel.py) through
  wheel 440. Test direct coordinates, character
  counts and FLINT primality on identical labels.
  Use widths 1, 2, 3, 4, 7 and 8 and test a shorter
  last block, omitted multiples, false singleton,
  exact budget exhaustion, mixed prime losses and
  all occupied branches. Compare the old coordinate
  tree and the true parity bitmap. Check collision
  charges for every prime in the full panels, including
  signed slot gaps when re-indexing by the first label.
  Require all true prime losses to have an explicit
  debit. No interpolation of toy rates.
* Count the worst-case coordinate work of the actual
  reduced interval reader. A lower request cap is useful
  only if the corresponding predicates can be obtained
  at their new all-in price. The proof-only sieve sums
  receive no algorithmic speed credit.

## Paired variant and independent slopes · before the run

Use the [two-form conditions](prime_norm_joint.md) as
a separate arm. On each of the same panels intersect
the first form with positive \(u^2+6v^2\) at the same
label. Check against independent coordinate enumeration.
Count a product of multiplicities per slot. Compare
to multiplying two interval totals, which can include
cross terms. Check every jointly represented label for
even valuations at the three toy inert classes and
test the second square sieve including fourth powers.
Verify the numerical constant with rational powers.

For both the ordinary and paired readers compare the
fixed common slope with drawing independently for
each read. Charge a new slope even if the run stops
early. For both designs minimize the cap over constant
width, including all integer widths that meet the
probability floor. Check that the smallest cap satisfies
the floor and that the first wider infeasible width fails.
Use the same 64-try cap for each anchor. Price the
time per interval and the explicit list sizes separately.
Hold data generation, proof, stop on the first singleton,
loss and reserve assumptions fixed.

## Local control · before its run

Try to answer the joint query by testing local feasibility
on every label. Check [the obstruction](prime_norm_joint_local.md)
by enumerating both primitive solution sets through powers
of 2 and 3 up to 512 and first and second powers of the
primes 5, 7, 11, 13, 17, 19. For the strike comparison
use all starts of a full period of 7, 11, 13 and 17 with
five consecutive positions. Check every subset of slots,
the complete avoidance formula, all-hit upper bound,
clipped prefixes and Bonferroni endpoint errors. Include
a step divisible by one of the primes, with and without
a common divisor. Verify physical losses by rational
comparison. Require at least one locally surviving toy
label with no actual paired witness. Compare the cost of
the explicit implementation with the all-in query ceiling.

## A smaller one-form occupancy bound

Keep \(D=2^{83048000}\), \(t=\log D>57550000\),
the indicator \(f\) of integers supported on inert primes
off the wheel, \(\chi=\chi_{-3}\), \(c_m\), \(G\) and
\(L=L(1,\chi)>.60459\) from the [original
sieve](prime_norm_saturated.md). Write
\[
 F(s)=\sum_{n\le e^s}\frac{f(n)}n,\quad
 B(t)=\sum_{ab\le D}\frac{f(a)f(b)}{ab},\quad
 \nu=\mu m/\varphi(m)<1.1157479967(28.93).
\]
The last factors follow from the [outward norm
product](prime_norm_wheel.md) and [wheel
census](prime_shared_inverse.md). The Dirichlet
convolution identity
\[
 f*f*\chi*c_m=\mathbf1*w,\qquad
 w(n)=[n=a^2,\ f(a)=1\text{ for some integer }a>0]
\]
holds coefficientwise. A wheel or split prime gives
\((1-z)^{-1}\) on both sides. An inert prime off the wheel
gives \((1-z)^{-2}(1+z)^{-1}
=(1-z)^{-1}(1-z^2)^{-1}\).

Take harmonic sums through \(e^s\) and average over
\(t-T\le s\le t,\ T=10000\). The right side contributes
at least \(t-T/2\) by the term \(a=1\). Holding the
arguments of \(f,f,c_m\) fixed with product \(b\),
the inner sum over \(\chi\) vanishes for \(s<\log b\)
and is at most \(L+2e^{-(s-\log b)}\) thereafter.
The exponential term contributes at most \(2/T\) on
average. Positivity of \(c_m\) and \(L\sum c_m(n)/n=\nu\)
now give
\[
                t-T/2\le B(t)\nu(1+2/(TL)).
\]
Using \(B(t)\le F(t)^2\le G^2\) already bounds the
complete mean including the \(2^{-21}\) square allowance
by .000749552.

### Accounting for the product cutoff

For \(s\ge0\) let \(A(s)\) be the sum of \((\log p)/p^j\)
over inert prime powers \(p^j\le e^s\) off the wheel.
Then \(|A(s)-s/2|\le C=50\). In detail, write
\(P(x)=\sum_{n\le x}\Lambda(n)/n\). The elementary
binomial and logarithmic sum estimates in the
[fourfold proof](prime_norm_joint.md) give
\(\log x-2\le P(x)\le\log x+4\) and
\(\left|\sum_{n\le x}\chi(n)\Lambda(n)/n\right|<20\).
Their half difference counts odd powers of inert primes
and assigns half weight at three. Remove three at cost
below one. Add even powers at cost below three by
\(\sum_{n\ge2}2\log(n)/n^2<3\). Removing the wheel costs
at most \(P(2^{27})+3<26\), including higher powers of
its primes. These errors sum to less than 50.

Put \(I(s)=\int_0^s F(v)\,dv\). Expanding \(\log n\)
over prime powers gives
\[
 sF(s)-I(s)=\sum_{n\le e^s}\frac{f(n)}n A(s-\log n),
 \qquad (s-C)F(s)\le\tfrac32 I(s)\le(s+C)F(s).
\]
For \(\eta=75000\) integrate \(I'/I\ge3/(2(s+C))\)
from \(v=\max(s,\eta)\) to \(t\). Use monotonicity
\(F(s)\le F(v)\), the lower inequality at \(v\)
and the upper one at \(t\). For \(0\le s\le t\)
this yields
\[
 F(s)\le F(t)\frac{\eta+C}{\eta-C}
                 \sqrt{\frac{s+\eta+C}{t+C}} .
\]
After replacing the numerator under the root by its
positive part this upper cumulative function dominates
the measure of \(dF\) truncated to \([0,t]\) on the
entire real line. Replace the two measures successively
in \(B(t)\). Each section with the other variable fixed
is a lower half-line. In coordinates
\(\sqrt{s_i+\eta+C}\) the majorant integral is the area
of a quadrant disk times a constant density, so
\[
 B(t)\le F(t)^2\left(\frac{\eta+C}{\eta-C}\right)^2
          \frac\pi4\frac{t+2\eta+2C}{t+C}.
\]
Using \(\pi<3.141592654\) bounds the mean with squares
by .000666080. Substitution into the guarded bounds
(1)–(4) of the original sieve gives \(p_*=.0006661\),
\(h=.0001755\). These arguments control how often an
interval can hide a prime by a second occupation.
They require neither a numerical fit nor independence
of different positions in a row.

## Independent slopes

For the paired reader use [the fourfold
proof](prime_norm_joint.md), including its second
square sieve, \(p_*=.000018,\ h=.000004743\).
One positive point of each form on the **same** label
is a singleton pair. Every prime is such a singleton.
An erroneous composite submission requires an ordinary
singleton in both designs.

Write \(a_B=\max(0,u-c/2-(B-1)h)\) for the per-read
floor from the original collision argument. With
independent fresh slopes, independent proposal streams
and at most \(q\) reads the ideal row successes are
independent, giving
\[
 P_{\rm fresh}\ge1-(1-a_B)^q
                  -q\epsilon-.002002-2^{-60}.
\]
This statement concerns independent draws from a
fixed deterministic population, even when possible
sets of labels overlap. Charge a failed proof on
any composite singleton as a stop. The debits include
the 64-try anchor sampler and proof-distance errors.
Each slope is uniform among exactly \(2^{166096785}\)
choices and needs a new setup. At \(q=6\) the packed
randomness cap becomes 8,097,219,949 bytes, generated
progressively. The common-slope comparison keeps the
geometric sum in (5) of the [original
reader](prime_norm_saturated.md).

The [rational replay](prime_norm_saturated.py) finds
the last feasible width and checks its successor, then
minimizes \(q\lceil l/B\rceil+\lceil\log_2 B\rceil\)
over every feasible integer width. It selects the smaller
width on ties. Only one descent occurs across the whole
run. It also checks every dyadic width and the cap in (6)
for both-child traversal with a shared slope.

| Occupancy argument | Both children | Shared skip | Fresh skip | Fresh dyadic skip |
|---|---:|---:|---:|---:|
| Original | 579,449 | 50,668 | 30,477 | 36,873 |
| Averaged cutoff | 419,341 | 34,964 | 20,986 | 24,585 |
| Disk | 379,762 | 31,034 | 18,628 | 20,489 |
| Two forms | 15,767 | 854 | 519 | 654 |

| Schedule | Reads | Width | Net floor, rounded down | All-in seconds per request |
|---|---:|---:|---:|---:|
| Disk shared | 5 | 338 | .50224823 | 518.55–568.47 |
| Disk fresh | 6 | 676 | .50202799 | 863.91–947.06 |
| Joint shared | 5 | 12,484 | .50205985 | 18,844.24–20,657.97 |
| Joint fresh | 6 | 24,967 | .50219107 | 31,007.68–33,992.12 |

The joint fresh design uses 84 roots per read, including
the partial last root, and 15 bisection requests. Its
allowance of 8.61–9.44 hours per request includes setup,
acquisition, guard work, memory, checking and all retries.
It uses the [original calendar](prime_norm_budget.md)
and the same conditional supply under Dirichlet GRH,
zero prior exclusions, two setup hours, a further hour
for bookkeeping and 12–60 seconds for proof input.
The projection includes one deterministic primary and
one independent replay at the stated T4 rates, with a
75-day reserve. All four rows require a feasible exact
interval predicate.

## Reduced implementation and controls

For \(N=A+is\), \(A<s\), first write
\[
 e=(x^2-1)/24,\quad f=(y^2-9)/32,\quad R=s/96,
 \qquad e+f=r+iR,\quad r=(A-31)/96.
\]
For \(u^2+6v^2\) instead use
\(e=(u^2-1)/24,\ f=(v^2-1)/4,\ R=s/24,\ r=(A-7)/24\).
Here \(u,v\) are odd and \(3\nmid u\), forced by the
target residues. Group each exponent by residue modulo
its respective stride in ascending quotient order.
For a first residue \(c\), match only the second list
at \((r-c)\bmod R\). A matching slot is the sum of the
two quotients plus \([c>r]\). For an interval \([a,b)\)
advance the first quotient and move a pointer backwards
to the least admissible second quotient. In a single
form only that entry and its successor need inspection
per first quotient, stopping after two hits. For the
paired test collect the first-form slot counts and
sum their values at the second-form hits until two.
Multiplying interval totals failed 213 capped checks.

With \(U,V\) unary clip lengths a single-form scan
takes \(O(U+V)\) work after grouping. The joint version
also pays for enumerating interval witnesses from both
forms up to its stopping point. Preparing the clips
already fails the calendar. All permissible \(x,y\)
through \(2^{k-2}\) are inside the [full
clips](prime_norm_budget.md). Just \(y=3\bmod16\)
in this range contributes \(2^{k-6}\) entries. At a
single bit each and 320 GB/s, reading that list alone
exceeds \(2^{166096347}\) years. The reduction in
requests supplies no realized discovery speedup.

The panels are tests of identities. Bands use the largest
label in a row. Rows can share labels, so counts include
repetitions. No data were fit or used for rate inference.

| Maximum bits | Rows | Labels | FLINT primes | Ordinary points | Paired points |
|---|---:|---:|---:|---:|---:|
| Through 16 | 650 | 3,154 | 1,034 | 2,871 | 3,165 |
| 17–22 | 975 | 10,009 | 2,706 | 9,074 | 9,828 |
| Above 22 | 72 | 974 | 320 | 922 | 784 |

All 32,262 ordinary and 32,209 joint interval comparisons
agreed, including 20,364 traversal and exact-cap tests
per arm. Ordered neighboring occupations covered all
16,500 and 14,744 respective lost prime occurrences over
the six widths. There were 356 and 63 composite singleton
slots, giving 989 and 320 wrong stops over repeated
schedules. Each first and second coordinate enumeration
agreed with the slot implementation. The ordinary
character sum and the earlier parity tree with its
reference fallback agreed as well. An initial assertion
that all earlier tree terminals would resolve failed.
Exactly 12 terminal groups contained more than two
points with the identical first coordinate. They
require the old diagnostic fallback on these panels.
The new interval tests use none of those fallbacks.

The controls included 3,895 valuation-one exclusions,
442 represented square exceptions and 8,547 positive
and 8,220 negative occupied gaps from prime labels.
The three wheel tests gave 12,288 coefficient and
logarithmic identities and 24 integrated tail checks.
For the small Selberg weights the common denominator of
the grouped square coefficients was 529. In 125 valuation
patterns, omitting square exceptions missed 26 admissible
patterns. Nine admissible patterns included a fourth
power at five. All 1,344 compatible CRT endpoint
checks passed, with contradictory intersections empty.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_saturated.py
~~~

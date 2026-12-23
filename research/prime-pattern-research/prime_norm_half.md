# One half-range of divisors for both interval tests

## Protocol · 2026-12-19

Use the [22-answer public search](prime_norm_single.md),
the original fixed TF25 wheel and the residue three at
seven. Keep the residue two at five, all other odd wheel
residues one and the same bit lengths. The change at
seven makes the elementary additive table
\(l(3^j\bmod7)=j\bmod6\) equal to one at every label.
Test whether a **single list of divisors below the
square root** suffices for the upper nonzero tests and
the binary parity queries below. Compare the full
Möbius-weighted sum, signed smaller divisors, unitary
divisors and the elementary square modulo four.
Include all preparation, per-hit updates, clipping,
division and selection in the comparison. Check the
physical budget before proposing any large run.

* Try \(A=\sum\lambda(d),\ B=\sum\lambda(d)l(d)\)
  on \(d\mid N,\ d^2<N\), with \(\lambda\) the
  Liouville function. Test \(A(A-2B)\) modulo six,
  and a version using \((-1)^{\omega(d)}\) only on
  unitary divisors. Require exactness at primes, zero
  on labels having two or more odd exponents, the
  exact binary projection, and a characterization
  of all remaining terms including nonsquarefree
  labels. Check if changing the orientation on each
  complementary pair preserves the claims. Test
  omission of the outer multiplier, the derivative
  term, the Liouville sign and the unitary restriction.
* Use all \(N=31\bmod96,\ N=3\bmod7\) through
  \(2^{21}\). Separately check the smaller census
  \(N=3\bmod7,\ N=3\bmod4\) below \(2^{15}\) for
  repeated-prime stress. Validate with FLINT primes
  and independent prime-exponent formulas. Check
  the two linear full-divisor identities and the
  modulus-four and triple alternatives. Exercise all
  possible orientations on short lists. Include
  prime powers, an alternate residue with a nonunit
  derivative and incorrect endpoint handling.
* On the eight consecutive anchors from the first
  admissible residue at step \(m=3360\), use slopes
  \(m\Delta,\ 1\le\Delta\le8\) and 16 slots. Compare
  a shared arithmetic progression update for every
  eligible smaller argument with separate per-label
  divisor lists, all interval totals and the older
  sorted triple loops. Include slopes sharing a
  divisor with a label, both endpoint ties in the
  sorted triple, a skipped public-sieve slot, and
  zero versus nonzero tests. Report loop counts
  separately from CPU time. No production integers.
* Test a cost-saving cutoff by taking a common small
  divisor range to cover a row at once. Bound the
  chance of missing a contributing prime through
  the public schedule and check a squarefree
  semiprime control with both factors beyond a short
  cutoff. Price one-bit traffic even after discarding
  wheel multiples. The tests concern this explicit
  acquisition algorithm. The follow-up
  [linear orientation test](prime_norm_half_orientation.md)
  examines shortcuts to the nonlinear combination.

### Endpoint and early exit checks after the row replay

No upper tie occurred on the 64 rows. Supplement them
with the first \(11\le x<y\) found in increasing \(y,x\)
with \(xy^2=2047\bmod3360\), namely \(103\cdot157^2\).
No slope in the original eight can share a prime with an
anchor since all their prime divisors divide \(m\). Test
slope 11 times the step on the first anchor divisible
by 11. Check the early exit which instead rejects at
the first proper divisor. This removes all signs and
per-slot products at the cost of seeking all zero-hit
slots. Check the truncated variant separately.

## Two answers from one list

Take the [fixed wheel](prime_norm_prefix.md) through
\(Y=2^{25}\) with \(N=3\bmod7\) in place of one at
seven. This is still a reduced class, so the uniform
single, pair and overflow bounds of the
[public search](prime_norm_split.md) apply. The residues
\(N=31\bmod96,\ N=2\bmod5\) for the trace-three proof
are preserved. With \(H=332192840=2k,\ X=2^H\),
all labels lie in \((X/2^{27},X)\), are nonsquares
and obey \(N=-1\bmod D\) for \(D=2^d,\ d\ge117521799\).
If \(N=p^e\), then \(e\) is odd. Odd powering permutes
the units modulo \(D\), so \(p=-1\bmod D\) and
\((D-1)^3>X\) forces \(e=1\).

Define \(l\) by the six-entry table in the protocol.
It is additive under multiplication modulo six with
\(l(N)=1\). Choose one side of each divisor pair,
including 1 from the unit pair. On the chosen sides put
\[
 A=\sum_d\lambda(d),\qquad
 B=\sum_d\lambda(d)l(d),\qquad W=A(A-2B)\bmod6 .
\]
The sum of \(W\) over a queried span gives a ternary
test modulo three and binary parity modulo two. The
one multiplication is **per position** before summing.

To prove the formula, note that
\(\sum_{d\mid N}\lambda(d)=0\), since some prime has odd
exponent. When \(\lambda(N)=1\) the full sum is \(2A\)
over the integers, so \(A=0\). When \(\lambda(N)=-1\)
the complementary contribution gives
\[
 A-2B=-\sum_{d\mid N}\lambda(d)l(d)\pmod6 .
\]
Expand the right side by prime powers. For each
differentiated factor the other factors contribute
\(\sum_{j=0}^{e}(-1)^j\). Thus it vanishes for two or
more odd exponents. For exactly one odd exponent
\(p^e\Vert N\) it equals \((e+1)l(p)/2\), with the
division on the integer \(e+1\). The prime value of
\(W\) is one. Every possible composite nonzero term
has the shape \(pf^2,\ f>Y\). Also
\(W\bmod2=A\bmod2=\tau(N)/2\bmod2\).
Changing the orientations preserves the zero and
parity assertions. Reversing the unit pair on a prime
gives five in place of one, and changing sides can
alter the nonzero composite terms.

Two other identities make the distinction precise.

* The full sum \(-\sum_{d\mid N}\mu(d)l(d)\) is zero
  for at least two distinct prime factors and \(l(p)\)
  for \(N=p^e\). Each other prime contributes \(1-1\)
  in the expansion. This gives a linear full-divisor
  answer at the cost of values above the square root.
* Retain only unitary divisors, those with
  \(\gcd(d,N/d)=1\), and use \((-1)^{\omega(d)}\)
  for their sign. Each full prime-power block is
  selected or absent. Repeating the argument for \(A,B\)
  gives zero for every mixed label and one for a single
  block with the unit pair fixed. This is exact on
  the physical domain. A simpler solution squares the
  unitary half count \(2^{\omega(N)-1}\) modulo four.
  It gives the same prime indicator. Squaring the
  ordinary half count modulo four likewise gives its
  parity as a zero or one. A sum of two ones survives
  modulo four just as it does modulo three.

In particular the signed version gives a shared pass,
but a count squared requires less information at the same
range of arguments. The unitary version requires the
complementary quotient and a gcd, or equivalent
prime-power information. Even the count and square
can be avoided if every proper hit clears its position
in a bitmap. This last version is an ordinary exhaustive
compositeness screen on the list.

## Calendar effect

Use three independent rows of lengths
2,676,000, 1,338,000 and 1,338,000, and the same
[22 replies](prime_norm_single.md), testing the first
two roots as needed. Sieve the selected row publicly
through \(2^{32}\) and descend over its ordered
survivors. A nonzero total is enough to select a
child with nonzero total. For prime-only marks one
and two primes always give a nonzero root modulo
three or four. Larger counts receive no positive
credit in \(Z-\binom Z2\). The fixed wheel and slope
law retain over \(2^{k+377}\) prime anchors per slot
at every slope under Dirichlet GRH, with zero prior
exclusions assumed.

The earlier [two-moment floor](prime_norm_single.md)
after public overflow, proof distance and .002002
execution loss is .503941470140 for exact answers.
For \(W\) without the unitary restriction the union
debit over **all** 5,352,000 raw labels is at most
\[
 5352000\,\epsilon/2^{21}<2.143\cdot10^{-8}
\]
by the [cofactor bound](prime_norm_prefix.md). This
single event covers all upper and lower answers,
including deleted slots in the physical intervals.
The net exceeds .5039414487. Using six upper
bisections and random orientations in binary descent
gives over .5025609647 after subtracting the block
and pair bounds .000068400 and .001312084.
There is no additional cube event in this calculation.
These are selection probabilities conditional on the
availability of the specified reader and the mathematical
and execution assumptions. No physical-year credit follows.

## Explicit acquisition and failure of clipping

For a row \(N_i=A_0+si,\ 0\le i<n\), loop over the
wheel-coprime \(d\le\lfloor\sqrt{N_{n-1}-1}\rfloor\).
Put \(g=\gcd(s,d)\). If \(g\nmid A_0\) there is no
hit. Otherwise the initial class is
\[
 i=-\frac{A_0}g(s/g)^{-1}\pmod{d/g},\qquad
 i\ge\max\left(0,\left\lceil\frac{d^2+1-A_0}{s}\right\rceil\right).
\]
For modulus one use the full interval. Clip to the row,
then update each hit. A count needs no signs. The two
signed sums use the sign of \(d\) and its residue table
entry once per nonempty class, with an exact division
and gcd per hit for the unitary version. The miniature
uses trial division for signs and includes this work
in the timing. An implementation must also pay for
the initial gcd, inverse, clipping, any sign table,
rank construction, aggregation, selection, proof and
independent replay. At full width any prime-bearing
row has \(\gcd(A_0,s)=1\). A common prime factor
would have to equal the prime label \(N_i\) and divide
\(s=m\Delta\). Every label is coprime to \(m\) and
\(\Delta<2^{k+458}<N_i\).
Each proper hit therefore has \(g=1\), and \(d>Y>n\)
makes its slot unique. The benefit is in sharing
setups across the row, with no repeated proper hits.

For comparison the [sorted triple loop](quadratic_line_triple_sum.md)
visits \(x\le y,\ xy^2\le N_{n-1}\), applies the same
class solver to \(xy\) and clips at \(xy^2\). For
\(z=N_i/(xy)\) the weights are 6 when distinct, 3
when a pair is tied and 1 when all are equal. Even
the \(x=1\) slice covers the half-divisor range.

Stopping at the first slot's square root retains
the unit at every prime. A proper factor can be missed
at later positions. For a semiprime with both factors
beyond the cutoff the reply then equals the prime
reply, even with unitary restriction. There is no
prime loss from the cutoff at individual labels.
False answers can misdirect the adaptive search,
and the complete-list debit does not cover that error.

A single common range already includes
\([2^{k-16},2^{k-15})\) below every square root.
The inverse Euler product through \(Y\) is below
\(1/.0323\) by the [wheel bounds](quadratic_line_radius_strip_square_budget.md).
Inclusion-exclusion counts at least
\(.0323\cdot2^{k-16}-2^{\pi(Y)}>2^{k-22}\)
wheel-coprime integers there, even using \(\pi(Y)<Y\).
An explicit sweep moving just one bit per such argument
at 320 decimal GB/s exceeds **\(2^{166096331}\) years**
for one row. This prices the stated argument loop,
including empty rows. An implicit evaluator would
need its own cost analysis. After deterministic proof,
signed independent replay, reserve and the high public
sieve cost of 246,710 seconds, one pass over all slots
has **2.98–3.27 seconds per raw slot** for all remaining
work. The paired computation fails this test.

## Reduced replay

The [two censuses](prime_norm_half.py) used trial
prime-exponent data and FLINT prime decisions. They
are separate controls with overlapping labels.

| Progression | Labels | Primes | Higher powers | Nonprime \(W\ne0\bmod6\) | Nonprime odd | Nonprime triple nonzero mod 9 |
|---|---:|---:|---:|---:|---:|---:|
| 31 mod 672 | 3,121 | 811 | 0 | 96 | 96 | 17 |
| 3 mod 28 | 1,171 | 291 | 1 | 95 | 94 | 25 |

The formulas held in 66,848 orientation tests. Reversing
the prime pair changed 1,102 replies and composite
values changed in 816 cases. Across the two checks,
dropping the outer multiplier, derivative, sign or
unitary restriction produced 1,608, 391, 1,983 and
305 failures of the respective zero assertions.
At prime 29 the additive table value is zero, showing
why the chosen label class matters. Including equality
at \(11^2\) incorrectly admits the central divisor.
At \(11\cdot41\) the cutoff ten misses both factors.

All 64 toy rows used the first anchor 2,047 and seven
successors spaced by 3,360. There were 6,932 shared
setups and 1,893 hits, versus 77,057 per-label setups
subject to the same miniature wheel, or 18,954 setups
and 1,989 hits in the sorted triple loop. The per-label
first-hit comparison made 162,390 unfiltered probes.
There were 220 clipped starts and 38 proper classes
with multiple hits, possible because the toy width
exceeds its small wheel cutoff. The fixed rows gave
1,032 lower ties. The extra \(103\cdot157^2\) control
gave the missing upper tie, and the extra slope
gave a repeated proper hit. There were 34,816 raw
interval totals and 21,690 masked totals, with 3,073
intervals spanning holes. Clipping at the initial
square root gave 198 spurious unitary nonzero marks
and 130 false zero-hit replies. None of these
small-label frequencies estimates physical enrichment.

The [independent linear test](prime_norm_half_orientation.md)
rules out one additive trit using only the sign on one
residue-selected side of each pair. All 52,488 reduced
tables failed. Under Dirichlet GRH, seven contradictory
profiles can occur even after the public survivor cap
at more than 99.89% of slopes at each fixed slot.
This exact obstruction leaves the error frequency open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half.py
~~~

The first replay detected missing upper-tie coverage.
Together with the corrected replay and the directed
wheel check it used 1.17 M4 CPU seconds, 1.42 summed
wall seconds and 32,325,632
bytes peak RSS. The linear orientation checks took
another .28 M4 CPU seconds. No GPU or cloud resources
were used.


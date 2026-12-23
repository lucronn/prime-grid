# Integer certificates for one winner at each quartic exponent

## Protocol · December 20, 2026

The [global threshold test](prime_norm_window_wheel_quartichulls.md)
left ranking within exponents open. On the same
1,214 TF17 survivors at \(192\le a<384\), measure
how well an arbitrary linear score of all 24 signs
could fit the answer key. Retain the exact
[holdout tie order](prime_norm_window_wheel_quartictransfer.md).
A constant intercept per exponent or subtracting
the group mean leaves the question unchanged.

* Count the occupied exponents and the subset
  having exactly one prime. For these single-prime
  groups form every signed prime-minus-composite
  difference. Seek a nonnegative integer sum of
  them equal to zero including at least one strict
  comparison forced by a tie. Challenge a perfect
  retrospective fit, then test whether every set
  of up to three missed exponents still leaves
  a contradiction. Use at most 256 numerical
  proposals for this initial limit. Check each
  witness with integer arithmetic. Give multiple-
  prime groups free credit in the upper bound.
* Separately evaluate support for a quadratic
  score using all 24 signs and their 276 pairwise
  products. Include **every** candidate at every
  occupied exponent. Check whether the differences
  to an anchor per exponent have full row rank
  over the rationals by two independent modular
  computations. If so, construct a score with the
  true winners and another with deliberately
  wrong winners. Check their margins exactly.
  Use no holdout-derived weight as a prediction.
* Recheck against the independent base-six labels,
  direct signs and a separate tie calculation.
  Include a corrupted relation and a case in
  which omitting strict comparisons would give
  a spurious impossibility result. Target six
  M4 CPU seconds on one low-priority thread.
  No GPU, cloud, additional labels, later
  exponents or physical-size powers.

## Result

All 36 primes in the holdout were at different
exponents. Every common linear score on the 24
signs must miss at least four of these exponents
with the original tie order. With the 276 pairwise
products added, a score can be fitted retrospectively
to rank **any desired member first in every one**
of those 36 groups. This includes an assignment
that misses every prime. The earlier independently
trained quadratic score found three primes.

### Linear comparison certificate

For an occupied group with a unique prime \(p\),
use binary feature vectors \(x\) and put
\(d_j=x(p)-x(j)\) for each competitor. Either
binary or signed coordinates give the same family
of rankings. Write \(b_j=1\) when the competitor
precedes the prime in the original shuffled tie
order, and zero otherwise. The required weak and
strict comparisons are equivalent to
\[
 w\cdot d_j\ge b_j
\]
for one common weight vector, since there are only
finitely many strict inequalities and we can rescale.
The prime-researcher agent proposed the resulting
alternative. Any nonnegative integer combination
of the \(d_j\) summing to zero, with positive
weight on at least one strict comparison, gives
a contradiction. This includes scores with an
intercept or with arbitrary per-exponent centering.
If all comparisons in the combination are weak,
a constant score could still win the ties.
The replay checks that failure mode explicitly.

The [replay](prime_norm_window_wheel_quarticorders.py)
identified 229 surviving positions at occupied
exponents, giving 193 comparisons, 121 strict.
The search normalizes the coefficients to sum
to one and translates each difference by the
all-ones vector, then applies the earlier
[phase-one search](prime_norm_window_wheel_quartichulls.py)
to a nonnegative right-hand side. Only exact
rational solves with nonnegative weights, no
artificial mass and a positive strict weight
count. Integer checks after clearing denominators
test all 24 coordinates. Adding one to the
first weight broke each identity.

Each identity requires a miss in its supporting
exponents. For every proposed set of at most
three misses, either an existing support is
disjoint from it or the program searches for
another using just the remaining groups. There
were 1, 11, 46 and 214 cumulative identities
after handling subsets of size 0, 1, 2 and 3.
Support sizes ranged from 17 through 24 and
weights used at most 35 bits. Independent masks
confirmed that all 7,140 triples miss at least
one whole support. This proves the upper bound
of **32 hits in 192 attempts**. It does not
establish that a 32-hit score exists.

### Quadratic interpolation control

Within each of the 36 occupied groups subtract
the first member's feature vector from those
of all other members. The resulting matrix
\(D\) has 193 rows and 300 columns. The signed
encoding has rank 193 modulo 65,537 by FLINT.
An independent elimination with binary coordinates
in the opposite bit order gives rank 193 modulo
1,009. A nonzero minor over either field proves
full row rank over the rationals. Signed and
binary monomials of degree at most two span the
same space after centering.

Thus \(Dw\) can realize every assignment of
relative scores in these groups. In particular,
the same design can interpolate every permutation
of the prime labels preserving the per-exponent
margins. It imposes no constraint on exponents
with no prime, where every choice is a miss.
The integer construction rounded two numerical
fits after scaling by one million. The largest
absolute weight was 483,208, maximum deviations
from the prescribed contrasts were 10 and 8,
and independent integer rescoring verified
36 and zero hits with minimum strict margins
999,991 and 999,992 respectively.

### Verification and consequence

The replay rebuilt all 1,214 held-out labels with
the [base-six census and direct signed operands](prime_norm_window_wheel_quartichulls_check.py).
It verified the signatures per label and reproduced
every original tie permutation from sorted
multipliers using the same seed. One run used
2.62 M4 CPU and 2.69 wall seconds, peak RSS
60,866,560 bytes. No GPU or cloud.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticorders.py
~~~

These certificates use the answer key. They earn
zero ranking credit and leave the previous proof,
replay and roughly 138,000-year .50 estimate intact.
A separate question raised by the reconstruction
is whether zero coincident prime exponents is
unexpected, and how large an effect on discovery
odds is even possible from that dependence.

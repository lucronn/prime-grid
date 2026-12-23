# Reading the paired norm count with two bits of precision

## Protocol · 2026-12-19

Continue the [same-label test](prime_norm_joint_tangent.md)
with the [quartic coefficient](prime_norm_ideal.md)
\(F=\mathbf1*\chi_{-3}*\chi_{-24}*\chi_8\) on the actual
\(31\bmod96\) progression. Compare the corrected pointwise
product, the uncorrected positive count \(F/4\), and
the residue \(\tau_4/4\bmod4\), where \(\tau_4\) counts
ordered quadruples with product equal to the index. Require
a proof of equality at the stated precision, the entire
exceptional set of nonzero composite residues and a bound
on its incidence under the accepted anchor law. Compare to
the [binary fourth-power control](quadratic_line_fourth.md).

* Test all \(n\le65535,\ n=7\bmod24\) and report the
  \(31\bmod96\) progression separately. Use direct positive
  coordinates for both forms, independent character
  convolutions, FLINT-certified primes and both quartic
  sectors with integer sign tests. Test the extra square
  terms, a discarded boundary, a missing second cone,
  a larger modulus, a nonunit and a nonprincipal class.
  Require every prime and every composite singleton to
  be accounted for. Check all four unramified local cases
  through exponent 64 and test the residue law on products.
  Include fourth powers, cubes and nonsplit pairs.
* On disjoint progression tests, take lengths 3, 7 and
  15, steps 96 times 5, 35 and 385 and the first eight
  unit anchors below each stride. Use the true maximum
  label for the direct coefficient arrays. Compare the
  complete Dirichlet convolution to summation by a short
  variable and its complementary quotient on the same
  row. Count potential and actual shared summands.
  Test a step with a common divisor, and distinguish
  repetitions within a slot from reuse across slots.
  Prove or refute an affordable bound for a full sweep,
  including setup, intervals with no contributions and
  the independent replay.
* For the [old capped positive query](prime_norm_saturated_checks.md)
  remove the false-singleton term only if the exact
  criterion passes. Test a different search using
  weighted contiguous intervals and arithmetic modulo
  four on \(F/4\). Charge each scalar request and count
  the underlying unweighted intervals separately. In
  four independent rows of \(2^{21}-1\) real slots and
  one known zero each, try twelve adaptive two-bit
  replies. Count the first two rows modulo four. For
  one use base-four descent. For two or three try
  weights \(+1,-1,0,0\) on the quarters and a final
  descent. At zero query base-four digits on the two
  fresh rows, selecting the quarter equal to the
  answer. Use the first two prime moments with the
  actual pair bound per pair. Check all low-weight
  occupancy patterns and the pointwise inequalities
  on two toy heights. Check the remaining high weights
  algebraically. Require a net floor above .502 with
  all earlier losses, zero prior exclusions and actual
  query ceilings. A checksum that leaves a label
  unresolved earns no success. Compare the best
  single-proposal limit from eleven such replies.
* Test a direct four-coordinate scan, a split into two
  convolution arguments and a shared transform. For the
  latter, charge any required addresses and coefficient
  formation. Keep oracle query prices separate from
  measured costs. The reduced panels test identities
  without training or estimating a physical prime rate.

### Additional checks before running

Use all eligible positive anchors if fewer than eight fit.
The progression rows are separate checks and may share
labels with each other and with the coefficient census.
Compare to a truncated sum of the three-character
convolution on the divisors through \(D\), including
the analogous \(\tau_3\) expansion. For the whole
anchor class test whether many consecutive masks can
be accumulated by one short homogeneous recurrence.
Isolate primes \(D/2<p\le D\) and work over the binary
field. Compare finite prefix complexity and the predicted
number of surviving frequencies for \(D=11,17,31,47\)
and unweighted and signed interval masks. Check a constant
mask, an even mask, a zero step and the recombined
coefficient. Price a sequential sweep separately from
an arbitrary coefficient-access algorithm.

For the two-bit plan use the three groups \(+, -, 0\)
of lengths one quarter, one quarter and one half on the
first pair of rows. At residue zero of this signed question
take the positive quarter. At residues one or three take
the indicated quarter. Ignore residue two. In the fallback
tree a sufficient pair has one of its labels in quarter
zero and one in any other quarter. Bound slot-pair
contributions separately for same and independent rows.
On lengths four and sixteen for the combined pair of
padded rows enumerate all placements through three hits,
plus all higher weights at length four. Check the digit
decoder on full 22-bit addresses as sparse lists. Bound
the worst unweighted interval charge with actual row
breaks. The eleven-answer upper concerns a single
submitted label whose index depends on the replies and
independent randomness alone.

## Removing the square correction

On labels \(n=7\bmod24\), put \(A_D=\mathbf1*\chi_D\).
The [ideal and cone proof](prime_norm_ideal.md) establishes
\[
 r_3(n)r_6(n)=\frac{A_{-3}(n)A_{-24}(n)}4
       =\frac14\sum_{t^2\mid n}\mu(t)\chi_8(t)F(n/t^2).
\]
The uncorrected \(F(n)/4\) counts orbits of ideals in
\(\mathbb Q(\sqrt2,\sqrt{-3})\), or equally the specified
integer quadruples in a bounded cone. It is positive
exactly on the same slots as the original product and
is one **if and only if the label is prime**. Thus the
[capped two-form schedule](prime_norm_saturated_checks.md)
works with the same occupancy and prime-collision bounds
and zero false-singleton charge. The rational search over
three through twelve reads still selects six independent
rows of width 24,967 at 519 requests, with the net floor
increased to .5021920097. It continues to require a fast
exact capped sum.

### The two low bits after dividing by four

The simpler coefficient \(\tau_4=\mathbf1^{*4}\) satisfies
\[
                     F(n)\equiv\tau_4(n)\pmod {16}.          \tag{1}
\]
Indeed \(n\) is nonsquare. At any odd exponent \(e\)
the unrestricted local coefficient \(\binom{e+3}3\)
is divisible by four. The restricted one is either equal
or zero. Two odd exponents already give a multiple of
sixteen in both products. If there is just one, its prime
is \(7\bmod24\) because every square coprime to six is
one modulo 24. This prime splits completely. At any
nonsplit prime with exponent \(2a\) the difference
\[
 \binom{2a+3}3-(a+1)=4a(a+1)(a+2)/3
\]
is divisible by eight. The odd local exponent supplies
the other factor of four. In this one-odd-exponent case
the two products even agree modulo 32. In general the
extension to 32 fails at \(319=11\cdot29\), where
\(F=0,\ \tau_4=16\).

The response per position is \(b(n)=F(n)/4\bmod4\).
At a prime \(b=1\), and a nonzero composite response
requires \(n=pf^2,\ f>1\). More precisely there must be
just one odd exponent and
\(\sum_{p^e\Vert n}v_2\binom{e+3}3\le3\).
The [square-cofactor estimate](prime_cube_wheel.md)
as applied to [the actual anchor law](prime_row_origin.md)
charges **every** \(pf^2\), including \(p\mid f\).
All prime divisors are beyond \(2^{21}\), and the
[reverse-guard replay](prime_scalar_bands.py) gives a
per-row upper \(\epsilon=.000000156412\). The underlying
GRH bound runs over every cofactor through \(2^{128}\),
using the \(H-283\) lower logarithm, then just counts
square multiples. This is sufficient for (1).

A one-bit request has the [fourth-power
criterion](quadratic_line_fourth.md). It is odd exactly
at \(n=p^e b^4,\ (p,b)=1,\ e=1,3\bmod8\).
Indeed the odd exponent must contribute valuation two
in the binomial coefficient and all even exponents must
contribute zero. For \(b>1\) charge all fourth powers
off the wheel. At fixed slope a possible divisor
\(r^4\) gives at most \(K/r^4+1\) raw anchors. If
\(b=1,\ e\ge3\), even charging all \(p^3 t^4\)
covers the remaining cases: odd \(e=3\bmod4\) has
this form, and \(e\ge5,\ e=1\bmod4\) was already
covered by the fourth powers. There are fewer than
\(4X^{1/3}\) such integer pairs by summing \(t^{-4/3}\).
With \(K=2^{166096820},X=2^{332192840}\), rounding
and this thin family cost less than \(2^{-200}\)
per raw slot. Consequently the one-bit false mark
allowance is below
\[
   \frac{2^{21}-1}{.803}
       \left(\frac1{3\cdot2^{63}}+2^{-200}\right)
                <9.45\cdot10^{-14}.
\]
The two-bit schedule below uses the larger \(\epsilon\).

## Twelve two-bit requests

Draw four independent rows including independent slopes,
with the [reversed guard law](prime_scalar_bands.md).
Pad each row of \(l=2^{21}-1\) real positions by one
known zero. Each ordered pair of rows below is a single
array of length \(2(l+1)=4^{11}\), with an artificial
zero at each row end. A query returns
\(\sum_i w_i b(N_i)\bmod4\) with piecewise constant
integer weights. For the proof first replace the residues
by genuine prime indicators. Later subtract a union
charge for the four rows.

A digit descent partitions the current interval into
four equal consecutive quarters, numbered from zero.
Use those numbers as the weights and retain the quarter
equal to the returned sum modulo four. If exactly one
hit remains, this always keeps it. Eleven descents
suffice for a whole array, ten for one quarter.

* First query the total on the first array. A one enters
  digit descent on this array. A zero enters digit descent
  on the independent second array.
* For a total of two or three, query the first array
  with weights \(+1,-1,0,0\) on its quarters. Take the
  first quarter at zero or one, the second at three
  and abandon the attempt at two. Use the remaining
  ten calls for descent inside the selected quarter.
* Treat a final padding position as failure. Otherwise
  submit just the selected label for deterministic proof.
  Stop on a failed primary. Budget independent replay
  of a successful one.

All queries use at most three nonzero contiguous
intervals, except that the first total uses two.
A quarter or any smaller aligned interval fits in a
single padded row. Discarding zero padding keeps its
real part contiguous. Thus the charged maximum is
**12 weighted replies or 35 ordinary interval sums**
modulo four. To compute an ordinary reply from \(\tau_4\),
sum raw coefficients modulo 16 before dividing by four.

### Probability and optimal number of answers in the hidden model

Write
\[
 u=.26347447784,\quad v=.26347593000,\quad
 c=.06941920653,\quad d=\max(c,v^2),\quad
 C=2d((l+1)/l)^2<.138839264 .
\]
The [per-slot prime estimates](prime_scalar_bands.md)
give lower \(u/l\), upper \(v/l\) and joint upper
\(c/l^2\) at each distinct pair in one row. The latter
is the uniform bound at a specified pair, obtained
before summing over pairs and rounding up their number
to \(l^2\) in the [moment calculation](prime_row_shared.md).
The upper across independent rows is \(v^2/l^2\).
Hence an array has expected count at least \(2u\)
and expected unordered pairs at most \(C\). Within
disjoint groups of length fractions \(f_j\) the pair
upper is \(C\sum_j f_j^2\), by counting all padded
positions in the upper bound. No exchangeability of
labels is needed.

For the fallback array let \(Z\) be its prime count
and \(W\) its within-group pair count at group fractions
\(1/4,3/4\), using quarter zero and its complement.
A pair across groups gives digit equal to the nonzero
quarter, isolating that prime. Thus its success indicator
is at least \(Z-\binom Z2-W\), since the right side
is nonpositive at three or more primes. Its success
probability is at least
\[
                 T=2u-(1+5/8)C>.30133515 .
\]

Now use \(Z,W\) for the first array, with three groups
of fractions \(1/4,1/4,1/2\) and signs \(+,-,0\).
A pair in distinct groups always yields a singleton
in the indicated quarter, including a pair with opposite
signs. A triple with one in each group gives zero in
the signed question and leaves the positive quarter a
singleton. Conditional on the first array, success
therefore has lower bound
\[
                  T+(1-T)\left(Z-\binom Z2\right)-W .
\]
At zero the fallback is independent. At three, either
the protected triple occurs or \(W\ge1\). At four or
more the expression is at most \(3T-2<0\).
The [rational replay](prime_norm_ideal_calendar.py)
and independent prime-researcher audit give
\[
 T+(1-T)(2u-C)-3C/8
 -4\epsilon-.002002-2^{-60} > \mathbf{.5184264013}.          \tag{2}
\]

For comparison, suppose labels are hidden and a single
output index depends only on replies and independent
randomness. Fix the latter. Eleven four-valued answers
even with arbitrary adaptive questions have at most
\(4^{11}=2l+2\) distinct possible outputs. If \(n_j\)
are the numbers of those addresses in independent rows,
the probability of hitting any prime is bounded by
\(1-\prod_j(1-vn_j/l)\) by row independence and the
marginal union bound. At fixed sum this expression is
maximized by concentrating the addresses into whole
rows: the product of two factors has its minimum at
an endpoint of the allowed split. Thus even allowing
additional independent rows the ceiling is
\[
                  1-(1-v)^2(1-2v/l)<.457533 .
\]
This proves optimality of twelve replies in this
single-submission hidden model. A predictor using visible
arithmetic features lies outside that upper bound.

### Calendar

The [existing price](prime_norm_budget.md) uses a
single deterministic primary and one independent replay,
each with 553,315,605 squares and 774,438,373 linear
operations. At .0066899224 T4 seconds per square and
zero or .001 per linear operation, after 75 reserve days,
two setup hours, 12–60 input seconds and one further
bookkeeping hour, 16,092,986–17,641,911 seconds remain.
This allows **372.52–408.37 hours per weighted answer**
or **127.72–140.01 hours per ordinary interval**, rounded
down, with all inputs, guards, acquisition, memory,
checks, handoffs, retries and recovery included.
The four independent slopes and four 64-proposal
sequences cost at most 5,398,146,633 random bytes,
generated progressively. The inherited sampler and
proof-distance errors fit \(2^{-60}\). Use zero prior
exclusions and more than \(2^{166096794}\) accepted
prime anchors per slot at every slope under Dirichlet
GRH. The four rows provide \(4l\) index occurrences.
The supply bound is per slot. Realized overlaps between
rows are permitted in the independent-draw proof.

## Price of forming an answer

The [integer cone](prime_norm_ideal.md) bounds every
coordinate by \(O(N^{1/4})\). An explicit sweep of
even one full side through \(2^{83048000}\) at one
bit per entry and 320 GB/s needs more than
\(2^{83047933}\) years. A dense convolution table
through the largest label is larger still.

Two alternative direct hyperbola formulas follow by
interchanging complementary divisors below and above
the square root. Set \(A=A_{-3}\). Since
\(\chi_{-24}*\chi_8=\chi_{-24} A\) off six, and
\(\chi_{-24}(n)=1\) on the target, one gets
\[
 \begin{aligned}
 \tau_4(n)&=2\sum_{d\mid n,\ d^2<n}\tau(d)\tau(n/d),\\
 F(n)&=2\sum_{d\mid n,\ d^2<n}\chi_{-24}(d) A(d) A(n/d).
 \end{aligned}
\]
Here \(\tau\) is the ordinary divisor count.
The short argument \(d\) is shared across a whole row
for the sweep. If a row contains a prime at a positive
index, the labels are pairwise coprime. A common prime
of two labels would divide the step or a gap. Every prime
of the gap is on the wheel, and a prime of the step
dividing one label would divide every label. The
last case would force the prime label itself to divide
the step. For slot \(i\ge1\) the label is larger than
the step. Slot zero needs separate treatment below.
Thus no nontrivial exact divisor hit can be reused
between slots of the row once the common-divisor
case is removed.

A sufficient amendment for slot zero is to charge every
prime at the first slot as lost in this cost comparison,
at most \(v/l\) per row. This amendment is only needed
for the no-reuse argument. Alternatively a row with a
nontrivial common divisor can be handled by testing
only the first label, since all others exceed the step.
The full digit protocol itself retains every slot.
Even visiting just the primes between \(2^{k-16}\)
and \(2^{k-15}\), within the smaller side for every
label, costs over \(2^{k-46}\) visits by the classical
bounds \(x/\log x<\pi(x)<1.25506x/\log x\). At one
bit per visit this already exceeds \(2^{166096307}\)
years on the same bandwidth allowance. This prices
a sweep before any complement evaluation.

### A linear recurrence for a whole truncated response

Fix an accepted guard class and a slope. Its anchor
index runs through a consecutive interval of length
at least \(2^{114094290}\) in the
[free coordinate](prime_norm_rank_lattice.md).
The label at slot \(i\) is \(n_i(x)=A_1+mP_g x+is\)
where \(P_g\) is the product of all guard primes.
For \(D=2^{57047000}\) consider the truncated
numerator stage
\[
 U(x)=\sum_i w_i\sum_{d\le D} h(d)[d\mid n_i(x)],
 \qquad h=\chi_{-3}*\chi_{-24}*\chi_8
                  \quad\text{or}\quad \mathbf1^{*3}.
\]
Assume the polynomial \(W(Z)=\sum_{i<l}w_i Z^i\) is
nonzero over the binary field. The full convolution
would equal the corresponding sum of \(F\) or
\(\tau_4\) when the divisor cutoff is removed.

For \(D/2<p\le D\), \(h(p)\) is odd. Such a prime is
absent from \(mP_g\). Exclude the at most five that
divide \(s\), since \(6(57047000-1)>332192840\).
Its term has period \(p\) in \(x\). At each primitive
\(p\)-th root over the algebraic closure of the binary
field the period polynomial evaluates to a monomial
times \(W\) at a permuted primitive root. Indeed the hit
positions are \(-(A_1+is)/(mP_g)\bmod p\), with a
nonzero slot step. At least \(p-l\) roots survive.
They are simple poles of the generating function
since \(p\) is odd. No other \(d\le D\) has period
divisible by \(p\). Thus summing **all** truncated
terms and all positions cannot remove these poles.

The same prime count bounds give over \(.36D/\log D\)
primes in this band. After the exclusions at least
\(D/2^{28}\) remain, so more than \(2^{114093970}\)
simple poles survive. Any homogeneous linear recurrence
over the binary field producing this entire stage
requires at least that order. This holds on the stated
finite interval too. For a proposed recurrence of
smaller order, the residual sequence of successive
linear combinations is a sum of periodic sequences
of periods dividing \(d\le D\). Its generating
function has denominator dividing
\(\prod_{d\le D}(1-Z^d)\) of degree less than \(D^2\)
and numerator of smaller degree. More than \(D^2\)
consecutive zeros force it to vanish forever, contradicting
the pole count. Reduction modulo two applies to a
monic recurrence computing the raw stage modulo 16.
A dense state storing one bit per term exceeds
\(2^{114093903}\) years for one transfer at 320 GB/s.
This obstruction concerns a specified truncated stage.
At the full coefficient the low two bits vanish on
the entire target class. The proof leaves direct
formation of the high bits and sparse random access open.

## Controls

The [coefficient replay](prime_norm_ideal_read.py)
checked 260 local cases and 756 exponent profiles.
With label limit 65,535 it examined 861,283 coordinate
tuples, of which 31,632 passed the first cone and target
class. Either final sector gave the same 2,636 orbits.
Dropping the boundary tie cases changed 296 labels.

| Residue | Labels | FLINT primes | Changed by square correction | Earlier composite singletons | Nonzero composite two-bit responses | Odd composite responses |
|---|---:|---:|---:|---:|---:|---:|
| 7 mod 24 | 2,731 | 824 | 160 | 17 | 145 | 6 |
| 31 mod 96 | 683 | 196 | 41 | 4 | 38 | 2 |

All exact replacement singletons were prime, and all
primes were singletons. The nonprincipal control at
five and ramified control at three failed the unqualified
normalization. The 20 progression rows gave 188 labels
through 518,527. Both hyperbola sums agreed with the
dense arrays. Of 94,728 row-position and short-argument
combinations, grouping by the short argument and removing
nonunits left 1,497 visits. Of these 1,331 were empty.
There were 334 short-side hits with zero nontrivial
arguments reused between slots on these particular rows.
A nonunit starting pair gave a common divisor on all
three positions. The finite Hankel checks were as follows.

| Cutoff | Guaranteed large-prime frequencies in toy mask | One slot | Three slots | Signed difference | Even weights |
|---:|---:|---:|---:|---:|---:|
| 11 | 16 | 20 | 20 | 20 | 0 |
| 17 | 38 | 48 | 48 | 48 | 0 |
| 31 | 114 | 146 | 146 | 146 | 0 |
| 47 | 222 | 325 | 325 | 324 | 0 |

The [decoder replay](prime_norm_ideal_calendar.py)
passed 1,426 pointwise inequalities including 130
protected triples and 113 missed pairs covered by
the debits. At full address width it checked 16
singletons and 54 protected arrangements. A composite
with residue two can misdirect the decoder, justifying
the square-cofactor charge.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_ideal_read.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_ideal_calendar.py
~~~

These calls used .77 M4 CPU seconds, .90 summed wall
seconds and 106,954,752 bytes peak RSS. All timing is
for reduced arithmetic and schedules. An exact physical
two-bit response at the required price remains open.

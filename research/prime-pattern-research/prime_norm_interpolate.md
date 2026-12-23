# Testing a single index by adaptive arithmetic

## Protocol · 2026-12-19

The [forced corners](prime_norm_merge_xor.md) exclude
some complete tables. A program might instead use all of
the supplied index to choose its next order or its next
integer calculation. Test that possibility directly.

For any two proposed positive paths, color the lifted
integer registers by their residues modulo a common
interpolation length \(D\). If the paths and colors
agree, try all the integral \(t/D\) interpolants of
the two input values. Check that the path survives
every interpolation. A long enough progression in
one passing cohort must hit a missing norm. Count
the resulting limit on short accepting paths even
when other paths use unbounded time. Compare with
a constructive use of the same forced zeros on
individual rows. Give both the ordinary cohort and
a high fiber of a mixed permutation. Include the
advice cost of the CRT multipliers.

Use two versions of the path test.

* On one cohort, allow adaptive affine assignments,
  comparisons and floors with positive fixed divisors
  on each branch. Track the quotient at every floor.
  Charge arbitrary branch arities and variable stopping
  times. Test simultaneous division and remainder with
  negative numerators and divisors sharing factors with
  \(D\). Check failed as well as passed comparisons.
* On a high fiber, test a strided quadratic interval
  or a bit or cyclic interval of a polynomial evaluated
  modulo the whole power of two. Include repeated
  multiplication, odd inversion, arbitrary low bits,
  short cycles and zero slopes. Test whether a
  congruence failure needs a second coordinate.
  Include a counterexample to multiplying extracted
  high coordinates as though they were still affine.

Use seed 20261219. On the passing panel
\(Z_j=31+24^2j,\ 0\le j<32768\), use
\(D=35\) and inert primes 5, 11 and 17. Check whether
their product exceeds the largest divided step. Test every distance
divisible by \(D\) at deterministic offsets, and
compare forced obstructions with the independent
character array. Check color uniqueness also for
true supports after partition into whole accepting
branches. Use a shorter \(D\) as a negative control.
For each small dyadic high period from 32 through
4096 check all inputs of one fixed adaptive tree and
one ring computation, including conditional stride
tests and variable stopping. Check the lifted tracks
and path on interpolants of equal colors. Require a
failure on removing a necessary quotient and on
dropping an effective path decision. Small periods
can use \(D=3,5,7\) to generate collisions.

Compute the physical bit budgets by integer comparisons
using the existing explicit theta estimate. Report the
upper on six accepted reads. Require the fixed-index
method to flag zero at every unrepresented label.
Heuristic decisions with false positives, changes to
the input law and numerical work outside the tested
model need separate analysis. Reject the proposed
identity on any mismatch and infer no speedup from
a small run.

### Additional checks before arithmetic

Also condition on the guard product alone, and use
the smaller auxiliary interval from \(8000000001\)
to \(2^{33}\). Test \(D=2^{34}-1\) with the same
conservative Chebyshev error \(x/160\). Count each
floor as one lifted integer irrespective of divisor
width. Use a \(2^{-32}\) six-read probability upper
as a numerical comparison point. For conditional
intervals charge three outcomes for a missed cycle
or either answer in the cycle.

On the row test take \(q=2^{20}, K=Q=1024\),
\(n=3q/4,\ Z_0=31,\ F=24,\ c=0\).
Force each shifted label to 5 modulo 25 with a
positive move of at most 25 high units. Discard
the top 25 high positions. Check the complete
row responses and independent counts on the fiber.
Each of the 25 possible residue transcripts must
contain an empty origin forced by 11. Check that
each fixed row can cover at most one input there.
Allow a full-index choice of row as a negative
control to the transcript-only argument.

**Panel correction before the run.** The proposed
three toy primes multiply to 935, while
\(\lfloor32767/35\rfloor=936\). Step 935 needs
a separate check. Keep it as a failing coprimality
control at 35, and add a second panel at \(D=47\)
with the fourth inert prime 23. For 35 test the
actual character array on every exceptional start.
The physical product margin is checked separately.

## Exact acceptance at one supplied index

### A forced zero between two positive inputs

Fix the slope and slot of the [original law](prime_norm_budget.md).
The input is the raw anchor index \(a\) of a label
\(Z=A_0+i\sigma+ma\). The guard checks depend only
on \(a\bmod P_g\), where the [guard product](prime_shared_inverse.md)
has 52,002,530 bits. Giving that residue for free
leaves a consecutive interval of at least \(2^{114094290}\)
possible indices \(x\) in \(a=a_*+P_g x\). For a
[mixed cohort](prime_norm_fan_mixed.md) replace \(P_g\)
by \(W\) and use at least \(2^{111070928}\) positions.
On a high fiber write \(j=c+Kx\) as in the
[corner proof](prime_norm_merge_xor.md). There are
at least \(Q/2=2^{55535463}\) valid high positions.
In every case the accepted input conditional on that
class is uniform.

Use \(D=2^{34}-1\). Take inert primes between
\(u=8000000001\) and \(v=2^{33}\).
By [Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/html/1802.00085)
for modulus 3 the sum of their logarithms exceeds
\[
     (v-u)/2-(v+u)/160 >191280204>166096820\log2 .
\]
Here the weaker error \(x/160\) suffices. No such
prime divides \(m\). For any nonconstant progression
of \(D+1\) raw anchor indices inside the original
range, some such prime \(p\) misses its step, whose
absolute value is below \(2^{166096820}\). Among
the first \(2p\) terms of the label progression,
two multiples of \(p\) differ by a number with
valuation one. At least one is itself divisible
by \(p\) exactly once. Inertness then rules out
a representation by \(4x^2+3y^2\).

Consider a single-index program whose accepting
answer is sound, meaning it must reject inputs
with zero representations. This includes reporting
a nonzero count or a marked parity bit. It can miss
any number of represented labels. Allow arbitrary
advice fixed for the class, and fix any coins that
preserve soundness. All costs below apply just to
the accepting executions being counted.

### Integer lifts of adaptive paths

On a fixed path allow affine assignments, convex
branch conditions on the current registers, and
\(f\) operations of the form
\[
          y=\lfloor L(x,y_1,\ldots,y_{i-1})/d\rfloor
\]
with affine \(L\) and fixed \(d>0\). Constants can
depend on the preceding path. Quotient and remainder
together cost one lift because the remainder is
\(L-dy\). The inequalities \(dy\le L<d(y+1)\)
describe a convex strip even when the numerator is
negative or the divisor shares factors with \(D\).
All registers are affine in the input and the lifted
quotients on that path. Split a nonconvex branch into
its convex alternatives and charge them.

Record \(x,y_1,\ldots,y_f\bmod D\). If two distinct
positive inputs had the same path and record, the
\(D+1\) interpolants of their lifted vectors at
\(t/D,\ 0\le t\le D\), would all be integral.
Convexity preserves every strip and every branch,
so all would be accepted. Their raw anchor indices
are an ordinary progression inside the same passing
class. The forced zero contradicts soundness.
Consequently the number accepted per path is at most
\(D^{f+1}\). For a general convex set of integer
witnesses one may select a witness per distinct
accepted input. The same bound uses the dimension
of the full vector, or the rank in coordinates of
a fixed affine lattice. Uniqueness of the witness
is unnecessary here.

If the path uses branch arities \(b_i\), put
\(B=\sum_i\log_2 b_i\). Leaves with different
stopping times have \(\sum_{\rm leaves}2^{-B}\le1\)
by distributing mass equally to the children. Thus
paths satisfying \(B+34f\le R\) accept at most
\(2^{34+R}\) inputs in total. Longer executions
may be arbitrary. If desired one can truncate the
program and reject on timeout. For a final variable
signed affine answer, charge its sign test as a
branch to make acceptance constant on each leaf.

### Dyadic arithmetic with products and adaptive orders

Work now on a fixed [high fiber](prime_norm_merge_xor.md)
with \(q=KQ\) and \(q\mid K^2\). A polynomial in
\(j=c+Kx\) modulo \(q\) is \(a+Kbx\bmod q\).
This form is closed under sums and products,
including powers. An odd register has inverse
\(a^{-1}-Kba^{-2}x\bmod q\). The inverse of a
quadratic permutation also has this form by the
odd derivative on the fiber. This permits a fresh
such computation per node with constants chosen
from earlier answers.

For a bit or cyclic interval test, rotate and
reduce modulo the appropriate dyadic modulus to
make each answer a single ordinary interval.
The lifted residue at the two endpoints, recorded
modulo \(D\), interpolates to integers in that
interval. Because \(D\) is odd, the interpolation
preserves the dyadic congruence. This costs one
lift and two branches. For a strided interval,
test the cycle congruence first. On failure record
only its nonzero remainder. On success divide the
difference from the start by the power of two in
the stride and undo its odd part on the reduced
cycle. Record just the resulting cycle coordinate.
Interpolation preserves the cycle condition and
the tested interval by the same odd-unit argument.
There are at most three cases and one recorded
integer per test, including short cycles. The tree
need not use the same orders on different paths.

Products of **extracted** high coordinates can escape
this reasoning. At \(Q>D^2\), for example,
\(x(x-D)=0\bmod Q\) holds at both 0 and \(D\)
and at none of the intervening integers. Arbitrary
nonlinear functions of the high index, data-dependent
divisors and unrestricted table lookups require
separate analysis.

### Quantitative consequences

If the conditional interval has at least \(2^H\)
positions, multiply the per-class bound by
\(6l/2^H<2^{24-H}\) for the six accepted reads,
using a union bound over all slots. A program may
be specialized to the slope, the public class,
previous reads and independent coins. It must be
sound for every current input given those choices.
A CRT transcript from the [corners](prime_norm_merge_xor.md)
depends, at fixed low fiber and fixed displacements,
only on \(Z_j\bmod P\), with \(P<2^{13440}\).
Grant this transcript by treating each residue
separately and interpolating its progression index,
at a debit of at most 13,440 bits. Raw extra advice
varying arbitrarily with the high input need not
preserve interpolation.

Each column gives a separate sufficient restriction
for the prime-hit probability on such short positive
paths to be **below \(2^{-32}\)**. The floor column
allows a single convex accepting path. Mixed costs
use \(B+34f\le H-90\) after any transcript debit.
The binary arc and conditional arc columns use 35
and 35.585 bits per decision. The latter follows
from \(3^{200}<2^{317}\).

| Free conditioning | Binary affine comparisons | Floors | Binary arcs | Conditional arcs |
| --- | ---: | ---: | ---: | ---: |
| Guard residue | 114,094,200 | 3,355,711 | 3,259,834 | 3,206,244 |
| Mixed cohort | 111,070,838 | 3,266,789 | 3,173,452 | 3,121,282 |
| High fiber | 55,535,373 | 1,633,393 | 1,586,724 | 1,560,639 |
| High fiber and CRT | 55,521,933 | 1,632,998 | 1,586,340 | 1,560,262 |

In the first two rows the arc tests must already
be affine in the remaining coordinate. The closure
under unrestricted raw dyadic products uses a high
fiber. These are path costs for a fixed answer.
Sharing operations across slots or using a different
preliminary classifier can change the price.
No hardware time per operation is inferred here.

## Applying the forced zeros directly to rows

At a nonempty forced corner the norm is missing
on **every row separately**. Thus the alternating
sum on each row equals its original membership
at the input. In particular the identity provides
no cancellation between distinct points of that
row. A [regular row](prime_norm_merge_geometry.md)
has span below \(2^{339568}<K\) in the integer
parameter. Since its index permutes modulo \(K\),
at most one hit belongs to a specified high fiber.
For any physical row, including the exceptions,
the parameter span is below \(\sqrt X/F\).
At most \(1+\sqrt X/(FK)<2^{29}\) positions can
belong to that fiber.

Suppose the only input information besides the
fiber and previous reads is the CRT transcript and
answers of individual row probes at the input or
the other forced corners. Fix the transcript by
fixing the label residue modulo \(P\). The interior
starts in this class form a long progression of
step \(P\) in high units. After the top trim at
\(d=192,\ w=128\) they have length greater than
\(2^{34}\), since before division by \(P\) there
are at least \(Q/2-dQ2^{-128}\) consecutive starts.
Force a missing norm on that progression too.
This supplies an input answering zero to every probe.
A sound all-zero path therefore cannot accept.

The first positive reply in \(M\) probes belongs
to one of the rows on that single empty path.
Even arbitrary adaptive choice from the transcript
and the replies thus gives a six-read hit upper
\[
        12l\left(P M 2^{29}/Q+192\,2^{-128}\right).
\]
At \(M=2^{55521969}\) it is below .375. Full
high-index access for choosing a row escapes this
particular bound.

## Replay

The [checks](prime_norm_interpolate.py) verified
1,632 forced progressions, 43 exceptional starts
and 153,870 positive colors. Length three failed
to force a hole in 1,005 four-term windows. The
floor paths passed 80,306 interior checks on 20,851
pairs. Dropping the first quotient changed an
interior branch in 4,312 examples. Dropping the
first comparison merged 6,490 pairs across that
branch. The modular paths passed 81,348 checks
on 20,967 pairs. All 23 eligible high-coordinate
product controls broke interpolation as predicted.

On the actual reduced fiber all 733 points on
768 positions matched the signed character count.
Of the 743 interior starts, 324 had a point. One
row choice per CRT transcript could reach at most
21 positions, whereas full-index choice could
reach all 324 given the row lists. This last
control grants the cost of first finding those lists.

Use the [single-thread command](prime_norm_merge.md)
with SCRIPT set to prime_norm_interpolate.py. The
first run detected an even slope in the modular
coverage test. Changing the cubic base from
\(7j+5\) to \(7j+4\) exercised the intended odd
slope. The last run added a constant-slope-zero
case and the changed-interior check. CPU and wall
seconds were .36/.43, .45/.46 and .54/.57.
Total **1.35 M4 CPU seconds**, 1.46 summed wall
seconds and 54,067,200 bytes peak RSS.

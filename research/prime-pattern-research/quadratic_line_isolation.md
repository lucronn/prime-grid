# Can a wrong singleton bit disappear from every first query?

## Protocol · 2026-12-18

Test a stronger form of the [finite collision
result](quadratic_line_visible.md) on the actual
[full-length decision plan](quadratic_line_rank.md).
For each screened index \(x\), try to isolate its
bit as the difference of two allowed first queries.
Include both the \(2^{22}\) survivor limit on
\(2^{25}\) positions and the 145 million strike
limit across all four blocks. Require a positive
uniform bound for every fixed \(x\), including
both raw endpoints. Distinguish additive formulas
from arbitrary scalar computations on an interval.

Use an inward odd unsigned step of at most
\((2^{252}-1)/2^{26}\), with sign chosen by
the half containing \(x\). Force the far endpoint
to fail the 7 test, make the step a unit at 17,
31 and 47, and average over this step progression.
Use the degree-eight upper sieve on larger wheel
primes. Account for every prime dividing a rank
and for finite endpoints. Try an analytic upper
bound on the sum of the inflation factors over
classes \(16n\pm1\), then compare with the actual
small primes through 4,096 and a tail bound.
Check the transfer of the proof to each of the
four sizes and both cyclic directions if the
margin allows.

Check the step argument and strike counts directly
on a mixed miniature wheel of 3, 5, 7, 11 and 13,
one or two forbidden residues per prime, and
every admissible index on a period of 256. Check
both adjacent windows, all step restrictions that
fit and every column of the query matrix. Compare
unrestricted cyclic queries against a fixed-stride
negative control and test empty lists.

Independently recalculate the [agent's forced
composite certificate](quadratic_line_visible.md).
Use a different prime sieve and modular powers,
a direct polynomial root check and independent
precision for the probability bounds. Where
possible strengthen the bound by adapting the
two-group degrees to the actual progression length.
Use tiny one-core checks only, with no new holdout
or large powers.

### Refinement before the replay

Use full widths \(2^{23},2^{24},2^{25}\).
The last width is the actual first-call size.
For the short synthetic test choose one forbidden
residue zero at three and the first one or two
at each remaining prime. Try widths 2, 4 and 8.
Use cap equal to width for the rank control and
also count cases fitting half the width. Check
fixed-stride rank loss on the unfiltered cyclic
list, then charge every skipped and empty row.
On the target certify the average with the four
primes 7, 17, 31, 47 and a uniform small-pattern
endpoint error of 250. Compare the analytic tail
and the 4,096-prime prefix. Check that admissible
later scans exist even imposing all remaining
capacity limits.

For the independent certificate use trial sieving
through \(2^{16}\), repeated modular squaring, direct
integer arithmetic for the four claimed roots and
FLINT's prime proof on their modulus. Bound logarithms
by the positive rational atanh series. Use the agent's
degrees at lengths \(2^{174},2^{178},2^{216}\),
then try odd upper-group truncation through five
with last small order zero if needed and compare
endpoint charges. The ordinary bound is also a
lower bound for periods smaller than the maximum.

## Independent forced-composite check

Write \(R=2^{252}\) and use \(r\) for the extra
observation period in the [visible list calculation](quadratic_line_visible.md).
The [independent replay](quadratic_line_isolation.py)
uses 6,542 trial primes up to 65,536, binary squaring
for \(K\), and rational products. It recovers 6,526
prefix classes, the two group masses and the lower
product bound. At \(q=184683593729\), the integer
prime test and the power of 3 agree. All four
claimed roots have \(N=0\), nonzero derivative
and \(AD\ne0\) modulo \(q\). The positive series
for \(\log x=2\operatorname{atanh}((x-1)/(x+1))\)
through degree 59, bounding the tail by the next
term divided by \(1-((x-1)/(x+1))^2\), gives the
Brun–Titchmarsh mass below 0.750652.

The prefix orders \(11,10,9,6\) give lower fractions
above 0.03085663 at \(2^{174}\), 0.03138486 at
\(2^{178}\), and 0.03142008 at \(2^{216}\).
At the actual minimum
\(H=\lfloor R/(2^{36}q)\rfloor\) the lower bound
exceeds 0.03139642. The four disjoint progressions
therefore give more than \(7.16\cdot10^{52}>2^{175}\)
screened composites per prime-containing class.

For an odd outer order \(d=3,5\) and large-group
mass bounded by \(x\), the lower Taylor factor used
in the replay is
\[
 \sum_{i=0}^d(-1)^i x^i/i!-
 \sum_{\substack{2\le i\le d\\i\ {\rm even}}}
 \binom i2\eta x^{i-1}/i!,\qquad \eta=2^{-14}.
\]
For a positive term subtract a union bound on
repeated pairs in the expansion of the power.
For a negative term use the whole power. The
polynomial decreases on the nonnegative axis
because the even Taylor section of \(\exp(-x)\)
is positive by the integral remainder. The same
sign argument as for the cubic applies pointwise
when every inner order has parity opposite to
its outer index. Orders \(11,10,9,6,3,0\) give
a negative bound even on the original class.
Orders \(13,12,9,6,5,2\) give a 185-bit endpoint
cost and a negative bound on the forced classes.
Neither improvement survived the finite error.

## Isolating one bit with valid first queries

Fix either sign and a screened index \(x\). Use
\(B=2^{25}\), and also test \(2^{24},2^{23}\)
as possible first widths under the same budgets.
Choose a signed odd step \(s\), positive in the
lower half of the raw line and negative otherwise,
with \(1\le |s|\le \lfloor(R-1)/(2B)\rfloor\).
All \(B+1\) positions \(x+is\) stay on the line.
Choose the step modulo 7 to make \(x+Bs\) hit the
unique rejected class. The step is a unit there
since \(x\) passes. Take its magnitude congruent
to one modulo 17, 31 and 47. These conditions
define one class modulo \(346766=2\cdot7\cdot17
\cdot31\cdot47\). There are at least \(2^{207}\)
eligible magnitudes at every width.

Average over the admissible steps. At ranks
\(1\le i<B\) the four small-wheel tests have a
deterministic pattern. Since each step is a unit
at all four primes, the number passing divided
by \(B\) is bounded by
\[
 P_s+250/B,\qquad
 P_s=(6/7)(13/17)(27/31)(43/47).
\]
Indeed inclusion and exclusion on these primes
costs at most \((1+1)(1+4)^3=250\) endpoints.
For larger wheel primes \(p\mid i\) there are
no strikes, since \(x\) passes. At every other
larger prime the step progression is invertible
and has the usual \(\nu_p\) forbidden classes.
An upper bound for the remaining product before
deleting primes dividing \(i\) is
\[
 U=\frac{0.12652981}{1.03844718P_s}.
\]
Here the numerator bounds the old complete
product and the denominator includes the [new
octave gain](quadratic_line_rank.md). The mass
is bounded by \(m=2.042727-\sum_{p\le47}\nu_p/p
<1.450438\). The degree-eight upper sieve on
the step progression adds at most \(m^9/9!\)
and \(E_8(7602950)/\#\{\text{steps}\}\) to the
product. The latter term is below \(9\cdot10^{-13}\).

The deleted primes multiply the product by
\(D(i)=\prod_{p\mid i,\ p>47}(1+\nu_p/(p-\nu_p))\)
over wheel primes. Expanding the nonconstant terms
and counting multiples of each squarefree product,
\[
 \frac1B\sum_{1\le i<B}(D(i)-1)
 \le\prod_{p>47}\left(1+\frac{\nu_p}{p(p-\nu_p)}\right)-1
 \le\frac z{1-z},\qquad
 z=\sum_{p>47}\frac{\nu_p}{p(p-\nu_p)} .
\]
The split primes are a subset of \(16n\pm1,\ n\ge4\).
Bound their terms by \(8/(16n-5)^2\) per pair.
The first term and the integral, plus the special
prime 7207, give \(z\le8/59^2+1/(2\cdot59)
+1/(7207\cdot7206)<0.010773\). Counting through
4,096 and bounding the later sum by \(4/(4096-4)\)
plus the special prime gives \(z<0.003696\).

Charge rank zero separately and drop the gcds
for the upper bound. The mean survivor fraction
in the first window is at most
\[
 1/B+U(P_s+250/B+z/(1-z))+m^9/9!
      +E_8(7602950)/\#\{\text{steps}\}.
\]
Even the analytic bound is below **0.124472**
at all three widths. The finite prefix improves
it to 0.122796. Thus some step fits the \(B/8\)
cap. Moving the window one step drops \(x\) and
adds a rejected endpoint. The second list has
one fewer survivor, including the possible empty
list whose sum is known. Reversing both windows
gives the opposite step direction in reverse order.

### Compatible strike budget

For \(p\mid s\) every rank passes that prime.
Otherwise each root contributes at most
\((B+1)/p+1\) strikes on the union. An upper bound
on the union is \(J=(B+1)2.042727+7602950\).
At \(B=2^{25}\) it is less than 76,145,497.
The remaining independent scans have mean at most
\((2^{26}-B)(2.042727+7602950/R)\). Use Markov
at \(145000000-J\) and subtract the [one-sided
capacity bounds](quadratic_line_stride.md) for
the remaining widths, with density 0.121860.
The lower margins for a **common** feasible
continuation are 0.00129990, 0.00011737 and
0.00033201 in descending width order. This proves
existence for the actual first query and for the
other widths used first. It does not assert that
every such later query is reached adaptively.

### Implication and scope

The two incidence vectors differ by the singleton
at \(x\). Over the binary field the first queries
span the entire screened space, of dimension
greater than \(0.1144895R\). Suppose a proposed
answer XORs fixed per-position bits on screened
entries, always contributing zero on rejected
entries. Correctness on **every** allowed first
query implies correctness on every screened slot,
by subtracting each adjacent pair. The empty
sum is zero. By the finite collision, if a prime
exists, such an exact formula cannot depend only
on unitary divisors through \(2^{36}\) and raw
index data of joint period at most \(2^{36}\).
The claim leaves arbitrary nonlinear computations
of an interval, distributional errors and methods
with further inputs open. Existence of an isolating
pair gives no useful lower bound on its sampling
probability.

Use the [one-core command](quadratic_line_supply.md)
with this replay's filename. The miniature checked
435 screened slot and width cases, 2,180 pairs,
1,464 satisfying the half-width cap and 874 empty
second lists. Every screened matrix had full
column rank. At fixed stride on the unfiltered
cycle of length 256 the rank was \(256-B+1\),
since the length-\(B\) sum polynomial is
\((1+x)^{B-1}\) in characteristic two for dyadic
\(B\). The M4 replay used 0.36 CPU seconds, 0.39
wall seconds and 58,818,560 bytes peak, plus
0.43 CPU seconds for the first pass. A separate
prime-researcher review checked the step, capacity,
strike and additive hypotheses. The argument
changes no screening or proof cost. The [direct
50% scenario](quadratic_line_rank.md) is still
308,334–337,421 T4-years and 23 exact answers
would still have to fit within 237.78 days total.

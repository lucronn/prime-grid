# How much does a 36-bit sieve buy?

## Protocol · 2026-12-18

As a matched conventional control, require no prime
divisor through \(Y=2^{36}\) after both input gcds
at the same target k, period and signs. Instead of
enumerating billions of roots, use the [explicit
prime progression estimates](quadratic_line_cells.md)
for a finite supply and cost projection. Keep the
same unmeasured hardware, local rate and independence
assumptions. Price construction, root tables,
strikes, proof and independent replay. Check the
relative gain after removing the split \(A,D\)
corrections that ordinary sieving already absorbs.
Use the conservative count \(2^{33}\) of root classes
including gcds. Compare a contiguous scan and an odd
affine scan. Retire deeper ordinary screening as a
standalone shortcut if even the optimistic gain falls
short of tenfold.

Test whether it saves one binary answer on the
[fixed-mark plans](quadratic_line_marks.md). Bound
the global survivor fraction using a two-group upper
polynomial through order six with inner orders
16, 15, 14, 11, 10, 7, 4 on the prefix ending at
\(2^{16}\). Compare against a direct upper bound
from the original wheel through \(2^{27}\), outer
order four, inner orders 10, 9, 8, 7, 4. Use both
upper and lower progression estimates, retaining all
exceptional-prime losses. Use the previous prime
mean interval \([1.11,1.30]\) and a second check
on \([1.1489,1.2169]\). Do not apply any deeper
local gain to the number of actual primes.

Test widths \(0.60,0.61,\ldots,0.67\) times each
old raw width, rounded down, and caps exactly half
as large as the original. Try a 145 million strike
limit on shorter scans, 165 million on full scans.
Test nonempty interval and parity answers, full
retention, with zero and 0.02 false marks per
\(2^{26}\) raw positions. Check the prior 23-call
profile with both mean bands at 0.065 parity and
0.45 nonempty, and at the necessary false floor
of the whole observable cells. Price a dedicated
ten-day sieve allowance in addition to the raw
charge and 75 days of reserve. Compare to the
21-bit decision bound under a single-guess model
without arithmetic side information. Validate
small upper polynomials pointwise through 32 hits
in each group, including a missing-term control.

Use one low-priority core, no new target search,
large sieve, new holdout, GPU or Colab. The
question is the improvement in the conditional
cost and response requirements. Charge the entire
oracle acquisition separately.

### Adaptive parity test and length refinement

The four-block nonempty plan cleared half on the
width grid and parity failed. Check whether this
gap is intrinsic to one-output parity queries.
Use the prime-researcher first-nonzero-transcript
argument on an independent Bernoulli prior with
mean 1.111 per \(2^{26}\) raw slots. Pad the set
of possible screened outputs to \(2^{22}\),
condition outside it and normalize each parity by
those external labels. Count missed pairs with
the same first nonzero singleton response. Charge
all duplicate leaves against missed singletons
and test monotonicity in the unknown density.
Exhaust the complete depth-two trees on four
labels up to equivalent output relabeling, or use
every mask at all three internal nodes and every
multiplicity partition at the leaves. Include
failure of a bound that assumes distinct outputs
without charging missing singletons. Compare to
the original uniform-assignment 21-bit bound.

Check the proposed three-block nonempty lengths
\((.662,.657,.657)\) on widths \(W/2,W/4,W/4\)
and the four-block comparison
\((.662,.657,.649,.649)\) on the original widths.
Apply the new density ceiling, the same strike
charges, both mean brackets and false mass caps
0, 0.04 and 0.05. Also check 22 parity queries
with two final attempts by omitting the last
bisection on the old schedule, charging the extra
proof. Keep the binary query type and number of
final candidates explicit.

## Supply without running the deeper sieve

Let \(W=2^{26}, R=2^{252}\). Keep one sign at a time.
Choose a uniform start and odd step modulo \(R\) for
each independent scan. Use the [same two primitive
gcds](quadratic_line_supply.md). At the old wheel the
lower screened fraction now exceeds 0.1182655.
With the extra restrictions through \(Y=2^{36}\)
the [class calculation](quadratic_line_cells.md) at
period one gives a lower fraction of **0.08848490**.
That lower sieve applies directly to any class whose
fixed prime tests pass, including the unrestricted
class without any assumption of primality.

For an upper bound, the sum of \(4/p\) over the
split primes in \(2^{27}<p\le Y\) is between
0.28745 and 0.28792 using the two-sided explicit
progression estimate. On a factor of \(A\) two
roots are lost and on a split factor of \(D\) one
is lost. Charge the previous upper mass 0.013747
for both losses. Additional nonsplit roots can
only decrease the product. Thus the complete
survival product through \(Y\) is bounded by
\[
 P=\frac{0.12652981}{1.03844718}
      \exp(-0.28745+0.013747)<0.09267034 .
\]
The finite upper sieve may omit gcds at \(p>Y\).

With hit counts \(S,T\) on a prefix and the rest,
use the upper polynomial
\(\sum_{j=0}^d(-1)^j\binom Tj B_{r_j}(S)\)
where \(B_b(S)=\sum_{i=0}^b(-1)^i\binom Si\),
\(d\) is even and every \(j+r_j\) even. Each
term is nonnegative at \(S>0\), and at zero
the polynomial is \(B_d(T)\). For prefix and
remainder masses \(u,v\), prefix product upper
\(P_s\), class counts \(C_s,C_l\), the finite
fraction is at most
\[
 P+P_s\frac{v^{d+1}}{(d+1)!}
 +\sum_{j=0}^d\frac{v^j u^{r_j+1}}{j!(r_j+1)!}
 +\frac1R\sum_{j=0}^d\binom{C_l}j E_{r_j}(C_s).
\]
On complete periods first replace each inner
sum by its product and then the outer one,
bounding each loss by its next elementary sum.
The last term charges one endpoint per compatible
CRT choice, using \(E_b(C)=\sum_{i=0}^b\binom Ci\).
Take \(C_l=2^{33}\), an overcount of all roots,
and use the [verified prefix](quadratic_line_visible.md).

| Prefix | Orders | Mean error below | Endpoint bits | Finite upper |
|---|---|---:|---:|---:|
| Old wheel | 10, 9, 8, 7, 4 | 0.000410 | 245 | 0.097334 |
| Through 65,536 | 16, 15, 14, 11, 10, 7, 4 | 0.000046 | 236 | **0.092728** |

The former uses \(u=2.042727,v=0.31\).
The latter uses the 6,526-class prefix with
\(P_s<0.206\), measured prefix mass bounds
and \(u+v\) bounded via the full mass 2.352727,
with outward rounding of the two terms.
Both polynomial checks passed all 1,089 small
pairs each. Dropping the final term gave 29
and 27 failures respectively.

## Direct test projection

When the cutoff moves, a split prime of \(A\)
or \(D\) already sieved to \(Y\) loses its earlier
exceptional correction. For instance the local
factor \((1-2/(p-1))/(1-4/p)\) for split \(D\)
times the new survivor gain \((1-2/(p-1))^{-1}\)
equals the generic sieve gain \((1-4/p)^{-1}\).
On \(A\) the previous correction already equals
the generic gain and the new gain is one. The
nonsplit \(D\) class was excluded by the gcds.
This leaves a **generic** extra log gain between
0.28745 and 0.287921, bounding the negative
log by its linear term times \(2^{27}/(2^{27}-4)\).
The exceptional upper log correction beyond \(Y\)
is at most
\[
 \left(4\cdot0.00003714+
       \frac{2\lfloor166096418/36\rfloor}{Y}\right)
 \frac{Y}{Y-4}<0.000283 .
\]
Apply these factors to the [same reference,
generic estimate and two measured octaves](quadratic_line_cells.md).
Under the same unverified local distribution law
the per-survivor probability is \(1.92972857\)
to \(1.93118464\) times \(10^{-7}\). This is
roughly a 1.30–1.34-fold gain over the preceding
sieve sensitivity. It uses ordinary divisibility
information and misses the first tenfold target.

In the independent trial model take
\(\lceil\log(1/2)/\log(1-p)\rceil\) tests.
A full scan has 5,938,121 to 6,222,871 expected
survivors by the finite bounds. Use the [affine
variance bound](quadratic_line_stride.md) and
charge its strike count with mass \(s=2.352727\)
and \(C=2^{33}\). At scan length \(L\) the mean
strike count is at most \(L(s+C/R)\) and variance
at most \(L(s+s^2+(C+C^2)/R)\). Cantelli at
165 million strikes on the full \(W\) and the
lower-tail capacity bound give a combined redraw
risk below \(1.15\cdot10^{-5}\). For \(n\) tests,
redraw probability upper \(e\), and path price
\(t=25.721604\) days, use total days
\[
 75+(n+1)t+\frac{10+W/86400000}{1-e}.
\]
Here \(n\) includes the successful proof and
the additional path is independent verification.
The 75 days include recovery, retries and other
setup. The selected scan's prime rate and the
one-T4 arithmetic timings remain hypothetical.
At these rates the independent median is
**3,589,233–3,591,941 tests, 252,934–253,125
T4-years** to the nearest year.

### What the extra ten days must cover

The [small prime setup](quadratic_line_supply.md)
needs extension to 36-bit moduli with double-width
intermediates. Segment enumeration, compute \(K\)
modulo each prime, generate the split square roots
and translate them to positions. The root count
bound is below \(2^{33}\), with at most \(2^{31}\)
fully split moduli by the earlier count of split
classes and at most 6,643,856 additional \(D\)
moduli. Budget up to three modular square roots
per split prime. A table of two 64-bit words per
root could consume 128 GiB. Stream it in batches,
applying each batch to every planned bitmap.
The full scan bitmap is 8 MiB. A prefix rank
structure, gcd work and witness recovery are
also required.

For a contiguous scan of \(W\) positions the
simple bound \(Ws+C\) can exceed 8.7 billion
strikes. Randomizing only its start gives the
same small mean, but the variance bound above
uses the random odd step. For each affine scan
use the [rotation procedure](quadratic_line_stride.md)
with separate roots at the exceptions. At the
old 34.44 microseconds per four-root setup,
four scans over the split modulus cap would
take about 3.43 CPU-days. That pilot excluded
prime generation, root finding, actual strikes,
indexing and gcds. The ten-day allowance for
the deeper sieve would require preparing and
applying an average of roughly 2,500 moduli
per second at the count cap. It is a proposed
cost allocation. Production runtime and memory
have not been measured.

## Distinguishing binary answers

Use the [first-mark and parity inequalities](quadratic_line_marks.md).
For a block of length \(L_i\) set
\(x_i=\mu L_i/W,\ y_i=\phi L_i/W\). The lower true
stop probability is \(p_i=x_i(1-(x_i+y_i)/c)-\delta_i\),
with \(c=1\) for parity or 2 for nonemptiness,
and the one-sided capacity charge \(\delta_i\).
An independent forward implementation gives
\(\sum_i p_i\prod_{j<i}(1-p_j-y_j)\) before the
single strike charge. It agrees with backward
recursion. Use the same endpoint tests on the
common mean. The deeper sieve changes the number
of eligible slots, not the raw prime count.

For the old 23 calls at full retention the
broad and narrow mean bands give parity floors
0.50080953 and 0.50470253 at \(\phi=0.065\).
Nonemptiness gives 0.50099034 and 0.50900993
at 0.45. The [finite observable-cell limit](quadratic_line_cells.md)
requires at least \(0.57156\mu\) false marks
for a whole-cell rule keeping all primes. Even
plugging the smallest such constants 0.6344316
and 0.656665284 into the nonempty calculation
gives only 0.44360767 and 0.44346680 for its
minimum lower bounds. Such markers cannot meet
the advertised false caps. A failed sufficient
bound alone gives no upper bound on their actual
success.

### A 22-query plan

Halve the old capacities to \(2^{21},2^{20},
2^{19},2^{19}\). On the declared grid the best
nonempty result uses scale 0.66 and gives floors
0.50743229 and 0.50391184 at \(\phi=0,0.02\).
The best parity floor at zero is 0.44529220,
at scale 0.65. Use the 145 million strike cap
once, across all potential scans.

The prime-researcher length refinement uses
**three** independent blocks of 22,213,033,
11,022,630 and 11,022,630 positions, with
capacities \(2^{21},2^{20},2^{20}\).
Query the first two for nonemptiness in order
and descend on the first hit. If needed assume
the third and test the final candidate.
The longest route costs 22 answers. The strike
loss is below \(2.09\cdot10^{-7}\).

| False mean cap | Three scans, broad band | Three scans, narrower band | Four refined scans, broad band |
|---:|---:|---:|---:|
| 0 | 0.51022043 | 0.52186157 | 0.50905262 |
| 0.04 | 0.50309252 | 0.51455494 | 0.50198346 |
| 0.05 | **0.50131832** | 0.51273623 | 0.50022377 |

The three scans take 44,258,293 raw positions.
After 1 ms per position, ten sieve days, 75
reserve days, one full attempted proof and
independent replay, this leaves 228.04454 days
for all acquisition and decoding, **10.36566
days per binary answer** on average. At the
highest tested false rate the broad-band floor
has only about 0.001318 of spare probability.
The plan requires an exact nonempty answer for
a fixed set of marks with extremely few errors.
The ordinary sieve by itself leaves millions
of composites in a typical scan.

## A separation between parity and nonemptiness

This argument concerns a known screened set of
\(S\) slots with **arbitrary** primality flags,
only their global mean interval known. The
algorithm can ask binary questions and output
one slot. Extra arithmetic data or additional
proof attempts are outside this model.

The [one-guess counting bound](quadratic_line_stride.md)
at \(S\ge0.08848490R\), using a uniformly random
set of \(\lfloor1.30R/W\rfloor\) positives, gives
success below 0.368160 for 21 binary answers.
Thus the 22 nonempty answers above at zero false
marks are optimal in worst-case depth for this
broad-band single-output model.

### Why even unrestricted adaptive parity needs 23

Take \(n=2^{22}\). Fix the search coins and pad
to a full tree of depth 22 with at most \(n\)
distinct possible screened outputs. An abstention
can be replaced by a guess. Enlarge the set of
outputs to \(n\) screened labels. Give every
screened position an independent Bernoulli flag
with probability \(p=1.111R/(WS)\).
Condition on all flags outside the enlarged set.
Their effect on any adaptive parity question is
a fixed bit for that node. Interchange child order
where necessary so that every remaining question
is the parity of a subset of the \(n\) labels.
The remaining prior is independent of those
interchanges.

Suppose the normalized tree misses \(t\) of the
\(n\) singleton inputs. At least \(n-t\) leaves
are needed for the successful ones, so at most
\(t\) of those successes have duplicated output
labels. At least \(n-2t\) singletons are therefore
correct and have unique output leaves. Group these
by the position of the first one on their singleton
answer paths. The capacities of the groups are
\(n/2,n/4,\ldots,1\), plus a single all-zero leaf.

Any pair within one such group must fail as a
two-positive input. Its two singleton paths agree
up to and including the first one. The preceding
zeros are still zero on the pair and the two ones
cancel. The pair enters a subtree containing
neither unique successful output. Filling all
groups would give
\[
 A=\sum_{j=1}^{22}\binom{n/2^j}{2}
  =(n-1)(n-2)/6
\]
missed pairs. Deleting at most \(2t\) leaves loses
at most \(t(n-2)\) such pairs. The singletons
give at least as much failure weight as those
deleted pairs since \((n-1)p\le1\). The zero
input always fails. Thus success is at most
\[
 1-(1-p)^n-Ap^2(1-p)^{n-2}.
\]
This increases for \(np\le1\). Factoring out
\((1-p)^{n-3}\), the derivative is
\(n(1-p)^2-Ap(2-np)>0\).
At \(np\le0.78473842\) the upper is below
**0.496935**. The prior mean lies outside
\([1.11,1.30]\) in realized count per \(W\)
with probability at most
\(1.111W/(0.001^2R)<1.04\cdot10^{-62}\)
by Chebyshev. Conditioning on the admissible
population therefore still leaves average
success below half. Averaging over all algorithm
coins gives an admissible placement on which
the randomized strategy fails the 50% target.

This is a worst-case result at the broader mean
band with one guess. At the old sieve depth
the [23-call construction](quadratic_line_rank.md)
already clears half with parity. Its raw parity
questions about true primes are also valid after
deeper sieving, since the newly removed slots
are composite. With two proof attempts instead,
omit the last bisection on the old schedule and
test the remaining pair. That retains the previous
success floor with 22 parity calls and allows
9.63902 days per answer after both attempts and
a replay, using the old setup.

### Verification

All \(16^3\) adaptive choices of the three
internal masks on four labels were tested for
all 15 equality patterns of the output leaves.
These cover all leaf assignments up to permuting
the labels. The 61,440 trees satisfied the
charged inequality. In 384 cases the pair
bound alone failed when the singleton loss was
omitted. The [replay](quadratic_line_deep.py)
uses the [one-core command](quadratic_line_supply.md).
The M4 run used 0.41 CPU seconds, 0.42 wall
seconds and 59,441,152 bytes peak, plus 0.35
CPU seconds for the initial grid. No target
sieve, large powers, GPU, Colab or new labels.

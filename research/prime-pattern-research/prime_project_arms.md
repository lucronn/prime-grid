# Twenty-three adaptive scalar reads on the rounded cube

## Protocol · 2026-12-19

Apply [adaptive parity bisection](quadratic_line_parity_tree.md)
to the **actual** [23-shift cube](prime_cube_compact.md).
Keep its common wheel through \(2^{20}\), residue two
at five and 23 distinct sampled denominators. Use
ordinary norm parity. On the first odd arm bisect to a
marked slot. Try one proof and one alternate replay.
For each \(j=1,\ldots,h\) use the disjoint prefix
\(0^{j-1}1\), with \(h=1,\ldots,8\). The size
\(2^{23-j}\) fits \(23-j\) further questions. Stop
for failure on all even arms. Compare the first
passing depth with its predecessor. Require .5 after
the common costs, under Dirichlet GRH, zero prior
exclusions and an exact affordable reader. Include
a matching 22-reply limit for the hidden-label model
if possible. Make no independence assumption on actual
prime flags. Count acquisition calls and slots across
the whole path.

Use the Walsh expansion of the event that every arm
is even. For each union of arms under the integer-shift
law upper bound the expected sign by the degree-six
truncation of the binomial series at minus two.
Check the pointwise tail by forward differences.
Extend the existing [joint sieve](prime_cube_joint.md)
to four and six slots. Average before transferring to
the rounded grid and charge a single sampler coupling.
Compare degree four and six, and seek a simpler
conservative bound with explicit constants. Check
the classifier, Walsh sums and adaptive tree for
all flags on small cubes, including more than two
marks. Check a wrong sign and a wrong descent on
direct toy norm parity. Count marker errors once.

Test a trimmed initial arm by cutting it in blocks
of \(2^{15}\). Fix the later arms and check success
in this block grid. Count generating an interval as
a union of disjoint suffix cubes. Consider separately
the stronger plan with more arms and fewer total
labels. Bound the cost to actually acquire the parity
at every step, distinguish the number of scalar replies
from the number of source coefficients inspected, and
reject any unconditional speedup based on bit counts
alone. No GPU or production search.

### Additional checks fixed before the sign calculation

For all 23 arms the union sizes in the Walsh average
are consecutive integers. Use the binomial summation
identity to evaluate the bound in constant dimension.
Charge the same upper bound for exceptional tuples
on every union, including the empty union. Test discrete
monotonicity and convexity of this conservative degree-six
polynomial on the whole grid by intervals. If certified,
minimize the position count among disjoint arms under
the depth caps by balancing the largest unsaturated
arms, then check the integer crossing and its neighbor.
The first arm may have a non-dyadic length. Count the
requests to implement that length with suffix cubes.
Compare the number of scalar queries with the amount
of work on the longest path.

### Checking an approximate first answer

Allow the first read to be replaced by an arbitrary
predictor of the fixed shifts and a limited view of the
anchor. Give it the top \(t\) bits and adaptive residues
with final lcm \(R\) satisfying \(2^tR\le2^{396}\).
Try to bound the best error in predicting the first
half's ordinary parity on the actual draw, conditional
on GRH, by comparing to the constant zero and charging
extra marks. Include any full-period binary linear
recurrence of order at most \(2^{396}\), or an arbitrary
function of such outputs within the same period cap.
Check whether 22 additional arbitrary bits still leave a
one-output strategy below half. Verify the endpoint
error directly and check small cyclic states exhaustively.

### Paired-anchor stress test

Before computing the constants, allow the predictor to see
**all but one predetermined anchor bit**, all frozen
rounded offsets and arbitrary private randomness. Fix the
hidden bit independently of the sampled grid. Couple
\(a\) to \(a'=a\mathbin{\rm xor}2^j\). Lower bound the
probability that the first true parity changes using its
marginal and the expected product of prime counts. For
different slots, change the anchor variable by this
permutation before applying Parseval on a separating
shift. For the same slot, drop the bit restriction and
apply the two-form upper sieve to both fixed lags.
Test an absolute error floor .09 and include ordinary
false marks, transfer and sampler costs.

If several fixed bits are omitted, pair two independent
anchors conditional on the visible bits. Bound the
variance of the conditional **prime count**, then the
best possible improvement for parity over guessing zero.
Use all ternary signed differences of the hidden bits
and a worst-case singular product bound. Compare one
through 20 missing bits and carry the strongest valid
bound forward by revealing additional bits. Check the
conditioning, tie cases and Parseval prediction on
exhaustive short panels including repeated visits.

## What the replies recover

Write \(q=2^{23}, X=2^{332192808}\) and take the
[full common wheel](prime_cube_compact.md) through
\(2^{20}\), with label residue two modulo five and
one at the other odd wheel primes. In each requested
subcube, return the XOR of ordinary representation
parities for \(4x^2+3y^2=N_e\) at positive odd
coordinates. For a prefix \(s\) and free suffix \(I\)
this is one [dyadic coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with the prefix displacement applied to the index,
all remaining weights set to one, and no field inversion.
The detector uses disjoint subcubes \(1,01,001,\ldots\).
After one answers odd, exactly one child is odd.
The other child's answer follows from its sibling
and the parent. At a leaf, expand and prove just
that label. Arbitrarily many genuine marks can be
handled. Failure occurs if every initial arm is even,
or through one of the separately charged losses.

For the first four arms this gives a **.50652378**
conditional probability floor with at most **23
adaptive binary replies**, one primary and one
alternate replay. The [independent proof](prime_project_arms_review.md)
gives .5021 using only affinely independent moments
and bounds the preceding three-arm probability
above by .495. With all 23 arms, the first
calculation gives **.53280652**. The probabilities
refer to an exact reader fitting the budget, under
Dirichlet GRH and zero prior exclusions.

### Sign bound on the actual draw

For a fixed union of arms with \(u\) slots let \(Z\)
count true prime labels, first under uniform integer
shifts. Average \((-1)^Z\) over an auxiliary inclusion
of each arm with probability one half. For every
fixed flag vector this is exactly the indicator
that all the arms are even. Thus there is no need
to assume independence of the arm replies.

For \(P_j(z)=\sum_{r=0}^j(-2)^r\binom zr\), write
\(E_j(z)=P_j(z)-(-1)^z\). We have \(E_j(0)=0\),
\(E_0(z)\ge0\) and \(\Delta E_j(z)=-2 E_{j-1}(z)\).
Consequently \(P_j\) is an upper bound at even
degrees and a lower bound at odd degrees for every
nonnegative integer argument.

Use degree six, with degree four as a control. In
the [integer-grid sieve](prime_cube_joint.md) a
coordinate splitting four or six tags into groups
of at least two has factorial product at most
4 or 48 respectively. The groups have at most four
members. The same Hölder bound of 1.012 and the
singleton-split alternative therefore give joint
upper factors \(J_4=1100,\ J_6=200000\) multiplying
\(p^4,p^6\). The replay checks both inequalities.
Take \(D_r\) to be the full-cube upper bound on
dependent \(r\)-sets from the [circuit census](prime_cube_trim.md),
independent of the union. Put \(J_2=0\). With
\(\xi=2^{-25}\), an upper polynomial for the sign
expectation on \(u\) slots is
\[
 S_j(u)=1+
 \sum_{\substack{1\le r\le j\\r\ {\rm even}}}
  2^r p_+^r\{(1+\xi)\binom ur+J_r D_r\}
 -
 \sum_{\substack{1\le r\le j\\r\ {\rm odd}}}
  2^r p_-^r(1-\xi)(\binom ur-D_r).
\]
Taking a negative count lower bound at a small
union is conservative. The constant excess over
one in \(S_6(0)\) is .00006807345 rounded up.

Transfer **each sign**, prior to averaging, to
the rounded grid. Freezing all other shifts, a
sign factors into two functions of magnitude one
on the anchor and the anchor plus the shift.
The [Parseval bound](prime_cube_wheel.md) costs
at most \(23\sqrt2\,2^{-42}\) in total for any
fixed union, hence also for the average. Use the
single \(2^{-35}\) envelope for that step, the
sampling caps, denominator distinctness and proof
distance. Subtract .002002 for execution and
.000000857902 rounded up for possible ordinary
extra marks anywhere. The table uses the unrounded
ordinary upper bound. For \(w_0\) prior exclusions
also subtract \(qw_0/K\).

With \(h\) full arms, the union size is uniform on
\(i q/2^h,\ 0\le i<2^h\). The [rational calculation](prime_project_arms.py)
sums on this grid by forward differences of the
polynomial and checks direct enumeration through
eight arms. Floors rounded down follow.

| Arms | Distinct slots | Degree four | Degree six |
|---:|---:|---:|---:|
| 1 | 4,194,304 | .29249597 | .29451465 |
| 2 | 6,291,456 | .41334938 | .42158389 |
| 3 | 7,340,032 | .46605792 | .47922180 |
| 4 | 7,864,320 | .49041270 | .50652378 |
| 5 | 8,126,464 | .50208585 | .51979276 |
| 8 | 8,355,840 | .51202347 | .53119381 |
| 23 | 8,388,607 | .51342201 | .53280652 |

### Fewest slots certified by this polynomial

For the more general disjoint-arm plan require that
arm \(j\) have at most \(q/2^j\) positions, allowing
zero-size arms. The replay proves that \(S_6\)
decreases and is convex on the integers through
\(q\). On 256 equal intervals bound each binomial
term in the first and second forward differences
at the appropriate endpoint. The upper on
\(q\Delta S_6\) is below \(-.1957\) and the lower
on \(q^2\Delta^2 S_6\) exceeds .8231.

If two arm sizes differ by at least two and the
smaller is below its cap, moving one position to
it decreases the average bound. Indeed the two
unions including just one of these arms become
closer at fixed sum, and the other two stay fixed.
For totals above \(3q/4\), therefore, the optimum
fills arms 2 through 23 and places the rest in arm
one. For smaller totals monotonicity permits extending
to the preceding tested failure. This optimizes
**this certificate** on the disjoint-arm class.

At first-arm length \(a\) the two equally weighted
ranges of union sizes are
\([0,q/2)\) and \([a,a+q/2)\). Sum each binomial
coefficient exactly by the hockey-stick identity.
The first passing length is **3,151,532** for a
total of **7,345,835** slots. The neighboring floors
are .499999993206 and .500000028708. At multiples
of \(2^{15}\) the first passing length is 97 blocks
or 3,178,496 positions, giving **7,372,799** slots.
The predecessor and passing values are .499793838124
and .500954342833. If limited to the original
four arms and cutting the first in the same blocks,
122 blocks pass with 7,667,712 slots and .50058543.

A contiguous first arm can begin at index \(q/2\).
Its parity is the XOR of one dyadic suffix result
per set bit of \(a\). After a positive answer, pad
the rest with zeros and descend by testing the full
lower half whenever both children can be nonempty.
Skip forced empty branches. At most 22 more suffix
queries suffice, and at most \(q/2-1\) additional
slot visits. The two trimmed lengths above use
at most **31 and 25** individual suffix reads
respectively if the first interval has to be
decomposed. A reader supporting arbitrary prefix
lengths directly still uses at most 23 binary
replies. In the untrimmed plan every requested
set is one suffix cube.

### Prices and upper limits

On full arms a successful path costs \(q-1\) slot
visits with repeated scalar scans. On either trimmed
23-arm path at most \(a+q/2-1\) visits suffice.
The [ordered decoder](prime_project_arms_reader.md)
can instead take completed marks once in leaf order.
Unordered representation toggles admit a 960 KiB
bitmap for the four-arm result. The same note proves
a full-orbit linear recurrence and translate bound
for the physical unweighted unary section. It uses
the index \(L/2-1\) with \(L=2^{d-2}\). A sparse
stream of completed marks would still have to be
generated.

With a 365-day year, 75 reserve days, two setup
hours, [one trace-three primary and its independent
signed replay](prime_cube_compact.md) at the stated
T4 rates, also allow 12–60 seconds to construct
both proof inputs by the [shared formula](prime_project_postcost.md).
The remaining **17,026,668–18,361,533 seconds**
must cover all acquisition, memory operations,
validation and retries. At 23 replies that averages
8.568–9.240 days per reply, or 2.030–2.189 seconds
per visited slot in the full plan. The 97-block
plan has 2.309–2.491 seconds per visit. The costs
of a feasible implementation are unknown.

For a one-proposal decision tree getting only
22 binary replies, freeze its coins and all
offsets. The list of possible outputs has size
at most \(2^{22}\). The [marginal bound](prime_cube_seven.md)
over a fresh anchor puts its chance below .449786
without any assumption about label independence.
This comparison allows no additional anchor
information for choosing which index to propose.
A more general version, including the cost of
approximating the first answer from bits of the
anchor, is proved in the [paired-anchor note](prime_project_flips.md).

### Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_project_arms.py
~~~

The 3,136 schedules gave 14,528 Walsh sign checks.
Wrong descent missed 1,392 marks. Of 96 direct
toy norm paths, 73 found a mark and seven missed
existing marks. Reversing the offset changed 133
query values in 616 slot visits. The separate
independent-set inequalities held on all 256
three-bit patterns. Ordered and sparse scans agreed
with recursive bisection on 5,310 patterns. The
section-order calculation passed 24 reduced orbit
checks and the period implication passed all
65,812 binary states through cyclic length 16.
A section length eight violated the proposed
generalization four times. The physical section
has length far above the required minimum 16.






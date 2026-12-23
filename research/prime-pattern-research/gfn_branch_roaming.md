# Two independently positioned windows of stored powers

## Protocol · December 21, 2026

The [single window](gfn_branch_window.md) permits any cut
but constrains all saved powers for one input to a contiguous
interval. The [aligned second window](gfn_branch_taps.md)
permits an arbitrary gap shared locally by the group.
Test whether its rank argument can handle input-dependent
gaps, even if the schedule can choose both positions after
constructing the tree.

* Keep two intervals each spanning 1,584 signed steps on
  the same path per input. Allow different endpoints and
  unrestricted tree depth. Grant each individual projection
  and all storage free. Use exact positive or negative
  formal targets with any retained subsets and ordinary
  components. Keep distinct products and the same prices
  and proof checks. Use no prime labels.
* Remove signed self-loops at the root. Prove an effective
  depth cap under arbitrary cancellations including an
  unused last interval. Partition **per charged edge**
  by the depth of the older interval. Seek capacity one
  at each extreme by using the common two-adic divisor,
  and a uniform bound in the middle using the aligned
  odd-support cover. Test the conservative cardinalities
  305, 100 and the independent researcher's proven bound
  when available. Report the threshold for one T4-year
  in this arithmetic price model and retain failures.
* Test a 1,584-edge width, a private cutoff of 4,096,
  and optimize the integer radius from 1 to \(2^{24}\)
  using monotone interval counts. Check against exhaustive
  small optimizations including both endpoints of every
  bin. For tiny signed paths enumerate all pairs of tap
  positions and signed combinations including cancellation
  and an added scalar. Verify the effective cap and the
  two extreme tests. Check the coefficient and determinant
  bounds for triples using direct integer substitution.
  Include a failure from imposing a depth cap before
  removing canceled intervals and a failure from combining
  distant taps as one narrow interval.
* Charge all other work at zero for the lower sensitivity.
  Also show the single-write sensitivity at 320 GB/s.
  The full list, its incidents, independent replay and
  proof stay charged in the campaign comparison. Use one
  priority-19 Apple M4 thread and tiny arithmetic only.

### Second design before the first calculation

The preliminary aligned cover of 106 is close to the
limit for this approach. Try larger depth bins. A minor
between jobs j and k has a power of two from the **smaller**
of their old offsets. To bound odd valuations of that
minor one can divide out the power directly. For the
valuation at two, instead rebuild the triple at the
earliest of its three old starts. If the sole low-valuation
job starts earlier than the other two, its opposite minor
can gain extra powers of two. Test this point explicitly.
Allow a split of the bin for exceptional valuations or
use the fact that the *other* two minors then have a
unique short term. Demand a proof covering arbitrary
relative positions. In all cases check the entire volume
bound when the old column is longer than the late one.
Compare the ordinary minor threshold with a wider threshold
using the prime seven, charging any additional exceptions
at full cost. Keep the original caps and gate.

### Three valuation levels

A very early low-valuation tap defeats removal of a common
power of two from its opposite minor. Use a three-level
cover instead. Allow residuals \(q,2q,4q\) with q odd,
charging one further row for a valuation gap of three.
For five, delete up to two rows with valuation above the
minimum using two halves of each depth bin. At seven and
above keep the ordinary argument. Predict that these
exceptions together with the three-level cover still
leave the lower time sensitivity above one T4-year.
Reuse the [axis construction](gfn_branch_taps.py) and
admit every split of a two-power across both axes.
Check the masks against direct divisors on a disjoint
strided panel. Use the threshold 41, cutoff 250,000,
and a direct interval bound above the cutoff. If the
test misses, report it before trying a finer cover.

### Refinement after independent replication

At a cap of 131 the first calculation exceeded one T4-year.
The independent reviewer noticed that the small-h prime
mask already pays for one lane divisible by five. Keep the
original h when deleting the exceptional rows. Charge just
one further lane at five for small h. Require the full replay
to reproduce the 131 result and to improve its cap to 130.

## Result

Two freely placed windows of 1,584 edges on the same signed
path still require at least **5,183,264,931 operations**
for the nominal list and **5,235,670,704** at .99 density.
At the lower modeled price that component takes 1.064340 /
1.075101 T4-years, granting every projection and all other
work for free. The arithmetic count holds without a timing
assumption. Its conversion to years depends on the price.
The [aligned variant](gfn_branch_taps.md#controls-and-price)
has a much stronger bound. The following argument permits
different gaps for every candidate, including unbounded
depths in the original tree.

## Effective depth and common anchors

Use the [formal powering tree](gfn_branch_window.md#disjoint-final-paths).
Let \(w=1584,\ T=4096,\ S=w+T+3=5683\).
Count at least T private operations for jobs with \(t_i\ge T\).
For a short job the total absolute seed weight is below
\(2^{t_i+1}\le 2^T\), including the scalar. The formal target
\(F_i=\pm(16x_i y_i)^L/(2W_i)\) has magnitude between
\(2^{332192436}\) and \(2^{333192839}\), with the upper
endpoint excluded.

Contract any initial signed step from one to one. The exponent
at depth d is below \(2^{d+1}\) and at least \(2^{d-1}\),
since after the first strict increase the excess over one
at least doubles. Relative to the power at the start of a
window, its contributions have an integer slope and a
signed remainder. The slope is at most \(2^{w+T}\) in
magnitude and the sum of all within-window remainders
and scalar contributions is below \(2^{w+T}\).

If the later slope vanishes, keep its scalar remainder
and use the end of the older window as effective endpoint.
At least one slope survives by the minimum target size.
For a single job write F for its target and i and j for
the older and newer starts, \(i\le j\).

* If \(j-i>w+T+3\), the older contribution is below
  \(2^{i+w+T+1}\), less than a quarter of the minimum
  newer contribution \(2^{j-1}\). Even including the
  remainder the target has magnitude at least \(2^{j-2}\).
* Otherwise express both windows at i. The combined
  remainder is below \(2^{j-i+w+T}\), negligible compared
  to the minimum target. The combined slope must be nonzero,
  giving \(2^{i-1}\le |F|+2^{j-i+w+T}\). The endpoint
  lies at most \(2w+T+3\) edges after i.
* With only the older slope left, the same single-slope
  argument applies at i, including the retained remainder.

Thus an effective endpoint can always be taken at depth
at most \(H=333192839+2w+T+6=333200109\).
It still lies much deeper than \(2^{24}+w\) by the upper
growth bound and the minimum target. The argument only
changes how an existing computation is counted. All
remaining charged edges belong to the original tree.

For radius R up to \(2^{24}\), charge a short job the
last R edges ending at this effective endpoint. For a
charged edge whose child has depth k, anchor V on that
path at depth
\[
 v=\min(k-w,H-R+1-w).
\]
This node is common to every job charging the edge. The
recent seeds all lie between V and at most \(R+w-1\)
edges below it. Assign jobs with one effective interval
to the late group below. For the others write u for the
start depth of the older interval. Put
\(K=4L-1,\ a=R+S\). Every target is divisible by \(2^K\).

### The two extremes each admit at most one job

For \(u\le e=K-a-S-3\), treat the older powers as part of
an additive constant. In \(F_i=A_i V+C_i\) the coefficient
is below \(2^a\) in magnitude and the constant is below
\(2^{\max(a,u+S)+1}\), including any retained scalar tail.
The pair determinant is divisible by \(2^K\) and smaller
than that in magnitude because \(2a+3\le K\). It vanishes.
Both slopes are nonzero by the target size, and proportional
slopes are impossible by the [reduced ratio](gfn_branch_window.md#disjoint-final-paths)
of at least \(13^L/2^{369}\) on an odd side.

At the other extreme take
\[
 \ell=\min(K-2a-3,3L-369-a-1).
\]
If \(u\ge v-\ell\), express both intervals at the common
node of depth \(v-\ell\). For each pair of seeds the
shared trunk before V counts only once in the determinant.
The union of the paths from the anchor to the two seeds
has at most \(\ell+2(R+w)\) edges. Signed digit span two
and the two private coefficient sums therefore give a
determinant below \(2^{\ell+2a+3}\le2^K\). This also
covers the extra scalar tail after cancellation, bounded
by \(2^{w+T}\). The slopes are below \(2^{a+\ell}\),
so again the zero determinant cannot represent distinct
targets. The selected radii have \(\ell>w\).

### The middle permits a short integer relation

There are at most
\[
 M=\max(0,H-R+1-w-\ell-e-1)
\]
possible middle depths u. Group consecutive starts into
bins of at most m integer positions. Take U at the first
depth of a bin on the common trunk. Every older window
in that bin ends before V. With \(b=m-1+S\) we have
\[
 F_i=A_iV+B_i U+C_i,\qquad
 |A_i|<2^a,\quad |B_i|<2^b,\quad |C_i|<2^{\max(a,b)}.
\]
Require \(a+b+\max(a,b)+3\le K\) and
\(2\max(a,b)+1\le K\). As in the
[aligned proof](gfn_branch_taps.md#determinants-with-one-more-column),
replacing the constant column by F makes the three-row
determinant divisible by \(2^K\), so it vanishes. A zero
minor \(m_{ij}=A_iB_j-A_jB_i\) would also force the other
two minors to vanish. That would give proportional rows
too small for the reduced ratio. Consequently each triple
satisfies
\[
 m_{jk}F_i+m_{ki}F_j+m_{ij}F_k=0,\qquad
 0<|m_{ij}|<2^{a+b+1}.
\]

## Larger depth bins from three valuation levels

Write \(D_i=x_i y_i\) and \(h=\gcd_i D_i\) in the bin.
For a prime p, choose a job k with minimum valuation of
D at p. If two other jobs i and j exceed that minimum
by at least one, their opposite coefficient \(m_{ij}\)
must be divisible by a p-power at least \(p^L/2^{369}\).
This follows from the triple relation after removing the
p-part of \(F_k\). The component denominators account for
the loss. At two there is no loss because W is odd.

For the smaller bins the condition \(a+b+1\le2L-369\)
allows the [two-level cover](gfn_branch_taps.md#the-residuals-must-use-different-primes).
It gives 98 per bin, but the nominal sensitivity is only
.812881 T4-years. To enlarge bins use
\[
 a+b+1\le\lfloor14L/5\rfloor-369,\qquad
 a+S+\lfloor(m-1)/2\rfloor+1\le\lfloor58L/25\rfloor-369 .
\]
Here \(7^5>2^{14}\) and \(5^{25}>2^{58}\).

* Each prime at least seven divides at most one residual
  \(D_i/h\). At most one residual has valuation at two
  of three or more. The remaining residuals are q, 2q
  or 4q with q odd.
* Divide the bin into two consecutive halves with sizes
  differing by at most one. If two residuals in the same
  half contain five, write their start offsets from U
  as \(d_i,d_j\). Each old coefficient is \(2^{d_i}\)
  times a coefficient below \(2^S\) in magnitude.
  Divide \(m_{ij}\) by \(2^{\min(d_i,d_j)}\). Its
  magnitude is now below
  \(2^{a+S+|d_i-d_j|+1}\), preserving every factor of
  five. The second inequality rules out this pair even
  when k is in the opposite half. There are at most
  two excess-five jobs. Removing that power of two
  cannot serve the same purpose for the valuation at
  two itself.

### Covering every possible common divisor

Keep h fixed even when dropping exceptional jobs. Use the
two [axis lists](gfn_shift_four.md#inventory-and-the-shared-calculation)
before any sieve, with \(D\in[\mathrm{LOW},\mathrm{HIGH}]\)
from the full intervals. Each remaining odd quotient uses
only primes through 2,017.

For \(h<250000\), split \(h=ab,\ a\mid x,\ b\mid y\).
Pay once for each possible odd grid prime through 41.
For larger least primes, form masks at a and b for the
least odd prime of the residual, allowing a sentinel for
one. The permitted exponent pairs of two have nonnegative
sum at most two. Take the union truncated at the smaller
of the two mask maxima and union over splits. This collects
all possible minima. The [checker](gfn_branch_roaming.py)
processed 1,797,411 split visits and found 81,755 nonempty
masks with maximum price 128 at h = 17,710. A separate
783-product panel verified all 2,183 bins against direct
divisors, with 2,229 / 1,774 / 1,159 admissible divisors
at the three valuation levels.

For \(250000\le h<\lfloor\mathrm{LOW}/(4\cdot2017)\rfloor\)
the odd part exceeds 2,017 and must be composite. It
has a prime through \(\sqrt{\mathrm{HIGH}/250000}\),
giving 89 choices. For larger h, composites have a prime
in a set of 22. For each possible smallest scaled prime
residual z among the others, count the primes p for which
p, 2p or 4p lies in \([z,z\,\mathrm{HIGH}/\mathrm{LOW}]\).
There are at most 41. At most one row has odd part one
since the interval ratio is below two. This gives 64.

Adding all three exceptions initially gave 131. The
independent audit rebuilt the axes with a largest-prime
sieve and inserted odd residuals directly at common
divisors below one million. From 3,405,987 insertions
and 149,716 nonempty masks, the union at h, 2h and 4h
reproduced the same 81,755 masks by occupancy and the
same worst case. The reviewer observed that the small-h
price includes five already. Dropping both excess-five
rows leaves the original residuals free of five. Thus
the cap is \(\max(128+2,89+3,64+3)=130\).

## Optimization and controls

Each edge serves at most \(2+130\lceil M/m\rceil\)
charged jobs. For any fixed bin count n, smaller radii
keep feasibility because the available bin width increases
and M decreases. Binary search the largest feasible R
for each n, stopping when \(2^{24}/(2+130n)\) cannot
improve the best ratio. Divide R by the capacity and
take the smaller of this and T to include private-only
jobs. The optimum here concerns this charging formula.

| Method | R | Bins | Per-bin cap | Edge capacity | Nominal T4-years | .99 T4-years |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Prime inventory alone | 8,198,975 | 33 | 305 | 10,067 | .261298 | .263939 |
| Original two-level mask | 8,198,975 | 33 | 106 | 3,500 | .751566 | .759165 |
| Two-level protocol threshold | 8,198,975 | 33 | 100 | 3,302 | .796633 | .804688 |
| Refined two-level cover | 8,198,975 | 33 | 98 | 3,236 | .812881 | .821100 |
| Three levels | 11,219,619 | 26 | 131 | 3,408 | 1.056220 | 1.066899 |
| Three levels with five counted once | 11,219,619 | 26 | 130 | 3,382 | 1.064340 | 1.075101 |

Here \(e=22323443,\ \ell=11103824,\ M=288551639,\ m=11098142\).
The final rate is 3,317.450917 operations per job. An
independent check at 26 bins found two bits of slack and
a one-bit failure on increasing R by one. The independent
replay checked all competing n through 40 for the first
three-level result and the elementary upper bound beyond.
The parent replay exhaustively checked 5,868 scaled radius
choices including bin edges.

The signed-path replay covered 427,680 recent, 116,640
canceled-recent and 43,740 constant combinations. At
depths 32, 64 and 256, \(5-2V+(2V-1)=4\) defeats capping
depth prior to cancellation. Both extreme tests passed
4,005 pairs, with 1,871 failures of the narrow-window
control. Direct substitution passed 117,480 triples and
266,904 close-minor checks. The two rows with coefficients
\((1,2^{23})\) and \((2,2^{23})\) have minor \(-2^{23}\).
Removing the common shift drops the two-adic valuation
to zero.

### Costs and limits

At .00648008869930816857 seconds per operation the table
prices only the lower count. Spending the entire year
on these operations would allow 6.088363 / 6.027423 ms
per step. A dense 332,192,806-bit write per operation at
320 GB/s takes .021313 / .021529 years. This weaker
sensitivity leaves substantial room. Early small values
or implicit representations can avoid such a write.
Other circuits, three or more separated intervals,
residue-specific relations and different tests are open.

Retain the [baseline, supply and full charges](gfn_branch_window.md#reproduction-and-scope)
at the same modeled discovery and proof odds, 0% time
credit and 1×. Run gfn_branch_roaming.py with the
[offline command](gfn_wave_bisect_price.md#reproduction).
The initial, controls and final passes used .72, .92 and
1.19 M4 CPU seconds, .73, .96 and 1.22 elapsed, peak
45,760,512 bytes. The independent census and price check
used .82 CPU seconds, .85 elapsed, peak 46,530,560 bytes.
All ran locally at priority 19 on one thread, with no
device or cloud use.

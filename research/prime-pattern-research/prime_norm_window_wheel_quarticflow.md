# Sharing the final screening passes as square time falls

## Protocol · December 20, 2026

Retain the [eight logical deliveries](prime_norm_window_wheel_quarticdual.md),
their depths, bin widths, test order, quotas and scores. Keep the
[limb price](prime_norm_window_wheel_quarticlimb.md) from the two
16-step receipts as the base case, and reduce the full primary
square price hypothetically by 1%, 5%, 10% and 20%. The [row
trial](prime_norm_window_wheel_quarticrotation.md) found that
the final CPU delivery already binds at 5%. Never infer a device
speed from the local row pilot. Retain all 40 fallback slots,
corrections, builds, transfer, proof, screening and reserve costs.
Use 1.6 ns per phase and keep .8, 1.8 and 2 ns as stress prices.

The [existing schedule](prime_norm_window_wheel_quarticcoalesce.md)
only joins neighbors across four of seven boundaries. Try any
number of calls across each boundary, with no required periodic
residue classes. A physical call at one prime covers contiguous
whole logical intervals, costs 10 µs plus the original phase
cost and starts on the first covered pass. Generate primes in
increasing order with the original padded counts and generation
allowance. Charge 100 ns per padded ordinal for every pass
incident to an enabled boundary. Test all 128 boundary masks.

Derive a minimum elapsed time among schedules using singles
and pairs. Bound the optimum even when a call may span more
than two intervals. Try to close the gap by matching the lower
bound to a constructive schedule. Report any gap. Reject a
claim of optimality if the feasibility monotonicity, lower
bound or dispatch construction fails an exhaustive tiny case.
Reject an advantage if the old or new calendar fails a direct
release replay, if any input disappears or is marked twice, or
if the modeled calendar fails to fall at a matched rate.
Test shorter actual prime prefixes, including zero and mixed
depths. Include an incorrect route control. Separate arithmetic
predictions from observed scan timings. Start with an exact
integer calculation and tiny mock lists on one low-priority
M4 thread. No target tests, new labels, GPU or cloud.

## Follow-up after the pair-only solution

The first test gave a 40.431764-year gap to the relaxed
lower bound at both 1% and 5% primary reductions. It also
gave strict gaps on 14 of the 280 tiny cases. The bound
ignored the need to scan a third interval early when two
successive joins share an ordinal. Test the prime-researcher
agent's shortest-run assignment. For fixed boundary counts,
require every contiguous intersection to attain its smallest
possible size simultaneously. Use the exact cost of these
intersections in a backward recursion for the smallest
cumulative numbers of joins. Compare its optimum to all
tiny partitions and the previous bounds. Test the attained
schedules by replaying the full ordinal ranges as endpoint
blocks and clipping them against shorter actual lists.

Require exact integer optimality for the rounded arithmetic
model to report a closed result. Compare the new fixed-depth
numbers to the [newly available shallower schedule](prime_norm_window_wheel_quarticfrontier.md).
The longer proof-step receipt used the same worst prices.
Keep the original 16-step references for reproducibility.
Report both scheduling and depth effects without multiplying
savings. Execution timings and candidate quality remain open.

## Result

At the current price the minimum among the specified continuous
interval scans is **290,269.47 projected years**, matching the
earlier 128-class sensitivity. The 64-class baseline costs
290,324.77 years. This leaves at most 55.30 years or .01905%
from scheduling alone at the current rate. The new result is
an optimality proof within the fixed model, including how it
changes when screening becomes the bottleneck.

### Cuts and counts

Use one-based passes \(1,\ldots,m\), with \(n_i\) nondecreasing
padded prime counts. Use common increasing prime ordinals.
Here \(m=8\), with depths 52,56,60,60,60,60,61,61 and ends
1,2,4,7,11,18,23,26 in bins of 4,096. Put \(w_i\) equal to
the phase cost for the whole width of pass \(i\) on one prime
and \(s=10000\) ns the setup. For an enabled set of boundaries
charge generation at 5 ns per integer on every pass and
dispatch at 100 ns per prime at each incident pass.
Let \(B_i\) denote the ordinary cumulative CPU cost including
those fees through pass \(i\), less all primary square times
strictly before it. Then total elapsed time equals the
primary square cost plus serial charges plus the largest
adjusted cut. This is the forward waiting recursion expanded
back to the first release.

Let \(A_i\subset[0,n_i)\) contain ordinals joined across
boundary \(i\) and \(x_i=|A_i|\). Define \(C_i=\sum_{j\le i}x_j\)
and \(C_0=0\). Take \(A_m\) empty. Each run of consecutive
joins is a single call on the concatenated interval. At
cut \(i\) the exact adjusted cost is
\[
 B_i-s C_{i-1}
 +\sum_{j=i}^{m-1}w_{j+1}|A_i\cap\cdots\cap A_j|.
\]
A setup disappears for each join ending by this cut. An
interval beyond the cut has been prepared precisely when
all intervening boundaries were joined. The cost is monotone
under deletion of leading intervals on one ordinal. Hence
when actual prime counts come in below the padded budgets,
trim each physical call to its surviving suffix, issuing
it at the first surviving pass. This only removes or delays
work. The dispatcher needs the achieved earlier counts to
avoid skipping a later ordinal whose planned first pass had
no such prime. There are no duplicate strikes or missing
prime/exponent comparisons. The marks for later bins remain
private until their original delivery.

### Adjacent calls

For single and double calls only, at a trial delay \(D\)
the slack before a join is \(D-B_i+sC_{i-1}\). Any negative
slack rejects that path. For enabled boundaries the maximum
possible cumulative number of joins satisfies
\[
 C_i=\min\left(C_{i-2}+n_i,\,
 C_{i-1}+\left\lfloor\frac{D-B_i+s C_{i-1}}{w_{i+1}}\right\rfloor
 \right)
\]
with \(C_{-1}=0\). The first term enforces disjointness
with the preceding join. Select any permitted number from
the complement in the new, weakly larger prefix. Both terms
are nondecreasing in the preceding cumulative counts.
Induction therefore gives simultaneous prefix dominance
and an exact feasibility test. Disable an edge by setting
\(C_i=C_{i-1}\). Check the last slack and bisect on delay.
Changing the first term to \(C_{i-1}+n_i\) and forgetting
the extra interval charges relaxes arbitrary spans and
gives a lower bound. The same monotonicity proof applies.

### Exact arbitrary spans

The prime-researcher agent identified a simultaneous
construction. At boundary \(j\) choose \(x_j\) ordinals
with the shortest immediately preceding run of joins,
breaking ties by increasing ordinal. For each \(i<j\)
the preceding intersection \(A_i\cap\cdots\cap A_{j-1}\)
is the set whose run has length at least \(j-i\).
These sets are nested. Filling shortest runs first
therefore minimizes overlap with all of them at once.
Induction gives the sharp equality
\[
 |A_i\cap\cdots\cap A_j|=
 \left(C_j-C_{i-1}-\sum_{k=i+1}^{j}n_k\right)_+ .
\]
At each step adding a new boundary subtracts \(n_j-x_j\)
from every previous intersection down to zero. Handling
whole ordinal ranges of equal run length keeps the
computation independent of the number of primes.

For a given delay \(D\), set
\(M_i=\max(0,\max_{\ell\le i}\lceil(B_\ell-D)/s\rceil)\).
Necessarily \(C_{i-1}\ge M_i\). Start at
\(C_{m-1}=M_m\) and work backwards. For cut \(i<m\) put
\(H_j=C_j-\sum_{k=i+1}^j n_k\) and let \(a_i\) be \(n_i\)
on an enabled edge or zero otherwise. The least possible
\(C_{i-1}\) is the maximum of \(M_i,\ C_i-a_i\) and
\[
 \left\lceil
 \frac{B_i-D+\sum_{j=i}^{t}w_{j+1}H_j}
      {s+\sum_{j=i}^{t}w_{j+1}}
 \right\rceil,\quad i\le t<m .
\]
In fact \(H_j\) is nonincreasing since \(x_j\le n_j\).
The weighted sum of the positive parts of \(H_j-C_{i-1}\)
is the largest prefix sum, including the empty prefix.
Every listed lower bound is necessary. Taking \(C_{i-1}=C_i\)
always satisfies the local cut and \(M_i\) by construction,
so the computed maximum never exceeds \(C_i\). All bounds
are nondecreasing in the already computed suffix. Backward
induction proves componentwise minimality. Feasibility is
equivalent to obtaining \(C_0=0\), and the shortest-run
assignment realizes it. One delay check takes quadratic
time in the number of passes. No independence assumption
enters the scheduling result.

### Calendar

The [integer replay](prime_norm_window_wheel_quarticflow.py)
uses \(10^5\) ticks per ns. It rounds the verified reference
to 12.629118549 ms, then applies the indicated whole-square
time reduction exactly. At most half a picosecond of
rounding per reference square costs under .000012 years
on the primary list. All 128 masks enter the comparison.
Skip a mask only when its relaxation cannot improve the
current feasible result. Check a successful delay and
the infeasibility one tick below it for the solved masks.
The script reports one attaining schedule. Equal elapsed
times can have different total CPU work.

| Primary reduction | Original years | Pairs only | Arbitrary spans | Relaxed floor | Saving vs original | Factor |
|---:|---:|---:|---:|---:|---:|---:|
| 0% | 290,324.77 | 290,269.47 | 290,269.47 | 290,269.47 | .01905% | 1.00019 |
| 1% | 288,643.41 | 288,037.06 | 287,996.63 | 287,996.63 | .22408% | 1.00225 |
| 5% | 286,385.40 | 280,606.86 | 280,566.43 | 280,566.43 | 2.03187% | 1.02074 |
| 10% | 284,869.73 | 273,196.43 | 272,295.90 | 271,535.74 | 4.41389% | 1.04618 |
| 20% | 281,838.39 | 264,659.91 | 259,513.17 | 254,840.96 | 7.92128% | 1.08603 |

At .8 ns all five reference schedules attain their startup
floor. At 1.8 and 2 ns the current-rate span minima are
300,447.51 and 316,188.84 years, worse than the independent
one-bit changes of 295,183.73 and 295,185.44 years. At
1.6 ns and 5% faster squares the one-bit plan already takes
about 280,425 years, also shorter. At 1% the span solution
lowers the original calendar by 646.78 years. Both the 1%
and 5% optima need one type of triple call, on the first
128,881,762,225,043 padded ordinals across passes 1 through
3. These triples explain the 40.43-year differences from
pair-only optima. At 10% and 20% the simple lower bound
misses by 760.16 and 4,672.21 years.

At today's rate the first attaining mask uses boundaries
2 through 5 and joins respectively 1,646,256,815,685,057,
6,790,863,765,817,485, 2,795,228,836,347,671 and
3,108,447,429,180,598 ordinals. CPU work for this example
is 257,581.72 years in parallel. Release one is unavoidable
and no waiting after that is needed. No assumption about
cost-free dispatch is required. The exact optimum is in
the specified uniform padded cost model. A timing result
for the new list of physical calls remains open. Keep
the existing 64-class reference as the measured-input
projection pending that check.

### Validation and cost

The [replay](prime_norm_window_wheel_quarticflow.py)
exhausted 3,053 partitions over 280 four-pass cases and
replayed 3,920 clipped prefixes. The first strict gap
has counts 0,1,1,3, mask 6, widths 8,2,3,2, work
6,20,26,39, fixed costs 2,1,5,4 and setup 11.
The relaxed delay was 13 and the exact and pair-only
values both 15. Skipping the first two ordinals at the
second pass after a zero-length first pass lost both
when clipping was omitted.

The independent BigInt check covered all masks and
nondecreasing counts through three on two to five passes,
1,276 cases, 31,300 partitions and 23,536 clipped prefixes.
Its LCG starts at 1234567, advances by \(1664525u+1013904223\)
modulo \(2^{32}\) and returns one plus the shifted high 24
bits modulo the requested range. Use counts in lexicographic
order and masks increasing. Draw generation, service, width
and setup with limits 11,40,8,14 respectively and charge two
per dispatched ordinal. There were 68 strict relaxation gaps.
The independent solver agreed at 1% and 5% on both masks
and exact delays of 2200702103996474729016874 and
15383339470866431197833970 ticks. Interpreter cost unmeasured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticflow.py
~~~

Both parent runs took 1.86 M4 CPU and 2.17 wall seconds,
peak 46,694,400 bytes. No new GPU, cloud or prime label.
Keep the [conditional supply and score](prime_norm_window_wheel_quarticdual.md)
of .500083251 on 2,181,282 slots, 9,306,635 eligible TF17
and 8,790,679 TF18 positions, with the full 40 fallbacks,
proof, independent replay, preparation, builds, corrections
and reserve. Next test changing individual opening depths
while preserving the three published probability floors.

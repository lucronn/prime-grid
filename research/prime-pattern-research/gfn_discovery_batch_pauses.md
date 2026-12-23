# Charging active transitions with arbitrary pauses

## Protocol · December 21, 2026

The [contiguous-step bound](gfn_discovery_batch_pairs.md#last-defects-with-staggered-starts)
charges simultaneous entries in consecutive layers. Test
how far the obstruction survives if every candidate can
wait arbitrarily, including inside any marked window.
Retain the literal mixed trajectory and the same eight
draws. Allow free persistence through inactive layers,
free reassignment of representatives, no routing cost
and no price for reading a cached but inactive entry.

Count the union of projective values used as targets on
the previous tick and as sources on the current tick.
Permit a value serving both roles to count just once.
Enforce at most one transition per lane per tick. Derive
a first bound from at most eight marks per defect. Then
try a second-moment argument using exact suffix lengths
and a fractional split between the two charges at each
height. Seek at least 95% of the contiguous count without
assuming a positive cost for a pause. Check all height
cells with rational arithmetic. Keep any failed class
assignment. Test the counting rules on all short abstract
marked paths and on small staggered examples with actual
fractional powers, including stretched and repeated gaps.
No more exponent draws or target primality tests.

### A bounded live set and persistent cache after the weight pilot

The first rational matrices have extreme second moments
256 and 2 and first moments 32 and 2 on opposite
orientations. A direct additive test with potentials
15,2,2,0,0,0,0,0 in order of increasing suffix length
gave a maximum of 17. Test the refinement that the
same target cannot support eight marks for both bits.
Require all 64 inequalities, including self-pairs.
Price at most 199 entries per layer separately.

Then discard the charge for every active occurrence
after a value enters a cache. Count just admissions,
including initial values. Require both endpoints of
each charged edge to be simultaneously available.
For a fixed pair of particular uninterrupted residencies,
separate repeated use of that same directed transition
by the same lane. Seek a deterministic inequality
between paid admissions and marks on repeat uses,
including arbitrary eviction, reloading and self-edges.
Check small traces against direct expansion. Specify the
repeat fraction needed to fit one T4-year at the earlier
unverified rate per admission, all else free. Keep read
bandwidth and actual computation separate.

## How much can a single use carry?

Use the [same marked exponents and confidence event](gfn_discovery_batch_frontier.md#physical-activity-and-simultaneous-confidence).
From each filled quota of 1,562,424 / 1,578,221 inputs
choose R = 437,986 / 453,783 distinct rows with at least
\(T=183520000\) marks each. The existence of both cores
holds on the same one-sided 95% sampling event. This
event concerns the cost model. The discovery probabilities
use a separate conditional prime model.

Keep a nonzero short projective value for every logical
state in each binary chain. Different integral representatives
of the same global fraction may be used freely. A pause
keeps that logical state. Switching to a globally different
fraction during a pause, even if it agrees on one input,
would be an additional operation outside this model. A
tick may process any subset of lanes with at most one
update each. A lane can wait arbitrarily many ticks.

Use the [projective height and local capacity](gfn_discovery_batch_pairs.md#projective-heights-and-local-equality).
A mark starts an eight-update word whose first three
bits are nonconstant. Assign it to its last defective
update, meaning an update that holds on the lane but
fails as a global identity in the cyclotomic field.
Every mark has such an update by the [valuation check](gfn_discovery_batch_frontier.md#seven-consecutive-global-transitions).
If one update receives m marks, at most one can start
at each of the eight possible offsets. Some assigned
window therefore contains at least \(m-1\) exact updates
after the defect. The argument uses logical steps and
is unaffected by gaps in execution.

Put
\[
 H_r=2.085+(52-2.085)2^{-r},\qquad 0\le r\le7.
\]
Assign each projective value the largest r for which its
height is at most \(H_r\). Having k exact successors
implies height below \(H_k\) for \(k\le7\). Thus a
source of class r and target of class s can have
\(m\le s+1\). Per fixed ordered pair and bit b the number
of distinct lanes using this defect is at most
\[
 c_b(r,s)=\left\lfloor
 \frac{2H_r+1.585b+H_s}{39.59}\right\rfloor .
\]

An independent reviewer found an additional bit restriction.
When \(m=8\), one mark starts at the defect itself and
the next seven updates are global. At both places above
three the target must have the same valuation v, and for
the seven-bit suffix w one has \(|128v+w|\le25\).
For \(v=0\) the first two suffix bits are 00, while for
\(v=-1\) they are 11. The first three bits of the mark
must differ somewhere. Consequently **only one defect
bit can receive eight marks for a given global target**,
even on different lanes and at different times.

For \(k=1,2\) take the following upper bound on the sum
of \(m^k\) over distinct using lanes with one chosen use
per lane for an ordered pair.
\[
 W_k(r,s)=
 \begin{cases}
 (s+1)^k(c_0+c_1) & s<7,\\
 8^k\max(c_0,c_1)+7^k\min(c_0,c_1) & s=7 .
 \end{cases}
\]
For an individual tick the one-use requirement follows
from the schedule. The later cache argument applies it
by explicitly subtracting repeated uses.

## Active layers without charging pauses

Let \(G_i\) be the union of all targets at tick \(i-1\)
and all sources at tick i, and \(g_i=|G_i|\). Include
the final target layer. A value in both sets counts once,
and a value held only in reserve contributes nothing.
Different schedules of the same paths can have different
active counts.

The basic bound uses \(W_2\le6\cdot8^2=384\). Each
tick has at most R charged lane updates. By Cauchy–Schwarz
and the arithmetic-geometric mean inequality the marks at
that tick are at most
\(\sqrt{384R g_i g_{i+1}}\le\sqrt{384R}(g_i+g_{i+1})/2\).
Summing gives \(\sum_i g_i\ge T\sqrt{R/384}\),
or 6,197,947,636 / 6,308,729,396.

The [checker](gfn_discovery_batch_pauses.py) verifies all
64 cells of \(W_2(r,s)\le271x_r(1-x_s)\) for the shares
\[
 (x_0,\ldots,x_7)=(457,250,100,75,43,43,43,43)/500.
\]
The largest required constant is exactly 56500000/208849.
The preliminary shares (147,80,32,24,13,13,13,13)/160
without the extra bit restriction give at most 304,
already yielding 13,931,783,561 / 14,180,799,459.
Write \(S_i=\sum_{v\in G_i}x_{r(v)}\) and
\(D_i=g_i-S_i\). Cauchy–Schwarz over the marked lane
updates and then the cell inequalities give
\[
 \sum_{\text{tick }i} m\le
 \sqrt{R\sum_{\text{tick }i} m^2}
 \le\sqrt{271R S_iD_{i+1}}
 \le \frac{\sqrt{271R}}{2}(S_i+D_{i+1}).
\]
Each active occurrence has total weight at most one
when summed over ticks, giving
\[
 \boxed{\sum_i g_i\ge 2T\sqrt{R/271}}.
\]
This gives **14,755,667,662 / 15,019,409,618**,
5.0900% above the former lower count even though this
comparison permits pauses. The strengthened proof also
applies to every contiguous schedule.

### A limit on active entries

For \(p=(14,2,2,0,0,0,0,0)\) all 64 cells satisfy
\(W_1(r,s)\le16+p_r-p_s\). The opposite cells (0,7)
and (7,0) sum to 32, so the constant 16 is optimal for
this form of bound. If \(g_i\le C\) at every layer,
split the charge for a pair into \(1+p_r\) at the source
and \(15-p_s\) at the target. Each endpoint has at most
C partners. Summing the two charges per active value
gives \(RT\le16C\sum_i g_i\). At \(C=199\) this
requires **25,244,720,704 / 26,155,231,207** occurrences.
A limit on simultaneously stored records need not impose
this layer limit if the worker streams within a tick.

## Counting admissions into a persistent cache

Now charge each uninterrupted residency once. Every
initial occupied slot counts as an admission. Reloading,
regenerating or replacing a value starts a new residency.
Allow arbitrary eviction, reuse and waiting. Require
both endpoints of every charged transition to coexist
in a cache of at most C values at the instant of use.
This is a separate assumption from the active-layer cap.
The timing of different lanes need not be aligned.

For each ordered pair of particular residencies and each
lane, retain the use with the greatest number of marks.
Let D be the total **mark mass** of the discarded uses.
Two uses on that lane of the same ordered values must
have the same bit, since the states are units and the
two multipliers differ by two modulo an odd integer
larger than two. The retained marks for both directions
of any distinct residency pair sum to at most 32 by
the first-moment bound.

For a self-pair a defective local equality
\(3^b\alpha^2=\alpha\) forces local equality with
\(3^{-b}\), since the state is a unit. These global
values must differ or the step would be exact. Both
possible constants have height below two. The
[height inequality](gfn_discovery_batch_pairs.md#projective-heights-and-local-equality)
therefore gives \(h(\alpha)>37.59\), hence class zero,
so each use has at most one mark. At most one lane per
bit fits since \(52+2<2\cdot39.59\). A self-pair
contributes at most two retained marks.

Charge each overlapping pair of different residencies
to the later admission, breaking simultaneous arrivals
in any fixed order. At most \(C-1\) earlier residents
overlap it at entry. With F admissions this proves
\[
 \boxed{RT\le [32(C-1)+2]F+D}.
\]
At C=199 the coefficient is 6,338. At the previously
borrowed price per **admission**, one year allows
4,869,933,339 admissions with all other work free.
Thus D must cover at least 49,513,553,217,418 /
52,412,618,657,418 marks, at least **61.60% / 62.94%**
of the marks rounded to two decimal places. If more
than RT marks occur, substitute their actual total in
the inequality and the required fraction increases.
This measures the weight carried by discarded uses.
No assumption of rare repetitions has been made.

### In-place replacement across a boundary

After the initial check a reviewer proposed including
transitions that consume an old value and produce a new
one at the same replacement boundary. Count every such
old-to-new pair once even if the two records never
coexist. A boundary can replace any number \(1\le a\le C\)
of slots at once. This includes the initial admissions.
For counting, retain each evicted value as an unused
record until its slot is needed. Start vacant slots with
potential zero. Padding this way can add overlap but
cannot remove an allowed transition. A source disappearing
at the boundary may lead to a newly arrived target. The
reverse direction for those same residencies is impossible.
Extra staging outside the cache needs separate accounting.

Let \(\Delta\) be the sum of departing potentials minus
the sum of arriving potentials. Charge two-way overlap
with survivors, two-way overlap among arrivals, one-way
old-to-new transfers, and self-pairs. The retained mass
newly covered by the boundary is at most
\[
 32a(C-a)+16a(a-1)+16a^2+a\Delta+2a
       =(32C-14)a+a\Delta .
\]
The one-way term uses \(W_1(r,s)\le16+p_r-p_s\).
Summing \(\Delta\) gives a nonpositive number since
initial potentials are zero and final potentials are
nonnegative. For a fixed batch size this gives a
coefficient \(32C-14\) per admission. For arbitrary
batch sizes subtract \((C+1)\Delta/2\) from the final
term at each boundary. The absolute remainder is at
most \(7(C-1)a\), since \(|\Delta|\le14a\) and
\(|a-(C+1)/2|\le(C-1)/2\). Thus even the variable
batch policy obeys
\[
                 RT\le(39C-21)F+D .
\]
At C=199 the coefficients are 6,354 and 7,740 for
fixed and variable batches. In the more permissive
case the repeat-free admission floors are
**10,384,908,362 / 10,759,464,621**. At the borrowed
price the corresponding cost is 2.132454 / 2.209366
T4-years. Reaching one year under this price requires
at least **53.11% / 54.74%** of marked windows on
discarded uses, rounded to two decimal places.
For fixed batches the percentages are 61.50% / 62.84%.

## Price and checks

All rows price only the indicated component and grant
the rest of the search, proof and verification for free.
The transferred rate is 6.48008869930816857 ms per
counted event. A single dense write uses 85,983,232 bytes
at 320 GB/s. Neither price measures an implemented cache.

| Counted component | Nominal / .99 counts | T4-years at borrowed rate | One-year limit, ms | Dense write years |
| --- | --- | --- | --- | --- |
| Arbitrary-pause active occurrences | 14,755,667,662 / 15,019,409,618 | 3.030 / 3.084 | 2.139 / 2.101 | .126 / .128 |
| At most 199 active per layer | 25,244,720,704 / 26,155,231,207 | 5.184 / 5.371 | 1.250 / 1.207 | .215 / .223 |
| Admissions, 199 slots and D=0 | 12,682,106,457 / 13,139,516,592 | 2.604 / 2.698 | 2.488 / 2.402 | .108 / .112 |

The [full campaign](gfn_skip_weave.md#campaign-sensitivity)
retains the same 112,524.879600 / 113,642.206628 T4-years
at 50.008836246% / 50.008867697% modeled discovery and
proof probability. Screening, preparation, transport,
retries, recovery, proof, independent replay and audit
all remain charged. Measured survivors through 46 bits
remain 3,129,803 of 3.6 million. Deeper survival, hazard
and device delivery remain assumptions. Credit 0%, 1×.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_batch_pauses.py
~~~

The driver checked 32,569 marked subsets over every
11-step defect pattern, 65,062 assigned marks and both
eight-mark orientations. Four small modular trajectories
with rational representatives retained all 53 marks
at gap parameters 0,1,7,127. The active totals were
88, 151, 151 and 151, respectively. The small trajectories
test bookkeeping only. Across 729 two-slot request
traces the checker independently formed all intersections
from the time intervals and by slot snapshots. Both
methods gave 1,578 overlapping pairs and 2,307 individual
residencies, and the weighted expansion agreed for
both class assignments on each trace. The in-place
extension passed all 270,528 old and new class
assignments for batch and cache sizes through three.

Two M4 weight pilots and three runs used .78 CPU / .85
elapsed seconds, peak 20,054,016 bytes. An independent
reviewer derived the extra bit restriction and checked
the two second-moment calculations in .06 CPU / .08
elapsed, peak 18,268,160 bytes. A second reviewer
checked the cache bound and prices in .03 CPU / .04
elapsed, peak 17,711,104 bytes. No GPU, cloud work or
target labels. Next test whether the actual paths can
repeat identical transitions that often while both
values remain available, or provide a low-cost update
that bypasses the two cache models.

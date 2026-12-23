# Can the outer and middle transforms share their data?

## Protocol · December 23, 2026

The last [signed product trial](gfn_family_four_sign.md) changed
less than a percent of the compiled schedule. The complete forward
store and middle load, then the middle store and inverse load,
move 352 MiB per internal square. At 320 GB/s their transfer
equivalent is 1,153.4336 µs. The [revised budget](gfn_family_intervals.md)
needs roughly 57 µs per eligible internal boundary to save one
percent of the nominal total. This comparison motivates checking
whether storage can remove even a twentieth of that traffic.

Hold the arithmetic, carry, signed words, draws, checkpoints and
proof fixed. Use the staged 142-epoch assignment, with the current
atomic 16-column and one-row tasks. Test three proposals.

1. Fuse the launches. Check both directions against the generated
   source and the earlier device dispatch. Bound data that can
   remain in the same block across grid synchronization, first
   using the remaining shared memory, then the full 64 KiB and
   an optimistic allowance including all registers. Check whether
   any grid rendezvous can be removed by assigning middle rows
   to particular column owners.
2. Keep the launches, reorder tasks within each epoch and middle
   rows arbitrarily. Use the observed complete bipartite incidence
   to bound cross-launch reuse under a fully associative LRU cache.
   Include partial order and overlapping blocks. Check the ceiling
   against a literal sector model and exhaustive small examples.
   Use 3, 3.5 and 4 MiB, with no other cache traffic. Compare with
   a separate capacity-only result allowing arbitrary retention.
3. Estimate the joint cost of scheduling the middle within the
   40-block grid. Include shared storage, register limits and
   barrier costs. Compare the time needed to save 1% and 5%
   under the fixed plan with the archived launch comparisons.
   Allow the most expensive list to change under repricing.

The 1% and 5% levels are sensitivities. Give no credit for static
traffic or comparisons on other kernels. Reject a dedicated timing
request if retaining the present layout has little upside under
the bandwidth model or demands a resource reduction without a
demonstrated implementation. Use one low-priority CPU thread and
public layouts. No new primality outcomes or GPU requests.

### Extension before checking the schedule-independent bound

The LRU test gave 3.33 µs at most at 4 MiB in the original
epoch layout. Try concentrating middle data by finishing one
field at a time. Include all four links from one carry to the
next. Compare the existing work-image-only hit guarantee with
a bound allowing arbitrary replacement for the new order.
An independent first count predicted at least 169.40625 MiB of
hits for the original at 4 MiB and at most 96 MiB for a full
field sweep. Test partial deferral too. Permit any legal order,
different fields on the two sides, and partial fields. Check
all feasible small topological orders and storage choices,
and repeat with the original schedule's draw and parity traffic
if their mapped addresses fit a simple conservative envelope.

### Secondary test before changing dispatch addresses

The field sweep has a large unavoidable loss on the carry side.
Try improving the existing schedule with just a permutation of
tile addresses. Keep all 5,680 actions and carry indices and
the two resident root slots per block. First serve tiles in
order within the same field and half, then pool both halves,
then try a common FIFO for all fields subject to the same
two-slot constraints. Give the eleven bootstrap halves priority.
Require the generated table to pass the physical-order audit
and all synchronization dependencies. Check the inclusive
footprint bounds with and without the auxiliary arrays.
Compare the earlier phase and striped LRU simulations at each
of the three capacities. Require lower traffic on at least one,
no regressions in any, and a stronger guarantee in the 4 MiB
case before pursuing a hardware experiment. The latter two
models are sensitivity tests, independent of a speed claim.

### Bounded reassignment after FIFO

Both local FIFO choices missed the traffic gate. The straight
global order failed to match the available root slots. A
relaxation without the bank constraint improved 4 MiB but cost
more than 130 µs at 3 MiB in phase order. Test a narrower
change. In each regular ten-carry run, split a long early or
late assignment by moving part of its work through a nearer
epoch. Keep both halves of each field together where possible.
Use the same bank, action, barrier, coverage and traffic gates.
If a change passes, verify it on the physical address map and
price the possible gain separately from timing.

### Boundary cases after the regular obstruction

An independent exploratory check suggests combining the first
inverse exchange (tiles 3 and 2, fields 0 and 2) with a final
forward exchange (tiles 124 and 125, fields 9 and 2). The last
run has only eleven inverses alongside that forward group.
Replay both separately and together, then compare with a uniform
regular exchange. For each improved table verify every bank and
physical address against the compiled layout, reproduce the
sector counts using a separate implementation, and report both
4 MiB guarantees and any losses at other sizes. Include the
best possible gain at 4 MiB even if all avoidable misses vanish.
These are exploratory boundary cases of the dispatch test.

## Results · December 23

The two boundary exchanges together saved 0 to 0.8192 µs of
transfer time at 320 GB/s across six cache simulations. Each
simulation had an independent full physical replay. The largest
conversion would reduce the fixed plan by 0.01427% if every
eligible boundary saved that much wall time. Keep the existing
cost estimate. All measurements below are on the CPU.

### How much time has to come out of a square?

The [conversion](gfn_family_four_handoff.py) uses
$661(1584-1)=1{,}046{,}363$ internal boundaries per complete
mixed span. At the fixed quotas the least possible span count
from the [supply table](gfn_family_distinct.py) is 490,650,619.
The [current most expensive list](gfn_family_intervals.md)
uses 491,049,068. A uniform saving of $u$ microseconds on these
boundaries reduces every list by at least the lower count times
the saving per span. The former maximizer is still feasible,
so its own reduction bounds the decrease from above.
Dividing by 31,557,600,000,000 µs per year gives 16.268622
to 16.281833 T4-years per µs. A 1% change needs 57.4203 to
57.4669 µs. A 5% change needs 287.1013 to 287.3344 µs.
This keeps candidate supply, odds, screening, proof, retries and
all other prices fixed.

### Both synchronizations are necessary for the existing jobs

The [address audit](gfn_family_four_incidence.py) expands
the generated high fourth-power layout. The same dispatch
table matches the text digest of the B confirmation.
In each of eleven fields the 256 half-columns and 512 middle
rows form a complete bipartite graph with 16 words on every
edge. Each direction therefore moves 1,441,792 edges, or
23,068,672 words (88 MiB), between producers and consumers.
Every row needs both final forward producers in epoch 141.
It also supplies all three first inverse consumers in epoch
zero. A single owner cannot coincide with all of either set.
With atomic jobs, fixed epochs and no peer signaling both
global publication points are necessary.

Even unlimited storage with one common row owner can cover
at most 1,405 of 5,632 half-column equivalents locally by
maximizing the combined owner counts per field. Across the
two cuts 38 and 40 blocks respectively have column work.
Each byte kept locally can remove one store and one load.
Granting all 64 KiB of shared storage per such block saves
at most 10,223,616 of 369,098,752 bytes (31.9488 µs at
320 GB/s). The [original staged footprint](gfn_family_column_slots.md)
leaves 11,296 bytes per block (5.5068 µs). The fourth-power
version leaves 10,528 bytes (5.1324 µs). Even giving every
block all 65,536 registers as well as shared storage bounds
the reduction at 13.84943% of these transfers.

The [native counts](gfn_family_four_sign.md) are 64 registers
per thread for the 1,024-thread pipeline and 80 for the
256-thread middle. A fused allocation needs to fit the
pipeline's register limit. One middle scratch area uses
17,408 bytes, exceeding the fourth-power slack by 6,880.
Three fit if storage is reused. Four need 69,632 bytes.
With three groups on each of 40 blocks the middle requires
at least 47 waves of work. Two groups would require 71.
The [empty barrier measurement](gfn_aligned_octet_placement.md)
would price two grid barriers at 2.790822 µs before credit
for replacing launches. An [earlier regrouping](gfn_family_batch.md)
saved 4.593 µs in one case and lost 5.063 µs in another.
The [resident experiment](gfn_discovery_resident.md) reduced
requested traffic 28.8061% and ran 61.964821% slower. The
[shorter schedule](gfn_family_column_forty.md) ran 1.109447%
slower. A merged kernel would need its own measurement.

### Cross-launch retention under LRU

Consider the last column writes and first row reads in
request order. Reverse the second cut, preserving distinct
sectors in each reuse gap. For a row of zero-based first-touch
rank $r$, at least $p=\max(0,r+1-W)$ earlier rows have
completed if at most $W=120$ can be partly active. Suppose
$n$ columns lie in strictly nearer complete epochs, with
at most $m$ of them in any one field. The gap contains at least

$$512n+p(256-m)$$

distinct 64-byte intersections. The first term counts whole
columns. Each completed row adds the intersections outside
those columns. This lower bound works for either 32-byte
sector of a target intersection. A hit needs strictly less
than the capacity in these units. Apply the rank limit to
successive prefixes of epochs nearest first. At each rank
one row can use at most the largest field width in the
eligible prefix. Sum the increases in this maximum width
times the corresponding nonincreasing rank limits, then
cap by the storage at the cut.

| MiB | Forward serial bytes | Forward ceiling | Inverse serial bytes | Inverse ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 42,752 | 211,968 | 52,352 | 217,792 |
| 3.5 | 59,776 | 236,544 | 68,416 | 244,416 |
| 4 | 80,768 | 261,120 | 88,256 | 271,680 |

An independent table decode and reuse-distance count reproduced
all twelve entries. The [small enumeration](gfn_family_four_handoff.py)
passed 242,304 gap checks, including 3,376 that rejected a false
one-active-row limit. At 4 MiB, two avoided transfers per hit
give at most 1,065,600 bytes, or 3.33 µs (0.0580% of the plan).
Even arbitrary retention in 4 MiB at each cut gives 16 MiB
of transfers or 52.4288 µs at the same rate. These bounds use
separate storage assumptions and exclude other traffic.

### Charging both neighbors of a field sweep

Write $C,F,M,I,C'$ for carry, forward, middle, inverse and
the next carry. Use atomic carry cells that emit all eleven
fields, whole columns and whole rows, with no duplication,
compression or recomputation. Let $A=88$ MiB, $S$ be available
storage, and $\alpha_f$ the bytes of forward jobs of field $f$
still pending just after the last C. No M can have run by
that cut. Even one M needs every column in its field, so it
depends on every carry cell.

For each datum exactly one of the first two edges crosses
the cut. At most $S$ bytes of those edges can hit by staying
resident continuously. Earlier $C\to F$ hits contribute at
most $A-\sum_f\alpha_f$. Later $F\to M$ hits from the pending
jobs contribute at most $\min(\alpha_f,S)$ in each field,
since every one must cross the instant before that field's
first middle row. Hence

$$H_{CF}+H_{FM}+\sum_f\max(\alpha_f-S,0)\ \le\ A+S.$$

Reverse the argument on the other side with $\beta_f$ the
inverse bytes complete before the first following carry.
This allows different choices in each direction and arbitrary
eviction. The [exhaustive scheduling DP](gfn_family_four_sweep.py)
visited 59,238 states on five small graphs. The augmented
inequality attained equality for every tested capacity.

For the control count the entire union from the producer
epoch through the consumer epoch inclusive. If it fits,
every sector in that half-column survives fully associative
LRU in this model. The auxiliary allowance charges five
32-byte sectors per carried row (draws and parity), all
eleven predecessor halves at initialization and three
extra sectors per row there.

| MiB | Control work only, MiB | With auxiliary allowance, MiB | All fields deferred on both sides, ceiling MiB | Excess allowed, MiB |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 161.90625 | 161.40625 | 72 | 20.59375 |
| 3.5 | 164.78125 | 164.53125 | 84 | 18.46875 |
| 4 | 169.40625 | 169.28125 | 96 | 14.71875 |

A complete sweep with all forward jobs after the final carry
and all inverse jobs before the next carry has at most $24S$
hits in bytes. Partial sweeps also lose when the two sums of
positive excess exceed the last column. At 4 MiB that already
happens with four whole 8 MiB fields counted by direction.
At the two smaller capacities five suffice. This comparison
counts retained data assuming the stated order and storage.

### Dispatch-only trials

The [FIFO replay](gfn_family_four_fifo.py) and
[bounded exchanges](gfn_family_four_relay.py) retain every
carry byte and action in the 142 by 40 table. Each banked
trial checks both selectors, wrap seeds, complete coverage,
strict dependencies, and the packed 24,320-byte image.
The [six traces](gfn_family_column_waves.py) use in-place
work plus draws. Parity is charged separately in the
inclusive guarantees. One phase order finishes a role for
all 512 rows before the next role. Striped order traverses
the roles within each row. Both do reads before writes.

Each entry below is 32-byte sectors saved, including dirty
drains, with positive values favorable. At 320 GB/s divide
by 10,000 for µs. The control row gives absolute sectors.

| Dispatch | Phase 3 | 3.5 | 4 | Striped 3 | 3.5 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 6,698,724 | 6,606,828 | 6,330,880 | 6,543,872 | 6,330,880 | 6,178,572 |
| FIFO by half or by field | −172 | −180 | 0 | 0 | 0 | −132 |
| Global FIFO ignoring slots | −1,356,572 | −14,868 | 409,600 | 352,040 | 409,600 | 257,292 |
| First and mirrored swaps in all eleven regular runs | −43,256 | 76,788 | 0 | 90,112 | 0 | −44 |
| First exchange alone | −632 | 2,324 | 0 | 4,096 | 0 | 0 |
| Last exchange alone | 2,048 | 2,048 | 0 | 4,096 | 0 | 0 |
| First and last together | 1,416 | 4,372 | 0 | 8,192 | 0 | 0 |

The two restricted FIFO orders moved 418 and 5,358 words
respectively. Global FIFO fails the bank matching at epoch 2.
The relaxed order also loses 135.6572 µs at 3 MiB in phase
order. With the eleven early wrap jobs fixed, the six traces
need at least 5,921,280 sectors for cold input, final drains,
draws, the wrap draw and those eleven long gaps. This leaves
at most 40.96 and 25.7292 µs available at 4 MiB in the two
orderings, even ignoring bank constraints.

The first exchange trades inverse field 0 of tile 3 in
epoch 1 for field 2 of tile 2 in epoch 2. The last trades
forward field 9 of tile 124 in epoch 140 for field 2 of
tile 125 in epoch 139. Both move the entire pair of halves.
Rematch only changed epochs. The combined table digest is
c3ce0e77185f910ec4a090e6de0a269fd8cf3e83981bf2671ef3df0b0193a668.
A separate C++ linked-list cache decoded the packed addresses
and matched all 30 full physical traces for the control and
four exchange cases, including all 512 rows.

The combined case passed the traffic gate. The work-only
guarantee at 3, 3.5 and 4 MiB changed from 5,181 / 5,273 /
5,421 to 5,181 / 5,275 / 5,421 half-columns. Including the
auxiliary allowance it changed from 5,165 / 5,265 / 5,417
to 5,161 / 5,265 / 5,419. This gains two guaranteed halves
at 4 MiB and loses four at 3 MiB. Both 4 MiB traces tied.

### Why the exchange cannot scale through the regular runs

Consider a larger family than the tested pair swaps. Number
the carry tiles from zero within each run of ten (eleven runs)
or nine (two runs). Permute inverse jobs of tiles 1 through 5
among their existing slots. Independently permute forward jobs
of the five tiles ending at the penultimate tile among their
slots. Preserve carry dependencies and all other assignments.
Allow arbitrary half choices and ignore banks for this bound.

Read in from the outer end of each pool. The endpoint has
38 or 36 jobs. It must supply 22 at lag one, leaving $d=16$
or 14. The next four groups have sizes 18, 18, 18 and 18
(or 20 in the last group of a short pool). Thus the endpoint
must take at least four jobs at lag two. Write the count as
$4+x$. At least $x$ jobs in its neighbor lose adjacency.
For phase order at 3 MiB an adjacent job has 1,024 read
hits in the control. The whole read-to-write pass fits, so
each additional read miss also causes a dirty drain.

Measure intervening sets in half-columns, with two sector
tags per half. Let $m$ count the union of complete intervening
groups and $a,b$ the portions of the producer and consumer
groups outside that union. Dropping the nonnegative same-row
suffix and prefix gives an upper bound $R(m,a,b)$ on rows
hitting per sector tag. Count rows $0\le r<512$ with

$$512m+(511-r)a+rb<512\cdot96.$$

The first and last groups give the following lag-two cases.
For example, in a regular inverse pool the intervening set
consists of the 22 carry and two earlier forward jobs,
63 in the next whole epoch and 18 more inverse jobs,
with 22 carry/forward duplicates. This gives 83. The
initial run lacks the two earlier jobs. On the final forward
side there are eleven inverses in the intervening epoch and
zero in the last epoch.

| Side | Count | $(m,a,b)$ | Control lag-two read hits |
| --- | ---: | --- | ---: |
| First inverse | 1 | $(81,16,5+x)$ | 3,728 |
| Other regular inverse | 10 | $(83,16,5+x)$ | 2,980 |
| Regular forward | 11 | $(84,4+x,16)$ | 2,730 |
| Short inverse | 2 | $(83,14,5+x)$ | 3,646 |
| Penultimate forward | 1 | $(84,4+x,14)$ | 3,276 |
| Last forward | 1 | $(82,4+x,14)$ | 4,096 |

Interior lag-two gaps normally include at least 103 halves
(22 + 63 + 18, or the reverse after removing duplicated
groups). A lag of three or more spans at least two full
intervening epochs. At ordinary ends these cover at least
$63+63-40$ halves plus at least 18 outside. Even the last
forward endpoint has at least $18+63+52-40+12=105$.
Boundary jobs outside the pools are fixed. Gaps across the
empty carry epochs still see the same numbers of distinct
jobs from each endpoint. The sole further opportunity is
the last run's carry of tile 124 through forward epoch 139.
There $m=93$, $a\ge4$, $b=x$, with at most $x$ such jobs.

For each row of the table subtract the recorded hits and
$1024x$ from $2(4+x)R(m,a,b)$. At $x=0$ total possible
credit from sector order is at most 114 read hits. A positive
$x$ costs at least 132 in each of the first eleven runs.
Thus those runs alone cannot displace any adjacency without
losing at 3 MiB. Keeping every adjacency fixes tile counts
at each epoch and leaves all inclusive guarantees identical.

Including both short runs, the exception contributes at most
$2xR(93,4,x)$, giving 0, 684, 1,028, 18 and then zeros.
Across all pools the 3 MiB phase gain is bounded by 2,284
transfers (0.2284 µs). Direct evaluation over $0\le x\le d-4$
also charges at least 180 read hits per unit of displacement
outside the last forward pool, giving back 56 hits once for
the first inverse. Any additional loss of adjacency costs
1,024 hits.

For 4 MiB, the control's 200 misses beyond the wrap jobs,
in units of whole halves, are precisely endpoint lags four
and five. For endpoint counts $n_j$ at lag $j$, deadlines
give $n_2+n_3\ge8$ and $n_2+n_3+n_4\ge12$. At lag four
the intervening union is at least $121+n_2+n_3$ on the
ordinary inverse side and $122+n_2+n_3$ on the forward
side. The first inverse has $119+n_2+n_3$ but $m+a=135$
and $m+b\ge132$, so even its best row misses. Longer gaps
already exceed capacity. Each reduction of the count at
lags four and five needs at least one lost adjacency in
the nearer groups. The final forward pool has only six such
misses. Thus with $x$ for that pool and a nonnegative
3 MiB phase result, at most

$$\min(x,6)+\left\lfloor(114+56+2xR(93,4,x))/180\right\rfloor
\ \le\ 8$$

whole misses can be removed at 4 MiB in phase order. That
allows 1.6384 µs, or 0.02854% under the same price. The
bounds apply to these within-pool assignments and orderings.

### Decision and reproduction

Run the incidence, handoff, sweep, FIFO and relay Python
scripts above with assertions enabled, the project Python
dependencies and clang++ for the last test. The five final
runs took 12.53 CPU seconds / 12.96 elapsed seconds on one
low-priority M4 thread, apart from exploratory runs. No GPU
or Colab use. The original test and proof plan still costs
93,490.705158 conditional T4-years at .500089126765061
modeled delivery probability. Retire dedicated device work
on these permutations. A more consequential target is
eliminating a whole pass over the transform data. Next count
which middle operations can commute across the last butterfly
layer while retaining the exact signed ranges and paired
outputs, and compare the instruction bound with the current
compiled middle before another implementation.

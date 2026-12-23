# Does changing the separator order recover the centered premium?

## Protocol · December 21, 2026

The [stable optimum](gfn_carry_mid_exact.md) misses by
2,169,600 distance units with a four-unit producer delay.
The [matching witness](gfn_carry_mid_interleave.md#free-separator-order-with-precedence-constraints)
has enough adjacency savings but its choice of order
misses the delay target by 8,539,488 units. Directly
optimize the full delay rule while allowing any order
of adds and shifts that preserves every explicit register
conflict. Hold multiply order fixed. Keep the same region
boundaries and the same old-order timing recurrence.

* Use the original order and the stable optimum as safe
  fallbacks. For any incomplete search use matching for
  a lower bound on time. Stop after 35,000 state expansions
  per region and 500,000 aggregate at delay four. Avoid
  device work. Test delay one against the matching optimum
  in small cases. Enumerate short unrestricted separator
  orders independently. Verify reconstructed orders and
  require both native shifts and multipliers to match.
* Require at least 13,818,560 recovered units for a tie.
  Only price timing sensitivity if this test passes.
  An independent calculation will relax producer constraints
  as a cross-check. No elapsed saving follows from a
  favorable model result alone.

### Second test after the capped run

Five strings hit the per-region cap. The interval from
13,187,264 to 15,251,744 straddles the threshold. Try
an exact dominance rule for states with the same set
of issued instructions. A prefix can be dropped if a
second prefix is ready no later for every unfinished
consumer, every possible following multiply and the
next free issue. Keep the same expansion limits for
a separate pass. Check against the same permutation
optima and require each uncapped result to agree with
the first pass. Stop if the interval separates from
the threshold. Record capped regions individually if
the comparison remains unresolved.

### Test at the boundaries

The second pass and independent calculation agreed on
a saving of 14,085,920. The margin is only 267,360.
Reconstruct the same orders. For each input register
read before overwriting, allow an external producer
to delay its first read by up to three units from entry.
For each last register write allow an exit demand of
one to four units after issue, before the next region
can start. Take the worst change over all such margins
for the original order versus the chosen witness,
falling back to unchanged order if the guaranteed
saving is negative. Verify the reduction to at most
one affected input and one affected output by enumerating
short examples. Reprice the aggregate and all 352 fixed
placement types at both the isolated optimum and the
robust witness. Include nonempty waits as a sensitivity
at zero, four, 16 and 64 units each and hold all other
charges fixed. No timing credit if any gate fails.

### Can any fixed order survive every boundary condition?

The first optimal orders guarantee only 11,887,360
units, even using the original order whenever safer.
This leaves orders tied at the isolated optimum or
trading isolated cost for better edge behavior open.
Try an upper bound on the guarantee for **all** such
orders. Give every external input its old first use
time clipped at three and every output its old final
write's distance to the last issue clipped at three.
The old earliest schedule remains feasible. Reoptimize
every region from scratch under this one simultaneous
setting. If the gain falls below 13,818,560, retire a
universal guarantee against arbitrary register margins
in this region model. Recheck the small permutation
cases with the new release and deadline rules and use
the same caps. This adversarial setting allows all
boundary registers to have independent margins.

## Exact free-separator result

The [full optimization](gfn_carry_mid_exchange.py)
holds the multiply order fixed. The set of issued sites
determines all remaining precedence requirements. Charge a
consecutive multiply one extra unit after a low product and
three after a high product. For a delay of four, store
three sets of unissued sites owing at least one, two or
three units to a producer. Wait for the maximum applicable
charge, issue one site and advance all waits by the elapsed
amount. Mark every new consumer as owing three units.

For a given issued set, let A have free time T and B have
free time \(T+\delta\), with \(\delta\ge0\). If the
surcharge in A is at most B's plus \(\delta\), and
each wait in A is at most its counterpart in B plus
\(\delta\), discard B. Indeed the next eligible operations
are the same, and all absolute deadlines on their issue
are no later in A. A can use the entire continuation of
B at the same times. Moving each issue forward wherever
feasible can only advance successors for that order.
In the bit representation it suffices to test inclusion
of A's threshold \(j+\delta\) set in B's threshold j
set. Sorting by free time and then sum of all waits and
surcharge puts every possible dominator first.

The first pass used 255,287 expansions and capped five
strings. The dominance pass used 68,844 with peak 22,699,
agreed with every completed case and settled all five.
Each witness passed the order, final-writer, input-source
and independent earliest-issue checks. The small check
compared all four delays on 84 examples, covering 585
legal orders and 336 optima. In 31 comparisons the
separator exchanges strictly helped. At unit delay the
matching optimum agreed throughout.

| Previously capped length | Multiplies | Adjacency floor | Stable cost | Free optimum | States |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 102 | 82 | 194 | 206 | 204 | 5,294 |
| 139 | 106 | 248 | 259 | 254 | 5,338 |
| 95 | 79 | 195 | 199 | 198 | 3,111 |
| 159 | 120 | 270 | 282 | 275 | 22,699 |
| 126 | 99 | 217 | 224 | 219 | 10,818 |

The [independent computation](gfn_carry_mid_exchange_bound.md#results)
keeps two then three preceding sites and prunes consumers
whose unfinished requirements already preclude a binding
wait. The two-site relaxation permits 14,852,256 recovered
units. The exact three-site result matches all four roles.
Both shifts and both multipliers agree. Counting only
mixed regions would miss 64 units in carry.

## What crosses an arithmetic boundary?

The [boundary checker](gfn_carry_mid_edges.py) keeps the
[fixed endpoints](gfn_carry_mid_interleave.md#what-the-partitions-permit).
For each register read before any local write assign an
incoming release between zero and three from the next
free entry time. Only its first read can bind. For every
register written, require exit at least one plus an
independent margin from zero to three after the final write.
The order may change which use comes first. Keep the
same register margins on both sides. These tests concern
the explicit four-unit register model only.

For a fixed order, finish time is the longest path through
the issue and producer constraints. A path contains at
most one incoming release and one outgoing margin, each
with coefficient one. To find the largest new minus old
time, take any maximizing assignment and a longest path
in the new order. Raise just that path's endpoint variables
to three and lower all others to zero. The new time
increases by at least the total increases on that path.
The old time can increase by at most that amount. Thus
one full release or none, and one full exit margin or
none, suffice. In the new order a first read beyond
the first three sites or a final write before the last
three cannot bind. Omitting those variables can only
decrease the old price with the new one fixed.

Take the original order if a chosen witness guarantees
no saving. Among 49 changed strings, 33 lost some margin
and 13 fell back to the original. Across 60 small cases,
enumerating all 29,328 boundary settings agreed with the
endpoint reduction, including 11 strict penalties.

### A ceiling even after choosing a different order

Assign each incoming register the smaller of three and its
old first-use time. Assign each outgoing register the smaller
of three and the difference between the old last issue and
that register's old final write time. The old optimum still
works. For any alternative order mark every use before
the first write with the incoming lower bound. The original
read-before-write sets and final write identities are forced
by conflicts. Include a virtual terminal consumer with the
required remaining wait after each final write. The same
dominance test applies including this bit. At the end
add any outstanding terminal delay. This computes the
minimum cost against that fixed setting. Its saving bounds
from above what any order could guarantee against *all*
settings, even one chosen after disclosure of the setting.
The 60 short examples agreed with direct permutation
enumeration. Both physical passes completed without caps,
using 72,484 and 74,806 expansions respectively.

| Role | Stable | Free isolated | Selected witness guarantee | Ceiling on any guarantee |
| --- | ---: | ---: | ---: | ---: |
| Carry | 1,245,248 | 1,245,312 | 983,104 | 983,104 |
| Forward | 3,121,184 | 3,578,784 | 2,856,480 | 3,037,056 |
| Inverse | 2,101,088 | 2,548,480 | 2,190,496 | 2,458,720 |
| Middle | 5,181,440 | 6,713,344 | 5,857,280 | 6,037,504 |
| Total | 11,648,960 | **14,085,920** | **11,887,360** | **12,516,384** |

The isolated optimum exceeds the 13,818,560 premium by
267,360. Even the ceiling on a universal guarantee is
**1,302,176 short**. This adversary treats all boundary
registers and regions as independently constrained.
A particular compiled neighborhood could have much
more slack. The next decisive test is to derive the
actual input releases and output consumers from the
surrounding instructions and their paths. A change in
compiler waits, additional instructions, memory hazards
or control fields needs explicit pricing and checking.

### Placement sensitivity

Subtract the recovered units from the original centered
distance totals by role. Keep the residual and the
nonempty wait counts fixed. For each cost per nonempty
wait, compare to lane-negative in aggregate and with
the [same busiest pair plus middle](gfn_carry_join_native.md#scheduling-sensitivity)
over 352 fixed placement types. Positive is a modeled
saving. The witness guarantee prices the lower saving
against independently chosen boundary margins.

| Order price | Wait cost | Aggregate saving % | Minimum peak saving % | Maximum peak saving % | Peak losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Isolated | 0 | .086833 | −.321333 | .524733 | 254 |
| Isolated | 4 | .080774 | .067764 | .414730 | 0 |
| Isolated | 16 | .067032 | −.872376 | .124943 | 218 |
| Isolated | 64 | .041101 | −3.782844 | −.599532 | 352 |
| Witness guarantee | 0 | −.627211 | −.794001 | −.256711 | 352 |
| Witness guarantee | 4 | −.579968 | −.370067 | −.324673 | 352 |
| Witness guarantee | 16 | −.472817 | −1.693449 | −.544022 | 352 |
| Witness guarantee | 64 | −.270615 | −4.254287 | −.940285 | 352 |

No reordered kernel has been timed. The assignment of a
price to a wait is a sensitivity. Retain 0% elapsed credit,
1× and the [existing full prices](gfn_skip_weave.md#campaign-sensitivity).

## Reproduction

Use the [original two compiled trees](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_exchange.py "$one_root" "$four_root"
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_carry_mid_edges.py "$one_root" "$four_root"
~~~

Final M4 checks used 4.12 CPU / 4.18 elapsed and 3.37
CPU / 3.46 elapsed, peak 99,221,504 bytes. Including
the three pilots, 16.53 CPU / 16.81 elapsed. Independent
implementation 2.43 CPU / 2.52 elapsed, peak 32,653,312
bytes. No new compilation, device or cloud cost.

# All-divisor graphs on the shift-four screen

## Protocol · December 21, 2026

The [pruned schedule](gfn_axis_pruning.md) can choose
only among products present in an earlier greedy pairing.
Add **every proper divisor** as a possible intermediate,
retaining the same underlying prime powers. Try to use
exactly two operands at each terminal, avoiding a separate
product on 35 left and 87 right outputs. A fresh composite
can substitute for several older nodes. Keep the 478
marking, the 255 / 322 seed sets, both orders and all
2,400 keys on each axis. Allow at most three binary
product levels before the final multiplication. A product
must be computed before every consumer.

* Enumerate contributors and use the minimum possible
  structural depth per divisor, charging the marked
  inverse scale exactly once. First discard nodes by
  decreasing depth, then increasing number of potential
  consumers, then decreasing magnitude. Require a live
  split at every consumer when deleting a node. Include
  the greedy plan and its pruned replacement as controls.
  Before testing the numeric key panels, try also static
  decreasing magnitude and increasing fan-out alone as
  deletion orders. Freeze the feasible schedule minimizing
  scalar products, then rounded assembly warp issue count,
  then order listed. Keep failures and count any overflow.
* Predict fewer than 5,791 scalar assembly products and
  184 per-level and partitioned 32-lane issues in total
  on the [pruned control](gfn_balanced_warps.md), with
  at most 1,024 cached slots per axis including zero.
  Compare also to the tighter 419-issue integrated virtual
  schedule, including the original inverse tree, seed
  expansion and marks. A reduction in the isolated
  assembly count alone does not pass the integrated gate.
* Derive all 4,800 values exactly as integer monomials.
  For arithmetic validation take one fresh mask survivor
  at each of q widths 73, 79, 84 using Python
  Random(202612213876), drawing k uniformly from the
  width band for q=1+2^24 k until the mask passes.
  Use independent direct powers and include composite
  mask survivors. Check every key and the exact full join.
  Add a shallower positive control if these all have zero
  actual hits. Reject on any mismatch. No full-size
  primality labels or new ranking. Screening, confirmation,
  proof and replay costs are identical outside the named
  arithmetic changes. Report only conditional sensitivities
  until actual elapsed times are independently validated.
  One low-priority M4 thread, no accelerator or cloud.

### Frozen order after the shape check

Descending magnitude won on each axis. Keep that order
for all numeric checks. The first left level has 317
products and needs to fit with 128 products from the
tree. Defer 29 independent first-level nodes to the
second pass, then 11 independent second-level nodes to
the third. Integrate the last nine nodes and the 11
deferred nodes with the three existing shadows inside
the idle halves of the upper tree warp. On the right,
defer 21 second-level nodes to join the final seven.
Test whether the left graph retires at least 25 nodes
before emitting keys. If it does, reuse those slots
and release all lower tree operands before overwriting
them. Seek 418 integrated issues, with the same 214
ladder issues. Test all numeric strata and the first
mask survivor at k=1 or above for a shallow challenge.

### Rescue after the 25-node test

Only 19 nodes retired. Keep the same graph and replay
window. Find six more intermediate values, each occurring
in just one terminal, with six different consumers.
Assign those consumers to the first output warp. Preload
that operand before the warp finishes the inverse descent.
Read the other operand normally. Test every slot, alias,
boundary and original index under the new assignment.
Also compare joins using independent sorted-list searches.

## Graph search and checks

Take every distinct divisor greater than one of every
axis value, including the value itself. Each proper
divisor is smaller than the minimum target on its axis,
since both axis ranges have maximum below twice the
minimum. Visit magnitudes in increasing order. A left
label \(a>0\) means \(a^L\), with \(L=2^{23}\).
On the right, \(a>0\) means \(a^{-L}\) and \(-a\)
means \((16a)^{-L}\). For each label \(v\), consider
every split \(v=ab\) with \(a>1\), both operands
already available and \(a\le b\) when \(b>0\).
All prime seeds are units because the mask covers
their factors. Multiplication gives the parent residue
by induction, with exactly one scale at a negative
node. Negate the final right residue separately.
Consequently equality of the two keys is equivalent to
\((16xy)^L\equiv-1\bmod q\), including at composite q.

Keep only earliest-depth recipes at each intermediate
and all eligible final splits through depth four. Remove
a node only when every live consumer has a remaining
recipe, then remove its incident recipes. Each retained
recipe refers to strictly earlier depths, so choosing
one per target and tracing back terminates at seeds.
This gives an exhaustive divisor universe and a greedy
choice of retained nodes. Optimality is open.

The left universe has 11,695 magnitudes, 9,040 feasible
intermediate labels and 38,748 retained recipe choices
before pruning. The right has 11,484 magnitudes,
14,396 intermediate labels counting both signs and
76,615 choices. The [original greedy control](gfn_axis_pruning.md#measured-counts-and-limits)
required 6,386 products and 206 partitioned warp issues.
The driver rebuilds the stronger pruned control.

| Axis and deletion order | Levels | Ternary outputs | Products | Partitioned issues |
| --- | --- | ---: | ---: | ---: |
| Left, pruned control | 274, 149, 27 | 35 | 2,885 | 92 |
| Left, depth first | 650, 79, 1 | 0 | 3,130 | 100 |
| Left, decreasing magnitude | 317, 142, 9 | 0 | 2,868 | 91 |
| Left, increasing fan-out | 369, 129, 1 | 0 | 2,899 | 93 |
| Right, pruned control | 242, 148, 29 | 87 | 2,906 | 92 |
| Right, depth first | 1,113 slots, rejected | — | — | — |
| Right, decreasing magnitude | 318, 149, 7 | 0 | 2,874 | 91 |
| Right, increasing fan-out | 417, 153, 1 | 0 | 2,971 | 95 |

The first attempt stopped at the overflow assertion.
The replay reports and rejects that order explicitly.
The selected pair uses 73 more intermediates and
eliminates 122 extra output products. Assembly falls
from 5,791 to **5,742 products** (−.84614%, 1.00853×
count ratio) and from 184 to **182 partitioned issues**.
The three choices per axis were compared on exact
counts before numeric validation. No labels, fitting
or inference were used. The result applies to these
axes at this exponent. There is no estimated enrichment
or transfer across exponents.

## Integrated schedule

For the deferrals above, take the first eligible nodes
in the selected order, excluding every node needed by
any later intermediate level. The replay checks all
consumer dependencies after moving them. This gives
left widths 288, 160, 20 and right widths 318, 128, 28.
Use the [upper-tree warp](gfn_balanced_warps.md#two-tighter-schedules-after-the-initial-test)
to form U3, U4, D1 and D2 in sequence, with 23 of
the 32 unused U4 and D1 lanes occupied by the last
20 left products and three scaled siblings. Each
lower-tree warp completes D3–D5 before processing
its own left keys.

| Stage | Warp product issues |
| --- | ---: |
| Ladders | 214 |
| Left 1 and 2 with the tree and scale, 416 and 224 products | 13 + 7 |
| Upper tree including left 3 and shadows | 4 |
| Lower tree and 17 marked copies | 14 + 1 |
| Left keys | 75 |
| Right 1, 2, 3 | 10 + 4 + 1 |
| Right keys | 75 |

Thirty-two lanes issuing one modular multiplication
count as one issue, even if some lanes are idle. The
matched virtual plan drops from 13,246 to **13,197**
calls (−.36992%, 1.00371×) and from 419 to **418**
issues (−.23866%, 1.00239×). With 5,352 forward and
1,351 inverse ladder products fixed at 214 issues,
the 6,494 remaining calls need at least 203 more
issues. The resulting 417 floor ignores dependencies.

### Storage and preload check

Only 19 left nodes have no direct terminal consumer.
Their labels are 4, 8, 10, 14, 22, 25, 26, 34, 35, 38,
46, 49, 55, 58, 62, 94, 118, 121 and 122. To release
six more slots, assign original zero-based left ranks
2285, 813, 2328, 1926, 1165 and 1286 to lanes 0–5
of warp zero in that order. Preload their sole uses
of labels 74, 77, 700, 1681, 1849 and 1853 respectively
before overwriting those slots. Keep other ranks in
order, carrying the original rank with each key.

| Slots | Initial contents |
| --- | --- |
| 0 | Reserved |
| 1–698 | Ordinary left labels including seeds |
| 699–717, 718–723 | Retired labels, then six preload labels |
| 724, 725–774 | Inverse two, then private right seeds |
| 775–782, 783, 784–786 | Roots, scale, three shadows |
| 787–914, 915–978, 979–1010 | U1, U2, D2 |
| 1011–1023 | Free |

Combine the last 13 slots and the 19 retired slots
in that order to make a 32-entry scratch array.
Branch \(b=0,\ldots,63\) publishes its four leaves
to U2 at \(b\mathbin{\mathrm{xor}}1\), U1 at \(2b\)
and \(2b+1\), and D2 for odd b or scratch for even b
at \(\lfloor b/2\rfloor\). Skip the two missing leaves.
Read all tree operands before a warp sync and stores.
The checker verifies disjoint writes and no cross-warp
read/write conflict. After warp zero reads its shadows
and preloads and synchronizes, reuse the eight roots,
three shadows and six preload slots for 17 extra marks.
Synchronize within that warp before reading its leaves
for these copies. After all left outputs and a block
barrier, the 322 right seeds occupy distinct addresses
above 474, allowing the right graph to use 1–474.
With 2,048 heads and 2,400 links the 1,024 triples
still fit in 30,080 shared bytes. These checks concern
logical addresses and rank permutations. Register
lifetimes, actual packed ranks, spills and barriers
require a device implementation.

## Arithmetic replay

The fresh width samples bypassed the usual Euler gate
to exercise the keys even on composite mask survivors.
The first two fail the base-two Fermat equality. A pass
does not certify primality. The last row supplies a
positive join control.

| q bits | k | Fermat equality | Exact hits |
| ---: | ---: | --- | ---: |
| 73 | 446083018582990 | Fail | 0 |
| 79 | 18578658402615307 | Fail | 0 |
| 84 | 1006390342204548528 | Pass | 0 |
| 28 | 10 | Pass | 288,186 |

All 19,200 keys matched direct modular powers. The
group roots use the [existing arithmetic](gfn_balanced_groups.py).
Independent powers and an opposite-direction sorted
lookup reproduced every pair of original indices,
including repeated keys. Direct powering of the full
base confirmed each hit. The address checker and
arithmetic replay run separately. No independent
device validation or target primality test took place.

## Cost and next test

The [campaign calculation](gfn_skip_weave.md#campaign-sensitivity)
has 3,129,803 observed survivors through 46 bits out
of 3.6 million candidates. Later supply, prime density
and full-size throughput are projections. At 1,562,424
and 1,578,221 jobs the conditional discovery and proof
probabilities are 50.008836246% and 50.008867697%.
Including setup, screening, retries, recovery, testing,
proof, independent replay and audit gives **112,524.879600
and 113,642.206628 T4-years**, or [112,535.807783 and
113,653.136004 with bounded retries](gfn_wave_grant_limit.md#result).
Credited elapsed savings are **0%, 1×**.

The [measured GPU plan](gfn_wave.md#projected-cost-at-matched-odds)
uses different ladders. For scale, the modeled cost
of high screening excluding setup and extra days is
\(1458.859898-29.701008+428.915212=1858.074102\)
T4-years including the [extension](gfn_wave_extend.md#matched-discovery-and-proof-budgets).
If a 419-issue implementation had that cost and the
entire charge scaled with issue count, one fewer issue
would save 4.435 T4-years, .00394% of the nominal
campaign. No measured time ratio or uncertainty
interval supports that sensitivity. The next useful
check would compare compiled instruction counts,
register use and spills on the same device before
timing full matched windows. The small possible gain
puts this behind reducing full-test cost.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_sieve_joint.py
~~~

Four low-priority single-thread Apple M4 runs including
pilots took 5.12 CPU / 5.64 wall seconds, peak RSS
131,350,528 bytes. The [final driver](gfn_discovery_sieve_joint.py)
took 1.32 CPU / 1.45 wall seconds, peak RSS 113,934,336
bytes, including .440252 CPU seconds for planning all
orders and the pruned controls. No GPU or cloud use.

A [separate cache replay](gfn_discovery_sieve_joint_check.py)
uses the chosen graphs and reconstructs the physical
slot contents with exact rational labels before powering.
Run the same command with the checker filename. Both
serial orders of the lower warps preserved all 322 inverse
seeds, all 4,800 original ranks and the six preloads.
Counting assembly after deferral gives 180 issues and
the integrated replay agrees at 418. The independent
audit used 2.24 M4 CPU / 2.41 elapsed seconds, peak
110,460,928 bytes. A parent replay used 1.52 / 1.59,
peak 110,346,240 bytes. The two orders exercise logical
storage. Compiled scheduling and throughput remain open.

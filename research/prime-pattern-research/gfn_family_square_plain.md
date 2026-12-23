# Can eight ordinary planes skip both weighted outer operations?

## Protocol before counting the resident paths · December 23, 2026

The [linked 116-cut experiment](gfn_family_square_link.md) left
a nominal mixed-rate allowance of +0.312652% if the host screen
ratio transfers. The indexed builds use the general two-root
wings in all eleven fields. In the two aligned and six fixed
planes, the outer scale and its inverse are both one. Consider
using B's ordinary front and back there. Check the existing
compiled resident paths separately from the standalone columns,
which run only once per 1,584 steps.

1. Test the most favorable direct substitution of B's measured
   instruction sequences for the eight ordinary columns at each
   endpoint. Keep carry, mixed middle, preloads, waits, exit and
   corrected columns at their indexed charges. Start with free
   dispatch and examine the allowable extra cost at each endpoint
   for both proportional visits and encoded spacing. Include both
   final multipliers and check the two resident multipliers.
   Recompute the 83-bit price at matched odds. Reject this exact
   static substitution as a route to agreement if either measure
   misses even with free dispatch.
2. Validate the mathematical simplification against actual tables
   and bounds. At the front use the ordinary split on the parent
   index, at the back use B's shifted plain sum and weighted
   difference. Check centered decoding and the permitted signed
   carry output for all ordinary fields, including small q. Test
   whether substituting the hard-coded multiplier four for a unit
   root gives identical words. Require negative controls. Run
   dense host checks if a viable route remains.
3. If the substitution misses, bound the size of an additional
   saving required, and compare against an optimistic version
   of eliminating the entire indexed correction. If promising,
   test a mathematically distinct improvement to the common path.
   Preserve the proof and stock model. These are static counts,
   with GPU time credit dependent on independent device timing.

Use public inputs, one low-priority thread and no GPU allocation.

## Follow-up before reassigning the fields

Initial path counts show a standalone spacing difference of 140,
against only 78 or 82 for the repeated resident pair. The free
substitution misses the nominal break-even condition. Also, under
a proxy summing the most expensive block in each epoch, one of
the unmodified jobs still ties every peak. Assess whether the
assignment itself prevents a benefit.

For fixed epoch job sets, preserve all 32 carry groups in their
original blocks and retain the two cached banks per block. Allow
forward and inverse jobs to switch blocks within each epoch,
including among the first eight blocks without carry. Try assigning
the three corrected planes to the three regular fields 2, 3, 4
in the original schedule. Swap both halves of each physical
field in each tile consistently, checking all seed dependencies.
If feasible, try to attain the unconstrained minimum worst
spacing per epoch at both endpoints and the minimum worst visits.
Use the sum of the 16 column and 16 carry warp charges per block,
with one seed and 15 skips on tile zero. The ideal lower bound
matches the largest column with the smallest carry and so forth.
Verify any schedule independently at the packed address level.
Report the preload slots, extra dispatch budget and effect on
peak wait sites. This is a supplementary concurrency proxy.
Keep aggregate totals and elapsed hardware time distinct.

## Charge before measuring the new assignment

A candidate layout passed address checks with 68 copies, the
sum of the eleven per-epoch peak demands. Use each of the three
quantities separately. Add to the ordinary full-interval total
a fraction λ of the idle work computed as forty times the
largest per-block charge minus the sum of block charges in each
epoch. Keep the original grid wait and startup model and account
separately for the reduction from 78 copies. Compare B and the
indexed endpoints with λ from zero to one, charging the same λ
on both sides. Calculate the least λ for a nominal spacing tie
at no branching cost, then with 4, 8 and 16 additional encoded
units for each active forward and inverse warp. No λ is a
measured device parameter. Also test the table with the original
unmodified kernels. Check the new front and back on the two
full host endpoint transforms if the table attains the best
spacing envelope in at least one case.

## Follow-up on waiting instructions

The 68-copy assignment attained the spacing and visit floors in
every epoch but missed the wait-site floor in twelve epochs. When
regular fields 2–4 are corrected, one epoch type needs six corrected
inverses and two ordinary forwards on the eight carry-idle blocks.
Another needs six corrected forwards and two ordinary inverses
there. Test whether allowing four extra copies can match all three
floors. Determine a lower bound under this permutation from the
field demands in these two epochs. Check the resulting table with
the same address, scheduler and cost controls.

## Additional controls before the final comparison

Test the two-epoch copy lower bound on all 165 choices of three
corrected roles when one permutation is used throughout. If the
two epochs alone are insufficient, report the scope of the bound.
Give B the same option to reassign column work and remove unused
preloads. Check the per-epoch floors for B with the 68 and 72
layouts. Compare against the faster static comparator in each
metric, including an optimistic B with 68 loads and all floors at
once. Price the same dispatch taxes and report any shift in the
crossing. Keep the original B timing as the unit of cost.

For every triple also compute all 142 unconstrained peak floors.
Test if any excess forced by the two witness epochs can be offset
elsewhere and compare the total with the selected permutation.

## Ordinary front and back

All 64 possible ordinary primes pass the [range checks](gfn_family_square_plain_bounds.py).
At both public endpoints every one of the 16 front pairs and
eight back pairs in an ordinary field has unit first root. Its
second root agrees in value and quotient with first[2+half] at
the front and first[1] at the back. The lane-dependent weights
in the three corrected planes still use both roots.

Using the old ordinary split requires stripping the three low
lane bits before loading the parent root. The inverse uses the
shifted representative of a+b and the weighted difference b−a.
For K = 2³⁰, L = 2³¹, R = 2³², h = ⌊q/2⌋ and padding
u = max(q−K, 2(K−q)), set

~~~text
W(m) = floor((Lq + mh)/R)
F(m) = q + u + ceil(mh/R).
~~~

Rounding a root's quotient costs at most h in its numerator.
Rounding the product adds q/2, giving W. Folding a signed word
at multiples of K puts it in [−u,q+u). A floor product lies
between −mh/R and q+mh/R. Subtracting q on the sum arm or
subtracting the product from the folded input gives F. Begin
with q+W(q), then F, and alternate m+W(m) and F through depth
16. The maximum is 2,141,433,635. At the wrap, L/q−1−m/R is
at least 0.44725, sufficient to recover the centered word after
two product errors. After the existing middle bound, eight rounds
of F followed by m+W(m) give an inverse peak of 2,141,433,607.

For sum x the last shift subtracts jq where j = ⌊(x+K/2)/K⌋.
On each of the five possible bins, the extreme absolute value
occurs at a clipped endpoint. Across all fields the shifted sum
is bounded by 800,587,775 and the weighted difference by
826,942,377. Both meet the actual carry limit field by field.
The unit quotient is four for 28 fields and five for 36. For
the latter, x = 2²⁹−1 gives x by the shift and x−q by exact
unit multiplication. Their residues agree.

Dropping normalization entirely changes a residue. For
q = 1,103,626,241, lane zero with input words (r0,r8,r4,r12)
= (q−1,39,109,0) produces 1,604,242,698 and 109 across the
first exchange. The next product is 547,239,724. Their raw
sum wraps from 2,151,482,422 to −2,143,484,874. Its residue
changes from 1,047,856,181 to 63,767,608. This is an input
within the stated word bounds.

The [host replay](gfn_family_square_plain.py) passed all
46,137,344 dense comparisons under undefined-behavior checks.
A damaged root changed 2,097,152 coefficients per corrected
plane and 1,835,008 per ordinary plane at both endpoints.
The low and high generated header hashes are

~~~text
7bcbdde5429155203b3a63293c659939461a5eaf285c2994ed2877ebc9bbefcb
274be885fe4b25901e333063ec1566923c3138348c88c5d2a1347218ba68dc4c
~~~

## Minimum copies at fixed column timelines

The [generator](gfn_family_square_slots.py) permutes whole
field timelines, then uses an augmenting path to assign jobs in
each epoch. No arithmetic values move between physical fields.
The carry bytes at all 40 blocks stay fixed. The [independent
replay](gfn_family_square_slots_check.py) starts at the original
dispatch image in the linked binary. It checks the actual
packed word addresses, all 5,632 half-plane jobs, 4,096 carry
groups and the seed reads across the final tile boundary.
It rejects four image faults and three dependency errors on
each schedule. The generator also rejects four alterations.

Peak simultaneous demands in the original roles are
(10,10,4,4,4,4,4,4,4,10,10). At least **68** persistent copies
are necessary under any global permutation. One layout attains
this count and all per-epoch minima in visits and spacing.
It misses the wait-site minimum in 12 epochs. A second layout
with **72** copies attains all three minima in every epoch.
The old table uses 78. At 4,752 useful bytes per copy the
two layouts save 47,520 and 28,512 bytes of loads per call.
Both dispatch images still occupy 24,320 bytes each.

For each metric, pair the largest column charge with the
smallest carry charge, and continue in opposite order. An
exchange of two pairs in the same order cannot raise the larger
sum. This gives a lower bound even without any bank limit.
The actual 72-copy placement meets these bounds together.

Of the 165 choices of three corrected roles, exactly 35 attain
the best unrestricted peak sums. These are all triples from
roles 2 through 8. The other 130 lose on at least one epoch and
have no compensating gain anywhere among the 142 epochs.
For a minimizing triple consider zero-based epochs 10 and 12.
In epoch 10 two ordinary inverses from role 0 and six corrected
forwards must use all eight carry-idle blocks to meet the
spacing floor. All ten jobs of role 10 need carry-active blocks.
In epoch 12 six corrected inverses need idle blocks for spacing,
and the two ordinary forwards from role 10 need the remaining
idle blocks for waits. All ten jobs of role 0 now need active
blocks. Each of those two roles thus needs ten active and two
idle copies. That proves the extra four are necessary under a
consistent global permutation. Changing the job sets or their
epochs would change the question.

Dispatch SHA-256 in order of increasing copy count

~~~text
f51c7c95447251b09ca67aed03a503cbc17f3d194e9f32d3996b70044c98ea1a
0f59ad7a076ab6ac97b3f8a8464a1119fc107371797046895d0a7d469e215764
~~~

## Why the substitution alone missed the price target

In order, charges per resident warp are instruction visits,
encoded spacing and dependency-wait sites. These come from
the archived sm_75 binaries for B and the two indexed endpoints.
The conditional splice retains the old middle, carry, synchronization
and exit charges of the indexed variant.

| Column | B | Low indexed | High indexed |
| --- | ---: | ---: | ---: |
| Forward | 591 / 1,122 / 47 | 603 / 1,171 / 44 | 603 / 1,172 / 45 |
| Inverse | 641 / 1,189 / 45 | 643 / 1,218 / 45 | 643 / 1,221 / 45 |

The repeated pair saves 78 or 82 spacing units in place of the
140 saved on the standalone pair. Only one of 1,584 steps uses
the standalone pair. Even with free dispatch, the interval uses
0.724–0.769% fewer visits but 0.527–0.542% more spacing. For
the [83-bit plan](gfn_family_square_link.md) the allowable
slowdown is 0.312652%. Reaching that limit needs another 20.18
or 21.66 spacing units per ordinary resident warp pair. Nominal
charges are 92,601–92,638 T4-years by visits and 93,668–93,681
by spacing. Removing all 237 correction-only spacing units too
would give 92,890–92,903. The correction is still required.

## Synchronized block calculation

For each of the 142 epochs add 16 column warp charges to the
carry warp charges on the same block. The bootstrap uses one
seed and 15 skips. Let T be the sum of these block charges over
all epochs and H the sum of each epoch's largest block charge.
For each of the 1,583 resident calls, add λ(40H−T) to that
implementation's full one-poll charge. Preserve the startup,
middle, outer passes, exit and rendezvous costs. Take the higher
exit cost. Calibrate the rate ratio to the original B workload
at the same λ. At λ = 0 only total work matters. At λ = 1
each epoch is charged as though all blocks waited for the slowest.
Neither assumption is an observed concurrency rate.

| Sum of epoch peaks | Low visits | High visits | Low spacing | High spacing |
| --- | ---: | ---: | ---: | ---: |
| Original B | 2,295,030 | 2,295,030 | 4,487,434 | 4,487,434 |
| Indexed, old schedule | 2,213,854 | 2,211,804 | 4,445,397 | 4,452,143 |
| Splice, old schedule | 2,213,854 | 2,211,804 | 4,445,397 | 4,452,143 |
| Splice, 68 or 72 copies | 2,199,998 | 2,197,948 | 4,372,821 | 4,373,455 |

With the original placement a corrected column still ties the
maximum in every epoch. The alternative schedules lower the
sums of peak spacing. Wait sites go the other way. For the
splice, the old and 72-copy schedules give 149,596 at both
endpoints. The 68-copy schedule gives 149,980. The corresponding
indexed sums before the splice were 145,468 and 145,500.

## Matched comparison and decision

**The schedule helps the incumbent too.** B with the same
68-copy table reaches its visit and spacing floors of 2,285,430
and 4,474,570. It misses the wait floor of 141,404 in 12 epochs
by a total of 384. Using the 72-copy table closes that gap.
At 68 copies, the reduction in B preload charges per call is
1,490 visits, 7,310 spacing units and 100 wait sites. For either
indexed endpoint it is 1,960, 8,900 and 120. At 72 copies all
three reductions shrink to 60% of those amounts.

The [price replay](gfn_family_square_plain_cost.py) uses the
same 83-bit screen and nominal yield as the indexed experiment.
It assumes transfer of the worst observed CPU screen ratio of
1.5432639 to the T4. With 1,576,360 primary jobs, 3,140,207
grants and the existing proof and shortage fees, the projected
delivery probability is 0.5000891349896002. It recomputes the
most expensive feasible list under the capacity relaxation
for every trial rate and checks the total via an independent
weighted order statistic.

Use the old measured mixed rate of 5.269105334318 ms as the
scale for the old B work at each λ. Give B the 68-copy load
cost and its optimal spacing. From the 12 published capacity
classes, any distinct list for B's 1,582,313 jobs contains
513,722,973,707,856 to 520,787,047,795,344 eligible mixed steps.
Multiplying the change in rate by these endpoints brackets
the change of the maximum over lists. This control moves the
reference from 93,490.705158 to 93,488.65–93,488.68 at λ = 0,
or 93,351.72–93,353.60 at λ = 1. All are conditional T4-years.

| Spacing scenario, free dispatch | λ = 0 | λ = 1 |
| --- | ---: | ---: |
| 68 copies, low | 93,665.47 | 93,119.15 |
| 68 copies, high | 93,678.43 | 93,125.38 |
| 72 copies, low | 93,666.42 | 93,120.05 |
| 72 copies, high | 93,679.39 | 93,126.28 |

The next table gives the λ required to tie. The extra charge
applies to every active forward and inverse resident warp,
including corrected fields. Extrema include the capacity bounds
for B. In each case the gap strictly decreases over [0,1] on
every eligible list. The comparison uses exact rational arithmetic
and bisects to a width below 0.00000024 if the maximizing
list changes.

| Extra units | 68 low | 68 high | 72 low | 72 high |
| ---: | ---: | ---: | ---: | ---: |
| 0 | .4153–.4173 | .4392–.4413 | .4175–.4195 | .4414–.4435 |
| 4 | .6434–.6465 | .6640–.6671 | .6457–.6487 | .6662–.6693 |
| 8 | .8724–.8766 | .8897–.8939 | .8747–.8788 | .8919–.8961 |
| 16 | misses | misses | misses | misses |

Against the old schedule, the free 68-copy threshold was just
.3073–.3264. Giving the same scheduling opportunity to B makes
even the full-wait, free-dispatch spacing advantage only about
0.24–0.25%. Charging 16 units loses at both endpoints. The
visit-only scenario with free dispatch is more favorable, saving
about 852–1,292 T4-years against the matched visit control over
the tested cases. The [previous yield sensitivity](gfn_family_square_link.md)
also puts a 1% drop in yield on the same scale as these margins.

Keep the **93,490.705158 conditional T4-year** benchmark.
The new arithmetic and schedules have host and address proofs.
The old machine-code paths price a hypothetical splice.
Branch cost, register pressure, memory stalls and actual waiting
need measurement. A decisive follow-up would compare a linked
hybrid and B with the same choice of schedules, including the
unchanged-arithmetic schedule control. The limited spacing upside
favors looking for savings in the common work first.

## Reproduction

Use the [linked native archive and 40-bit mask](gfn_family_square_link.md)
with Python 3.12, gmpy2 2.3.2, python-flint 0.9.0 and NumPy
2.5.5. The dense replay needs Clang with C++17 and UBSan.
The price replay includes the generator's own tests.

~~~sh
nice -n 19 python -B gfn_family_square_plain_bounds.py
nice -n 19 python -B gfn_family_square_plain.py "$mask"
nice -n 19 python -B gfn_family_square_slots_check.py compiled
nice -n 19 python -B gfn_family_square_plain_cost.py compiled
~~~

These checks used 41.99 low-priority M4 CPU seconds in total with
183,648,256 bytes peak. Development and preliminary checks were
additional. The experiment reused the existing compiled archive.
No new guest, GPU, Colab or reserved outcomes were used.

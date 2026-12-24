# Two masks sharing the screening head

## Protocol before the independent calculation · December 24, 2026

The [corrected primary](gfn_family_four_inline_bound.md) marks
8, 8 and 16 positions. Test whether an additional mask over
8, 8 and 4 positions in the upper twenty bits of the list head
can cut total issued read words by at least 25% versus A′ under
the same uniform model. Count secondary admission jointly with
the first, including their correlated boundary bypasses. Reject
the concurrency rule on any lost mark or altered index in an
exhaustive small schedule test. Prove the general rule and
test a broken restore. Check all relevant interval edges.

Charge one primary read for each active pass and a head read
only after primary admission. Compare with one 64-bit exchange
and a later 64-bit restore, requiring both 32-bit read words on
every active pass. Count D links after joint admission. Price
the break-even additional insertion fee by active row and by
warp instruction. Give both a fixed warp order and an order-free
bound. Include the final 19 lanes. Treat loads as a proxy with
no device or discovery credit. Use a single low-priority M4
thread for under one CPU second. No captured tags or labels.

## Why the exchange and delayed OR retain every bit

Initialize a slot to index 4,095 and zero mask. Each row i
exchanges its own index and secondary signature into the slot.
It writes the old low 12 bits beside its own rounded tag in
link i. If the old index was valid, it atomically ORs back
the old **mask bits alone**. Keep the own-tag primary bitmap OR
in a separate word. All writes must complete at the existing
block barrier before the right-hand lookups. Use one common
atomic width and scope for every operation on a given slot.

Fix a bucket and order its atomic operations by modification
order. Consider the union of the current mask and every mask
pending restoration. A swap puts its displaced bits into this
pending set while adding the new marks to the slot. A restore
moves bits back into the slot. Thus their union is exactly the
union of all signatures inserted so far. The only skipped
restore is from the original zero mask. After the barrier every
restore has finished. OR never writes an index bit, so the
indices still form the reverse exchange order, including
duplicates of the same tag at different ranks. The proof also
covers one 64-bit slot holding all 52 marks and the index, with
a 64-bit exchange and masked 64-bit restore.

The [calculator](gfn_family_four_cascade_bound.py) enumerates
all 1,156 reachable states up to a fixed exchange order for
seven distinct one-bit marks. Relabeling ranks gives any other
exchange order. Every complete schedule converged to the same
expected state. A broken unmasked restore fails with three rows.
For example, after exchanges 0, 1, 2 the index is 2. ORing the
old index 1 into 2 produces 3 and corrupts the list.

The [current table](gfn_family_four_wave.cuh) has 32,388 bytes.
The two arrays occupy 8,192 bytes at offset 13,496. A combined
array starts at an eight-byte boundary. Eight-byte alignment
of the complete struct ordinarily increases its size to 32,392
bytes through tail padding. Check the actual compiler layout,
shared atomics and instruction expansion before timing.

## Exact interval and the joint admission law

Label the six groups in order by the following widths and
low bit positions.

| Width | 8 | 8 | 16 | 8 | 8 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Low bit | 19 | 16 | 12 | 9 | 6 | 4 |

The first two are required together at \(r\bmod 65536\ge12\).
Each remaining group at bit a is required at
\(r\bmod 2^a\ge12\). If a stored tag v rounds down to s at
distance at most 12 behind r modulo \(2^{32}\), every required
cell contains s and hence v. The cell size is a multiple of
four, so adding up to three low bits cannot leave it. The first
two groups are covered by the same 65,536-value cell. A bucket
crossing bypasses all marks on both passes. The check covered
2,208 examples around all group boundaries, the bucket edge
and wrap. Requiring the lowest group unconditionally would
miss \(v=12,r=16\).

Let \(X_i\) be the occupied fraction of group i in a bucket
of size D. Given D and uniform independent tags they are
independent and have the [previously derived first and second
moments](gfn_family_four_inline_bound.md#costs-and-the-effect-of-sharing-one-table).
Write \(P_k=\prod_{i=1}^k X_i\), \(P_0=1\), and
\(a_j=12/2^j\). The probability of admission on the current
bucket, conditional on its marked positions, is

\[
 a_{16}P_0+(a_{12}-a_{16})P_2+(a_9-a_{12})P_3
 +(a_6-a_9)P_4+(a_4-a_6)P_5+(1-a_4)P_6.
\]

For each term, every assignment of the k required groups
allows the same number of low offsets. This counts joint edge
events exactly. Multiplying two independently averaged stage
probabilities would lose those coincidences. For primary-only
admission replace \(P_4,P_5,P_6\) by \(P_3\). The second pass
has unconditional weight \(12/2^{22}\). Cross moments for
\(k\le j\) use \(E[P_kP_j]=E[P_k^2]\prod_{i=k+1}^j E[X_i]\).

Average over \(D\sim{\rm Binomial}(2675,1/1024)\), evaluate
the probability that any lane reaches each link level, then
sum over both passes. Use 83 complete warps and one of 19
lanes. The [shared-table variance argument](gfn_family_four_inline_bound.md#costs-and-the-effect-of-sharing-one-table)
applies since every conditional instruction probability is
nondecreasing in D. The calculated intervals cover dependence
from sharing a random table under the same uniform model.

| Design | Bitmap words | Head words | Link words | All words | Lane admissions | Lane comparisons |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A′ | 1.000091 | .517637 | 2.516556 | 4.034285 | .022648 | .102876 |
| Split, conditional head | 1.000091 | .517637 | .911139 | 2.428867 | .006062 | .030833 |
| Wide, both words | 1.000091 | 1.000091 | .911139 | 2.911321 | .006062 | .030833 |

Words are issued 32-bit read words per mixed warp. The last
two columns count admitted lists and rounded comparisons per
lane. The split design saves **39.794%** or 1.661× by this
count, with dependence bounds of 39.752–39.816%. The combined
design saves **27.836%** or 1.386×, bounds 27.785–27.850%.
Both pass the 25% gate. These read counts ignore bank conflicts,
latency, divergence outside the walk and scalar instructions.

## What extra atomic cost can the saved reads cover?

One unit is the cost of one issued shared 32-bit read across a
warp. Let \(N=2675,\ B=1024,\ W=84\). The expected number of
restores per table is the number of noninitial insertions

\[
 D_* = N-B[1-(1-1/B)^N] = 1726.0302.
\]

If complete warps perform their exchanges consecutively, a warp
of w new rows after j earlier ones skips every restore with
probability \((B)_w B^{-w}(1-w/B)^j\). Its rows must all hit
different buckets, all missed by the earlier rows. Summing
the complements gives \(R=83.0391\) active restore warps. For
any ordering \(D_*/32\le R\le W\) in expectation. This counts
a participating warp once per restore instruction. Machine
serialization is an additional price.

The split design saves **134.855** read units per table against
A′. With all extra scalar work free, the break-even fee per
additional restore is .07813 units per active lane in a linear
row model or **1.6240** units per participating warp in the
consecutive model. The order-free range for the latter ceiling
is 1.6054–2.5002. Any extra mask preparation, extraction,
register pressure or stalls consume the same budget.

The wide design saves **94.329** read units per table. Let c be
the baseline cost of a 32-bit OR warp, and p the additional
cost of each wide exchange or wide OR above its corresponding
32-bit instruction. It uses W wide exchanges and R wide ORs,
displacing W narrow exchanges and W narrow ORs. To break even,

\[
 (W+R)p < 94.329 + (W-R)c.
\]

This gives \(p<.56471+.005752c\) in the consecutive model.
The order-free ceilings range from .56148 to
\(.68385+.21794c\) for nonnegative c. With per-lane pricing
replace W and R by N and \(D_*\), giving
\(p<.021433+.215624c\) for c per active lane. Both models
permit distinct exchange and restore premiums by replacing
the left side with their weighted sum. A perfect second stage
admitting exactly the lists containing a rounded hit could
save at most 211.314 or 170.788 units respectively under the
same fixed primary and full walk. This oracle uses the exact
hit probabilities in the [earlier control](gfn_family_four_inline_bound.md).

## Reproduction and next test

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_cascade_bound.py
~~~

The calculation took .05 CPU / .07 elapsed seconds on one
low-priority M4 thread with peak RSS 18,989,056 bytes. No GPU,
training, label selection or cloud use. Compare to an independent
replay with every matching index checked, then measure the price
of the restore and extra bit operations before any time credit.
At fixed sieve depth the same [4,093,353 public survivors](gfn_family_four_filter.md)
through 40 bits retain the same proof and verification policy.
Credit 0% savings and 1× elapsed speed against the [93,490.705158
conditional T4-year campaign](gfn_family_intervals.md#recount-of-the-existing-schedule).

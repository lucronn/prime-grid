# Does mixing all the seeds of an axis improve the prime ranking?

## Protocol · December 21, 2026

The [separate-seed bound](gfn_discovery_channels.md) leaves
out an encoder that mixes several seeds on one axis. Give every
one of the 4,800 keys its own simultaneous message computed
from every hidden coordinate of every odd seed in that key.
Grant all the public observations and use the same conditional
law, terminal coins and harmonic events. Compare three rules.

* A global decoder may read all messages and choose any t jobs
  with binary feedback. An initial census through the archived
  maximum product, before direct sieving, found 560,684 distinct
  primitive products where every seed pair occurs together in
  some key. Grant all these outcomes and jobs for free. Can
  the remaining jobs still require a million trials at half odds?
* Give each product one public representation fixed before the
  messages. Score it using just those two key messages, with
  arbitrary public training and fixed tie breaks. Take the top
  t scores. A pilot found 346,011 products, including possible
  nonprimitive ones, for which deleting one other key suffices
  to restore a missing seed pair. Bound how much reordering
  under such deletions could help. Aim to require at least
  1.3 million primaries at nominal half odds, even at one
  Mibit per key. Test 14 primaries separately.
* In a third rule decide admission from those same two messages
  with a public threshold for each cell, and require mean list
  size at most t. Include thresholds that sometimes overflow,
  granting all their selections. Test whether a .005 absolute
  discovery gain over an independent message copy is possible
  at 64 bits per key.

Use the actual 40-bit grid and upper bound any subsequent
subset of its measured 46-bit survivors. Count worst-case
representations when products coincide. Audit the support
graph and message bound independently, test order changes
exhaustively on small examples and use interval arithmetic
at both campaign densities. Include one full replay in the
optimistic primary cost. Preserve the full prices until a
measured saving survives. Reuse the documented one-thread
offline prefix. No new target-size primality tests.

## Result

Under the [independent-column model](gfn_discovery_channels.md#model-and-disclosures)
at one Mibit per key, a global decoder needs at least
**1,063,215** ordinary jobs to permit half odds, even with
every pairwise-covered cell granted for free. Sorting the
grid by scores local to each cell needs at least **1,356,316**.
With local thresholds the first integer upper limit on the
mean list length that can allow half is **1,441,673**.
These are necessary counts in a conditional model. The
[separate experiment with actual prime labels](gfn_discovery_pilots.md)
tests a possible departure from the model.

### Grid inventory

Work on the [original two axes](gfn_shift_four.md#inventory-and-the-shared-calculation)
at \(N=(16xy)^{2^{23}}+1\). Represent each key by its set
of odd prime seeds. The two supports in a cell have at most
five elements each. Join seeds occurring together in any
key. The 304 vertices have 4,442 edges. Among primitive
products through D = 56,032,534,376, the support is a clique
for 560,684 distinct D. Only 3,052 fit inside one key. The
40-bit screen and the 3.6 million limit reduce these counts
to **388,743** and **2,106**. A clique means every seed pair
has a common key, possibly different keys for different pairs.

For each publicly chosen representation of cell i, choose
a seed p unique to its x side and q unique to its y side.
Write \(D_i\) for all competitors whose chosen x or y key
contains both. Such competitors can depend on both pivots.
The score of i uses neither of these competing keys. Outside
the cliques at least one pair has \(D_i=\varnothing\).
For an upper bound on \(d_i=|D_i|\) count **every** live
occurrence of every key carrying both seeds. Minimize this
sum over exclusive pairs, assigning infinity if no pair
exists. Take the maximum over all representations of each D.
This covers every choice of one representation made from
public data before reading messages. Deleting more products
in deeper screening can only lower these degree bounds.

The 3.6 million products have 3,875,219 live representations.
The maximum key degree on each axis is 1,741. For 55,264
products, choosing the representation changes the charge.
The following rows use the full 40-bit pool before any
unobserved later screening.

| Allowed charge | Products over limit | Sum of accepted charges |
| ---: | ---: | ---: |
| 4,096 | 88,477 | 574,518,251 |
| 8,192 | 33,609 | 886,650,649 |
| 12,288 | 21,862 | 1,003,161,473 |
| 16,384 | 14,007 | 1,113,901,827 |
| 24,576 | 8,971 | 1,217,678,447 |
| 32,768 | 6,920 | 1,274,675,342 |
| All finite | 1,652 | 1,654,031,343 |

### How a missing pair limits information

Condition on the public wider screen, signs and the same
three archived harmonic events as the [separate-seed study](gfn_discovery_channels.md#model-and-disclosures).
Exposure beyond \(K=13\cdot2^{56}\) uses independent odd-seed
lifts, independent columns and independent terminal coins.
Use its exact-floor calibration and upper marginal u. At
nominal density \(u<4.768318\cdot10^{-7}\). All calculations
condition on these assumptions. Observed integers do not
establish the independence or density assumptions.

Fix any set S of r eligible cells. Let \(H_S\) mean all
those cells win. For a retained collection of sending keys
suppose each i in S has a pair that occurs together in
none of those keys. Include its own two keys in this
collection. The [batch proof](gfn_discovery_keys_audit.md#removing-a-batch-of-conditions)
compares the law of the messages given \(H_S\) to their
unconditional law. Reveal all other seeds for one missing
pair p,q, remove every condition involving both, then
discard the extra disclosures before changing pivots.
Retained conditions only restrict the p and q coordinates
separately once the other seeds have been fixed. The proof
charges the change in those other seeds' distribution too.

For each crossing condition the coefficients at p and q
are at most five since they split across its own retained
keys. Each coefficient in any condition is at most ten.
The two largest frequencies among the 4,800 keys are
1,258 and 954, so at least one of p,q participates in at
most 954 messages. Let g further one-bit flags be available,
each depending on at most one pivot in every batch, the other
seeds and independent coins. For message size b the
unscaled Hellinger distance, hence the total variation,
is at most
\[
 h_r(g)=r\sqrt{\frac{5(954b+g)\log 2}{K-10r}
                   +\frac{75}{4(K-10r-1)}} .
\]
Indeed a batch of a conditions has entropy term bounded
by a times the first summand and drift by \(a^2\) times
the second. Take square roots, apply the triangle inequality
and sum a over batches. For each fixed S the retained
collection must be fixed before the private table is drawn.

### From message laws to selection

Write \(n=3,129,803\) for the measured 46-bit cap. Pad
with unselected dummy jobs if needed. Set \(R=17\),
\(\epsilon=256/(K-1)\) and
\[
 B_r=u^r\exp(256\binom r2/(K-r-1)).
\]
The [joint success bound](gfn_discovery_channels.md#from-fixed-rows-to-a-selected-list)
gives \(P(H_S)\le B_r\). Compare to a copy of the winner
vector independent of the messages with the same joint
distribution. For any fixed slate of size t its gross hit
probability is at most \(1-(1-u)^t+\epsilon\). This bound
also holds with a mean size cap by concavity. Use R
Bonferroni terms for the upper bound on real success and
R−1 for the lower bound on control success. Each order r
in the difference sums
\[
 (-1)^{r+1}P(H_S)\{P(A_S\mid H_S)-P(A_S)\}
\]
over r-subsets, where \(A_S\) means the list contains S.
Pay the control's R-th term separately at most
\(\binom tR B_R\), or \(\binom nR B_R\) for unbounded
list sizes with a mean cap. The control example can
equivalently resample messages independently of the labels.

**Global decoder.** Give away every clique hit plus t
ordinary tests. Each clique label sees at most one member
of a globally missing pair. With \(g=388743\) supply these
labels to the algorithm, even if it learns nothing from
the messages. Include the event that all clique jobs miss
in \(A_S\). Binary feedback gives the same success event
as the list constructed by pretending every primary misses.
By the [independent control with clique disclosures](gfn_discovery_keys_audit.md#granting-every-exceptional-outcome-for-free)
the gross upper probability is
\[
 1-(1-u)^{t+g}+2\epsilon+
 \sum_{r=1}^R\binom nr B_r h_r(g)+\binom tR B_R .
\]
This intentionally overpays for the unknown ability to
combine messages within a clique.

**Local rules.** Here g is zero. Keep all cells in the
competition. Give each of E products over the chosen degree
limit its maximum success probability for free in the upper
bound. Count actual selection events for the other cells.
Let D bound the sum of their degrees. For fixed S put
\(D_S=\bigcup_{i\in S}D_i\). At most \(D\binom{n-2}{r-2}\)
sets meet their own deletion, by counting an ordered
conflict and choosing the other members. Charge their full
mass. Otherwise omit every key carrying both seeds of any
chosen pair and discard the competitors using those keys.
All members of S retain both of their keys. For a public
threshold rule applied separately per cell, \(A_S\) depends
only on those retained messages. Use the all-finite line of
the inventory. The error above the independent control is
at most
\[
 Eu+\sum_{r=2}^R D\binom{n-2}{r-2}B_r+
 \sum_{r=1}^R\binom nr B_r h_r(0)+\binom nR B_R.
\]
The mean length cap refers to all admissions before any
early success, conditional on the public history.

**Sorting the grid.** Use the 16,384 line with cap C and
replace n by t only in the remainder. After deleting the
competitors in \(D_S\), use the event that all members lie
in the first t surviving slots for odd terms. Use the first
\(\max(0,t-|D_S|)\) slots for even terms. This gives an
upper comparison on both signs, depends only on retained
messages and preserves public tie breaks. After applying
the message bound, return to the original control order.
For odd r take \(m=\min(n,t+rC)\), for even r take \(m=t\).
The additional one-sided charge is bounded by the sum of
\[
 B_r\left[C\binom m{r-1}+D\binom{m-1}{r-2}\right]
\]
over r, omitting the second term for r=1. Fix the other
r−1 members. The latest member can change status only
within C plus the sum of the other members' degrees on
one side of the cutoff. Sum this width over all choices.
The [order checker](gfn_discovery_keys_order.md) also gives
a sharper variant and an example requiring the degree term.

At small t, give away the 1,652 cells with no finite charge.
Of all other cells, at most \(21t\) can individually enter
the top t after deleting their own competitors, by the
[coloring argument](gfn_discovery_keys_order.md). Their
inclusion probabilities in the deletion control sum to at
most this quantity. For each such event of unconditional
probability p, its probability given success is at most
\((\sqrt p+h_1(0))^2\) by the Hellinger bound. Sum and
apply Cauchy–Schwarz. The gross hit chance is at most
\[
 u\left[1652+(\sqrt{21t}+\sqrt{n}\,h_1(0))^2\right].
\]
At nominal density and one Mibit per key, this is below
.092969% for 14 primaries and .091961% for 13 plus a replay.
The generous charge for all 1,652 cells dominates both.

### Costs and limits

The table gives the first integer budget permitted by
the upper bounds at gross 50% odds. Years use the optimistic
[332,192,433 steps per test](gfn_wave_queries.md#scope-of-the-ceiling)
at .00648008869930816857 seconds, one replay, and free
screening, messaging and recovery. Round years down. For
thresholds this prices the integer budget on mean admissions.
It does not bound realized stopping time.

| Density | Bits per key | Global tests | Local top t | Threshold cap | Global / top / threshold T4-years |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 64 | 1,064,873 | 1,357,874 | 1,443,344 | 72,638 / 92,624 / 98,454 |
| 1 | 1,048,576 | 1,063,215 | 1,356,316 | 1,441,673 | 72,525 / 92,518 / 98,340 |
| .99 | 64 | 1,079,557 | 1,372,642 | 1,458,200 | 73,639 / 93,632 / 99,468 |
| .99 | 1,048,576 | 1,077,924 | 1,371,106 | 1,456,553 | 73,528 / 93,527 / 99,355 |

At 1,562,424 nominal primaries, 64-bit local thresholds
can gain at most **.24636 percentage points** over the
independent control. Sorting instead gives a looser 2.49701
point ceiling. The corresponding one-Mibit bounds are
.28643 and 2.53707 points. With .99 density at 1,578,221
primaries they are .23981 and 2.46858 points at 64 bits,
.27888 and 2.50766 at one Mibit. The [full bounded retry
budget](gfn_wave_grant_limit.md#result) of 112,535.81 /
113,653.14 T4-years receives zero speedup credit. The
conditional model leaves room for selectors using other
information and for smaller improvements inside these limits.

### Reproduction and independent checks

Use the [offline one-thread prefix](gfn_direct_sass.md#reproduction).
Run [the driver](gfn_discovery_keys.py) with --census to
regenerate the degrees and verify both digests, or without
it to replay the 224-bit prices. The [independent inventory](gfn_discovery_keys_check.py)
uses trial division and key bitsets, then --live for the
shared verified 40-bit census and a separate rectangular
charge calculation. It found 703,740 representations
before primitive filtering and 158 distinct nonprimitive
clique products. The live clique and charge hashes in
increasing D order, little-endian uint64 with 3,600,001
for infinity, agree.

~~~text
cc34bf4a4959262669928c055fba7b46596fa5831a54d5dd58972dfe96c191d9
0599d0dc94fc628ff3180776c395e1d37b0244e5b0be2393cafa0f49781ae830
~~~

The [order tests](gfn_discovery_keys_order.md#exact-controls)
checked 5,488 order and budget combinations. The [channel
tests](gfn_discovery_keys_audit.md#exact-finite-check) covered
both pivot directions and positive drift of the other seeds.
A 54-digit Decimal implementation with falling factorials
matched all twelve adjacent integer crossings. The audit
also describes an [open extension](gfn_discovery_keys_audit.md#open-route-for-cliques-spread-over-several-keys)
to the cliques, with no quantitative credit.

The final M4 inventory and price run took 5.53 CPU and 5.88
elapsed seconds, peak RSS 299,515,904 bytes. Two graph pilots,
one earlier inventory and a price replay add 9.92 CPU and
10.38 elapsed seconds, peak 339,345,408 bytes. Independent
inventory passes used 1.21 / 1.23 and 4.65 / 4.72 seconds,
peak 403,046,400 bytes. Decimal check .03 / .05. Order check
.04 / .06, channel and optional extension .20 / .24.
No GPU or cloud usage.

# How much can joint observations of the seed table save?

## Plan before comparing the lists · December 21, 2026

Start with the [one-visit model](gfn_discovery_rank_adaptive.md),
the identical archived 46-bit population, signs, exact-floor
law, high independent columns and hidden terminal outcomes.
Give the selector two new ways of seeing the table.

1. At each visit choose **any** group of at most h unused
   seeds, its membership and encoder based on past replies.
   Permit an arbitrary one-GiB answer on the joint sequences
   and arbitrary feedback as before. Use h=2, 3, 4, 5, 8,
   12 and 16. Size five can fit any of the 4,800 axis keys.
2. Choose a fixed public set of high-frequency seeds and
   disclose their **complete** raw sequences before queries.
   Give every remaining seed a turn, one GiB and access to
   the shared disclosure and transcript. Compare two through
   eight public seeds. The [star inventory](gfn_discovery_star.py)
   is being counted independently. An initial estimate at
   four / eight hubs is 2,433 / 33,382 potentially local
   rows after the 40-bit cut.

A group can report whether a row entirely in its view survives
some further band. Grant every such local hit at zero test
cost. In the first model even the identity of the local rows
is random. Kill a fixed-set inclusion event if any member
becomes local, and charge only the visits still needed to
compare that event. Test whether enforcing zero local hits
can be priced as a public extension of the list by its maximum
number of local rows. A counterexample should separate
adaptively chosen groups from a single partition fixed before
the messages. Check drift of the hub distribution on ordinary
wins and any effect of the no-local event on the control law.

For h=5 pilots charging each axis key to two contained primes
gave 4,960 local presentations using the largest two, 3,122
using the least-loaded pair and 2,744 with oriented capacities.
Seek a stronger integer certificate from redistributing
pair mass and bounding the sum of squared group sizes.
Use both physical axis digests. Compare against an attainable
partition and direct small partitions, including repeated
keys and singleton supports. Charge even nonsurvivors and
duplicate presentations in upper counts. Test whether .5%
at h=5, 1% at h=8 and 10% at h=16 can be excluded relative
to product order, and .5% and 3% at four and eight hubs.
Check both densities, the absolute half-odds crossing and
the neighboring integers with interval arithmetic. Retain
a failed gate. All conclusions are conditional. A computational
benefit requires an actual cheap way to see the relevant
columns and a full price with proof and independent replay.

Use only the existing arithmetic receipts, small counterexamples
and one low-priority offline thread. Request independent checks
of packing and probability arguments. No new prime labels,
large primality tests or device allocation.

## What the comparisons exclude

At five adaptively chosen seeds per visit, the test count can
fall at most **.416085% nominally and .402859% under stress**
at the working product order's modeled gross odds. At four
fully disclosed hubs with singleton visits the bounds are
**.465815% and .452028%**. All five prespecified exclusions
hold, even though exact screening of some rows is possible.
The [constructive screen](gfn_discovery_star.md#construction-and-test)
illustrates the cost of doing so.

Keep the [calibrated law](gfn_discovery_rank_overlap.md#result-for-the-working-order),
including 3,129,803 unresolved rows through 46 bits out of
3.6 million, the same five sampling assumptions on compatibility
and the archived supply and mass conditions. Use the actual
79-bit floors, prescribed signs, independent later columns up to
finite cutoffs and independent terminal coins. Apply the
[weighted inventory bounds](gfn_discovery_rank_messages.md#a-weighted-comparison-for-nearly-full-lists)
with \(L=1673666,\ U=1777756,\ \sigma=890\). Let
\(K=13\cdot2^{56}\). The laws of the true primes at this size
are unknown. No inference from these limits to an arithmetic
classifier using different information is justified.

## Charging groups by contained keys

On any transcript the groups partition the 304 seeds. Complete
an early stop with unused singleton visits. For group J write
\(a_J,b_J\) for numbers of left and right keys whose odd
supports lie entirely in J. Every product local to J has
such a presentation. Even counting duplicates and nonsurvivors
the number of local rows is bounded by
\[
 \sum_J a_J b_J\ \le\ \tfrac14\sum_J(a_J+b_J)^2 .
\]
For each key of support size at least two, divide a unit among
arbitrary directed pairs of distinct members. Let \(z_{pq}\)
be the total directed from p to q, \(s_p\) the number of keys
supported on p alone, and \(u_p\) equal \(s_p\) plus the
largest h−1 entries of its outgoing row, padded with zeroes.
An internal key's entire charge stays inside its group, hence
\(a_J+b_J\le\sum_{p\in J}u_p\).

Sort the nonnegative loads and pack consecutive h entries
into each block. The block sums majorize all allowed group
sums since any j groups contain at most jh entries, with
equal grand totals. Thus the sum of squared block sums divided
by four, rounded down, is a valid cap B on every path. A
symmetric split between the two largest primes wastes capacity
on popular pairs. Moving load within each support lets many
different directed pairs share a price.

The [integer checker](gfn_discovery_rank_pack.py) uses a
primal-dual search for small loads. For \(k=h-1\) minimize
\[
 \tfrac12\sum_p\left(s_p+k c_p+\sum_q(z_{pq}-c_p)_+\right)^2
\]
over key simplices and nonnegative thresholds c. Minimizing
in c takes exactly the largest k entries. For fixed c introduce
dual prices \(v_p\ge0,\ 0\le w_{pq}\le v_p\), maximizing
\(\sum_p[v_p(s_p+kc_p)-v_p^2/2]+\sum_{pq}w_{pq}(z_{pq}-c_p)\).
Project the primal shares back onto each simplex. The dual
step clips arc prices at their source price. Use 220 iterations
at widths 5, 8 and 16. Round each assignment **up** in units
of \(2^{-20}\). The integer verifier separately checks every
key's assigned mass and allowed pairs and computes the final
bound with integers. Any feasible assignment suffices.

| h | Raw presentations within frequency groups | Bound B |
|---:|---:|---:|
| 2 | 1 | 55 |
| 3 | 4 | 276 |
| 4 | 54 | 776 |
| 5 | 135 | 1,657 |
| 8 | 1,398 | 7,257 |
| 12 | 8,192 | 24,098 |
| 16 | 24,874 | 50,819 |

The middle column groups by decreasing key frequency with
smaller primes first in ties. On seven synthetic seeds the
checker tries all 826 partitions of maximum size two to
four. The respective maxima 4, 7, 10 fit caps 5, 7, 11.
An independent check using FLINT factorizations, the same
floating shares and separate integer aggregation recovered
all seven bounds. It checked 23,516 directed assignments
per solve and found 7,465, 7,054 and 6,398 excess rounding
units across 4,790 nonsingleton keys. For public hubs B
instead uses the [actual 40-bit coverage](gfn_discovery_star.md#actual-group-sizes)
before further filtering.

## A control that carries local successes

Fix the public screen, independent policy coins and the
all-miss execution. Let D denote the set of eligible local
rows, i.e. those covered within one group or within the hubs
and at most one other seed. Give away all local discoveries.
Keep up to t distinct nonlocal rows T, padding to
\(\min(t,N-|D|)\). This grant only enlarges the hit event.
Let G mean there are no local wins. Add one bit to each group
answer to record any local win and the analogous flag for
hub-only rows. These extra flags are for the comparison.
The original decoder can ignore them.

Compare the probability of G and a hit in T to that with
all T outcomes supplied by an independent table. For an
r-set S the inclusion event is \(A_S=G\cap\{S\subseteq T\}\).
Write \(H_S\) for the simultaneous success of S. Under both
laws, stop evaluation of \(A_S\) at false **before** processing
any group covering the entire support of a still untouched
member of S. In the hub case omit S with any local member,
as D is fixed. This permits even the flags of local rows
to be charged as one extra message bit. In detail, condition
on terminal coins outside S, which are independent of \(H_S\).
Up to the stopping decision no added flag uses a coin in S.
Whenever the event remains possible, all constraints met at
that visit have a still unvisited coordinate outside the group.

For a realized sequence of groups without hubs, let \(m_j\)
denote the ordinary miss probability of all rows local to
group j at that visit. Its inputs are fresh given the prefix.
Run a new process with each transition conditioned on no
local win there. Integration of any function against the
original law restricted to G equals expectation in this
normalized process weighted by \(\prod_j m_j\), by the
conditional probability formula at each step. Each normalizer
is positive by \(Bu<1\) with u the upper marginal. On
**each normalized path**, \(\prod_j m_j\) is exactly the
ordinary probability of missing the realized D on a fresh
table, since local rows from distinct groups use disjoint
seeds and independent coins. Thus \(P(G)\ge1-Bu\).
For fixed hubs and singleton visits D is fixed, so the same
conclusion and representation use the one normalizer \(P(G)\)
directly, without splitting its dependent flags.

The independent control now misses with the average product
of the ordinary D-miss probability and an independent T-miss
probability. The [public comparison](gfn_discovery_rank_overlap.md#cancelling-the-shared-candidates)
applies on each path to the union of at most t+B distinct
eligible positions. Its \(10^{-8}\) dependence allowance
still suffices. Each subset moment splits into the two
independent tables, whose individual log errors add to at
most the original per-row allowance times the full subset
size. The public inventory has its original distribution
because the normalized process has mass one at each public
history. This allows direct substitution of t+B in both
public witnesses. Averaging over the original unconditioned
partitions instead would give the wrong answer.

For example take independent uniform \(x,y,z,w\bmod 3\).
Let A, B, C, D indicate nonzero sums x+y, z+w, x+z, x+w.
Read x and y, then read z and w together only if A misses
and x is nonzero. The joint branch occurs with probability
2/9, but after normalizing the first local miss it has
probability 2/3. Naive averaging of local miss products
gives 23/81. The normalized result is 15/81, matching
enumeration. Taking the first winning nonlocal in B,C,D
order, falling back to the first available, gives 1/81
all misses versus 5/81 with independent nonlocal flags.
The event G and B selected has prior 7/81, increasing to
1/9 conditional on B winning. This example uses full small
residue replies.

## Comparing selected sets

For an ordinary S the [first-contact argument](gfn_discovery_rank_adaptive.md#removing-conditions-in-the-order-of-observation)
still works after treating the group's complete table as X.
At a column k the excluded probability with this group fixed
is at most g/k, for g the gcd of untouched positive coefficients.
The reverse drift has a coefficient at most ten from X.
After a path stops at false the remaining divergence charges
are zero. The comparison is on this stopped transcript.
Conditioning on the common prefix before a charge keeps
unvisited inputs independent in the ordinary law.

If hubs are present, first compare the hub marginal under
\(H_S\) with the ordinary hub law, keeping the other inputs
conditioned on all of S given those hubs. Every such row still
has an outsider, so at a fixed hub value the surviving
fraction of the other coordinates lies in \([1-10r/k,1]\).
The [variance estimate](gfn_discovery_channels_audit.md#one-column)
sums to at most \(25r^2/(K-10r-1)\) nats in marginal
divergence. Pay Pinsker separately, then use the preceding
group comparison at every fixed hub value with all rows
retained. This step does not require conditional primitivity.

For any first contact of i,
\(g_i\le\max_j v_{ij}\le2+\sum_j(v_{ij}-2)_+\).
Convolving exponent counts on the two 2,400-key axes separately
for each prime, including zero counts, gives multiplicity counts
2 through 10 of 2,187,963, 449,558, 110,168, 29,028, 5,928,
1,178, 241, 37 and 6. Total excess over two is 788,333,
including even unavailable or repeated products. This avoids
pricing every first contact at ten.

Use the [adaptive moment formula](gfn_discovery_rank_adaptive.md#averaging-and-prices)
with these changes. With \(b=2^{33}+1\) bits use
\[
 Y_r=r\left[\frac{b\log 2}{K-10r}
 (2rX_r+788333e^{H_+/2}X_{r-1})+
 \frac{50r^2 X_r}{K-10r-1}\right].
\]
Keep the old upper endpoint for selected mass and replace
the lower endpoint by
\[
 (1-Bu)\left(1-\sigma^2/(L-1500000)^2\right)
 \binom{1500000-B}{r}.
\]
When \(N\ge1500000\) and \(1500000\le t+B\le Q\), at least
that many individual positions can be padded in T on G.
For hubs only, add \(X_r r\sqrt{12.5/(K-10r-1)}\) inside
the scale \(I_r\eta^r\) after minimizing the two moment
bounds. Keep the odd 13-term comparison and control remainder.
All adjacent crossings below lie in this tier and smaller
budgets are covered by padding.

## Necessary primary counts

Each pair gives nominal and .99 density results. Half means
50% gross mathematical discovery. Match compares to product
order at 1,562,424 and 1,578,221 primaries. The last column
rounds the maximum permitted count cut upward.

| Observations | First half left open | First match left open | Possible cut |
|---|---:|---:|---:|
| Group 2 | 1,527,324 / 1,542,774 | 1,557,526 / 1,573,467 | .313488% / .301226% |
| Group 3 | 1,527,103 / 1,542,553 | 1,557,305 / 1,573,246 | .327632% / .315229% |
| Group 4 | 1,526,602 / 1,542,052 | 1,556,804 / 1,572,745 | .359698% / .346974% |
| Group 5 | 1,525,720 / 1,541,170 | 1,555,923 / 1,571,863 | .416085% / .402859% |
| Group 8 | 1,520,115 / 1,535,565 | 1,550,317 / 1,566,258 | .774886% / .758006% |
| Group 12 | 1,503,260 / 1,518,710 | 1,533,460 / 1,549,401 | 1.853787% / 1.826107% |
| Group 16 | 1,476,520 / 1,491,971 | 1,506,717 / 1,522,659 | 3.565422% / 3.520547% |
| Hubs 2 | 1,527,230 / 1,542,680 | 1,557,432 / 1,573,373 | .319504% / .307182% |
| Hubs 3 | 1,526,842 / 1,542,292 | 1,557,045 / 1,572,986 | .344273% / .331703% |
| Hubs 4 | 1,524,944 / 1,540,394 | 1,555,146 / 1,571,087 | .465815% / .452028% |
| Hubs 5 | 1,521,406 / 1,536,856 | 1,551,608 / 1,567,549 | .692258% / .676205% |
| Hubs 6 | 1,514,420 / 1,529,870 | 1,544,621 / 1,560,562 | 1.139448% / 1.118919% |
| Hubs 7 | 1,505,851 / 1,521,301 | 1,536,051 / 1,551,992 | 1.687955% / 1.661935% |
| Hubs 8 | 1,493,969 / 1,509,419 | 1,524,168 / 1,540,109 | 2.448504% / 2.414871% |

## Reproduction and scope

Run [the comparison](gfn_discovery_rank_groups.py) with
the [offline one-thread prefix](gfn_direct_sass.md#reproduction).
Regenerate the hub caps separately using the
[star driver](gfn_discovery_star.py). A 68-digit Decimal
calculation used direct logarithmic and affine inversions
and matched all 56 interval crossings, including adjacent
integers. Parent pilots, packing and prices used 6.07 M4
CPU / 6.54 summed elapsed seconds, peak 78,430,208 bytes.
The independent checks of all preliminary steps and prices
used 1.99 / 2.11 seconds, peak 78,512,128 bytes.

These grants say little about overlapping queries with multiple
visits or several hubs and adaptive groups together. No
model training, candidate exclusion, accelerator use, time
credit or discovery. Keep the [full comparison](gfn_wave_grant_limit.md#result)
including preparation, discarded inputs, transport, retries,
proof, independent replay and audit at 112,535.807783 /
113,653.136004 T4-years. Check whether the actual number of
live candidates per axis can force a higher price for the
constructive extension, including adaptive choices of depth.

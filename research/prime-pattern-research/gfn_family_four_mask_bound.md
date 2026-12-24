# Four-bit signatures for the fourth-power screen

## Protocol before the finite calculation · December 24, 2026

Use the [three-mark comparison](gfn_family_four_filter.md) as
the control. Keep 2,675 independent uniform tags per side,
1,024 buckets, a single 32-bit bitmap word per bucket and the
same membership test on rounded tags. Price full linked reads
and the sum of per-pass maxima for 32 independent probes.
Derive the shared-table interpretation of the approximation.
No candidate labels, withheld tags, GPU or cloud computation.

Compare four independent bytes at an edge by requiring only
the bits common to the two endpoint signatures, by testing
either complete signature and by dropping the lowest byte
with a bypass at a carry out of that byte. For the first two,
require the correct separate signatures on a bucket crossing.
Demand at least 10% lower modeled maxima than the three-mark
control before pursuing a new four-byte design.

An interior pilot with no edges gives 2.22407 maximum reads
for four bytes and 1.94750 for uniform four-subsets of 32.
Test a single shared bank of 64 four-bit masks, each read
with 32 rotations. Choose the bank deterministically by
balancing shared bit pairs and then triples over rotations,
breaking ties by mask value. Compare ordinary edge bypass,
the extra rotated test inside an orbit, and a 32-mask prefix.
Require 5% fewer modeled maxima than even the two-signature
four-byte comparator for the 64-mask construction. Check
coverage of every prefix, both sides of wrap and the exact
rounding convention. Reject a lost admissible tag. Check
joint probabilities independently at small occupancies.
The estimates are work counts. Wider gates require a paired
timing comparison including setup before any time credit.

### Follow-up before modeling a second mark at insertion

The 64-mask design with adjacent tests gave 1.995384 maximum
reads. Bypassing every edge gave 2.269856. Test a third rule
that adds the adjacent rotation at insertion, leaving one
subset test on every query. Use the same 32- and 64-mask
banks. Continue to bypass across classes and buckets. Allow
the next mark on the last cell of a class even though that
mark has no purpose. Check the conditional model exactly for
two stored keys by separating the four possible insertion
types. Require a maximum below the four-byte two-mask
control, less than 3% above the adjacent two-test design,
and no loss of any possible hit.

## Exact endpoint rules

Let \(B=2^{22}\) be the width of one bucket, \(e=12/B\)
and \(D\sim\operatorname{Binomial}(2675,1/1024)\). The
[linked test](gfn_family_four_wave.cuh) uses the inclusive
cyclic interval from \(r-12\) through r. The stored tag v
rounds down to a multiple of four, which preserves every
cell used here. Cells are wider than 12, so the interval
meets at most two. A mark in every region common to the
endpoint signatures is necessary for a hit. A stronger
test requires one full endpoint signature. At a bucket
crossing query each list with its corresponding endpoint.

With four bytes indexed by bits 10–12, 13–15, 16–18 and
19–21, condition on \(D=d\). Write \(p=1-(7/8)^d\) and
\(u=1-2(7/8)^d+(6/8)^d\). The probability of covering
one particular mark in a byte is p, and that of covering
two different marks in that byte is u. Distinct bytes are
independent. For a boundary changing j digits, the common
mask succeeds with probability \(p^{4-j}\). The either
test succeeds with probability \(2p^4-p^{4-j}u^j\).
There are \(7\cdot8^{4-j}\) such boundaries internal to a
bucket, each of mass e. The remaining first-list probability
is \((1-4095e)p^4\) and the extra list contributes \(ep^4\).
For one carry, drop only the lowest mark when it alone
changes, and bypass the filter if higher digits change.

## Rotating four-subsets

The [generator](gfn_family_four_mask_bound.py) selects 64
distinct four-subsets of 32 bits up to rotation. Each must
have 32 distinct rotations. Greedily minimize the increase
in the sum of squared pair multiplicities over all rotations,
then the corresponding triple sum, then the smallest unsigned
representative. Pairs at distance 16 have half the orbit
size so their weight doubles. The 2,048 resulting masks place
every bit in exactly 256 masks, every pair in 24 or 25 masks
and every triple in at most three. The 32-seed arm takes
the first half of the same list.

At K seeds split each bucket into K classes, each containing
32 cells of width \(L=B/(32K)\). Rotate the class seed left
by the five-bit cell index. With K = 64 this uses bits 16–21
for the seed and 11–15 for its rotation. A bank of 64 words
uses 256 bytes, giving 32,644 nominal shared bytes with
the old table. It adds a seed access and rotation per tag.
Bank placement, contention, synchronization, occupancy and
load costs require measurements.

* In the neighboring rule insert the current signature.
  Accept a list if its bitmap covers the query signature.
  For \(r\bmod L<12\), also accept coverage of that signature
  rotated right by one. At \(r\bmod(32L)<12\) bypass both
  applicable list checks.
* In the insertion rule form the same signature m. If
  \(v\bmod L\ge L-12\), also set its left rotation by one
  in the same atomic OR. Query only the current mask, with
  the same bypass across classes. A hit from the preceding
  cell must have been stored in its last twelve positions.
  This includes the lower endpoint exactly. The extra mark
  at the end of a class is harmless. Both rules preserve
  one bitmap read per visited bucket.

The boundary check covered 44,032 and 88,064 rounded
tag/query pairs at the 32- and 64-seed settings. Ignoring
edges lost 15,360 and 30,720 of them. It checked raw offsets
zero and three from each rounded multiple. The two interior
offsets cannot change its cell, insertion threshold or bucket.

For a target set S let \(A(T)\) count stored tags whose marks
avoid T out of M equally likely possibilities. Then
\[
 \Pr(S\text{ covered}\mid d)=
 \sum_{T\subseteq S}(-1)^{|T|}(A(T)/M)^d .
\]
For ordinary insertion take \(M=32K\). For expanded insertion
set \(M=B\), weighting each ordinary signature by \(L-12\) and
each expanded one by 12. A separate count by ordered pairs
of intersections with S agreed for d = 2. Rotational invariance
reduces each class to one target. For the neighboring test
subtract the joint probability of covering the union of the
two signatures from twice the single probability. Its
internal edge mass is \(31Ke\). Both versions bypass on mass
\(Ke\) and visit an additional list on mass e.

## Results and shared-table bounds

| Rule | Reads per query | Independent maximum sum | Shared lower bound |
| --- | ---: | ---: | ---: |
| Three marks, current bypass | .10895631 | 2.626616 | 2.573841 |
| Four bytes, full bypass | .11550329 | 2.734124 | 2.678178 |
| Four bytes, one carry | .09055402 | 2.313283 | 2.269421 |
| Four bytes, common | .08743774 | 2.254751 | 2.212399 |
| Four bytes, either | .08647027 | 2.235872 | 2.193988 |
| 32 seeds, full bypass | .08310461 | 2.160767 | 2.120513 |
| 32 seeds, neighboring | .07610381 | 2.021391 | 1.984529 |
| 32 seeds, insertion | .07668374 | 2.033827 | 1.996683 |
| 64 seeds, full bypass | .08884558 | 2.269856 | 2.226821 |
| 64 seeds, neighboring | .07482434 | 1.995384 | 1.959141 |
| 64 seeds, insertion | .07599797 | 2.020694 | 1.983883 |

For a list pass and threshold j, let x be a lane's chance
of reading at least j links conditional on the shared table.
The exact conditional probability that a warp reaches j is
\(F(x)=1-(1-x)^{32}\) under independent uniform queries.
Average first over tables. Concavity and
\(-992\le F''\le0\) place the result between
\(F(Ex)-496\operatorname{Var}(x)\) and \(F(Ex)\).

Write x as the average of 1,024 fractions in [0,1], one per
list, measuring the share of offsets accepted at this pass
when its size is at least j. For the second pass include the
probability of crossing to that list. Distinct fractions
have nonpositive covariance. Conditional on bucket sizes
their contents are independent. Each expected fraction is
nondecreasing in its own size since extra insertions preserve
all marks. Given one size, another has a binomial law with
that many fewer trials and fixed probability \(1/1023\).
Its conditional expected fraction is thus nonincreasing in
the first size. This proves the covariance sign. Hence
\(\operatorname{Var}(x)\le Ex/1024\).

Sum over j and both passes. The independent maximum sum is
an upper bound for a shared table. Its possible excess is
at most \(496/1024\) times the expected link count. Thus
the 64-seed neighboring version cuts expected maxima by
at least 22.4% against three marks and 9.0% against either
four-byte signature under this shared uniform model. Its
independent estimate saves 24.03% (1.31635×). The 64-seed
insertion rule saves 23.07% (1.29986×) on that estimate and
is only 1.27% above the neighboring rule. Bypassing on every
64-seed cell edge loses to the four-byte either comparator.

All occupancy probabilities use integers and rational
arithmetic through d = 40. Round each unconditional accepted
mass down in units of \(2^{-80}\) before computing the tail
sums. The maximum error from rounding is bounded by
\(32\cdot40\cdot41/2^{80}<10^{-19}\) since \(F'\le32\).
The omitted tails cost at most
\(64\cdot2675\binom{2675}{41}/1024^{41}<10^{-21}\).
The decimal table rounds to the displayed precision. All
gates use rational comparisons including a \(10^{-17}\)
allowance.

## Reproduction and decision

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_family_four_mask_bound.py`.
The final M4 run used .33 CPU / .34 elapsed seconds and
19,677,184 peak resident bytes. The pilot, insertion and
integer-bound runs together used .87 CPU / .98 elapsed
seconds. No GPU, cloud or holdout data. The same exact
confirmations and proof costs apply on an identical list.
Credit zero elapsed savings against the [conditional search
budget](gfn_family_intervals.md#recount-of-the-existing-schedule)
of 93,490.705158 T4-years. A paired replay on actual tags
should check grouped maxima, bitmap costs, bank conflicts
and identical output before considering device timing.

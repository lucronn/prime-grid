# Four screening masks from one 32-bit immediate

## Protocol before selecting the bases · December 24, 2026

Replace the [rotating mask bank](gfn_family_four_mask_bound.md)
by four full affine orbits modulo 32. Let \(1\le a<b\le15\)
and take \(\{0,1,2a,2b\}\). Choose four inequivalent sets
and pack their four pairs of nibbles in an unsigned word.
Apply an odd slope from the low four class bits, using the
two high bits to select a byte. Rotate by tag bits 11–15.
Use the same 2,048-wide cell, insertion-side adjacent mark,
and complete bypass within the first twelve values of each
65,536-value class. No extra memory read or atomic update.

Choose the lexicographically first representative in each
affine class and minimize the sum of squared pair occurrence
counts across all 2,048 masks, then the analogous sum for
triples, then the ordered base list. Verify both objectives
directly and show the minimum for pairs within this family.
Require 2,048 unique masks, exact boundary coverage, and
independent two-key verification of the inclusion-exclusion
calculation. Price both insertion and neighboring variants
but keep insertion as the primary rule. Use the existing
integer uncertainty bounds. Stop if the primary rule fails
to save 20% of modeled full-warp link maxima against three
marks or exceeds the 64-seed insertion bound by over 4%.

If either this or the independent [progression formula](gfn_family_four_mask_formula_bound.md)
passes its own model gate, test passing formulas on the
third and then, conditional on a pass, third-last passing
positions in each of the same 64 synthetic windows. Check
disjointness from the four prior positions and between new
positions. Keep multiplier 20, increasing insertion order,
and the separate circular oracle. Require in both halves
of each sample at least 10% fewer total issued reads and
5% fewer bank services versus corrected A′ and fewer exact
tag comparisons. Include a direct four-byte common-mask
control. Require a positive pooled margin over that simpler
rule on both counts in each sample. Report scalar overhead
separately, validate every matching pair and include
adversarial wraps and duplicates. No device time or real
candidate outcomes. Use one low-priority M4 thread.

## Protocol for the generated implementation after the tag replay

Both direct expressions passed the two sample gates. The
affine rule used 18,221 and 18,375 reads versus 18,324
and 18,732 for the progression. The latter saves two
variable products per signature. Use the affine rule as
the main host candidate by the predeclared memory prices.
Compare static sm_75 instruction sites at width 320 for
the timed three-bit filter, the affine rule and the
progression rule in one compilation. Count the difference
in integer products, atomics, barriers, loads, stores,
shuffles, total sites and explicit local memory. Require
equal memory operations and launch constraints and report
the scalar penalty. Keep each additional scalar operation
separate from any read credit.

For the affine candidate require the complete archived
27,080,216-byte replay, all released 33–40-bit positions
and the synthetic checks, damaged chain, overflow and
planted confirmation. Require the ordinary 256-, 320-
and 384-thread static checks with 32,388 shared bytes,
ten barriers and no explicit local array. Reuse the
existing host oracle and UBSan. No target searches or
device timing. Reject a time claim without a paired
sustained measurement.

## A four-orbit construction

Let \(G\) consist of the 512 maps \(x\mapsto sx+t\bmod32\)
with odd s. Every selected base has three even points and
one odd point, 1. A stabilizer must fix the unique minority
point, so its translation is determined by its slope. Its
action on the other three points is free since their differences
from 1 are units. Its order divides both three and sixteen.
It is therefore trivial. Each orbit has 512 masks. Normalizing
a chosen majority point to 0 and the minority point to 1
gives exactly three representatives per orbit. This partitions
the 105 starting pairs into 35 classes.

Pairs of points are equivalent exactly when their differences
have the same 2-adic valuation j. There are \(256/2^j\)
unordered pairs of valuation j for \(j=0,\ldots,4\). If
\(n_j\) such pairs occur across the four bases, each pair of
that type occurs \(2^{j+1}n_j\) times across their orbits.
The sum of squared multiplicities is therefore
\(1024\sum 2^j n_j^2\). Always \(n_0=12\), with 12 pairs
left to distribute. For \((n_1,n_2,n_3,n_4)=(6,3,2,1)\)
the marginal costs of the last units are 22, 20, 24 and 16.
The next units would cost 26, 28, 40 and 48. Since these
marginal costs increase in each coordinate, the distribution
minimizes the sum even before requiring realizable bases.

For any subset orbit with stabilizer size h and m occurrences
in the four bases, the orbit has \(512/h\) elements with
multiplicity mh. Its contribution to the squared sum is
\(512hm^2\). The [enumeration](gfn_family_four_affine.py)
checked all 52,360 choices. The best pair and triple scores
divided by 512 were 600 and 37, with 84 ties. The first is

\[
  (a,b)=(1,3),(2,4),(3,8),(4,5).
\]

Direct expansion confirmed 2,048 distinct masks. Of the 496
pairs, 448 occurred 24 times and 48 occurred 32 times.
Of 4,960 triples, 416 were absent and 1,536, 2,816, 128
and 64 occurred one, two, four and eight times respectively.

The packed word is `0x54834231`. With class
\(c=(v\gg16)\bmod64\), shift the word right by
\(8\lfloor c/16\rfloor\) and call the result d. Use
\(s=1+2(c\bmod16)\). Set bits at \(0,s,2sd\) and
\(2s\lfloor d/16\rfloor\), all indices modulo 32. Higher
nibbles vanish under doubling and reduction. Rotate the word
left by \((v\gg11)\bmod32\). When \(v\bmod2048\ge2036\)
also insert its next rotation into the same bitmap OR.
Require the query's mask unless \(r\bmod65536<12\).

A rounded hit in the previous cell of the same class
necessarily came from the last 12 raw values of that cell.
A hit across classes lies in the bypass. The multiple-of-four
rounding respects both thresholds. This covers wrap and both
bucket passes. All 88,064 edge examples passed. Omitting
the edge rule lost 30,720. Direct two-key calculations agreed
with inclusion–exclusion for each seed.

## Work predictions and paired tag replay

The independent uniform model gives .0769465120 linked reads
per probe and 2.040492012 summed maxima per full warp, **22.31%**
below the original three-mark maximum of 2.626616398.
The [shared-table bound](gfn_family_four_mask_bound.md#results-and-shared-table-bounds)
still guarantees 20.72% under that uniform model. The banked
insertion model gives 2.020694. The direct affine formula
costs .98% more by this count. The neighboring variant gives 2.015221121
with a second subset test at edges. The [independent progression
formula](gfn_family_four_mask_formula_bound.md) gives 2.068265770
for insertion. Both direct insertion rules cleared the gate.

The [paired replay](gfn_family_four_affine_replay.py) checked all
six positions in each of the 64 windows for disjointness.
All 384 positions were distinct. It matched direct masks against
the orbit table for every sampled tag and every class and
rotation on both sides of the thresholds. The constructed
control recovered 2,679 index pairs including duplicate tags,
class and bucket crossings and wrap. The third and third-last
samples each contained one exact pair in 171,200 queries.
Every arm agreed with the sorted circular oracle. Raw tags
and counts have the following SHA-256 digests in sample order.

~~~text
c4a5527a0c9bec496b7eb9cc6e3875bbd008243d4f17906f5157b1b8dcfca63b
f53853b631bbe611fcd3b1deb7b729ac3f27194d07dfd0ce3b0ca604a6c0ce27
~~~

| Positions | Rule | Issued reads | Bank services | Tag comparisons | Saved reads | Saved bank services |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Third | A′ | 21,782 | 34,968 | 17,520 | 0 | 0 |
| Third | Common bytes | 19,735 | 32,871 | 15,094 | 9.40% | 6.00% |
| Third | Affine | 18,221 | 31,310 | 12,998 | 16.35% | 10.46% |
| Third | Progression | 18,324 | 31,410 | 13,053 | 15.88% | 10.18% |
| Third-last | A′ | 21,553 | 34,773 | 17,553 | 0 | 0 |
| Third-last | Common bytes | 19,311 | 32,486 | 14,636 | 10.40% | 6.58% |
| Third-last | Affine | 18,375 | 31,501 | 13,296 | 14.75% | 9.41% |
| Third-last | Progression | 18,732 | 31,863 | 13,600 | 13.09% | 8.37% |

The [bank price](gfn_family_four_cascade.md#results-on-the-two-new-positions)
counts distinct ordinary addresses in the busiest bank for
each issued warp read. For the affine rule the four half-sample
read savings were 15.77%, 16.92%, 15.23% and 14.26%. Bank
savings were 10.11%, 10.82%, 9.78% and 9.04%. The progression
rule's minimum savings were 12.92% and 8.18%. Both reduced
comparisons in every half and beat common bytes on both pooled
metrics in each sample. On third-last positions affine gives
1.173× by reads and progression 1.151×. The two formulas
differ by only 357 reads across 5,376 groups there.

## Generated join and limits

The [offline compiler and replay](gfn_family_four_affine_host.py)
compared both formulas to the timed three-bit implementation
using LLVM 22 for sm_75. Width 320 gave 2,464 static PTX
sites in the earlier join, 2,495 for affine and 2,479 for
progression. Integer product counts were 543, 547 and 543.
All three had six atomic sites, 90 loads, 50 stores, ten
barriers, zero shuffles and no explicit local array. The
affine join passed at widths 256, 320 and 384 with 32,388
shared bytes and a two-block launch bound. These counts
include both branch bodies and count emitted loop bodies
once. They cannot establish an issued instruction rate or
actual occupancy. In particular, the affine formula's 16
extra sites, including four products, could offset its
memory advantage over the progression rule.

The UBSan serial build of the affine join reproduced **all
27,080,216 archived bytes**. At 4,858 released positions above
32 through 40 bits it returned 1,505,438 physical hits from
1,505,545 checks. The 41 synthetic windows gave 8,716 hits
from 8,985 checks. The damaged link, zero capacity, altered
keys, altered inverse scale and the planted and changed 85-bit
confirmations passed. The complete digest was
`4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd`.

At fixed depth this changes neither the 4,093,353 released
40-bit survivors nor the number of full tests, verification
charges or proof steps. Savings in search time remain
unmeasured. Keep 93,490.705158 conditional T4-years for the
[existing search](gfn_family_intervals.md#recount-of-the-existing-schedule).
The lower arithmetic count makes the progression formula a
necessary comparator for any future trial. Before spending
GPU time, compare both direct rules with A′ in the complete
host join, charging every generated instruction and checking
identical confirmations. The short-screen service fraction
limits the impact on total cost, even with a faster lookup.

## Reproduction and costs

Use the [offline libraries](gfn_family_four_inline.md#scope-and-reproduction)
for the last two commands, with the same numerical thread
limits, LLVM 22 and the released graph inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_family_four_affine.py
rtk proxy /usr/bin/time -l nice -n 19 python -B -u gfn_family_four_affine_replay.py
rtk proxy /usr/bin/time -l nice -n 19 python -B -u gfn_family_four_affine_host.py
~~~

One low-priority M4 thread. Affine enumeration .33 CPU /
.34 wall seconds, peak 19,988,480 bytes. Progression search
.22 / .24 seconds, peak 20,922,368. The new paired replay
used 2.26 / 2.65 seconds, peak 120,127,488. The first static
comparison stopped after 2.11 / 2.65 seconds because a name
match also selected the type namespace. Restricting it to the
kernel namespace fixed the comparison. The complete run used
7.85 / 8.43 seconds, peak 169,263,104 including compilation.
No GPU, cloud allocation, ranking or target primality tests.

## Protocol before the serial timing control

Compare A′, affine and progression in one optimized M4 host
executable using the original graph. Use the next 16 consecutive
synthetic Euler passes after the first three in each 8,192-position
window and check separation from the last three. Select no
positions by tags or timing. Use one unscored warmup group,
then each permutation of the three arms in turn followed by
its reverse on the same 16 positions. Aggregate by distinct
window. Keep full graph generation per position, table updates,
all extra arithmetic and exact confirmations inside each timed
region. The shared candidate setup, plan reads, gate and sorting
are outside. Compare every output to A′.

Require 1% lower pooled wall and CPU time, positive savings in
both halves and at least 48 paired wall wins out of 64 for a
host lead. The timed metric is serial join cost on this Mac.
GPU warp stalls require their own comparison. In the same run,
apply the complete standard UBSan replay to the progression
variant so both formulas have the same full archive check.

## Serial timing result

The [serial control](gfn_family_four_affine_time.py) checked
1,024 new synthetic positions across the 64 windows. All arms
agreed on 26 rounded checks and zero confirmed hits. The
second UBSan replay reproduced the same complete digest for
the progression formula, including all 1,505,438 physical hits.

| Method | Pooled CPU s | Pooled wall s | Wall wins vs A′ | Wall change | Wall speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| A′ | .120820 | .120939 | — | — | 1× |
| Affine | .128238 | .128391 | 3 / 64 | +6.161% | .94196× |
| Progression | .122904 | .123028 | 9 / 64 | +1.727% | .98302× |

Affine took 6.17% and 6.15% longer in the two halves.
Progression took 1.65% and 1.81% longer. Both miss the serial
gate. Each subtotal includes the two mirrored visits per
window. These are short, paired measurements on one M4
process, whose serial walk has no warp divergence. Static
instruction counts, serial timings and GPU memory proxies
measure different effects. Retire both as serial accelerations.
The [prior screen limit](gfn_family_four_seed_floor.md#campaign-limits-across-all-49-depths)
puts even completely free late work and setup at under 2%
savings for the two specific menus in that pricing model.
Prioritize work on the repeated primality arithmetic.

Run the following with the same offline environment. The
whole invocation including compilation and full replay took
6.30 CPU / 7.09 elapsed seconds on one low-priority M4 thread,
peak 169,656,320 bytes. No cloud or GPU work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python -B -u gfn_family_four_affine_time.py
~~~

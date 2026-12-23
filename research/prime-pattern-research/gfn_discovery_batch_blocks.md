# Can the actual powers reuse enough cached transitions?

## Protocol before drawing · December 21, 2026

The [cache tradeoff](gfn_discovery_batch_pauses.md#counting-admissions-into-a-persistent-cache)
left the weight D of repeated uses unmeasured. The
prime-researcher observed that every prime divisor of
\(N=(16xy)^{2^{23}}+1\) is one modulo \(2^{24}\)
and the Jacobi symbol of three is negative. Therefore
a repeated power on one lane requires its exponent
prefix to match in at least the last 24 bits. Apply this
only to transitions inside the physical odd exponent
\(H=d^L/W\). A repeated directed use must append the
same bit, so its **25-bit** word also repeats.

* Use the frozen 3,600,000 distinct primitive products
  through the [40-bit screen](gfn_shift_four.md#supply-beyond-40-bits)
  and fixed omission rule. Cross each with 1,855 disjoint
  blocks of 131,072 updates, counted from the low end of H.
  This fits on every lane with 24 preceding bits available.
  Treat the row and the block jointly as one population
  element. Make **14** fresh independent draws with replacement
  from this population. Draw raw integers in
  [0,2400² × 1855) from SystemRandom, splitting off the
  block by remainder. Save 64 raw draws before reading any
  exponents. Accept the first 14 with a minimum-x presentation,
  the endpoint, primitivity and all 4,882 sieve checks.
  Stop the gate on the first miss. Preserve all draws.
* For each block count M eight-update starts entirely
  inside it whose first three bits differ somewhere.
  Count U distinct 25-bit words ending at the updates.
  Require **M − 8(131072 − U + 398) ≥ 90,000**
  on every draw. The 398 allowance is twice the 199
  available source residencies at the block's entrance.
  Use the most permissive earlier cache model, with
  arbitrary pauses and variable in-place batch sizes.
  Test the duplicate bound with small synthetic histories
  and a failure case omitting the boundary allowance.
* If all pass, use a one-sided .05 test of the number
  of passing row-blocks. Remove every block outside each
  campaign quota adversarially. Derive a simultaneous
  lower bound on retained marks and admission counts for
  C=1 through 199 live slots. Predict at least one T4-year
  with 199 slots at the borrowed admission rate and with
  32 slots at one full external write per admission at
  320 GB/s. Fourteen is the smallest sample size giving
  the latter gate at this threshold. Quote the break-even
  prices and the largest supported slot counts. Retain
  all failures. Actual rates, streaming and implicit state
  representations need their own measurements.
* Use exact integer exponents, verifying division and
  two small residues. Check counts with two algorithms,
  including an independent slice on a subset if available.
  One low-priority M4 thread, one exponent at a time.
  Store compact receipts for inexpensive replay. No
  target modular power, new prime labels, GPU or cloud.

### Secondary gates after selecting rows, before the main block run

The raw draws and retained input keys are fixed. Extend
the test to arbitrary signed recodings of the same exact
integer exponent, one doubling and a digit of magnitude
at most K per update, for K=1 and K=2. Test the original
gate first. For signed digits, the exponent at a cut
differs from the ordinary prefix by an integer between
1−K and K. A repeated directed use therefore requires
the ordinary 25-bit words to be at cyclic distance at
most 2K−1. Count every word with **any** earlier word
in that distance as a possible repeat. Subtract eight
times this count and eight times \((2K+1)199\) from M.
Require at least 85,000 and 74,000 retained marks
respectively. Check the intersection of all gates with
the same exact .05 test. Retain the original test in
its own right if the broader claim fails. Derive new
cache coefficients for both alphabets and require more
than one year at the borrowed price for each before
retiring the corresponding priced model. Preserve any
miss. Check by direct finite signed enumeration, including
negative powers and wraparound. No additional draws.

### Inverting the time budget after the block replay

The three sample gates passed. Use the same population
bound to compute the maximum number of paths that a single
T4-year can finish in this model. Allow arbitrary subsets,
stopping on success and adaptive binary replies, and price
a completed test only through required cache admissions.
Give all supporting work away. Use both constant conditional
marginals and the [separate-summary model](gfn_discovery_channels.md#conditional-prices-and-limits)
with the largest earlier allowance, one GiB per seed.
Require the conditional chance of even one gross success
below one half for both densities and all three recodings
at the borrowed price. Verify integer thresholds on each
side. If the arithmetic allows one half in any case,
preserve the result and state the missing assumptions.
These are model comparisons after observing the sample.

## Sample and observation

For each \(B=16xy=2^s d\) use the [fixed first admissible
powers and side omissions](gfn_axis_separation.md#scope-and-maximum-prefixes),
\(L=2^{23}\), \(H=d^L/W\). Here \(s\le10\),
\(B>2^{39}\) and \(W<2^{369}\), hence \(H>2^{29L-369}\).
This leaves room for all 1,855 blocks, 24 preceding bits
and the leading one. Block j is the low 131,096 bits of
\(\lfloor H/2^{131072j}\rfloor\), with the high 24
providing context. Process the bits high to low. The
low-end block starts at the least significant end for
indexing only. It has the same execution direction.

The [driver](gfn_discovery_batch_blocks.py) stores RAW and
RECEIPTS. The raw draw was made once, before testing keys.

~~~python
from random import SystemRandom
source = SystemRandom()
print([source.randrange(2400*2400*1855) for _ in range(64)])
~~~

The row index is the quotient by 1,855, then divided
by 2,400 for the zero-based sorted x and y indices.
Reject nonminimal x for a product, products above
56,032,534,376, nonprimitive odd parts, and strikes
at any progression prime below \(2^{40}\). The 14th
acceptance came at draw 24. Taking the unique representative
for each product, the accepted draws are independent and
uniform on the product of 3.6 million rows and 1,855
blocks, conditional on the raw acceptance flags. This
uses the stated independent uniform drawing model.

Count starts M using two adjacent bit changes joined by
OR, dropping incomplete eight-step windows. Check against
literal strings. Count U and the numbers \(D_1,D_3\)
of tags with an earlier tag at cyclic distance at most
one or three. The primary computation extracts eight tags
per overlapping four-byte word and compares first-occurrence
indices of sorted distinct tags. For a radius r it suffices
to examine r sorted neighbors on each side, since there
are at most r distinct integers strictly ahead within
this distance. A second sequential set of previously
seen 25-bit words agreed on all counts. In the table
\(D_0=131072-U\) counts exact repeats.

| Raw draw | Block j | M | \(D_0\) | \(D_1\) | \(D_3\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 993 | 98378 | 332 | 871 | 1892 |
| 2 | 628 | 98269 | 246 | 686 | 1643 |
| 3 | 559 | 98615 | 290 | 809 | 1774 |
| 7 | 1007 | 98167 | 233 | 736 | 1775 |
| 9 | 160 | 98466 | 260 | 775 | 1818 |
| 10 | 1821 | 98211 | 281 | 817 | 1906 |
| 11 | 49 | 98479 | 226 | 734 | 1794 |
| 12 | 1605 | 98385 | 243 | 744 | 1795 |
| 13 | 927 | 98244 | 260 | 748 | 1713 |
| 15 | 1112 | 98520 | 258 | 799 | 1858 |
| 20 | 1167 | 98596 | 252 | 762 | 1758 |
| 21 | 1702 | 98284 | 210 | 682 | 1623 |
| 23 | 861 | 98548 | 261 | 742 | 1726 |
| 24 | 1828 | 98247 | 279 | 797 | 1786 |

All 14 divisions were exact with odd quotients and
agreed with direct modular exponentiation followed by
division at 1,000,000,007 and 1,000,000,009. The
[separate verifier](gfn_discovery_batch_blocks_check.md#input-and-bit-extraction)
reproduced all 14 identities through its own axis census
and sieve. It regenerated the first two blocks by outward
interval squaring, dropping 127,504,079 and 79,311,910
low bits. Both hashes over 16,387 big-endian bytes,
M and U agreed. Only the parent generated the other
twelve full-size blocks. None of these observations
labels a candidate prime or composite.

## From marks to different cache uses

Keep the [short-fraction format](gfn_discovery_batch_pairs.md#projective-heights-and-local-equality).
Each logical state has a fixed nonzero projective value
with unit denominators on its using lanes. Permit arbitrary
pauses, regrouping and representatives for the same value.
Count every distinct uninterrupted residency, including
each initial one. Both endpoints of a transition must be
available together or as input and output at a common
in-place replacement boundary. The argument permits
batches of arbitrary size up to C slots. Updates on one
lane proceed in order, one per logical tick. Compression
that changes these conditions has separate costs.

Alongside ordinary binary powers, allow any digits
\(|a_i|\le K\) with K one or two, acting by
\(X\mapsto3^{a_i}X^2\). Require the same formal integer
exponent and a literal update at each of the designated
positions. A paid list can mix all representations
allowed by its alphabet. Extra leading digits and other
work outside the measured blocks are free. With j places
remaining, position the ordinary and recoded expansions
by distance to the low end. Their prefix difference
\(\delta=\text{signed}-\text{ordinary}\) is an integer
in \([1-K,K]\) by subtracting the remaining suffixes
and dividing by \(2^j\). This applies also with a common
trailing power of two.

For a marked ordinary word \(32\le w\le223\), its
eight signed steps append
\(w+\delta_{\rm end}-256\delta_{\rm start}\).
If all are global, the two valuations above three start
equal, since their difference would otherwise grow by
256 beyond the allowed spread 102. The final common
valuation must then be within 25 of zero, as in the
[seven-step obstruction](gfn_discovery_batch_frontier.md#seven-consecutive-global-transitions).
But \(w+\delta_{\rm end}\in[31,225]\), impossible
modulo 256. Thus every mark has a last defect even
under these recodings. A defect can receive at most
eight marks. Only count windows lying wholly within
a block, so its chosen defect also belongs to the block.

For each lane and ordered pair of specific residencies,
keep only the earliest positively charged use. The
[24-bit implication](gfn_discovery_batch_returns.md#a-24-bit-restriction-before-any-primality-decision)
holds before primality is known, by the Jacobi symbol
and the power of two dividing each prime predecessor.
Any repeated directed use fixes the signed source
prefix modulo \(2^{24}\) and the appended digit, so
the next signed prefix agrees modulo \(2^{25}\).
Its ordinary tag differs by the ending discrepancy.
Hence later uses of this pair in the same block are
covered by \(D_0,D_1,D_3\) respectively, including
false matches. A use retained by the tag test but
lost to a prior block needs its source already resident
at the entrance. Replacing a source with a target in
place can join that particular pair only once.

The initial crossing allowances were 2C, 3C and 5C.
An [independent refinement](gfn_discovery_batch_blocks_check.md#signed-boundary-refinement)
gives **2C for all three**. The surviving ordinary tags
for a fixed signed source prefix r lie in
\([2r-2K,2r+2K-1]\) cyclically. They are separated by
at least \(2K\), so at most two fit. For ordinary binary,
the [walk refinement](gfn_discovery_batch_returns.md#directed-tags-and-missing-edges)
would reduce 398 to 365 at C=199. Keep 398 in the main
price. The lower count of marks retained after eliminating
possible repeats on a passing block is therefore
\[
 m_C=t+8(199b-2C),\qquad
 (t,b)=(90000,2),(85000,3),(74000,5).
\]
The observed minima before the refinement were **92,538,
86,634 and 75,003**. All primary and secondary gates passed.

## One population event for all completed lists

Put \(P=3600000\cdot1855=6678000000\) and \(G=5391575620\).
Exact integers give
\(20(G-1)^{14}<P^{14}\le20G^{14}\).
The probability of 14 passes if there are at most G−1
passing blocks is below .05. On the resulting one-sided
95% event **every** sublist of n rows has at least
\[
      A(n)=\max(0,G-(3600000-n)1855)
\]
passing blocks. This is simultaneous for lists of any size
selected after any screen, since at most 1,855 passes are
lost per removed row. No independence within a row is
needed. At the campaign quotas this gives 1,611,872,140 /
1,641,175,575. This event replaces the earlier eight-draw
activity sensitivity for this experiment.

The binary gate was fixed before drawing. The signed
gates were fixed after seeing the raw indices and accepted
keys, before the main counts and without choosing their
definitions from block outcomes. For these secondary
comparisons use the intersections with the preceding
gates. Under fixed definitions independent of the sampled
keys, a false population claim anywhere in this nested
chain requires all successes at the largest failing
population. The same .05 bound then applies. Treat the
secondary interpretation as conditional on that design.
The confidence level covers sampling of the work
obstruction only. It supplies no new prime hazard data.

## Cost per admitted value

Use the earlier [height argument](gfn_discovery_batch_pairs.md#projective-heights-and-local-equality)
in bits. For a signed step set
\(l=1/2+1.585K,\ H_r=l+(52-l)2^{-r}\).
Assign the largest \(0\le r\le7\) such that height
is at most \(H_r\). For a defect from class r to s
and fixed digit a, the number of distinct using lanes
is at most
\[
 c_a=\left\lfloor\frac{2H_r+1.585|a|+H_s}{39.59}\right\rfloor.
\]
Each charged use has at most s+1 marks, because it has
at least one fewer exact successors than its mark count.
In class seven only one parity of a can carry eight
marks for a given target. To see this, let v be the
common valuation at that target, b the ordinary incoming
bit, and u the next seven ordinary bits. If eight marks
are charged, the defect itself starts a mark, followed
by seven exact steps. With signed prefix discrepancies
\(\delta,\delta',\delta''\) just before, just after,
and seven steps after the defect,
\[
 |128(v-\delta')+u+\delta''|\le25,\qquad
 \delta'=2\delta+a-b.
\]
Thus \(\delta'=v\) with leading bits 00 of u, or
\(\delta'=v+1\) with leading bits 11. Respectively b
must be one or zero. Both cases give \(a=v+1-2\delta\).

For \(s<7\) use \((s+1)\sum c_a\) as the directed
weight. For \(s=7\) take \(7\sum c_a\) plus the larger
of the two parity sums. For all 64 ordered class pairs
the checker bounds this by \(\alpha+p_r-p_s\), with
the following values in increasing order of r.

| Digits | \(\alpha\) | \(p_0\) | \(p_1,p_2\) | \(p_3\) through \(p_7\) | Self-pair cap h |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0,1 | 16 | 14 | 2 | 0 | 2 |
| −1 to 1 | 24.5 | 21.5 | 3 | 0 | 3 |
| −2 to 2 | 40.5 | 35.5 | 5 | 0 | 5 |

The first row uses the [binary certificate](gfn_discovery_batch_pauses.md#a-limit-on-active-entries).
A defective self-pair is locally \(3^{-a}\), of height
below four. This forces source height above 35.59,
class zero, and at most one lane per digit. The proof
of the [in-place replacement inequality](gfn_discovery_batch_pauses.md#in-place-replacement-across-a-boundary)
then gives the following for F admissions of C slots,
including fills and regenerations,
\[
 A(n)m_C \le F q_C,\qquad
 q_C=(2\alpha+p_0/2)(C-1)+\alpha+h .
\]
Indeed a simultaneous batch of a admissions can gain
at most \((2\alpha C-\alpha+h)a+a\Delta\), with
\(\Delta\) the departing potential minus the arriving
one. Summed over batches the part \((C+1)\Delta/2\)
is nonpositive. The residual per admission is at most
\(p_0(C-1)/2\). Repeated use has already been removed
by the observed tag and boundary bounds.

### Results for complete campaign lists

A 16 GiB cache holds 199 dense pairs of 85,983,232
bytes. At this size the charges are 7,740, 11,858
and 19,598. Each table entry pairs nominal and .99
density quotas. Only the counts have the sampling and
mathematical justification above. The borrowed price
of 6.48008869930816857 ms is a [step sensitivity](gfn_branch_roaming.md#result)
with no measured transfer to admission cost.

| Digits | Minimum admissions at C=199 | T4-years at borrowed price | One-year break-even ms | One write each at 320 GB/s, years |
| --- | ---: | ---: | ---: | ---: |
| 0,1 | 18,742,699,303 / 19,083,436,919 | 3.84866 / 3.91862 | 1.68373 / 1.65366 | .159585 / .162486 |
| −1 to 1 | 11,770,554,255 / 11,984,540,006 | 2.41698 / 2.46092 | 2.68106 / 2.63319 | .100221 / .102043 |
| −2 to 2 | 6,479,071,319 / 6,596,859,226 | 1.33042 / 1.35461 | 4.87070 / 4.78373 | .055166 / .056169 |

At C=32 one full external write per admission alone
prices at 1.036560 / 1.055404 T4-years for binary,
.651728 / .663577 for signed unit digits and .359803 /
.366344 for signed digits through two. Without the
crossing refinement binary still gives 1.006673 /
1.024974. At 13 samples even the refined comparison
misses this gate. The [independent calculation](gfn_discovery_batch_blocks_check.md#population-inversion-and-price)
agreed. Across all C the largest slot counts still
exceeding one year with one full write each are
33 / 33, 21 / 21 and 11 / 12. At the borrowed
per-admission price they are 696 / 707, 457 / 464
and 261 / 265. This last comparison permits extra memory.
The ratio \(m_C/q_C\) falls with C until the bound is
empty. Actual full writes, bandwidth, caching granularity
and entry generation costs remain open.

## What can finish in one T4-year?

At the borrowed price there is room for \(F_*=4869933339\)
admissions in 31,557,600 seconds. Solve the last inequality
for n, allowing an arbitrary subset. At C=199,
\[
 n\le\left\lfloor
 \frac{P-G+\lfloor F_*q_C/m_C\rfloor}{1855}\right\rfloor.
\]
The checker evaluated the bound at n and n+1. This cap
is uniform over scheduled paths, adaptive order and
completion times as long as every charged result traverses
the designated positions. Other candidates can be dropped
for free. Learning labels from incomplete paths would
require another information model.

For a fixed list first grant the highest conditional
marginal in the [exact-floor thinning model](gfn_discovery_channels.md#model-and-disclosures),
\(u=1.781072417990198\cdot79\rho\exp(.11846039550956+
1/(2(2^{55}-1)))/332192807\). Use \(1-(1-u)^n\)
for the independent comparison. Then allow up to one
GiB of separately computed information per odd seed about
the independent future columns, free through the wider
sieve, independent policy coins and adaptive binary replies.
The [13-term control](gfn_discovery_channels.md#conditional-prices-and-limits)
adds its message and dependence bounds on the list a
policy would complete if all replies were negative.
This includes stopping at the first positive. Grant
perfect proof and verification at zero extra expense.

| Digits | Path ceiling | Independent nominal | With summaries, nominal / .99 | Minimum admission years at 50%, nominal / .99 |
| --- | ---: | ---: | ---: | ---: |
| 0,1 | 919,266 | 35.4891% | 35.5463% / 35.2620% | 3.35259 / 3.41765 |
| −1 to 1 | 1,053,001 | 39.4744% | 39.5364% / 39.2307% | 2.10545 / 2.14631 |
| −2 to 2 | 1,346,616 | 47.3819% | 47.4548% / 47.1145% | 1.15894 / 1.18143 |

The summary columns round probabilities upward to four
decimals in percent. The first counts at which that
model permits one half are 1,450,424 / 1,465,113.
The corresponding one-year price ceilings are 1.932861 /
1.896066, 3.077768 / 3.019178 and **5.591393 / 5.484952 ms**
respectively. These are necessary sensitivities for this
representation, under the indicated charge and information
assumptions. A different prime law, a stronger predictor,
batching with additional staging, or skipping logical
steps can change them. No method achieving the ceilings
has been built.

## Replay and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_batch_blocks.py --physical
~~~

Omit the flag to replay the grid, saved counts, signed
certificates and cost calculations. The full run preceded
insertion of the receipt assertions. It used 12.64 CPU /
12.90 elapsed seconds on one priority-19 M4 thread, peak
305,020,928 bytes. Including selection, pilots, controls
and the annual inversions gives 16.53 CPU / 17.28 elapsed,
same peak. The small checks covered 1,296 cyclic word
sequences, 16,354 signed digit sequences and 3,840 forced
windows. Separate parent replays of the original frontier,
return and independent block controls used 1.64 CPU /
2.01 elapsed seconds. The [independent reviewer](gfn_discovery_batch_blocks_check.md#replay-and-costs)
used 2.86 CPU / 3.12 elapsed seconds including the first
two physical slices, peak 469,549,056 bytes. No accelerator
or cloud work, new target labels, training or inference.

The [full campaign](gfn_skip_weave.md#campaign-sensitivity)
remains 112,524.879600 / 113,642.206628 T4-years at
50.008836246% / 50.008867697% modeled discovery and proof
odds. The 3,129,803 through 46 bits are measured. Later
supply, conditional hazards, delivery and time remain
modeled. All generation, screens, dispatch, recovery,
retries, proof, independent replay and audit stay charged.
Credited elapsed saving 0%, speedup 1×. A useful next
experiment is an explicit inexpensive representation
of a grouped step that skips the designated single-bit
states while retaining an exact certificate.

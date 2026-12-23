# A 5,500-key screen for five octet fields

## Count protocol · December 21, 2026

The [initial grid](gfn_aligned_octet_supply.md) admitted
6,229,021 radices at 7,000 keys. Try to retain at least
5,700,000 **distinct** products with at most 5,500 keys
at the same physical strip and carry guard. Count only
products of five distinct odd fields in \(B=512S\).
Use the six largest fields disjoint from S for T and
require \(ST\ge10953B^2\). Keep the old grid for comparison.
Use one low-priority CPU thread. No primality labels,
target-sized tests, training or device measurements.

The disjoint prefix pilot and short uniform samples of
overlapping grids motivated the following choices before
exact five-set counting. No screening positions or candidate
labels entered the choices.

* Use the 3,400 smallest triple products X at or above
  \(1.22\cdot10^{27}\). Permit at most one field from
  the top seven in S. Thus each T is drawn from seven
  fixed possibilities. Form all candidate pairs Y.
  Rank first by count of valid X, then by increasing Y,
  and take 2,100. Discard repeated fields, apply the
  correct guard for each T and retain the earliest Y
  decomposition of each five-set. Count the exact union
  by row bitsets. Check independently against literal
  decomposition tests. Reject for any disagreement.
* Compare the same slice and score at fixed T and when
  T can use all top eleven fields. These are geometry
  controls. If the seven-template count clears the gate,
  first try shrinking the menu by keeping some initial
  fields fixed. A smaller key count or a narrower range
  is secondary to exact supply. Report the costs of
  repeated powers, tags and duplicate filtering. Draw
  no timing conclusion from the raw count.

### Fixed-T follow-up frozen before the first divisor positions

The first seven-template count passed at 5,931,328. For a
fixed T, the original 5,500-key control gave 5,507,216.
Further counting pilots varied the lower triple threshold and
the key split. A duplicate-aware greedy triple pilot reached
5,368,958 distinct at 5,300 keys. The following direct slice
gives 5,312,089 and was chosen for simple construction and
independent checks. No residues entered this choice.

* Fix T to the six largest fields. Use the smallest 3,350
  triple products at or above \(1.17\cdot10^{27}\) from
  the remaining fields, and take 1,950 pairs by the same
  eligible-count rule. Canonicalize by earliest selected
  pair. Check the count independently in the transposed
  direction. Verify the actual axis ranges, signed fold
  coefficients, reverse-sweep key plan and direct key powers.
* Run all prime positions through 32 bits on this single
  selected population. Require agreement between inverse-key
  lookups in integers and the complement method, with direct
  treatment of zeros. Report the canonical and survivor
  masks and charge all 5,300 keys in the product count.
* Repeat the [five sign tests](gfn_aligned_octet_supply.md#conditional-deep-supply)
  on the new survivors with Random(20261221827) and \(2^{20}\)
  proposals. Keep the 52 dyadic bands and Chernoff exponent
  25 per endpoint. Use the j=82 lower bound as a conservative
  model mean floor at \(b=81.773\). Test nominal and stressed
  gates of 1,600,000 and 1,616,000 survivors. Price and proof
  work remain separate from this supply check.

### Precision follow-up after the five tests

The frozen j=82 lower mean was 1,593,464.92, below both
gates. The point estimate from 19,013 hits was above both.
Retain this result and make one fresh, larger check of j=82
alone on the same population. Use \(2^{22}\) independent
proposals with Random(20261221828), bands 10 through 60,
stop \(k<5\cdot2^{58}\), and Chernoff exponent 27. The
union sampling risk over the original five tests and this
one is at most \(5e^{-25}+e^{-27}<10^{-10}\). Keep both
gates, the fixed pool and all model assumptions. No further
selection of the candidate grid or tuning of the gates.

## The count and the overlap rule

Write \(L,H\) for the bounds on S in the
[original construction](gfn_aligned_octet_supply.md#product-count-and-complete-shallow-census).
For each selected triple X, the eligible pairs lie in a
multiplicative window of width at most \(H/L\). In the old
disjoint layout, reserving the first 32 variable fields
for triples leaves at most 1,557 pairs in any such window.
To reproduce this upper bound, sort all products of two
remaining primes, then at each possible first pair y count
the entries in \([y,\lfloor Hy/L\rfloor]\). This ignores
the actual X and so permits extra pairs. An initial disjoint
pilot tried the first 27 through 36 fields and 38 fields for
the triple pool. It took the largest X by product in batches
of 100 from 2,850 to 4,250, then filled the 5,500-key allowance
with the best pairs. Its highest count was 4,877,275 using
30 fields for 3,650 triples. This only measures those choices.

For overlapping pools, let each row Y have a bit mask for
admissible X. Group X by the subset of the top fields that
they use. Structural eligibility depends on the five-set
alone. For each group use binary searches to intersect the
sorted X list with
\[
 \left[\left\lceil L/Y\right\rceil,\quad
 \left\lfloor
 \frac{\min(\lfloor B_{\max}/512\rfloor,
              \lfloor T/(10953\cdot2^{18})\rfloor)}{Y}
 \right\rfloor\right],
 \qquad B_{\max}=(256\cdot3536515888)^4 .
\]
Subtract all triples containing either field of Y. The
largest six unused fields occur among the first eleven
since S uses five. With m templates for \(1\le m\le7\),
fix the first \(7-m\) fields in T, and allow at most one
of the top seven in S. This leaves m possible T values.

For each distinct selected pair \(Y=\{a,b\}\) remove every
already represented five-set by the following two operations.

* An earlier pair \(\{a,r\}\) can represent the same set if
  X contains r and replacing r by b gives another selected
  triple. Precompute the mask of all such triples by grouping
  triples on their shared two-element subsets. Apply the
  symmetric check to each earlier pair containing b.
* If the earlier pair is disjoint from Y, X consists of
  that pair and one field r. The other triple must equal
  \(\{a,b,r\}\). For each such completion r, remove X if
  its other two fields form an earlier pair. Maintain these
  masks incrementally as the pair rows are processed.

These cases exhaust all alternative decompositions. They
preserve the product, distinctness, guard and choice of T.
The [driver](gfn_aligned_octet_axes.py) checks 8,192 sampled
cells per principal construction by trying all ten choices of
a pair in a five-set, using Random(20261221826).

| 3,400 triples plus 2,100 pairs | Eligible cells | Repeats | Distinct |
| --- | ---: | ---: | ---: |
| Fixed T | 6,304,260 | 797,044 | 5,507,216 |
| Seven templates | 6,439,303 | 507,975 | **5,931,328** |
| Largest six unused fields | 6,563,757 | 534,586 | **6,029,171** |

The intermediate menu sizes 2, 3, 4, 5 and 6 give
5,618,221, 5,716,316, 5,797,301, 5,860,091 and 5,900,589
distinct products. Thus three templates already clear the
5.7 million count gate in this slice. All geometry results
are deterministic. The variable-T choices require fresh
carry coefficients and a separate screen.

### Fixed-T grid at 5,300 keys

The direct 3,350 by 1,950 grid has 5,989,499 eligible cells
and 677,410 repeated representations, leaving **5,312,089**.
It retains 85.28% of the original 7,000-key population on
75.71% of the keys. The disjointness of the two pools is
replaced by canonical row masks. The complete mask needs
\(1950\lceil3350/8\rceil=817050\) bytes with row padding.

An independent counting direction sorts the Y values and
reconstructs each triple's legal interval of pairs from the
physical bounds. Here \(\min X > (\max p)\max Y\) with
\(\max p=1205862401\). No selected Y can be a subset of
a selected X. Two different decompositions of the same
five-set must therefore share two fields in their triples.
For a current triple \(C\cup\{c\}\) and an earlier triple
\(C\cup\{a\}\), remove each Y of the form \(\{a,b\}\) with
\(\{c,b\}\) selected. This transposed count gives exactly
5,312,089 while assigning some cells to different owners.

The exploratory greedy alternative started from the 1,950
pairs ranked on the same-sized triple list at threshold
\(1.19\cdot10^{27}\). Among the first 8,000 triples above
\(1.17\cdot10^{27}\), choose 3,350 in succession by highest
uncovered count under the transposed rule, breaking ties by
smaller product. It yielded 5,368,958. Repeating the greedy
choice over Y added only 397 cells. On the 5,500-key pilot
with 3,500 triples and 2,000 pairs, the same rule gave
5,626,147 before reselecting Y. The subsequent screen uses
only the frozen direct grid.

## Screening cost and census

The X axis uses 87 fields from 813,170,689 to 1,205,862,401.
The Y axis contains all 87 among its 115 fields from
663,224,321 to 1,205,862,401. For the corrected
[signed fold](gfn_aligned_octet_supply.md#repairing-the-floor),
the X counts at \(k=4,5\) are 52 and 35. At \(k=4,5,6\)
the Y counts are 52, 41 and 22. The nearest-multiplier
rule would introduce high products on the X axis too.
The subsequent [reachable range proof](gfn_aligned_octet_shift.md#reachable-range-proof)
allows a literal shift by 30 on every field in this grid.

Use the [same complement identity](gfn_aligned_octet_supply.md#division-free-screen-keys)
with ordinary powers \(p^n\) for all 115 fields, one common
\(512^n\), and \(P=\prod_{p\in X\ {\rm pool}}p^n\). For
each X factor form the product of all other X-pool powers.
Multiplying three such complements gives a left key which,
times \(X^n\), equals \(P^3\). Compare this with
\(-P^3 512^n Y^n\). Shared factors therefore reuse a single
power. Recursively halve each ordered list at the floor
midpoint, computing the product tree bottom-up and propagating
complements top-down. Cover the X triples by choosing the pair
occurring in the largest number of still-uncovered triples,
breaking ties lexicographically by descending field rank.
Cache that pair and use one more product for each of its
triples. Apply the common negative scale to the first member
of each Y pair. There are 69 distinct first members.

| Stage | Products | Warp issues |
| --- | ---: | ---: |
| 116 powers at 21 calls each | 2,436 | 84 |
| Product tree by height, complements by depth | 256 | 15 |
| Cube, shift power application, 69 scaled starts | 72 | 6 |
| 652 pairs in the greedy cover | 652 | 21 |
| 3,350 left and 1,950 right keys | 5,300 | 166 |
| **Total** | **8,716** | **292** |

This proxy is 15.485% fewer products and 15.362% fewer
rounded warp issues than the 7,000-key schedule. Against the
[4,800-key anchor](gfn_anchor_screen.md#product-construction-and-costs)
the decreases are 14.077% and 16.809% with 10.417% more keys.
A full screen also pays for progression construction, filtering,
loads, synchronization, 1,950 tag insertions and 3,350 probes,
tag-chain traversal, canonical mask checks and full confirmation.
A nonunit P can create false matches. A composite position
sharing an X-pool prime cannot strike a live candidate, since
that factor is below the census cut. Native timing and retry
costs remain unmeasured. No time saving is credited here.

The tree keys agreed with direct integer complement powers
at the previous high prime and composite controls. Below
\(2^{32}\), all 96 progression primes agree with FLINT.
At nine positions with nonunit P, assemble ordinary forward
powers and invert the right keys directly, skipping zeros.
Use the tree at the other 87. A separate lookup inverts each
complete X power and directly powers each shifted Y. The two
methods agreed on every row mask before canonicalization.
There were **1,116,125** canonical strike events including
repeats and **4,301,440** survivors, 80.9745% of the distinct
population. Each of the following SHA-256 values covers 1,950
rows of 419 bytes, least significant bit first within each
byte, with the two unused high bits zero. The canonical mask
comes first and the live mask second.

~~~text
96346fcb16e2d72f6b3d8be8dda9933c79d47dd41db5aacc3b120a8647841e5e
991d6e73d9c4f53ed13689669f82f55159f5708ccd992b989fb200750d5d9ded
~~~

## Conditional means and uncertainty

Apply the [fixed-sign model](gfn_aligned_octet_supply.md#conditional-deep-supply)
to the distinct survivors. The five-set identity minor proof
still applies after deduplication. The variance ceiling is
\(4{,}301{,}440/4=1{,}075{,}360\). For u the upper count at
the prescribed Chernoff exponent, d dyadic bands and M draws,
the conditional mean fraction is bounded below by
\(\exp[-(1024/1023)du/M]\) subject to the sampling risk.
One uniform live cell is drawn by rejection per probable
prime, with replacement. Direct Euler powers and FLINT
checked the first 64 accepted positions in each run.

There were 38,377 probable-prime passes in the original
1,048,576 proposals. The table floors the conditional means
to whole cells. Depth is \(j+\log_2(5/4)\).

| j | Compatible | Upper count | Mean fraction lower | Mean lower |
| ---: | ---: | ---: | ---: | ---: |
| 79 | 18,231 | 19,203 | .385494 | 1,658,181 |
| 80 | 18,508 | 19,487 | .380098 | 1,634,969 |
| 81 | 18,758 | 19,744 | .375279 | 1,614,244 |
| 82 | 19,013 | 20,005 | .370449 | 1,593,464 |
| 83 | 19,267 | 20,266 | .365680 | 1,572,953 |

The original j=82 lower bound missed both gates. In the
fresh j=82 precision check 154,527 of 4,194,304 proposals
passed the probable-prime gate, 77,519 matched, and
\(u=79{,}584\). This gives compatible harmonic mass at most
.967689515 and conditional mean fraction at least .37960067,
or **1,632,829** expected survivors rounded down. Since
survival is nonincreasing with the cut, this lower bound
also applies at 81.773 bits. Both mean gates pass in the
follow-up. The combined sampling risk is at most
\(7.132\cdot10^{-11}\) under independent proposals.
The two samples use the same grid and higher-lift model.
They test its conditional mean and leave the actual deep
survival and primality distribution unresolved. A discovery
cost model must also account for finite-supply shortfall,
proof, retries and independent verification.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_axes.py
~~~

The complete local driver used 8.49 CPU / 9.06 wall seconds
with peak RSS 51,838,976 bytes. Including geometry pilots,
debugging and the initial screen, the study used 19.27 CPU /
21.37 wall seconds, peak RSS 60,853,248 bytes. All runs used
one low-priority thread. No cloud, GPU or target primality
test. The [matched screen](gfn_aligned_octet_screen.md#fresh-panel-results)
uses all 5,300 keys, complemented products and mask checks.
The [physical replay](gfn_aligned_octet_connected.md#physical-result)
connects the field transforms to both carry multipliers.

# Can a fourth-power prize candidate occupy any row of the 13-prime line?

## Protocol before counting placements · December 23, 2026

Keep all 4,093,353 distinct inputs z of the public
[40-bit fourth-power census](gfn_family_four_even_census.md)
in increasing order. Set P = (4z⁴)^(2²¹) + 1. At the original
spacing D = 30,030, test the twelve other entries P + kD,
1 − i ≤ k ≤ 13 − i, k ≠ 0 for every position i = 1,…,13.
The [center obstruction](prime_thirteen_predict.md#center-test-results)
already eliminates i = 7. Moving off center could avoid it.
This tests a necessary condition for a literal line containing P.
A failed placement gives a composite neighbor. Keep P unlabelled.

* Count positions and distinct z surviving all prime divisors
  through 17, 43, 100, 1,000, 10,000, 100,000 and 1,000,000.
  Report counts by row. Pin the ordered survivors at each cut as
  SHA-256 of little-endian (uint64 z, uint16 row mask), with
  row one in bit zero and no records for a zero mask. Check
  the height endpoints, the first obstruction analytically
  and a changed neighbor. If placements survive, report a
  concrete example and its digit count. Check its offsets
  independently. Search no further in this experiment.
* Require a second implementation of the placement and modular
  arithmetic, with matching counts and digests. Use one low-priority
  thread at a time. Use only the published list and the other
  rows of the line. Keep all higher target cuts and the five-set
  samples sealed. Charge no new full-size tests, GPU or cloud work.
* If all fail, the rule necessarily misses every prize prime
  on this list. Otherwise the remaining placements are questions
  about twelve extra integers apiece. A pass has unknown predictive
  value for P. Award no time saving in either case.

## Follow-up protocol after the first placement run

Only 18 placements for 15 inputs remained through 10,000. All
failed by 100,000. For these 18, locate the smallest obstructing
prime for each by direct modular powers and integer offsets.
Verify the last obstruction with a different implementation.

A weaker predictor can reward a nearly complete line without
requiring perfection. Test this using the two [reduced census
panels](gfn_family_four_yield.md), with n = 2 and 4. Keep the
common 12-bit cut on the center M = (4z⁴)ⁿ + 1. The counts and
digests of their prime lists have been seen. Freeze all rankings
before joining any predictions to individual labels. This is a
retrospective test of a specified rule, with no fitting.

* For each z take the **maximum**, over all thirteen positions,
  of the number of the other twelve cells coprime to every prime
  through 719. Do not count M. Compare to the fixed middle,
  uniform choice and direct screening of M through 14 bits.
  Check all 24 displacements and all maxima on a systematic
  sample against whole-value gcds. Include scores and maximal
  ties in the report. Count the work of the moving search.
* Use disjoint blocks of 1,024 consecutive surviving z, including
  the final partial block. Select floor(block size / 4) from each,
  breaking ties by a common random order, ascending PCG64 uniform
  draws with seed 2026122370 + n in increasing z. Use the same
  order for uniform and deeper choices. Hash each sorted selection
  before classification. Recover the exact proved labels by
  checking that the ordered z passing Euler at base three have
  the independently certified prime-list hashes. Require equality
  or use the original proof routines to resolve discrepancies.
* Compare prime count to the sum of the blockwise random means,
  with recall, misses, 19,999 stratified hypergeometric shuffles
  and 19,999 whole-block bootstrap replicates (PCG64 seeds
  2026122380 + n and 2026122390 + n). Require at least 1.05×
  average yield in **both** panels, lower 95% bootstrap endpoint
  above one, upper shuffle tail under .025 and more hits than
  either fixed position or deeper screen in each panel. A pass
  would need independent replication with fresh prime labels,
  a comparable cost and evidence of transfer. Retire this ranking
  on failure. Do not count a search through several positions
  as independent evidence, or combine the two powers as independent
  tests. No new target outcomes or reserved labels.

## Every exact placement fails at prize size

For **every one of 53,213,589 placements**, a prime at most
78,041 divides a different entry of the line. The actual targets
range from 100,000,062 to 100,300,478 digits. The obstruction
proves compositeness only for the named neighbors. A true prime
in this population would also fail the perfect-line rule.

The [Python computation](prime_thirteen_four_grid.py) used
21 squarings after forming the radix modulo q. For q ≥ 17,
a hit has k ≡ −P/D modulo q. A positive hit at k forces row
i > 13−k to avoid the hit. A negative hit forces i ≤ −k.
Take both constraints when applicable. For smaller primes q
the spacing is a multiple of q and the targets are units.
In particular D ≡ 8 mod 17 and P ≡ 1 or 2 according as
17 divides z or not. The hit is at +2 or +4 respectively,
leaving just rows 12–13 or 10–13. All tested neighboring
integers are larger than the largest prime used.

The [C++ check](prime_thirteen_four_grid_check.cpp) instead
used 1 + 2^(2²²) z^(2²³) with exponents reduced modulo q−1,
handling zero residues separately. It struck rows by mapping
each signed shift to the target residue that would exclude it.
The counts and all survivor digests agreed. Rows 1–9 were
empty from the first cut.

| Through | Distinct z | Placements | Row 10 | Row 11 | Row 12 | Row 13 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 4,093,353 | 14,368,708 | 3,091,001 | 3,091,001 | 4,093,353 | 4,093,353 |
| 43 | 279,628 | 579,533 | 114,494 | 133,993 | 213,306 | 117,740 |
| 100 | 62,181 | 107,902 | 22,617 | 24,381 | 36,555 | 24,349 |
| 1,000 | 552 | 783 | 184 | 225 | 233 | 141 |
| 10,000 | 15 | 18 | 9 | 2 | 4 | 3 |
| 100,000 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1,000,000 | 0 | 0 | 0 | 0 | 0 | 0 |

Direct GMP powering with an explicit loop over the twelve
neighbors reproduced the first strikes on the 18 placements.
The last two were z = 635,757,609,256 at row 11 with q = 62,351
and z = 618,200,253,424 at row 13 with q = **78,041**. In
the last case P ≡ 48,196 ≡ 12 × 30,030 modulo 78,041.
The first row is composite. Moving the witness to the second
row gives remainder 30,030. C++ independently recovered that
last z, row, prime, displacement and remainder.

~~~text
     17  274f322361c3ffa3f5a2e2fd1948f9cfbf253be7d6ee3d1fde0ba191bd16f454
     43  cad009c1b9cf41eba52dc41890645357f2d4a40197b8b8dd7dfece4bed73321b
    100  65404bffc1530faba955400dabb49c11fc7e68d12a01d60b3852f68e4a5e63a1
   1000  f0aec62eb6078dc83bb1a699cc5fec87d645461bdf758295a9bb56278be11620
  10000  ba67d5ab30f4eeadc2498d2af84231a5ae03947802d2bb043b8c632146fec90f
  empty  e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855
~~~

Together with the [Mersenne placement census](prime_thirteen_mersenne_grid.md),
the original step fails on 187,037,110 placements across these
two lists. Other spacings or number families require separate
analysis.

## Does a partial line predict primes?

The [ranking replay](prime_thirteen_four_rank.py) selected
**25,043 proved primes** in 407,237 slots. Uniform selection
would average 25,295.70. Applying a deeper divisibility screen
to the candidate itself selected 29,474, an extra 4,431 over
the line method at the same quota. These are sums of counts
from the two reduced panels. The comparisons below use each
power separately. The model for the 100-million-digit targets
receives zero savings.

| n | Eligible | Slots | Uniform mean | Uniform draw | Middle | Best of 13 | Deeper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1,370,222 | 342,555 | 23,117.47 | 23,201 | 22,718 | 22,934 | 26,986 |
| 4 | 258,730 | 64,682 | 2,178.24 | 2,122 | 2,101 | 2,109 | 2,488 |

| n | Moving rule misses | Recall | Ratio to uniform mean | Block 95% interval | Upper shuffle tail |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 69,536 | 24.80% | 0.99206 | 0.98139–1.00266 | 0.9278 |
| 4 | 6,604 | 24.21% | 0.96821 | 0.93100–1.00563 | 0.9607 |

At the highest possible score of 12, the respective tie sizes
were 309 and 60. There were 27 and zero proved centers in those
groups. A score of 12 counts neighbors surviving through 719.
Their actual primality is unknown. At the fixed middle the
maximum was 11 in each panel. After accounting for the freedom
to pick the best position, neither panel reached the predeclared
criterion. Retire this score. The reference tails assume
exchangeable labels within blocks. Resampling blocks may miss
longer-range effects from the shared radix construction.

The code formed one 25-bit mask per input with bit 12 disabled,
then counted each 13-bit window. It compared every displacement
and both scores at every 1,024th input with gcds against the
product of all primes through 719. The eight sorted selection
digests were fixed in the program before the label join.
Both positive lists agreed with the [two prior certificate
methods](gfn_family_four_yield.md#divisibility-and-certificates).
The base-three Euler step here recovers a checked list. A new
list of Euler passes would still need certificates.

## Reproduction and cost

Use [the published list](gfn_family_four_even_census.md#replay),
the [run13 environment](prime_thirteen_survival.md#reproduction)
and a macOS C++17 compiler with CommonCrypto. Pass the same
live.bin to each command.

~~~sh
run13 prime_thirteen_four_grid.py live.bin
rtk proxy clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_four_grid_check.cpp -o /tmp/prime_thirteen_four_grid_check
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_thirteen_four_grid_check live.bin
run13 prime_thirteen_four_rank.py live.bin
run13 prime_thirteen_four_rank.py live.bin --labels
~~~

| One low-priority M4 thread | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Python placements and last strikes | 1.23 | 1.48 | 266,387,456 |
| C++ placements and final witness | 0.12 | 0.14 | 45,662,208 |
| Ranking freeze | 3.49 | 3.56 | 387,809,280 |
| Replay with labels and statistical checks | 33.26 | 33.59 | 397,475,840 |

First placement runs before the last-witness extension used
1.15 and 0.12 CPU seconds. For n = 2 then 4, feature extraction
used 0.336 and 0.063 CPU seconds, ranking by the best position
0.287 and 0.043, and label recovery 15.57 and 12.06. These
timings exclude the earlier construction and certification of
the shared data. No full-size primality tests, GPU or Colab runs.

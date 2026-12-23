# Sampling rows to recover pooled overlap leaders

On four synthetic 768 × 16,384 grids, the two highest sample
scores recovered **zero of eight** full-score leaders. A shortlist
of 1,024 kept four. A shortlist of 16,384 kept all eight, but
resolving those scores used **97.19% of all later live cells**,
including the sample. Two additional grids with dispersed physical
columns gave 0/4, 2/4 and 4/4 respectively, using 96.74% of later
live cells at 16,384. These are score recovery tests on Boolean
inputs. They supply no prime labels or measured gain in the
arithmetic screening cost.

## Frozen scores and observations

Before the first experiment, fix seeds 20261220 through 20261223,
shortlists of sizes 2, 64, 1,024, 16,384 and 131,072, and a
32-column horizontal window. Generate independent cells with
an early survivor \(A\) of probability .8, then a later survivor
\(B\) of conditional probability \(5/8\) given \(A=1\).
Else set \(B=0\). This gives marginal density .5 for \(B\),
approximating the progression from screening exponents 25 to 40.
Arithmetic dependencies are outside this synthetic law.

For row \(r\) and left column \(j=0,\ldots,16352\), require
\(A_{r,j+15}=1\). Compare this window against a later window
of a different row at the same columns. Pool by summing
\[
 S(r,j)=\sum_{s\ne r}\sum_{d=0}^{31}A_{r,j+d}B_{s,j+d}.
\]
The score of each eligible center is a sum of 767 two-row
overlaps. The deterministic order uses descending score, then
ascending row and column. There are about 10.05 million eligible
centers per draw. Row or window positions at an edge use exactly
the same score definition.

Sample 164 distinct rows in a uniform random order. Use the
first 163 peers for each address, replacing the candidate's own
row with the 164th row if necessary. The global early mask and
exactly \(164\cdot16384=2686976\) later panel positions fit
the [one-panel allowance](prime_norm_window_sampler_cutscan.md).
The synthetic generator makes its remaining later mask only
after the sample list is fixed.

For a separate control, before reading seeds 20261224 and
20261225, fix the public permutation in row \(r\) to
\[
 \pi_r(j)=(513j+257r)\bmod 16384 .
\]
The window operates on logical columns \(j\) pulled back through
this permutation, including the same tie order and eligibility.
Since 513 is odd the map is bijective. In 32 consecutive logical
columns the physical gaps are 513, with cyclic closing gap 481.
A vertical or diagonal strip of width 32 can cover at most one
of those cells per row. Two horizontal strips cover at most
64 rows. Consequently the whole potential support of a score
spans more than two of the original physical strips. The public
permutation still allows grouping by logical columns. Independent
cells have the same distribution after relabeling.

## Gaps and ranks

The full and sample gaps in the table are second minus third
score in integer overlap counts. Full scores use 767 peers and
sample scores use 163. Ranks start at one. The last column is
the full rank of each of the sample's two leaders.

| Seed | Full top three | Full gap | Sample gap | Sample ranks of full leaders | Full ranks of sample leaders |
| ---: | --- | ---: | ---: | ---: | ---: |
| 20261220 | 12585, 12580, 12580 | 0 | 1 | 1127, 1126 | 2661, 2714 |
| 20261221 | 12572, 12572, 12544 | 28 | 2 | 142, 145 | 4496, 6161 |
| 20261222 | 12575, 12574, 12572 | 2 | 1 | 1949, 935 | 502, 3383 |
| 20261223 | 12523, 12516, 12514 | 2 | 4 | 6632, 248 | 253, 2956 |
| 20261224 | 12560, 12557, 12543 | 14 | 2 | 1867, 1555 | 4627, 1316 |
| 20261225 | 12510, 12507, 12503 | 4 | 4 | 742, 552 | 484, 1700 |

On the first draw both full leaders had sample tie ranks
1,086–1,157. Even choosing favorable ties would miss both at
1,024. The first full leader in the fourth draw had tie ranks
6,498–6,697. The sample tie group at position 1,024 contained
43 to 63 addresses across the six draws. The tie group at 16,384
contained 412 to 527. The deterministic order resolves them
without extra observations. Even full gaps of 14 and 28 lost
both leaders at list size 64.

## Counting the responses for exact rescoring

At a given logical column, form the set of distinct source rows
whose shortlisted windows use that column with \(A=1\). If empty,
no later bit is needed there. If it is a singleton, omit the
source row's own bit. Otherwise each peer's bit contributes to
at least one queried score. Charge every address in this union
that survived the early mask, removing those in the original
panel. Sum the resulting column counts and subtract each
candidate's own contribution wherever present. This counts
the reads of a specific exact rescoring method. A different
procedure could try to stop earlier.

The original sample uses 2,149,639.25 live late cells on average
in the four ordinary draws and 2,149,331.5 in the two dispersed
draws. The next table adds distinct late responses and shows the
total fraction of possible late responses including the sample.
Fractions are ratios of totals over draws. Hit counts measure
the original two leaders retained after reranking.

| List size | Ordinary hits | Extra cells, mean | Total fraction | Dispersed hits | Extra cells, mean | Total fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0/8 | 23,235.75 | 21.58% | 0/4 | 27,203.5 | 21.62% |
| 64 | 0/8 | 236,066.25 | 23.70% | 0/4 | 285,332.5 | 24.19% |
| 1,024 | 4/8 | 2,154,313.25 | 42.75% | 2/4 | 2,112,963.5 | 42.35% |
| 16,384 | 8/8 | 7,634,141 | 97.19% | 4/4 | 7,587,713.5 | 96.74% |
| 131,072 | 8/8 | 7,917,104.5 | >99.99% | 4/4 | 7,916,029 | >99.99% |

The four ordinary grids produced zero failures to retain both
leaders at 16,384. For four iid trials with zero failures the
one-sided 95% binomial upper limit is \(1-.05^{1/4}=.527129\ldots\).
Applying the one-panel list bound to actual arithmetic data
would cost at most .051684 for that many addresses. To derive
a ceiling below half by adding a miss term, one would need a
bound below .448316 for missing either leader on the actual
draw. The independent-mask observations leave that question open.

## Sampling addresses directly

An alternative experiment fixes 75 distinct addresses before
reading any later replies. For one full score the identity
\[
 S(r,j)=\sum_{d=0}^{31}A_{r,j+d}
 \left(\sum_s B_{s,j+d}-B_{r,j+d}\right)
\]
needs at most \(32\cdot768=24576\) later positions. This
is one physical vertical strip for the original score and a
known dispersed support for the permuted one. The union for
75 scores is bounded by 1,843,200 cells. Both eligibility and
the tie rule use only early data and public indices. The replay
checks all 450 scores and the sampled winner using only those
supports. The largest observed union was 1,761,024 cells.

Condition on the full grid. With \(m\) uniform addresses among
\(N=768\cdot16353\) valid window centers, a designated full
top-two member appears as sample winner with probability at
least \(m(N-m)/(N(N-1))\). For the runner-up require inclusion
and omission of the leader. Row-major tie breaking makes this
a fixed order even at a zero score gap. This direct observation
calculation uses separate panels from the row-sampling experiment.

## Cost and replay

The [offline code](prime_norm_window_sampler_poolsample.py)
uses 16-bit prefix sums with modular subtraction. The true
32-column window difference is at most \(32\cdot767\), so the
result is exact. Direct comparisons validated 60 windows across
the two leader sets, sampled rows, replacement rows, unsampled
rows and both column boundaries. Exact rescoring matched the full
grid on all 891,276 shortlist entries, counting repeats over list
sizes.

In the final replay, ordinary grids averaged 13.77 ms for early
mask and panel generation, 58.27 ms for sample ranking, 10.28 ms
for full late completion and 61.65 ms for full ranking. Dispersed
grids averaged 42.06, 57.02, 28.52 and 59.65 ms, respectively,
including the row permutations. Rescoring 16,384 addresses
from an already generated mask added 16.73 and 17.12 ms. The
code generates the full unsampled portion once for auditing,
then charges distinct required reads at each list size.

Three low-priority M4 runs including validation used 4.08 CPU
seconds, 4.22 summed wall seconds and at most 206,159,872 bytes
RSS. These timings measure synthetic generation and array work.
Acquiring the corresponding arithmetic occupancy bits remains
unpriced.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_poolsample.py
~~~

# Does the density ranking work at ordinary grid spacings?

## Protocol before counting these squares · December 23, 2026

The [large-number test](prime_thirteen_holdout.md) used steps
divisible by every prime through 23. Return to the original
30,030-wide grid. Use the next two panels (5N, 6N] and (6N, 7N]
with N = 536,838,145. Include **every** positive multiple of
30,030 that fits. The earlier fixed-step searches include these
numbers. These two panels have yet to be scored for neighborhood
density. This tests the rule across steps and at lower magnitudes.
It cannot estimate the effect at one fixed step.

In each panel, consider only central columns coprime to 30,030.
Take them in increasing order from 7 through 30,023, greedily
keeping a distance of at least seven from every earlier retained
column. No center can be a side cell. Choose the first (start, step)
per occupied column with all 169 sites inside the panel. If two
squares share side sites keep the earlier pair. Filter these
columns from the full [two-traversal census](prime_thirteen.py)
without using the other columns for ranking. Verify line members,
neighbors, eligible cells and rank results independently. Use
one low-priority CPU thread and public integers only.

Repeat the previous test. Within each panel, match pairs of
squares on the **number** of side sites surviving division by
every prime through 23. Compare their order under the fixed
cutoff of 719 with the observed numbers of neighboring primes.
Use +1 for concordance, −1 for discordance, 0 for a tie on
either measure. Require a positive sum in each panel and a
pooled one-sided tail below .05 under the exact conditional
permutation law. Include ties. Compare with 19,999 shuffles
using PCG64 seed 130719. The reference assumes exchangeability
within groups. Keep this separate from the higher panels.

Also compare the number of neighboring primes found by the two
rankings in the top quarter of squares per panel, rounded up,
ties by increasing start and step. Apply the **same** 719 screen
to both shortlists before counting the remaining tests. Report
their intersection, recall and prime yield per remaining test.
For an equal test count take as many surviving sites as the
smaller of the two lists in each panel. Within each list draw
sites uniformly without replacement and give the exact expected
difference. A descriptive fixed-budget comparison is sufficient.
Do not infer a change in prime discovery costs.

## Results

**The rule passed in the first ordinary-grid panel and failed in
the second.** Both rankings put the densest retained square first
in each panel. Further down the list, divisibility through 719 broke
ties helpfully in only one panel. A pooled exact permutation tail
of 0.002266 (simulation 0.0023) for a sum of +37 does not satisfy
the requirement for positive scores in both panels.

| Panel | All 13-term windows | Retained | Correct | Tied | Reversed | Net |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,684,190,726–3,221,028,870 | 121 | 47 | 49 | 27 | 9 | +40 |
| 3,221,028,871–3,757,867,015 | 102 | 39 | 13 | 19 | 16 | −3 |

Each pair counted here ties on available neighboring cells after
division through 23. All 86 retained squares have disjoint sites.
The two divisibility screens agreed on the top square in each
panel. The first began at 2,829,529,607 with step 19,549,530 and
contained 30 primes. The second began at 3,231,516,647 with step
28,828,800 and contained 27. The steps represented in the retained
sample ranged from 19 to 1,411 times 30,030.

| Panel | Ranking | Squares | Side primes | Out of | Recall | Checks after 719 | Primes per check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First | 23 | 12 | 107 | 264 | 40.53% | 208 | 51.44% |
| First | 719 | 12 | 120 | 264 | 45.45% | 221 | 54.30% |
| Second | 23 | 10 | 94 | 247 | 38.06% | 173 | 54.34% |
| Second | 719 | 10 | 94 | 247 | 38.06% | 177 | 53.11% |

The shortlists shared ten squares in the first panel and six in
the second. At equal cell budgets of 208 and 173, the deeper
ranking gives 112.94 and 91.88 expected hits under uniform subsampling,
versus 107 and 94. Screening all the retained squares took 11.26 ms
at the deeper cutoff and 4.22 ms at the smaller one. These are
single host observations. The second panel gives no evidence of
a per-check advantage.

The first execution stopped before either outcome comparison.
A whole-column assertion inherited from steps divisible by 223,092,870
does not apply at general steps. Restricting it to steps divisible
by the wheel preserves the original test. The [transfer script](prime_thirteen_transfer.py)
then used the original two traversals for all 223 windows, FLINT
and GMP plus [a separate integer replay](prime_thirteen_holdout_check.py)
on the 86 squares. Exact enumeration checked each group's permutation
distribution. Run `python -B prime_thirteen_transfer.py` in the
[offline environment](gfn_discovery_prefix42.md#reproduction).
The final run took 17.17 CPU / 23.78 wall seconds and 104,644,608
peak resident bytes on one low-priority M4 thread. The first
execution used another 7.57 CPU seconds.

## Visual comparison after the density test

Overlay the two retained leaders on the saved square, with the
first center prime on top. Check all four reflections preserving
the axis orientation. Show the unreflected alignment and the
horizontal reflection if it aligns more of the columns surviving
division through 13. Keep the original row order. Mark neighboring
prime overlaps distinctly and exclude the fixed center primes from
the match counts. Use this comparison to explain the geometry only.

## Check prompted by three matching side positions

After horizontal reflection the three squares line up at row 7,
offset +4, and rows 8 and 11, offset −6, counting from one on the
original square. Count how many matches survive in all three squares
when conditioning on divisors through 13, 23 and 719. At each cut
draw the observed number of neighboring primes as a uniform subset
of that square's surviving sites, independently across the three
disjoint squares. Calculate the exact distribution of triple overlaps
twice. For comparison tabulate pairwise expectations at 719 for
all four axis directions, including a reversal of row order. The
leaders and reflections were selected visually. This diagnostic
makes no prospective significance claim.

## Three matches against 3.02 expected

The two new leaders both admit columns at −6, −4, 0, +2 and +6
after division through 13. Reflecting them horizontally gives the
original −6, −2, 0, +4 and +6. The [five-column argument](prime_squares.md#what-remains-fixed-when-the-density-changes)
allows only these two orientations. The 13 central matches follow
from selection. Three other positions hold a prime in all three
squares. Column offsets in the table refer to the original view.

| Row | Offset | Original | First panel | Second panel |
| ---: | ---: | ---: | ---: | ---: |
| 7 | +4 | 15,113,807 | 2,946,826,783 | 3,404,489,443 |
| 8 | −6 | 15,143,827 | 2,966,376,323 | 3,433,318,253 |
| 11 | −6 | 15,233,917 | 3,025,024,913 | 3,519,804,653 |

[Flip the columns or rows on the dashboard](https://lucronn.github.io/prime-grid/milestones/#prime-mirrors)

![Three aligned prime squares with shared side positions in gold](prime_thirteen_mirrors.png)

| Divisors through | Eligible side counts | Shared sites | Mean matches | Chance of at least three |
| ---: | --- | ---: | ---: | ---: |
| 13 | 52, 52, 52 | 52 | 1.936 | 29.87% |
| 23 | 45, 45, 45 | 33 | 1.896 | 28.61% |
| 719 | 26, 29, 23 | 10 | 3.019 | 65.09% |

At 719 the ten shared sites give a mean of
10 × (22/26) × (17/29) × (14/23) = **3.01926**. Under this
shuffle, the three observed matches are typical. For the full
distribution start with the shared sites and thin their count by
successive hypergeometric draws. Independently, the expected
number of k-subsets in the intersection equals the number of
k-subsets of the shared sites times the product over squares
of binom(hits, k)/binom(eligible, k). Recover the mass at k
by subtracting the contributions of all larger sizes. Exact
rational results agree for every count at each of the three cuts.

The pairwise match counts against the original are below, followed
by conditional means after 719. Reversing both axes produces the
largest raw counts. The conditional means also increase when
the eligible columns align.

| Comparison | Original axes | Rows flipped | Columns flipped | Both flipped |
| --- | ---: | ---: | ---: | ---: |
| First panel | 4 / 3.47 | 2 / 3.47 | 5 / 7.94 | 10 / 7.94 |
| Second panel | 4 / 3.09 | 2 / 2.58 | 6 / 6.18 | 7 / 7.21 |

Run [the visual check](prime_thirteen_mirrors.py) and
[the exact replay](prime_thirteen_matches.py) with Matplotlib
3.11.2 added to the same offline environment. Together they took
2.01 CPU / 2.56 wall seconds and peak 141,770,752 resident bytes.
The two panels and the separate higher-magnitude test give a way
to find visually dense examples. They leave the prize forecast
at 93,490.705158 conditional T4-years.

# Can the 13 most similar strips predict the next screen?

## Protocol · December 23, 2026

Use [the released grid](gfn_family_four_lines.md) of candidates
$P=(4z^4)^{2^{21}}+1$, $z=xy$. An occupied cell is the first
address of a distinct 32-bit survivor. Work only with the published
32, 36 and 40 bit cuts. This is a retrospective test. The new
feature overlays entire strips to look for repeated **locations**
of composite eliminations.

* For rows, divide columns randomly into two balanced halves.
  Learn matches on one half and predict only the other half, then
  swap. Repeat with rows and columns interchanged. Use PCG64 seeds
  20261223491 and 20261223492 for the two permutations and random
  peers. Never let the cell being scored enter its own match.
* For a pair of strips use the n jointly occupied positions of
  the learning half. Let b and c count removals from 32 to 36
  bits in each strip, a the common removals. Rank by
  $(na-bc)\sqrt{n-1}/\sqrt{bc(n-b)(n-c)}$, the standardized
  overlap at fixed margins. Require $n\ge128$ and all four
  margins at least 8. Exclude self matches. Round to millionths
  and prefer the earlier strip for ties. Keep the top 13 eligible
  strips or all if fewer. Compare with as many random eligible
  strips sampled without replacement.
* At the withheld coordinate on each peer give +1 to a survivor,
  −9 to a removal and zero to an empty cell. Sum over rows and
  columns together and divide by the square root of occupied
  peer count, scoring zero for no coverage. Rank after rounding
  to millionths. Check match counts separately on sampled strips
  by sets or bit masks and check scores on sampled cells.
* First measure recovery within the same band by ranking the
  occupied cells and checking their own 36-bit status. Then use
  just 36-bit survivors and freeze the predictions before
  loading the 40-bit endpoint. Use the [original strata](gfn_family_four_lines.py)
  and upper-half quotas, with PCG64 seed 20261223493 for ties
  and random lists. Compare with the random peers, random
  selection and direct screen. Report both halves, matched
  means, 19,999 random draws and pointwise 95% intervals using
  9,999 height-block resamples. Shared axes and peers may link
  blocks. The within-band check is descriptive.
* Only the matched-strip score and its complement at 40 bits
  enter the decision. Require ≥1% relative enrichment, block
  lower endpoint above one and one-sided p below .025 to
  replicate on different products. Preserve unresolved
  candidates. Use one low-priority CPU thread, no GPU, later
  cuts or terminal labels.

## Check for exact deductions after the first ranking

The 32-to-36-bit overlay had a measurable within-band excess.
Its next-band excess was only 64.30 survivors. Test whether
the positions of actual known removals permit deterministic
inference when their screening primes are retained.

Hide the intersection of the first withheld row and column
halves. Keep only the other three rectangles of distinct
pre-band candidates. Build one bipartite graph per screening
prime from their hits. Deduce hidden hits via three-edge paths,
via three-edge paths using at least one of the center's 13
matched or random peers, and via arbitrary paths. Use the same
first-fold partners from the earlier band in both experiments.
Check reachability with a separate component computation,
confirm each inferred hit by direct powering, then compare with
the actual hidden cells. Report unique removals, repeated
prime contacts and coverage of the hidden removals on both
released bands. Charge the overlays and graph construction.
This exploratory diagnostic can only justify a saving if
the inferred cells remove work from the existing shared screen.

## What the overlays picked up

The 13 best matching rows and 13 best matching columns helped
reconstruct the same screening band. On the next band random
peers found ten more survivors than the matched peers at equal
quota. The 40-bit result missed all three decision thresholds.

| Cut | Selection | Picked | Passed | Matched mean | Relative gain | 95% block interval on gain | Upper p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 → 36 | Shuffled | 2,525,882 | 2,270,886 | 2,271,262.20 | −.01656% | −.04695% to +.01697% | .86770 |
| 32 → 36 | Random peers | 2,525,882 | 2,271,066 | 2,271,262.20 | −.00864% | −.03561% to +.01740% | .71815 |
| 32 → 36 | Matched peers | 2,525,882 | 2,273,787 | 2,271,262.20 | +.11116% | +.08506% to +.13947% | .00005 |
| 36 → 40 | Shuffled | 2,271,257 | 2,046,314 | 2,046,597.70 | −.01386% | −.04153% to +.01656% | .81080 |
| 36 → 40 | Random peers | 2,271,257 | 2,046,672 | 2,046,597.70 | +.00363% | −.02682% to +.03561% | .41180 |
| 36 → 40 | Matched peers | 2,271,257 | 2,046,662 | 2,046,597.70 | +.00314% | −.02504% to +.03005% | .42290 |

The [ranking replay](gfn_family_four_overlays.py) used four
partitions of 2,675 strips. Every strip had 13 eligible peers.
An occupied cell had 18.61207 votes on average across the
26 peers, versus 18.68047 for random peers. The 343 strata
match parameter height and power of two. The original 49 height
blocks give pointwise uncertainty estimates. The same-band
scores use the other cells' outcomes, so assigning an independent
significance test to that row would overstate the evidence.

At 40 bits the matched excess of 64.30 is .20 shuffle standard
deviations. Its complement had relative gain −.00314%, interval
−.03005% to +.02504% and p = .57825. The top list retained
49.99965% of survivors. It selected 224,595 confirmed composites
and left 2,046,691 survivors outside. Direct screening removed
all 449,336 known composites in this band and could fill every
quota. These measurements concern divisibility at published
cutoffs. Prime yield remains unknown.

## Same-prime paths give exact deductions

Write $u_i=4^{2^{21}}x_i^{2^{23}}$ and
$v_j=-y_j^{-2^{23}}$ modulo the screening prime q. Each
axis value is positive and smaller than q in both bands.
The candidate in cell $(i,j)$ has divisor q exactly when
$u_i=v_j$. Equality propagates along every alternating
path in the row–column graph for **that q**. A path of
three edges is a rectangle with three known hits. Longer
paths can bridge gaps left by unavailable grid addresses.

The [rectangle audit](gfn_family_four_quadrant.py) hid
1,337 rows intersected with 1,337 columns. It used the
other three rectangles to infer hits, with a separate
graph for each q. It compared graph traversal with a
disjoint-set implementation and checked every inferred
divisor directly on the whole product. The original
[independent census](gfn_family_four_even_census_check.cpp)
checked the complete hit lists. Every inferred hit was present.
An address can have several divisors.

| Cut | Hidden candidates | Visible prime contacts | Hidden prime contacts | Distinct hidden removals |
| --- | ---: | ---: | ---: | ---: |
| 32 → 36 | 1,266,337 | 401,846 | 134,727 | 127,828 |
| 36 → 40 | 1,138,509 | 354,188 | 119,063 | 112,968 |

| Visible path rule | First contacts | First removals | Share | Next contacts | Next removals | Share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Three edges with a random peer | 348 | 348 | .2722% | 1 | 1 | .00089% |
| Three edges with a matched peer | 1,299 | 1,297 | 1.0146% | 5 | 5 | .00443% |
| Any three edges | 26,444 | 26,157 | 20.4627% | 150 | 150 | .13278% |
| Any path | 27,269 | 26,966 | 21.0955% | 150 | 150 | .13278% |

Allowing longer paths added 809 unique deductions in the
first band and zero in the second. Even the best coverage
fell by a factor of 159. The first band shows a mechanism
for the within-band association. The table counts the
deductions available from labeled hits, without assigning
the full ranking effect to a single cause.

A hidden hit deduced by any visible path needs another
hit on its row in one of 1,338 visible columns. The
[conditional row argument](gfn_family_four_corners.md#how-much-can-still-be-inferred-deep-in-the-search)
therefore gives an upper bound $\min(1,1338\cdot256/t)$
at $q=1+2^{24}t$ under the uniform generator model.
At $q\ge 2^{84}$ this is below $2.98\cdot10^{-13}$ per
live hit. This model is conditional on the fixed grid,
quadratic signs and the coordinate for 2. Its assumptions
do not give an unconditional bound on future primes.

The [shared screen](gfn_family_four_even_census.md) already
computes an axis key once and joins equal keys. All rows and
columns occur in the visible rectangles. Completing paths
requires those keys or the observed hits and still leaves
112,818 unknown removals in the second rectangle. There is
no demonstrated reduction in the primary test count. Retire
this ranking and path-completion schedule for deep screening.

## Replay

Generate the public file from the [40-bit census](gfn_family_four_even_census.md#replay).
Use its pinned dependencies. Each program rebuilds the earlier
screen. The rectangle audit also rebuilds the final one.

~~~sh
run_overlay() {
  rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
    --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
    --python 3.12 python -B "$@"
}
run_overlay gfn_family_four_overlays.py live.bin
run_overlay gfn_family_four_quadrant.py
~~~

The three SHA-256 digests are the peers, the frozen 36-to-40
selections and the 32-to-36 selections in that order.

~~~text
b6e71b5c7a2e7d48240007ee20c4ec81b5309a0e30529eab271338c378345c70
3f2e539fae50288c2ac5e8263e835834654387d228e9ea6804f458c87f447c06
c95491eeaf122b0545e772b6ef5bb679c316edd0939cf1835472cfea6bc55eb5
~~~

One low-priority M4 thread used 9.51 CPU and 9.85 elapsed
seconds for the rankings, peak resident size 792,215,552
bytes. Features and scoring the later band took 3.28 CPU
seconds. The rectangle audit used 9.12 CPU and 9.29 elapsed
seconds, peak 493,158,400 bytes. First-fold peers took .844
CPU second, graph and component checks .509 and .265 seconds.
The totals include fixture setup and checks. Repeats are
extra. No accelerator or reserved prime results were used.

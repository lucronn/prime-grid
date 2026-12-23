# Matched progression screen for the anchor grid

## Protocol frozen before compiling or timing the screen

The [new grid](gfn_anchor_grid.md) has 2,400 terms per axis.
The hypothesis is that its 225 signed prime powers and a shared
assembly plan pay for its wider keys and more expensive confirmation.
Use the same raw progression indices as the old grid. Position
\(k\) denotes \(q=1+2^s k\), with \(s=24\) for the old grid and
22 for the new grid. Charge the full window including marking,
Euler filtering, lookup, powers, products, tagging, chains, direct
confirmation and collecting hits. Price fixed setup separately.
The primary statistic is the ratio of summed elapsed seconds
over matched raw windows in each of two panels. Also report time
per Euler pass and scalar and depth-rounded warp product counts.
The stationary host control is [arm 3](gfn_complete_screen.md).
Compare counts separately to the [stronger virtual schedule](gfn_balanced_warps.md).

Use Random(20261221562) in order at original bit lengths
73,79,84 then 74,80,83. Draw one 8192-position aligned window
uniformly from each band, with exclusive stop \(5\cdot2^{57}\).
Use both layouts on every window. Warm each once per panel,
then time ABBA and BAAB, reversing initial order on panel two.
A host improvement requires both ratios below one. Also test the
earlier conditional margins 1.147% / 6.059% and recompute them
with the new family's supply and proof charges. Reject on any
arithmetic disagreement. Grant no T4 saving from a host result.

For the new grid put \(n=2^{21}\). Let \(P\) be the product of
the five left field primes, \(X=F_i F_j x\), \(Y=F_u F_v y\).
Compare \(((P/(F_i F_j))/x)^n\) with \(-(4096 P Y)^n\) modulo
q, keeping all right indices in each tag chain. The mask removes
every divisor of x from q. All actual hits imply equality after
multiplication by the complement power. The reverse can fail at
composite positions sharing a factor with P. Directly check
\((4096 X Y)^n=-1\bmod q\) for every tag match. Reduce the two
axes separately before forming the product.

Validate masks against integer gcd and Euler passes against
integer powers. Count any disagreements with FLINT primality
separately. Compare both panels' first and last passing positions
with direct canonical keys times \(2^{87}\) modulo q, including
an independent researcher's precomputed digests for the new grid.
Inject two legitimate hits and a false tag, then force overflow
at capacity one and replay. Bypass Euler at the independently
identified composite k=281476923122178 and require five exact
key matches and zero confirmed hits. Check even residual products
at the true endpoints and on boundary and connected carry inputs.
These windows measure screening cost and correctness. They do
not supply primality labels for the large candidates.

## Additional control after the first timing

Natural confirmed hits were absent in both high panels.
Add a real positive control to exercise every step in the
new key graph and confirmation with unmodified axis values.
Use the first prime \(1+2^{22}k\) with \(k\ge2^{19}\).
This lies in the small-position range of the shared
position constructor. Enter the join directly, bypassing
the specialized high-band Euler gate. Compare hits
against an independent join of direct forward powers of
X and inverse powers of \(4096Y\), then check the whole
base for each pair in integers. Require a nonempty result
and an exact match, including forced overflow and replay
when there is more than one hit. Keep the initial timing
as the primary comparison.

## Competing grids

In a pilot with the two disjoint field sets fixed, allow
both axes to use residuals coprime to three, including even
residuals. Use the [axis construction](gfn_anchor_grid.md)
with \(r=125/100\). Enumerate admissible residuals in
increasing order within lexicographic field pairs. Allow any
residual with largest prime factor at most H. Count distinct
products within each pair of field pairs and sum, since the
four fields identify the two pairs. Taking the smallest
2,560 axis values on both sides at H=103 gives just
4,200,404 distinct products from 6,553,600 pairs (64.09%).
Shuffling each side in succession with Random(21), then
taking 2,560 per side, gave 5,841,702 at H=251 and 6,086,036
at H=379 (89.14% and 92.87%). These grids would need
deduplication and a new dependence argument.

The [prior unique grid](gfn_aligned_grid.py) needs 257
distinct X residual primes, 241 Y primes and eleven fields.
An independent pilot priced 4,613 and 4,820 calls for
the two seed groups, 231 field calls, 35 field products,
588 residual products and 5,120 output products. This
gives 15,407 calls and an estimated 490 warp issues.
The unique large prime on the right side of the new grid
removes duplicates and cuts the seed count.

## Product construction and costs

The [planner](gfn_anchor_screen.py) builds inverse powers
of the 28 left residual primes and forward powers of the
186 right ones. An unmarked field contributes its ordinary
power. Each of the six right fields includes 64, giving
\(64^2=4096\) per right pair. Left seed p above two uses
a byte table indexed by \(k\bmod p\) for \(t=-1/q\bmod p\).
Then \((1+tq)/p\) is the canonical inverse. The mask
guarantees a nonzero entry. The table has 1,475 bytes.
At two, \(2^{-64}R=2^{23}\) with \(R=2^{87}\), saving
the conversion. Start forward seeds at their eighth
power, except for two at its 64th power. Every starting
integer is below R. Even for a starting value above q,
the other Montgomery operand is below q, so the product
is below Rq and one final subtraction suffices.

All high-window positions are below \(2^{84}\).
The square with delayed reduction then stays below 2q.
At both shifts \(q-2=-q^{-1}\bmod 2^{29}\) since
\((q-1)^2\) vanishes modulo \(2^{29}\). Both arms
use the same generic base-two inverse Euler gate and
compare the canonical result to \(R\bmod q\).
Primes in either progression pass because two is a
quadratic residue. The gate admits possible composites.
The [host implementation](gfn_anchor_screen.cpp) changes
only a temporary copy of the constructor for the shift.

Partition the five left fields into a triple and a pair.
Their four internal edges cover a pair inside every
complementary triple. Four edge products, ten triples
and one product of a disjoint triple and pair give all
complements and P. Multiply P into five of the six
scaled right fields. Choose the marked smaller index
and ordinary larger index in every right pair. All
15 pairs now include P once. After the 35 common products
consume the right graph and reuse its slots for the left.
Residual computation greedily shares frequent pairs and
then joins the shallowest available terms in each row.

| Stage | Scalar products | Rounded warp issues |
| --- | ---: | ---: |
| Signed powers | 4,371 | 157 |
| Field graph | 35 | 5 |
| Right residuals | 320 | 14 |
| Left residuals | 618 | 25 |
| Final keys | 4,800 | 150 |
| Total | **10,144** | **351** |

The powers use \(15+27(22)+16+185(19)+11(21)=4371\)
calls. Allocate one warp for inverse starts, six for
forward and one for fields. Shorter ladders stop early.
Each subsequent graph level rounds separately to 32
lanes. The ordered level sizes are 4,10,1,5,15 for
fields, 137,99,55,22,5,2 for Y and 80,232,154,77,
50,11,7,5,2 for X. Against the 13,246 and 419 schedule
these are reductions of 23.42% and 16.23%. This proxy
omits instructions outside the products, partial-warp
setup, register use, barriers and memory costs. The host
uses separate full key arrays. Streaming the right keys
before the left would require at most 879 triples including
slot zero, 2,048 heads and 2,400 links, or 28,340 bytes
before padding, counters, mask and other shared storage.
The packed graph and output codes occupy 23,092 bytes.

## Matched host benchmark

Each panel used three raw k windows and four timed passes
per layout. The old and new plan and mask payloads were
665,752 and 145,563 bytes. Setup took .2162 and .0140
seconds after module loading. The old host control uses
15,364 calls. The smaller published virtual comparison
above is a separate scheduling estimate.

| Original bits | First k | Old passes | New passes | New / old elapsed |
| ---: | ---: | ---: | ---: | ---: |
| 73 | 314081645150208 | 342 | 341 | .674218 |
| 79 | 28845754090479616 | 303 | 275 | .616976 |
| 84 | 654115711337324544 | 290 | 299 | .700379 |
| 74 | 685409733124096 | 320 | 325 | .687900 |
| 80 | 41153708724084736 | 308 | 276 | .608982 |
| 83 | 470246423122157568 | 278 | 303 | .740662 |

Panel one took .531368126 and .352725499 seconds
(142.077 and 96.373 microseconds per pass). The
reduction was **33.6194%**, 1.50646×. Panel two
took .514684333 and .348594375 seconds (142.021
and 96.403 microseconds per pass). The reduction was
**32.2703%**, 1.47646×. Both passed the two old
and two revised host thresholds. These timings came
from a single Apple M4. The same k represents different
moduli, and the six windows have different pass rates.
They provide no T4 timing ratio or global confidence
interval.

The old and new masks left 6,064 and 6,146 positions.
Euler agreed with FLINT primality on every one in these
panels. The joins visited 5,176,611 and 5,110,778 links.
Direct checks rejected all six and two tag matches.
Every window passed the independent masks, pass and
endpoint residue checks. The new grid reproduced all
six independently supplied pairs of SHA-256 digests.
An independent sorted full-key join agreed on each
passing k. Forced tags at the first pass of each window
recovered the two planted signs, rejected a false tag
and discarded partial output on capacity overflow.

For \(q=1180599784559043674113=1107296257\cdot1066200465409\)
the mask passes but Euler fails. Bypassing Euler gave
five equal keys at zero-based pairs (239,61), (861,1143),
(1382,706), (1519,2206), (2063,126). The confirmed count
was zero. At the first low control prime 2199081975809,
the actual, unmodified grid gave seven confirmed pairs
(212,768), (400,495), (608,2265), (1110,504), (1325,2101),
(1797,1755), (1903,1131). All seven matched the direct
power oracle. Capacity six and a fresh replay detected
the overflow and recovered the complete result.

## Even residuals in the carry

The [carry](gfn_aligned_carry.py) uses inverses of
\(4096d\) only modulo the odd unshared fields, all
larger than d. Its lift, dot bounds and fractional
rounding tolerances do not use oddness of d. Keep
\(3\nmid d\) for the witness sign. The [rounding
checks](gfn_aligned_round.py) at both even d endpoints
of every field subset and both multipliers passed
10,560 guarded words and 1,320 arbitrary lifts. The
perturbed floor differed 2,798 times on the tie-heavy
panel. At the physical low endpoint \(d=8525\cdot7658\)
and \(t_2=-t_3=\pm d\), all other terms zero, the exact
integer tie gave deviations −1 and 0, independently
reproduced. At the two actual endpoints all 96 connected
transitions and 16,384 compiled GMP checks passed. Both
multipliers reproduced the 647 versus 762 packed carry
counts, or 2.677823% virtual reduction per square.
A separate 96 transitions at maximum and minimum
residual two-adic valuations passed, including
\(8192\cdot8128\) with valuation 19. Costing these
changes still requires native timing.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_anchor_screen.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_round.py --anchor
~~~

The smoothness and duplicate pilots used 5.42 CPU /
5.51 wall seconds, peak RSS 51,216,384 bytes. The
controller, host screen and added positive control
used 15.81 CPU / 19.77 wall seconds, peak 160,415,744
bytes. Even-carry testing used 6.52 CPU / 9.09 wall
seconds, peak 161,021,952 bytes. The separate old-grid
pilot, direct keys and parity audit used 1.87 CPU /
1.96 wall seconds, peak 24,461,312 bytes. A stopped
pilot had at least 11.92 CPU / 12 wall seconds before
interrupt, final charge and peak unavailable. No GPU,
cloud time or full-size candidate test in these checks.

# Scheduling the reduced square-family screen

**The 116-cut kernel saved 5.5875% of screening CPU time**
against the previous 105-cut square implementation, winning
63 of 64 windows and all four panels. The compiled sm_75
kernel has ten synchronization points and uses 31,928 shared
bytes. Host times give a conditional projection of 93,232.62
T4-years at 83 bits. The adopted campaign estimate remains
93,490.71 conditional T4-years pending native GPU measurements
and a matched test of the three rotated fields.

## Matched experiment

[Timing driver](gfn_family_square_wave_host.py)
· [CUDA screen](gfn_family_square_wave.cuh)
· [Earlier 105-cut experiment](gfn_family_square_host.md)

A uses the incumbent 119 starting powers and measured algorithm.
C uses the 105-cut host graph. D uses the 116-cut device routine
serialized on the Apple M4. Both square arms use 5y on all high
windows. For the same 8,192 positions t, A covers q = 1 + 2²²t
and the square arms cover q = 1 + 2²³t. The 64 archived windows
span 71–83 bits on A and 72–84 bits on C and D. Each arm ran
twice per window in mirrored orders. Timings include masking,
Euler tests, the full joins, conditional confirmations and
result collection. Host setup took 0.539 CPU seconds once.

| Quantity | A | C | D |
| --- | ---: | ---: | ---: |
| CPU seconds | 1.642836 | 2.629624 | 2.482695 |
| Wall seconds | 1.651600 | 2.647941 | 2.492126 |
| High passes per sweep | 19,535 | 19,143 | 19,143 |

| CPU time ratio | Panel 1 | Panel 2 | Panel 3 | Panel 4 | Pooled |
| --- | ---: | ---: | ---: | ---: | ---: |
| D/C | 0.935037 | 0.949433 | 0.946237 | 0.946134 | 0.944125 |
| D/A | 1.499469 | 1.486297 | 1.516690 | 1.543264 | 1.511225 |

The two pass orders give D/C = 0.942686 and 0.945569.
The pooled CPU speedup over C was 1.05918× and the wall saving
5.8844%. The difference includes the 54 fewer retained columns,
larger initial powers, changed product tree and fused data layout.
It measures their combined effect. A won all 64 individual
windows on raw time. The square family covers twice the physical
range per window. Candidate supply, screen depth, full primality
arithmetic, retries and proof costs enter the separate campaign
calculation below.

### Reusing powers and filling warps

The [schedule compiler](gfn_family_square_schedule.py) verifies
the 40-bit mask, then drops the 116 least costly eligible prime
supports from the same ordering as C. The grid has 2,675 rows,
2,600 columns and 247 independent power ladders. It retains
3,612,720 public survivors. The original row ownership and
column identities travel with the compressed grid.

Let P be the product of the 58 large variable primes and
M = 2⁸(5·7·11·13·17)². As in the [square identity](gfn_family_square_dag.md),
the row key for x is (P⁴M/x)ᴺ and the column key for y is
(P⁴My)ᴺ, optionally multiplying y by 5 for the test. All
divisions in these labels are exact integer operations before
modular arithmetic. The key equality at a true hit follows
from x(P⁴M/x) = P⁴M even when x is a nonunit. The terminal
comparison still requires whole-base confirmation.

* For each small prime start at the largest power p^(2^j)
  below 2⁸⁷. Conversion multiplies by a canonical Montgomery
  scale, so the input product is below 2⁸⁷q. Store 2ᴺ, 2²ᴺ,
  2⁴ᴺ and 2⁸ᴺ from one ladder. In the synthetic arm obtain
  5ᴺ and 5²ᴺ from one ladder as well. The sorted ladder lengths
  are 58 at 21, 176 at 19, 12 at 18 and one at 17 squarings.
  One conversion each and a common square loop give 164 warp
  calls. The control needs 170.
* Split 58 squared field labels into 16, 16, 16 and 10. For
  each field multiply its local all-but-one product by the
  complete product of the opposite three groups. Both parts are
  ready by level six. Level seven gives each omission. Level
  eight completes the 178 distinct row brackets.
* Six unused leaves in the 10-field group hold the six factors
  of M. A second copy has space for the column multiplier 1
  or 2 and the optional 5. Multiply these two complete trees
  at level seven, then form the 246 column brackets at level
  eight. A first implementation reused 6,400 = 16 × 400 even
  though 256 × 25 was available a level earlier. Keeping the
  shallower copy reduced the longest path from nine to eight.

| Real 116-cut variant | Products per level | Ladder calls | Other products | Combined warp calls |
| --- | --- | ---: | ---: | ---: |
| Original tree | 147, 87, 56, 31, 8, 5, 9, 17, 161, 170, 178 | 5,245 | 869 | 203 |
| Four groups, earliest | 180, 91, 26, 24, 36, 55, 60, 424 | 5,042 | 896 | 195 |
| Four groups, delayed | 128, 96, 32, 32, 32, 64, 64, 448 | 5,042 | 896 | **192** |

Moving 24 terminal products without readers into the final
level fills its last warp. Other independent products move
strictly before their first reader. Level counts in warps
become 4, 3, 1, 1, 1, 2, 2, 14. These **28** meet the
896/32 lower bound on this fixed graph. The synthetic graph
takes 29 for 900 products. These counts concern calls to the
full modular multiplication and squaring routines in 32-lane
groups. They exclude control, movement, inverse transforms,
terminal tags, atomics and confirmation. The original 105-cut
graph needs 224 combined warp calls. Its delayed version takes
212, including 29 for products after the ladders.

### Fused terminal storage

The first seven levels release each slot after its last
consumer finishes. The ordinary 116-cut layout uses 902
three-word slots on real data, 893 on the synthetic control.
The final phase handles 470 raw values and 303 transforms.
**31 raw and 51 transformed sources** also feed products in
that phase. Move those outputs into 82 extra slots. The
compiler checks each packed destination is unique and any
concurrent reader of that destination is its own writer.
In-place conversion overwrites three words only after their
owner has read them. Each transformed value has one additional
high word.

The last stage uses one common multiply before format selection.
Put 246 transformed products first. The other 57 transforms
occupy indices 448–504. Across 773 entries the 25 formatting
warps include 14 with products, 11 with copies and ten with a
transform on the real arm. The synthetic arm has 12 with
copies since one warp has both products and copies. These
counts overlap. One barrier after ladder generation, seven
after intermediate layers, one after final formatting and
one after insertion give ten.

The 984 slots, 303 high words, four inverse words, 2,675 links,
1,024 heads and 1,024 bitmap words total 7,982 words. Clang
emitted ten block barriers and 31,928 shared bytes for all
three sm_75 launch bounds, with zero explicit local storage
and no unresolved helper. The 256, 320 and 384 thread options
take respectively 11, 9 and 7 iterations of both the row and
probe loops. At two blocks per SM they would have 16, 20 and
24 resident warps. Native register allocation, local spills
and actual occupancy remain open. The desired two blocks at
384 threads need at most 80 registers per thread after rounding.

### Arithmetic checks

The [independent checker](gfn_family_square_schedule_check.py)
rederived ownership, support ranks and the common scale, then
compared 296,912 terminal values on eight schedules with whole
powers. All eight damaged descriptor trials were rejected.
The [sm_75 preflight](gfn_family_square_wave.py) runs the CUDA
arithmetic in serial under Clang undefined-behavior checks.
Seven moduli include a composite sharing 5, 7, 11 and a large
variable field, as well as a prime close to 2⁸⁴. The same 73,850
terminal values agreed with independent powers. Whole-base
confirmation accepted 75 of the 76 apparent matches.

The complete public 40-bit window starting at t = 65,536 gave
21,265 confirmations and **21,252 hits** on D. C had 21,734
confirmations and 21,721 hits. Each set matched the restriction
of all 24,583 independently computed hits to the retained
columns. The replay checked every reported base directly,
compared the pass sets and one full key digest per high window
per arm, and reproduced confirmation counts in the timed runs.

## Price sensitivity and decision

The [supply bound](gfn_family_square_host.md#a-minimum-loss-pruning-rule)
gives mean floor 1,622,316 conditional on the inherited higher
coordinate model. With five jobs of expected shortage reserved
it covers 1,576,898 jobs. At 83 bits, 1,576,360 primary jobs,
3,140,207 retry grants and 274,877,906,944 windows deliver
modeled probability 0.5000891349896002. The expected shortage
bound is 4.94137 jobs. This comparison fixes the depth.

Round the worst panel D/A up to 1.5432639 and transfer that
ratio to the incumbent 70.374079 ms. The hypothetical price
is 108.605776 ms per raw window against a 127.573152 ms tie
at this depth. Include both 25% screening reserves, setup,
worst-list arithmetic and the prior proof and retry charges.
The result is **93,232.623514 T4-years**, 258.081644 below
the adopted 93,490.705158, a conditional 0.276051% saving or
1.002768×. The previous 105-cut projection was 93,303.39.
The two projections are alternatives for a single screen.

| Assumption on D | Conditional T4-years |
| --- | ---: |
| Baseline mixed step | 93,232.62 |
| 0.25% slower mixed step | 93,438.91 |
| 0.5% slower mixed step | 93,645.82 |
| 1% lower terminal yield at the baseline rate | 94,156.79 |

The lower yield needs 1,592,288 jobs, 3,171,860 grants and
an eight-job reserve against expected shortage at most 7.56246.
At nominal yield the mixed step must stay below 5.2855793 ms,
only 0.312652% slower than the incumbent. The next decisive
test is the linked native implementation of the three rotated
fields against the same mixed control. A measured loss above
that margin would consume this screen projection. GPU timing
and independent validation of the transfer are still required.

## Reproduction

Use the [pinned environment](gfn_family_square.md#reproduction)
and the authenticated 40-bit bitmap with digest
f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e.

    python -B gfn_family_square_schedule.py MASK
    python -B gfn_family_square_schedule_check.py MASK
    python -B gfn_family_square_wave.py MASK
    python -B gfn_family_square_wave_host.py MASK

The schedule and checker used 1.27 and 3.30 CPU seconds.
The device preflight used 2.29 CPU seconds. The benchmark
including compilation, direct reference, sanitizers and
nominal price used 27.70 CPU seconds. The subsequent price
stress replay used 1.77 CPU seconds at the observed ratio.
It is now included in the host driver. Peak resident memory
was 188,973,056 bytes. Development and exploratory runs
were additional. All runs used a low-priority single thread
on the M4. No GPU allocation, Colab spending or reserved
outcomes were used.

## Protocol before compiling the schedules · December 23, 2026

Use the authenticated [public 40-bit census](gfn_family_square_census.md).
Remove the first 116 eligible prime supports in [this order](gfn_family_square_prune_bound.py).
Use the 105-cut version as a comparison, with all 2,675 original
rows and original mask indices. Compare the archived product tree
against four groups of 16, 16, 16 and 10 variable primes. Form all
local omissions independently of the products of the three other
groups. Combine the two results once per field. Fit scale factors
in the short fourth group. The target is at most **eight product
levels** including both sets of terminal operands, versus eleven
for the original tree, for both real and synthetic inputs.

Use only ordinary positive multiplication and repeated squaring.
Try larger initial powers below 2^87 on the small-prime ladders,
including early outputs for powers of 2 and 5. Require the two
58-field setups to be identical for both schedules. Compare with
the original ladders as a separate control. At 116 cuts require
at most eight starting warps. Count scalar products and issued
32-lane product warps per level, ladder squares including partially
occupied warps and all transforms. Count the actual row and probe
iterations at 256, 320 and 384 threads. Favor a shorter schedule
only when the total full-product warp count including ladders
does not increase relative to the original tree with original
ladders. Report components and any increases separately.

Reserve 1,024 heads and 1,024 direct bitmap words, 2,675 links
and four inverse words. Use three words per ordinary operand,
four per transformed operand and ten-bit input slots as in the
[earlier screen](gfn_fourth_wave.md). Compile the product descriptors,
track the last consumer of each shared slot, prohibit same-level
overwrites, check every terminal term after reuse and count
barriers. Require <=32 KiB per block. Fitting two blocks of 384
threads additionally needs at most 80 allocated registers per
thread. Treat that register bound as an open compiler check.

Reconstruct the exact integer labels of every operand using the
encoded descriptors, including the synthetic multiplier 5. Check
all final keys independently on low and high moduli, including
composite moduli and extremes through 84 bits. Test damaged
descriptors and retain explicit failure cases. One low-priority
M4 thread. Use no reserved labels, GPU allocation or timing
credit. Keep delivery, screening and arithmetic pricing unchanged
until measured. This experiment concerns the per-pass schedule.

## Follow-up after the first compile

The eight-level 116-cut candidate takes 31 product warps plus
164 ladder warps. The last level has 424 outputs. At the minimum
depth these are all forced there by their longest paths. The
remaining levels need at least ceil((896−424)/32) = 15 warps.
Try delaying independent terminal products on level 1 and local
omissions on level 5 to reach the resulting 29-warp lower bound,
also on the 105-cut and synthetic controls. Require no added
shared storage beyond 32 KiB and no extra product.

Then fold formatting into the final product stage. Only write
over a source when no other thread reads it during that stage.
Use new slots for the exceptional sources. Include the copying,
transforms, packing and warp rounding of distinct routines.
Require at most ten block barriers including hash insertion.
Build a sm_75 PTX test on the 116-cut layout. Verify the actual
serialized device routines with integer references, both
multipliers, nonunit inputs and an undefined-behavior check.
Inspect shared and local allocations and unresolved helpers.
No throughput credit from this preflight.

### Correction before final layout

The 15-warp argument holds only when the **set** of last-level
products is fixed. Extra terminal products from the first seven
levels could also use the 24 empty lanes in level eight. For the
116-cut real graph, try moving 24 independent raw products to the
last level for 448 + 448. This would attain ceil(896/32) = 28
warps unconditionally for this graph. Preserve the 29-warp path
for the 900-product synthetic graph and both 105-cut controls.

## Matched host replay after the seven-modulus preflight

The sm_75 frontend reports ten barriers and 31,928 shared
bytes. The serialized code matched 73,850 terminal keys and
75 confirmed hits. Test the whole window next. Reuse the
[host design](gfn_family_square_host.md) with A the incumbent,
C the earlier 105-cut implementation and D the fused 116-cut
kernel serialized on the M4. Use the same four 16-window
panels and mirrored orders. Include the 8,192-entry mask,
Euler test, all passing joins, final checks and hit collection.
Exclude preparation and the untimed audit. Check the public
40-bit hit set against direct powers, and the key digests of
one pass per high window per arm. Reproduce check counts in
both timed orders. Preserve the synthetic high multiplier of
five. Do not observe real high-band candidate outcomes.

Use pooled and per-panel D/C and D/A CPU ratios. D must beat
C in all panels to claim a replicated CPU gain. Even a gain
would require actual device and connected arithmetic tests.
At the nominal 83-bit depth a five-job shortage reserve is
certified for D. Check the raw-price threshold for that fixed
depth. If transferred D/A exceeds the break-even price,
retire the extrapolation. Retain any positive transfer result
only as a sensitivity. Keep the measured incumbent price.

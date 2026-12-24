# Reusing the boundary between consecutive primality-test squares

## Protocol before timing · December 24, 2026

A [shared screening list](gfn_family_four_sign_joint.md) uses a
single small modulus for millions of inputs. The main Euler
chains have distinct large moduli. The [common exponent](gfn_common_multiple.md)
and [copying a group of residue planes](gfn_family_five.md)
had severe limits. Try sharing the **linear** work between
successive squares of one test. Every inner step must produce
the same numerical state in all eleven fields and parity,
with the normal representation at verification boundaries.

* Compare the existing [four-column carry](gfn_family_four_sign_carry.md)
  and signed-octet square on the M4 to two changes on the same
  chain. First keep contiguous branches of the transform together,
  including the signed terminal squares. Then merge the next
  square's two opening transform layers into the carry. Move the
  three fixed rotations into the output coefficients. Return to
  ordinary residues whenever control leaves a run. The second
  change can eliminate 176 MiB of logical image accesses per
  internal transition at 2,097,152 words.
* On the three [matched scalar fourth powers](gfn_family_four_sign_visits.py)
  and three signed inputs, compare to the original implementation
  in all fields. Include odd and even depths, both bit values,
  extreme midpoint draws, lengths one and two, interrupted runs
  and checkpoint restore. For the shortest cases compare to
  independent integer arithmetic after every step. Test the
  intermediate transformed representation against explicit
  splits modulo each field and check the signed lane envelopes.
  Include undefined-behavior checks. These are forward tests
  of known prefixes without classifying any target.
* Use 131,072 words for a timing pilot on the middle scalar
  and middle signed geometries. Compare the original, 8,192-word
  branch grouping, merged forward carry alone and both. Warm
  the input using the actual leading exponent bits. Balance
  the order with eight blocks of four real updates and check
  every endpoint. Choose the fastest pooled CPU variant improving
  both CPU and elapsed time across both cases in aggregate.
  Require the same primary outcome on two separate full-width
  controls at weights zero and two with opposite leading orders
  before claiming a full-width reduction. If no variant wins
  the pilot, examine a full-width pair only for an independently
  justified memory effect.
* At target width run twelve paired blocks on each input.
  Begin timing after 30 updates and include the cost of starting
  and stopping the representation in every block. Require at
  least nine wins on each clock, lower pooled cost for either
  arm leading and a 3% CPU saving on each input. Check all
  states at every block end. Include a restart. Price setup,
  input, recovery and verification separately. These trials
  estimate the cost of the primary squares. The complete
  [checked visits](gfn_family_four_sign_visits.md) are a
  separate comparison, required before transferring any gain
  to checked chains. No GPU throughput inference.
* Use one low-priority M4 thread, no accelerator or cloud time
  and only the previously published candidates. Preserve the
  later outcome sets and the working discovery probability.

### Second protocol after the first full-width failure

The combination of branch grouping and carry merging saved
.35% elapsed pooled at full width. Both individual cases
failed the decision. The small pilot had saved 6.1%. On the
scalar fourth powers, the radical term vanishes. The carry can
move along one row of eleven arrays instead of revisiting
four distant stretches in each array. Try that alone with
the same bridge and projection, and with shorter formulas
for the remaining constant products. Leave the signed
candidate family on the earlier path.

* Preserve the original signed-octet field transform. Compare
  the regular carry, a direct single-row stream with matching
  precomputed coefficients, and a stream using signed inverse
  outputs, rotations for the fixed fields, and signed interior
  emissions. Compare every internal step modulo the field,
  K, d, projection, h, parity and canonical boundaries. Include
  the same direct convolution checks, seed wrap and damage tests.
* Use the middle scalar control for the 131,072-word pilot.
  Match precomputed weights on all paths. Retain the fastest
  alternative improving both clocks. At full width compare it
  against the cached control on the same cases and timing
  criteria as the first test. Time a third full-width scalar
  case with a different prefix segment if both pass. With
  success check the selected path in independent visits with
  normal sample spacing and the original verification programs.
  Include actual setup costs. Record each failed trial.

### Checked visits before running the matched replays

The two full-width trials passed 24/24 pairs. On 4,096 words
repeat the earlier three [scalar controls](gfn_family_four_sign_visits.md)
in both orders with fresh primary and verifier state. Use the
same second-row optimization throughout. Compare the original
optimized square, the precomputed-weight control, and the
single-row stream with signed residues. Charge plan preparation,
draws, all samples and equations, recovery and decode within
each visit. Retain only if the new primary and total visit
time improve for each control and clock in both orders
relative to both references, with at least 5% pooled visit
savings versus each. Require all independently checked raw
states and integer audits. The amount of verifier overhead
on these short visits exceeds that of a full span.

### Target-width verification before the connected run

Both 4,096-word timings failed. The opposite signs of the
full-width primary results and reduced visits may depend on
the working set. Directly measure a **full-width** prefix
with two check rows using the previous [paired visit](gfn_family_four_sign_connected.cpp).
Use the middle scalar selected for confirmation, then the
first scalar in reverse order if it passes. Compare cached
weights with the linear fast path on 12 pairs of 12 updates
after a common 30. Pay the complete cost of both original
check rows, setup, draws, restore and decode on each arm,
using shared samples only after full state equality. Use
the 30 then 48 interval schedule and a restart after 78.
Require 9/12 wins, lower totals with either leading order,
5% CPU saving on squares, and positive savings on charged
visits on both clocks. Test the same program on 64 words
with separate GMP powers before full width. Keep the
4,096-word failure as a separate result.

## Two ways to reuse the boundary

Use $P=(4z^4)^{2^{21}}+1$ and write $C=4z^4$. The forward
chain under test starts at 3 and consumes the remaining bits
of $(P-1)/2$, squaring at every step and multiplying by 3 on a
one. The [driver](gfn_family_four_sign_seam.py) extracts the
leading bits twice with directed arithmetic. Each scalar case
has its own exponent. The labels 0, 1, 2 below refer to the
[three matched inputs](gfn_family_four_sign_visits.md), in
order $z=609837546164,589428981388,589422391597$. Their
exponent lengths are 332,605,237, 332,193,297 and 332,193,162.
All three use the scalar unit weight zero.

### Merging two forward layers

The [opening](gfn_family_four_sign_seam.h) multiplies each
of the four quarter outputs by a different constant. Absorb
the constant into each coefficient of its linear emission
before centering that coefficient. With $\theta$ the first
transform root, $\alpha$ its square root and
$\alpha\theta$ the other child root, use multipliers
$1,\alpha,\theta,\alpha\theta$. If A,B,D,E denote these
preweighted outputs in order, the opening gives

$$
 (A+D)\pm(B+E),\qquad (A-D)\pm\theta(B-E).
$$

Expanding gives the [two opening layers](gfn_family_four_sign_radix4.h)
on the original outputs, with one remaining rotation per
four words. All four inputs are bounded by $.949q$ by the
[emission bound](gfn_family_four_sign_carry.md#three-types-of-dot-product).
The largest immediate sum is below $1.898q<2^{31}$.
Use the [signed center](gfn_family_four_sign_single_center.md#uniform-bounds-for-the-exceptional-lanes)
for A plus or minus D and for B plus E. A centered value
has magnitude below $.56q$. Rotation of x has magnitude
at most $q/2+|x|q/2^{32}$ so all four outputs are below
$(.56+.5+1.898\cdot.258)q<1.55q$. The next split gives
at most $(.56+.5+1.55\cdot.258)q<1.5q$, restoring the
earlier envelope. Any adjusted rotation before that split
also reduces the bound. The parity plane stays in ordinary
coefficient order. A run ends with canonical images.

The [branch schedule](gfn_family_four_sign_tiles.h) restricts
each layer's group interval while preserving its global root
indices. At full width with 8,192 words per tile there are
256 tiles of 1,024 octets. After the outer splits, do the
remaining five paired splits, the [terminal](gfn_family_four_sign_lanes.h)
and their five inverse pairs before moving to the next tile.
At odd depths there is also a final binary layer. The
subtrees use disjoint contiguous data. The tile cap changes
the schedule of accesses. Eliminating the first two layers'
separate pass removes $2\cdot4\cdot11\cdot2^{21}$ bytes
of logical accesses per internal transition. Physical traffic
depends on caching and the surrounding operations.

### Consecutive scalar columns

The [single-row implementation](gfn_family_four_sign_linear.h)
uses the same [lift](gfn_family_four_sign_resident.md#what-changed).
In scalar arithmetic the radical coefficient vanishes, so
no carry uses a distant quarter. Read one four-word packet
in each of the eleven arrays. Keep the six differences and
the preceding h packet. Only their last lanes feed the
next packet. Preprocess the last packet and negate the
delays before the first column to implement the negative
wrap. A dummy predecessor affects only lane zero of this
seed packet. Both inputs needed by the true last lane
are present. Retain the two range checks for every real
column, the prescribed midpoint draws and the exact low
parity. The ordinary stream changes only the access order.

For the faster stream write $R=2^{32}$ and let $T_c(x)$
be the [vector rotation](gfn_family_four_sign_vector.h) by
a constant c. With g equal to the nearest integer to
$2^{31}c/q$, the instruction sequence gives

$$
T_c(x)=cx-q\lfloor xg/2^{31}+1/2\rfloor,\qquad
|T_c(x)|\le q/2+|x|q/R .
$$

The rounded high product uses a signed saturating
instruction. Its saturation case would require two most
negative inputs, impossible for these nonnegative slopes.
All low additions and products use arithmetic modulo R.
The final signed values are unique within their proved
intervals. In particular, negative values pass between
steps via vector reinterpretation of the stored words.

* Leave the inverse outputs signed with magnitude below q.
  Recover the first five exact centered residues by comparing
  with $\pm\lfloor q/2\rfloor$. The bridge still gives a
  lift L of magnitude below $.822q$. The raw difference
  has magnitude below $1.822q$.
* In each fixed field, the transferred digit is congruent
  to $CL+x$ with x the preceding raw difference. Use
  $T_C(L)+x-q\lfloor x/2^{30}+1/2\rfloor$. The approximate
  center of x is below $.57q$ since the rounded quotient
  has magnitude at most two and these fields are within 3%
  of $2^{30}$. The total is below $1.283q$. Comparing to
  both exact half-prime cutoffs and adding or subtracting
  q once gives the **unique** centered digit. The six digits,
  level and 52-bit projection are thus identical to the
  original integer calculation.
* In the first five outputs take the delayed h outside
  the high-word reduction. With $H=2^{27}$, $M=2^{18}$ and
  $B=552000000$, the result has magnitude in units of q
  below $1/2+(6B+M+H)/(2R)+H/1050000000<1.031$.
  In the last six let $a=1$ or 3, $V_q=V/q$ and
  $w=-aV_q/M\bmod q$. The output uses
  $T_w(v)-T_C(h)+h_{\rm prev}$. Subtract the two
  quotient estimates before multiplying by q once.
  Its magnitude in units of q is below
  $.629+.53125+.128<1.289$. Both forms fit the next
  forward transform's input range. At the end of each
  run center and make positive before sampling or saving.

This path shares the field-wise reduction of two terms and
carries signed outputs into the next step. It never supplies
a signed array to the merged opening. Both algorithms restore
the ordinary representation at their public boundaries.

## Measured primary work

The first pilot took .361444, .359534, .342194 and .339415
elapsed seconds in the order original, grouped branches,
merged opening, and both. The combined implementation
included cached weights, while the original rebuilt them.
At full width the elapsed times for the original and
combined were 7.625011 and 7.567300 seconds on input 0,
then 7.546473 and 7.550764 on input 2. Wins were 6/12 and
5/12 on both clocks. The 6.095% pilot reduction became
**.352%** pooled. Retire this combination for this schedule.

In the scalar pilot all three paths used precomputed weights.
On the same 24 updates the four-quarter implementation took
.140040 CPU / .141128 elapsed seconds, consecutive columns
alone .127639 / .127893, and the fast stream .119044 /
.119208. This selected the fast stream. The [timing harness](gfn_family_four_sign_seam.cpp)
then compared it against the four-quarter control on two
inputs followed by one confirmation. Each row times 72 real
updates, in twelve blocks of six. The first two start after
30 updates and the confirmation after 60. Every first plane
had 2,097,152 nonzero entries at the start of timing.

| Input | Control CPU | Stream CPU | Control elapsed | Stream elapsed | Elapsed reduction | Wins CPU / elapsed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 7.656460 | 6.646393 | 7.668826 | 6.652636 | 13.251% | 12 / 12 |
| 2 | 7.623624 | 6.633878 | 7.649265 | 6.645781 | 13.119% | 12 / 12 |
| 1 | 7.593016 | 6.641800 | 7.596254 | 6.646234 | 12.506% | 12 / 12 |
| Pooled | 22.873100 | 19.922071 | 22.914345 | 19.944651 | 12.960% | 36 / 36 |

Each case passed the order and cost thresholds. These figures
exclude setup, warmup, state comparisons and checkpoints.
Setup including input took .075513, .063671 and .083730 elapsed
seconds. Building the extra tables took at most one microsecond
elapsed as measured. Warmup took 3.200994, 3.146331 and
6.313986 seconds and the two restorations together .081860,
.073594 and .078812 seconds per case. Both arms started from
the same warm state and kept separate images and parity.
They shared the plan, draws and scratch. All block endpoints
and both restorations in each case matched exactly.

### Independent visits on 4,096 words

All three controls passed the integer and endpoint checks
in both orders. Both timing decisions **failed**. The
[independent visits](gfn_family_four_sign_visits.cpp)
and [integer driver](gfn_family_four_sign_visits.py)
used the original 12,640 updates per input. This comparison
has separate primary states, two check programs, restore,
draws and decode in each visit. The check rows retain their
earlier arithmetic in all arms. Times below include setup.

| Order | Clock | Original | Cached | Fast stream |
| --- | --- | ---: | ---: | ---: |
| Forward | CPU | 7.285561 | 7.213819 | 7.384094 |
| Reverse | CPU | 7.337503 | 7.359833 | 7.425842 |
| Forward | Elapsed | 7.358884 | 7.283316 | 7.777369 |
| Reverse | Elapsed | 7.413673 | 7.447672 | 7.622337 |

On this reduced ring the fast stream used 4.54% more elapsed
time than the cached path. Even the primary-only comparison
lost against cached weights on both clocks in both orders.
The difference between the working sets gives a reason to
measure at the actual width. The comparison by itself cannot
identify which memory or instruction costs caused the change.

## Checked prefixes at 2,097,152 words

Both inputs passed the timing rule on both clocks. At full width
the two charged elapsed totals fell from **110.837815 to 106.459016
seconds**, a 3.951% saving or 1.04113×. Here each arm runs 144
timed updates on each input, starting after 30 shared cached
updates. The table separates these timed primary updates from
the charge with verification. Input 1 has 100,000,148 decimal
digits and input 0 has 100,124,154. Their Euler powers would
need 332,193,296 and 332,605,236 updates respectively.

| Input | Clock | Cached primary | Stream primary | Primary saving | Cached charged | Stream charged | Charged saving | Primary wins |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 15.511923 | 13.572090 | 12.505% | 52.743918 | 50.806179 | 3.674% | 12/12 |
| 0 | CPU | 16.840026 | 14.362645 | 14.711% | 55.849098 | 53.369219 | 4.440% | 12/12 |
| Both | CPU | 32.351949 | 27.934735 | 13.654% | 108.593016 | 104.175398 | 4.068% | 24/24 |
| 1 | Elapsed | 15.630642 | 14.047358 | 10.129% | 53.554435 | 51.973254 | 2.952% | 11/12 |
| 0 | Elapsed | 17.446489 | 14.651363 | 16.021% | 57.283380 | 54.485762 | 4.884% | 12/12 |
| Both | Elapsed | 33.077131 | 28.698721 | 13.237% | 110.837815 | 106.459016 | 3.951% | 23/24 |

With the cached method leading, the primary elapsed savings
were 13.005% and 17.410%. With the stream leading they were
7.277% and 14.596%. The 12 pairs per input share hardware and
consecutive arithmetic states. Treat these as paired observations
on two prefixes. The 12.960% result above used different block
lengths, boundaries and three inputs. It overlaps these prefixes.

### What the checks cover

The [connected comparison](gfn_family_four_sign_connected.cpp)
keeps distinct primary images and parity for the two methods.
All eleven images and parity matched after each block of twelve.
Both checkpoints restored at 78. The two original verifier
machines used the agreed states at 30, 78 and 126 and checked
the stream's decoded endpoint at 174. The two equations passed.
On input 1 the checks used 96 squares and 26 products. On input
0 they used 97 and 27. The separate 64-word controls checked
each endpoint by a full GMP power under sanitization. All
target primalities remain open.

The charge assigns the full shared elapsed cost of setup, plan,
prefix, draws, checks, decode and verdict to each method. Each
pays its own checkpoint capture and restore. The check steps
alone cost 32.900660 and 34.252733 seconds, about 61% of the
pooled cached charge. The two charged times reconstruct what
each path pays from one paired run. They exclude external
exponent and program preparation, buffer and recovery-table
setup outside the timers, harness comparisons, deliberate
corruption checks and teardown. The shorter intervals here
give verification a much larger share of the work than in
the [long replays](gfn_family_four_sign_spans.md).

This confirms a host optimization for short full-width scalar
prefixes. A transfer to the [T4 implementation](gfn_family_four_sign_device_delta.md)
would require a separate comparison. Its aligned radix already
removes parts of this host carry. The 93,490.705158 conditional
T4-year [campaign](gfn_family_intervals.md) at .500089126765061
modeled delivery gets zero credit. A decisive next check is
to identify which repeated carry operations actually exist
in that device implementation and price only their reduction.

## Reproduction and resources

Run the [single-thread probe](gfn_family_four_flags.md#reproduction)
on Apple silicon. The drivers check arithmetic with assertions
and print timing decisions separately. The reported CPU and
elapsed seconds below include builds for each listed invocation.
Pilots, controls and repeated runs outside this table cost extra.

| Run | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Grouping and merged opening pilot | 7.44 | 8.25 | 269,516,800 |
| Grouping and merged opening, two full inputs | 40.28 | 40.37 | 383,762,432 |
| Scalar pilot | 6.71 | 7.55 | 276,725,760 |
| Scalar full pair | 38.48 | 38.58 | 383,795,200 |
| Scalar confirmation | 24.03 | 24.21 | 383,418,368 |
| Independent reduced visits, forward | 28.82 | 30.12 | 280,936,448 |
| Independent reduced visits, reverse | 25.69 | 26.46 | 223,199,232 |
| Full verification, input 1 | 72.32 | 74.69 | 1,370,095,616 |
| Full verification, input 0 | 77.37 | 79.66 | 1,246,396,416 |

~~~sh
probe gfn_family_four_sign_seam.py
probe gfn_family_four_sign_seam.py --full 3
probe gfn_family_four_sign_seam.py --linear
probe gfn_family_four_sign_seam.py --linear --full 2
probe gfn_family_four_sign_seam.py --linear --full 2 --confirm
probe gfn_family_four_sign_visits.py --linear
probe gfn_family_four_sign_visits.py --linear --reverse
probe gfn_family_four_sign_seam.py --checked 1
probe gfn_family_four_sign_seam.py --checked 0
~~~

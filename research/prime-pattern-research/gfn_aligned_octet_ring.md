# Carrying the six fixed-field sources across a cooperative tile

## Protocol before compilation · December 21, 2026

The [five-factor carry](gfn_aligned_octet_carry.md#the-two-shortened-rows)
saves operations by forwarding six fixed-field source words
in addition to the eleven quotient words. Seventeen complete
planes of 544 signed words and the [48 slope slots](gfn_ring_arithmetic.md#warp-transfer)
would need 37,184 bytes. The cooperative kernel can use
32,768 bytes per block. Compare three routes on the
[5,300-key grid](gfn_aligned_octet_quota.md).

* Restore the diagonal locally, using eleven shared planes.
* Retain all six source edges in registers across tiles and
  exchange their predecessors through six warp shuffles.
* Use [rows of 33](gfn_ring_banks.md#ownership-and-bank-proof)
  for the quotients and four sources, leaving just two
  sources to shuffle. Keep the row layout common to the
  three variants. The original row timing failed its
  [native pilot](gfn_ring_rows.md#result), so compare
  against the original address layout too.

Try moving the sign of each incoming record at physical
position zero to the single bootstrap for that row.
The last coefficient and its predecessor have ordinary
positive indices when generating that record. Require
bitwise equality with ordinary signed emission and slope
use for both multipliers, including first and last tiles
and nonzero scratch addresses mapping to physical zero
or vice versa as applicable. Test every physical tag and
damage the source, wrap and edge schedules deliberately.

Use the actual [fixed-30 transform](gfn_aligned_octet_shift.md)
with the shortened roots, generated carry and cooperative
column adapter. Compare Clang virtual sm_75 bodies for
both multipliers at the live radix endpoints. Include the
one-time bootstrap separately from the repeated tile work.
Require no virtual local storage or calls, no increase in
per-block shared allocation or regular barriers, and a
smaller repeated carry instruction count than the local
version before preferring a forwarded version. Check the
old packed control under the same conventions. Native
spills, occupancy, sustained timing and elapsed savings
are separate measurements. No cloud allocation or prime
labels for these tests.

## Refinement after the first compiler probe

At the lower endpoint the three scalar layouts gave identical
line counts between the regular tile markers after moving
the wrap. Test a different prediction using the same
[aligned records](gfn_aligned_round.py) as the ordinary
kernel. Four-word vectors may remove enough shared operations
to recover a forwarded advantage. Keep all three scalar arms,
plus the original addressing and the original wrap location
as controls. Try one and three shared sources as well, making
12 or 14 shared words per slot. Use the smallest count of
repeated instructions across both endpoints and multipliers
only as a diagnostic. Check the actual emitted access widths.
Compare the local version with exactly the same packing.
If multiple forwarded versions tie, prefer the one with
fewer persistent shuffle values. Assess any storage and bank
trade-offs before selecting the replay.

## Replay choice before arithmetic testing

The fastest repeated block by the static count was the
packed one-source version at 658 and 660 instructions.
It uses five retained sources and one retained slope.
Build this actual generated code on the host. Exercise all
\(2^{21}\) physical coordinates at both survivors and for
both multipliers. Retain the original wide stride for the
last tile and the last two bootstrap reads and use the
three rotating narrow addresses. Compare bitwise with the
sequential signed carry fed by independently generated
coefficient tags. Guard each input by construction. Check
both the outgoing source records and the actual shuffles.
Poison the unused slots. Include counterfactual wrong
wrap, stale seam and damaged source records. Test bank
widths and address disjointness separately.

## Layout and sign proof

For each of the 16 warps let \(r\) be 33 times its index.
On an even tile write the 32 records to \(r+1,\ldots,r+32\)
and read the predecessors at \(r,\ldots,r+31\). On an odd
tile write the first 31 to the same addresses and the last
to r. Read \(r+32\) first, followed by \(r+1,\ldots,r+31\).
The incoming edge and outgoing edge are disjoint, and
a full warp barrier separates the stores and loads.
The [original column lifetimes](gfn_ring_indices.py) and
129 grid synchronizations apply. All in-place input reads
precede the warp barrier and the emission. Each narrow
row has exactly one owner.

Initialize using the last two positions before the row,
reduced modulo \(n=2^{21}\). The even lane supplies the
earlier slope and the odd lane generates the last quotient
at an ordinary positive position, including for row zero.
The bootstrap uses a warp barrier between them. For row
zero only, negate the outgoing slope, eleven quotient
residues and any forwarded sources before saving them.
The [signed bounds](gfn_aligned_octet_carry.md#the-two-shortened-rows)
exclude the minimum signed word. The previous diagonal
is linear in the previous source and quotient, so both
terms change sign exactly. The incoming slope is negated
before scaling and flooring. Thus neither sign decision
needs to run again in a regular tile. A block barrier
follows the bootstrap before the other warps read its seeds.

Let s be the number of source words stored with the eleven
quotient words. For each remaining source take the same
shuffle as the [packed slope](gfn_ring_arithmetic.md#warp-transfer).
Lanes 0 through 30 send their current value while lane 31
sends its previous value. Lane j receives from
\((j+31)\bmod32\), using the full warp mask. Every lane
retains its current value. Only lane 31's retained value
matters later. The bootstrap writes \(16(6-s)\) seed
words separate from the 48 slope slots and 528 records.
The sizes are
\[
 4\big(48+528(11+s)+16(6-s)\big)=23808+2048s
 \quad\text{bytes}.
\]
For s = 0, 1, 3, 4 this gives 23,808, 25,856, 29,952
and 32,000 bytes. Local restoration uses 23,424 bytes.
The 32 KiB column array determines the size of the union
in every case. The original layout with all six sources
in shared planes fails even after changing to rows of 33.

At width w in 32-bit words, each consecutive group of
\(32/w\) lanes maps to all 32 banks once. The uncommon
address differs by 32 slots from the one it replaces.
The [slot test](gfn_aligned_octet_exchange.py) exhausts
528 slots and 12,288 regular requests across both directions,
all 128 tiles and widths 1, 2 and 4. This counts ideal
shared requests. Wider instructions still have multiple
subrequests. A packed one-source record has three
four-word vectors, giving twelve subrequests in each
direction versus eleven for the local arm.

## Compiler results

The [generator](gfn_aligned_octet_ring.py) uses the same
aligned field order as the standalone kernel. It adds
the [cooperative adapters](gfn_ring_t4.py) for columns
and emission. The scratch address is independent of the
logical position. Two inline assembly comment markers
with memory clobbers delimit the repeated section.
The table gives static instructions between markers and
in the complete virtual sm_75 kernel, including the
bootstrap, column branches and grid stub. Whole-body
counts include mutually exclusive paths. The markers
can affect scheduling. The old control is the shift-four
[32-bit slope](gfn_ring_arithmetic.md) on the earlier
fields. Both new surviving endpoints gave identical counts.

| Path | Regular 1 / 3 | Whole 1 / 3 | Indexed shuffles | Shared words each way |
| --- | ---: | ---: | ---: | ---: |
| Old, original addresses and wrap | 769 / 770 | 4236 / 4237 | 1 | 11 |
| Old, packed rows and signed seed | 739 / 740 | 4218 / 4219 | 1 | 11 |
| Local, original addresses and wrap | 699 / 701 | 4113 / 4116 | 1 | 11 |
| Local, rows and ordinary wrap | 701 / 703 | 4117 / 4120 | 1 | 11 |
| Local, signed seed | 665 / 667 | 4094 / 4097 | 1 | 11 |
| Local, packed | 669 / 671 | 4095 / 4098 | 1 | 11 |
| Forward 0, scalar | 665 / 667 | 4106 / 4109 | 7 | 11 |
| Forward 4, scalar | 665 / 667 | 4094 / 4097 | 3 | 15 |
| Forward 0, packed | 669 / 671 | 4107 / 4110 | 7 | 11 |
| Forward 1, packed | **658 / 660** | 4087 / 4090 | 6 | 12 |
| Forward 3, packed | 660 / 662 | 4084 / 4087 | 4 | 14 |
| Forward 4, packed | 664 / 666 | 4087 / 4090 | 3 | 15 |

All regular sections used one barrier. The row versions
had five block and two warp barriers over the whole body
including the grid placeholder. The original used six and
one. No virtual local access or call appeared. The mixed
one-source arm saves 7/667 = 1.0495% against the shortest
local regular block, or 11/671 = 1.6393% against packed
local. The larger change in the local arm came from
moving the sign, saving 36/703 = 5.1209% on multiplier
three. The one-source version carries six live words
across the loop and uses two more than the three-source
version. Native allocation, register spilling and time
could reverse this order.

A further check used the last case of `survivor_examples()`,
the worst certified denominator at (2466,0). The one-source
body gave 658 / 660 again. Repeating `kernel_bodies` on the
same `pack(ring(1), 1)` without the comment markers reported
the same 4,087 / 4,090 whole counts, six indexed shuffles
and five block and two warp barriers. This checks static
counts only.

## Signed replay of the one-source version

The [host fixture](gfn_aligned_octet_exchange.h) extracts
the actual generated initialization, seed loads and advance
body. Use
\[
 v_i=(-1)^{\lfloor i/2\rfloor}
 (1+((1054597i+5123)\bmod n)),\qquad
 c_i=v_i\lfloor .495Q/n\rfloor .
\]
The multiplier is odd, the common unit is coprime to Q
at both endpoints and every q exceeds \(2n\). The input
residues of distinct positions are therefore distinct in
every field, with \(|c_i|\le.495Q\). Apply the inverse scale
\( (n/8)R^{-5} \), alternating signed representatives and
mt19937(2026122197+A) midpoint draws for multiplier A.
Supply the last tile through the wide work array and
poison the corresponding narrow input. Exercise every
scratch rotation, including the 127 later positions that
reuse local offset zero with a positive physical index.

The CPU executes each warp in increasing lane order. Each
shuffle returns the preceding send, with the saved lane-31
state at lane zero. Check the actual lane-31 send against
that saved value on all six calls. The serial order respects
the disjoint edge slots and the read dependencies after
the barriers. The reference computes a fresh per-position
input with unit stride, bootstraps the two preceding lifts
directly and carries sequentially with the physical sign.
It shares the arithmetic with the trial. Compare the signed
predecessor slope, all 17 previous and current words and
the final output bitwise. The separate [integer replay](gfn_aligned_octet_second.md#physical-result)
tests the arithmetic itself.

Both endpoint radices and both multipliers passed all
8,388,608 positions and **92,274,688 emitted words** under
UBSan. At each of 262,144 seams, suppressing the sources,
substituting a record one tile older and passing poison
each changed the output. Reversing the wrap changed all
44 checked residues. The host orders disjoint warps
serially and models the transfers. Real device barrier
behavior, allocation and timing remain open.

## Required native improvement

The [rate calculation](gfn_aligned_octet_hurdle.py) uses the
[new fourth-moment quotas](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
at 81.773 bits and applies the [measured cooperative rates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
6.480088699 / 6.519932732 ms to the new phase lengths.
Charge the more expensive phase on retries. Keep all
primary, retry, proof, recovery, audit and independent
verification charges. The two screen sensitivities are
.62 or 1 times the late cost, with the 58.675 early
charge intact. The nominal and .99 modeled discovery and
proof probabilities are .5000883668069 and .5000885086813.
These assume the calibrated prime rates, deep supply and
recovery model. No timing or enrichment credit here.

| Density | Late factor | T4-years at V rates | Uniform phase cut to match V | Cut to match earlier | µs per internal launch to match earlier, mixed / plain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .62 | 114,975.848 | 1.557190% | 2.381905% | 159.173 / 160.308 |
| .99 | .62 | 116,119.267 | 1.555926% | 2.381566% | 159.150 / 160.285 |
| 1 | 1 | 115,960.368 | 2.451481% | 3.276196% | 218.935 / 220.496 |
| .99 | 1 | 117,103.786 | 2.441273% | 3.266913% | 218.315 / 219.872 |

Divide the excess over the matched budget by the entire
phase price. For a fractional cut f in a phase priced at
t ms per step in slices of length l, an internal-only
saving must be \(1000ftl/(l-1)\) microseconds per launch.
Use 33 mixed and 32 plain as in the earlier trial with
one ordinary exit each. The displayed rates are the
campaign pricing rates, including the prior transfers.
For measured pilot rates recompute this conversion.

At .62 and nominal density a 2% uniform cut gives
112,774.060 T4-years, still .37421% above the earlier
price. A 3% cut gives 111,673.166, saving .60564% or
1.006093×, with 61.299 ms per export left for additional
costs if everything else holds. At full late charges
the same 3% yields 112,657.686. The [checkpoint](gfn_aligned_octet_export.md#physical-result)
must be priced with the new scale and radix. Each extra
millisecond per primary-path export or redraw costs
11.100619 or 11.084390 nominal T4-years. Repeated virtual
carry instructions cover only one role in the grid, so
none of the timing thresholds follows from their ratio.
Before a sustained rate comparison require native whole
pipeline correctness, two resident blocks per SM with
at most 64 registers, and clean stack and spill checks.

## Reproduction

Run from the project root with each of the three scripts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_ring.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_exchange.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_hurdle.py
~~~

Clang 22 virtual compilation of the two complete panels
took 30.75 M4 CPU / 39.64 wall seconds. The final serial
replay used 7.01 / 7.73, peak RSS 135,675,904 bytes.
The price test took .80 / .83. Pilots included a failed
check that conflated signed and bitwise 32-bit load types
and a rejected prediction that packing would also reduce
the local instruction count. Including these and the
earlier serial replay gives 63.73 CPU / 75.78 wall,
peak RSS 198,541,312 bytes. The additional denominator
and marker check used 5.45 CPU / 8.01 wall seconds,
peak RSS 186,597,376 bytes. No GPU or cloud allocation.

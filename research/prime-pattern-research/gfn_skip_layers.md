# Omitting alternating corrections in the generalized Fermat square

## Protocol before implementation · December 21, 2026

The [folded engine](gfn_fold_reuse.md) corrects the
unweighted side at each of 18 forward and 18 inverse layers.
A centered two-step recurrence works at smaller field primes.
Use eleven fields at order \(2^{19}\) and restore parity to
the lift. The initial calculation used the largest prime
1,099,431,937 and a rounded high product at each layer.
A separate review proposed retaining the biased product
on corrected layers. This increases the admissible prime to
1,103,626,241 and the product enough to cover the complete
original radix strip. Fix this latter schedule for testing.

* Use the eleven largest eligible primes up to that cap.
  Check all forward, terminal, inverse and recovery ranges.
  Require the original per-span arithmetic alarm bound
  \(2\cdot10^{-11}\) for independent uniform draws and
  check the 32 KiB grouped alternative on both benchmark
  bases and the retained list. Charge parity on every step.
  Include the next larger field as a negative range control.
* Omit the plain correction at forward depths 0, 2, …, 16
  and inverse depths 15, 13, …, 1. Use rounded root products
  at those layers and floor products with the 30-bit fold
  elsewhere except for the final signed output. Try all
  24 terminal corrections using the biased half shift.
  Retain the inverse orientation and twinned root layout.
  This removes 17 × 8 two-instruction corrections per group
  of three transform threads, or 12,255,232 warp instruction
  visits before pricing the other changes.
* Compare all eleven physical arrays with an independent
  geometric convolution under Clang undefined behavior checks,
  including boundary perturbations, signed representatives,
  root and scale damage. Require dense and paired carries
  against GMP, guard extremes, wrong parity and wrap, then
  two connected full squares on both timing inputs with
  verified refresh and checked export. Include parity damage
  at the export. Check independently both the range argument
  and the physical permutations needed in the proof.
* Compare the complete three ordinary transform bodies and
  carry at both multipliers against the previous twinned
  layout with the same compiler. A virtual instruction count
  can overcharge rounded high products. The earlier sm_75
  binary uses one IMAD.HI with a constant addend for them.
  Inspect product counts, stores, barriers and extra shared
  memory. Require lower native work with parity and acceptable
  occupancy before a device trial of this schedule. Preserve
  the existing combined timing trial. Give no campaign credit
  without matched independent elapsed results, including
  preparation, recovery and proof costs.

## Additional test before native compilation

The standalone PTX comparison including parity estimates
1.646446% fewer instructions for either multiplier and both
bases. It includes an extra scalar global load in the forward
column. Inspect the hardware compiler's treatment of rounded
high products and compare the integrated cooperative arithmetic.

Use two disjoint parity buffers of \(2^{21}\) bytes. The
buffer at input belongs to the same image as the transform
input. The coefficient at even logical position i has parity
equal to the XOR of the two input bits at \(i/2,i/2+2^{20}\).
This lookup always uses the full logical index, including
when the eleven inverse fields are stored at a 32-word pitch.
Publish the new parity at full pitch. Each output digit
combines its diagonal with the previous quotient parity.
Exchange those bits with one shuffle up per warp and use
the last 128 shared bytes for the alternating edge slots.
Check both sides of every tile, the held last column, startup
and wrap. Exercise incorrect indexing and parity mutations.

Compile both shifts, both multipliers and the previous folded
control with the same NVIDIA toolchain and cooperative
launch bounds. Require agreement of both disassemblers and
resource reports, zero stack and spill, at most 64 registers
and 32 KiB per pipeline block and 80 registers and 17 KiB
per middle block. Count active roles as in the [previous
comparison](gfn_fold_reuse.md#internal-arithmetic-paths).
Report the parity traffic and product mix. Give no device
time credit based on compiler counts.

## Placement sensitivity before evaluating the model

The native counts decrease overall but the carry path grows
from 711 to 745–747 sites. Test the effect of two carry
blocks sharing one multiprocessor. Reuse [all fixed role
assignments](gfn_floor_placement.py) with two slots on each
of 40 T4 multiprocessors. For each of the 130 epochs, charge
the largest sum of the two resident blocks' site counts.
Use the held inverse for the forward block at startup.
Charge forward dispatch on idle columns and add zero to
one extra warp of carry at initialisation per carry block,
independently on the two sides. Normalize by 40 times
16 warps per block and add the balanced middle cost.

Report the extremes on unchanged placements and under
arbitrary reassignment. Also price the new role test on
all 158,080 block-warp epochs, remove column dispatch for
a sensitivity check, and compare against the original
ring with and without its 388 disabled middle sites.
Check which pair sets the sustained peak. Treat all sites
as equal cost for this model. Actual assignment, scheduling,
memory latency, barriers and elapsed time require hardware.

## Signed range certificate

Use \(n=2^{21},R=2^{32},K=R/4\), digit radix \(C=B^4\),
and \(Q=\prod_j q_j\). The [field and range replay](gfn_skip_layers.py)
takes \(q_j=1+2^{19}k_j\) with

~~~text
k = 2105 2102 2097 2090 2084 2081 2070 2067 2049 2015 2010
~~~

The two terminal octets require roots of order \(2^{19}\).
Shorten the deep root planes with the [octet generator](gfn_aligned_octet_transform.py)
and retain the [twinned orientation](gfn_fold_reuse.md).
Root storage per field falls from 6,501,248 to 2,831,232
bytes. Both timing cases use the same primes. Their bases
are \(425666959249\cdot2\) and \(55826137939\cdot16\).

### Forward and inverse

Encode a centered root w with \(t=[Rw/q]\) rounded to
nearest. Write
\[
 U(x)=x-q\lfloor x/K\rfloor,\qquad
 V(y)=yw-q\lfloor yt/R\rfloor,\qquad
 D(y)=yw-q\lfloor yt/R+1/2\rfloor.
\]
For signed inputs of magnitude at most M put
\(p=\max(q-K,2(K-q))\) and \(e=M\lfloor q/2\rfloor/R\).
Checking the four bins of the arithmetic shift gives
\(-p\le U\le q+p\). The inequality
\(|Rw-qt|\le\lfloor q/2\rfloor\) gives
\(-e\le V<q+e\), \(|D|\le q/2+e\).

Start the forward bound at \(M=q\). On even depths
0 through 16 form \(x\pm D(y)\). On odd depths 1 through
17 form \(U(x)-q+V(y)\) and \(U(x)-V(y)\). Keep the
prescribed orientation, exchanges and sign changes.
The new magnitude bounds after a skipped or corrected
layer respectively are
\[
 M_{\rm skip}=M+\lfloor q/2+e\rfloor,\qquad
 M_{\rm correct}=q+p+\lceil e\rceil .
\]

For the terminal product use the [half fold](gfn_half_fold_check.py)
on all 16 inputs and all eight negative raw outputs.
Its bins subtract \(dq\) for \(d=\lfloor(x+K/2)/K\rfloor\).
All inputs to that shift are below \(3K/2\) in magnitude.
The maximum absolute bound on a folded input is 566,755,329,
on a wrapped input 624,629,280. Summing magnitudes of all
ordered products on each row bounds every partial by
2,799,295,414,575,930,081. The raw reduced output bound
is 1,203,574,873 and the join bound 1,770,330,202.

At inverse depth 17 take U of the sum and V of the
oriented difference. At 16 both children can have the
same type. Each is between \(-\lceil q/4\rceil\) and
\(q+\lceil q/4\rceil\), since \(p<q/4\) and the terminal
join is below \(R/2\). Subtract q from the sum before
narrowing. Both this sum and either difference have
magnitude at most \(M=q+2\lceil q/4\rceil\).

Apply U and V at depth 16 and even depths 14 down to 2.
Their children pair one U and one V at the next join.
Thus the q-shifted sum and the difference satisfy the
corrected bound above. At odd depths 15 through 1 keep
the q-shifted sum directly and take D of the oriented
difference. The next join uses an unshifted sum and
meets the skipped bound because each pair gets only
one D output. At depth zero reduce the sum by adding q
when negative and subtracting q otherwise, and apply D
to the difference. The input bound there is at least
65,818,875 below \(2q\), so both outputs fit \([-q,q]\).

| Maximum magnitude | Bound |
| --- | ---: |
| Forward | 2,141,433,635 |
| Inverse before final reduction | 2,141,433,607 |
| Final forward input to the octets | 1,408,639,919 |
| Next larger prime, forward recurrence | 2,155,191,651 |

The minimum gap to \(2^{31}\) is 6,050,013. The same
sufficient recurrence rejects \(q=2112\cdot2^{19}+1\).
This last check concerns a bound. It supplies no
overflowing input for that larger prime.

An independent traversal of the retained register and
lane exchanges gave 524,288 U/U and 524,288 V/V pairs
per field at depth 16, then 16,777,216 opposite-type
pairs over depths 15 through zero. The [pairing checks](gfn_floor_masks.py)
use the same exchange invariant. Independent literal
64-term polynomial tests covered 264 inputs, 16,896
outputs, 25,344 sibling words and 12,672 terminal joins.
All incorrect scale controls were detected.

## Reconstructing coefficients with parity

For convolution modulo \(X^n+1\), all off-diagonal pairs
cancel modulo two. For odd i the coefficient is even.
For even i its parity is the XOR of input bits at
\(i/2\) and \(i/2+n/2\), since the wrap sign vanishes.
Both multipliers are odd. Adding this one bit to the
eleven field residues gives period \(2Q\). Use the
guard \(|c|\le .995Q\) before applying the multiplier.

The [carry replay](gfn_skip_carry.py) uses the actual
inverse scale \(c(n/8)R^{-5}\), multiplying the old
recovery weights by four. The signed Montgomery
reduction with weight \(R^6/((Q/q_j)(n/8))\bmod q_j\)
gives \(t_j\equiv c/(Q/q_j)\pmod {q_j}\).
Put \(M_j=Q/q_j\). In
\(c=\sum t_jM_j-hQ\) the required parity of h is
the XOR of the diagonal and the low bits of all \(t_j\).

For multiplier \(a=1,3\), let J be the high word of
\(aQ/C^2\) scaled by \(2^{30}\), and H the dot product
of \(t_j\) with the corresponding high words of
\(aM_j/C^2\). As in the [signed carry](gfn_pair_envelope.md#signed-implementation)
each scaled high word is accurate to one unit. Here
\(J_-=5443\cdot2^{30}\le J\le J_+=31630\cdot2^{30}\).
Take the nearest integer of the required parity to
\(\lfloor H/2^{24}\rfloor [2^{56}/J]/2^{32}\).
The integer implementation first takes the floor, then
rounds to the matching parity, breaking ties upward.
For \(|t_j|\le T_j,\ \sum T_j/q_j<L,\ W=L+\sum T_j\),
the error before parity selection is at most
\[
 (W+2^{24})/J_- + (LJ_++W+2^{24})/2^{57}.
\]
The first term charges both the projection and shift.
The second covers reciprocal rounding. Both rows below
give error below .005, leaving distance strictly below
one from the true h on guard. Even off guard, the sum of
the ratio bound and error stays below L, giving
\(|h|\le L\) for either parity.

| Input bound | \(q_j\) | Arbitrary signed 32-bit word |
| --- | ---: | ---: |
| \(T_j\) | \(\lfloor(q_jR+q_j^2)/(2R)\rfloor\) | \(\lfloor(q_j+\lfloor q_j/2\rfloor)/2\rfloor\) |
| L | 7 | 9 |
| W | 7,477,648,327 | 8,953,528,329 |
| Sum of ratios, upper | 6.889771 | 8.25 |
| Estimate error, upper | .002932017 | .003655881 |
| Absolute integer adjustment | 3,739,267,006 | 4,477,333,531 |
| Absolute quotient word | 1,512,533,929 | 1,702,153,522 |
| Absolute emitted word | 835,255,771 | 876,848,709 |

The [paired dot products](gfn_dither.md#recovering-the-signed-lift-and-carry)
use unsigned wrap with bounded signed factors and signed
results. Keep the adjustment in 64 bits. The replay checks
each quotient numerator against \(W\lfloor q/2\rfloor\)
plus the adjustment bound. With quotient bound Z the final
numerator is bounded by
\(T_j\lfloor q/2\rfloor+Z(1+\lfloor q/2\rfloor)<Rq/2\).
The rightmost column concerns word safety after input
damage. Correct recovery needs the guarded coefficient
and its proper parity.

### Rounding risk

Over the original strip \(Q/C^2\) ranges from
5,443.367791 to 10,542.936717. Its minimum on the
retained interval including both timing inputs is
5,887.220723. In the [perturbed pair calculation](gfn_grouped_draw.md#a-bound-on-each-perturbed-pair)
use \(\rho=1/65536,\ \gamma=\rho+4\rho^2,\)
\(m=1+2^{-19}+64002/C_{\min}\). The signed normalized
pair bound is 2.00004 and the variance bound .250031.
The projection allowance holds since \(W/2^{54}<2^{-19}\).
After removing the two possible diagonals, the distance
for a single direction of a given coefficient is at least
\[
 .995Q/C_{\max}^2-2m^2-n\gamma
 -n(2m/C_{\min}+1/C_{\min}^2).
\]
This gives 5,382.148991 on the full strip and
5,823.782659 to displayed precision on the retained list.
For fresh independent 16-bit draws Bernstein's exponent
exceeds 54.498. A union over 4,400,911,220,736 positions,
directions and starts gives a per-span bound below
\(9.448480\cdot10^{-12}\).

For the retained interval recompute the [group moment bounds](gfn_wave_dispatch.md#short-seed-certificates)
with the smaller distance. An initial check used the
previous 5,830.29 threshold and failed. The exact
replay uses the new product and base cap 896,520,550,016.

| Seed bytes | Group | Exponent floor | Per-span upper bound |
| ---: | ---: | ---: | ---: |
| 32 KiB | 512 | 58.644 | \(1.495468\cdot10^{-13}\) |
| 24 KiB | 1,024 | 55.265 | \(4.387914\cdot10^{-12}\) |

Each bound meets the existing \(2\cdot10^{-11}\) allowance.
Freeze the mathematical trajectory before fresh draws on
every start including retries. The first-failure argument
allows dependence across later steps. The delivery model
still requires protected recovery and separate deterministic
proof and replay.

## Full-width replays and compiled costs

With Clang undefined behavior checks, all 23,068,672
field words agreed with the [geometric convolution](gfn_aligned_octet_shift.py).
The input adds 3, 11 and 29 at positions \(0,17,n-1\)
to the powers of 17, using randomized signed field
representatives. All eleven fields detected a factor
of four scale error. A changed deep root disturbed
1,835,008 outputs per field, 20,185,088 altogether.

At each base and each multiplier, compare dense and paired
carry to GMP on 4,096 coefficients including both guard
ends. The wrong parity, scale and wrap controls passed.
Connected full squares with multipliers three then one
matched the independent reference through refresh and
export at both bases. The two cases passed four and five
boundary and wrap checks. Corrupt parity failed export.

The [cooperative pipeline](gfn_skip_ring.py) uses two
disjoint 2 MiB parity buffers. Its lift addresses the
diagonal by logical index even when residues are at
32-word pitch. Within each warp obtain the previous
quotient bit by a shuffle up. Lane 31 publishes to the
current one of two 16-word banks. Lane zero reads the
preceding bank, initially populated by the preceding row's
last quotient. This consumes exactly 128 spare shared
bytes and performs the parity write at full pitch.
The [host comparison](gfn_skip_ring.cpp) matched the
full-pitch carry on 92,274,688 words and 8,388,608 parity
bits across four panels. Incorrect local addressing changed
519,076–519,970 bits per panel and a wrong edge bank
32,738–32,902. An independent review checked 2,097,152
addresses, 512 bootstraps, 65,536 lane-zero joins and
the compiled predicates. GPU synchronization and the
complete protected host loop still need a live test.

The standalone Clang PTX forward, middle and inverse
counts change from 939 / 2,050 / 965 to 906 / 1,987 / 926.
The transform adds a scalar forward load, preserving
barrier, shared and store counts. Weighted totals are
5,700,845,568 and 5,506,203,648, saving 3.414264%.
Carry increases from 770 to 805 per lane. Pricing all
ordinary steps gives 7,328,465,408 versus 7,207,806,208,
saving 1.646446% for both bases and multipliers.

### NVIDIA sm_75 assembly

The [binary audit](gfn_skip_counts.py) regenerated 28
inputs across the four builds and compared operands and
instructions from cuobjdump and nvdisasm at 40,560 sites.
All 20 functions have zero stack, local bytes and spills.
The columns and cooperative pipeline use 64 registers
and 32 KiB shared. The middle uses 78 registers instead
of 80 and 17 KiB shared. These limits allow two pipeline
blocks and three middle blocks per T4 multiprocessor.
The previous control here is twin_both_half.

| Role | Warp visits | Control sites | Revised sites |
| --- | ---: | ---: | ---: |
| Carry | 65,536 | 711 | 747 / 746 / 745 |
| Forward | 45,056 | 724 | 635 |
| Held inverse | 352 | 709 | 644 |
| Ordinary inverse | 44,704 | 725 | 659 |
| Middle | 45,056 | 1,604 | 1,452 |

The three revised counts correspond to ×1 on both inputs,
×3 at shift one and ×3 at shift four. The [original
ring](gfn_fold_reuse.md#internal-arithmetic-paths)
costs 233,367,712 body visits in the same convention.

| Case | Body visits | Saved vs control | Saved vs original | With column dispatch | Saved vs control with dispatch |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 184,146,432 | — | 21.091727% | 185,844,128 | — |
| ×1 | 172,673,888 | 6.230120% | 26.007807% | 174,509,920 | 6.098771% |
| ×3 shift one | 172,608,352 | 6.265709% | 26.035890% | 174,444,384 | 6.134035% |
| ×3 shift four | 172,542,816 | 6.301298% | 26.063972% | 174,378,848 | 6.169299% |

Dispatch per forward, held and inverse warp is 21/19/16
versus 23/21/17. Each idle column pays full forward dispatch.
The new role test outside the table adds one instruction
on 158,080 warp visits. Entry, polling, grid barriers,
bootstrap, carry dispatch and exits are outside the body
comparison. The number of low IMADs including unsigned
forms falls from 44,882,560–45,018,080 to 39,521,600–39,652,672.
High and wide counts are 17,186,816 and 14,303,232 on both.
Global read and write sites increase from 6,508,544 /
2,883,584 to 6,729,728 / 2,949,120. Logical reads and
writes go from 1,786 / 352 to 1,788 / 354 MiB. Actual
DRAM traffic depends on cache and transaction behavior.

### Sensitivity to the longer carry

The [placement calculation](gfn_skip_placement.py) and
an independent enumeration agree. The 20,952 role
histograms have 352 distinct sets of occupied pairs.
In 254 sets at least two carry blocks share a single
multiprocessor. Those counts carry no probability weights.
Epoch 0 uses regular and held inverse, epoch 1 inverse
and carry, epochs 2–126 all three roles, epochs 127–128
forward and carry, epoch 129 forward alone. The score is
\(40\cdot16\) times the sum of per-epoch maximum paired
site counts plus \(45056\) times the middle sites,
including the startup allowance in epoch one.

| Percentage less modeled work, over all inputs | Fixed placement | Independent reassignment |
| --- | ---: | ---: |
| Folded control, bodies only | 1.659538–5.630606 | 1.443211–5.855739 |
| Folded control with dispatch | 3.030397–6.483346 | 2.814512–6.702337 |
| Same plus revised role test before maxima | 2.945093–6.398550 | 2.729208–6.617545 |
| Original ring with dispatch | 24.670237–27.445011 | 24.502529–27.611507 |
| Original with 388 disabled sites free | 19.033381–22.057922 | 18.853124–22.236780 |

A double carry sets the highest sustained load wherever
present. With dispatch and a fixed placement the reduction
against the folded control is 3.030397–3.595706% in this
case and 6.039226–6.483346% otherwise. Charge the new role
test as well and stress only the new ×1 carry. Adding
33 equally weighted sites to 747 (4.42%) first erases the
worst reassigned advantage. On fixed placements the
break-even increments are 36 with a double carry and 142
without one. This sensitivity is large enough that real
elapsed results must decide. The comparison excludes the
cost of changing representation at protected boundaries.

## Reproduction and resources

Use the [pinned Python prefix and compiler setup](gfn_direct_sass.md#reproduction)
on a single low-priority thread, with a fresh staging
directory. Arguments to the Python interpreter on the M4
are as follows.

~~~text
gfn_skip_layers.py
gfn_skip_carry.py
gfn_skip_ring.py host
gfn_skip_ring.py stage /tmp/skip-stage
gfn_skip_placement.py
~~~

Transfer the staging directory, gfn_skip_ring.py and
gfn_direct_sass.py to the compiler guest. Use CUDA
13.0.88 and g++-13 as above. Then run in the guest

~~~sh
nice -n 19 python3 -B -u gfn_skip_ring.py build /tmp/skip-stage /var/tmp/gfn-cuda
~~~

Bring the directory back and run gfn_skip_counts.py
with its path under the pinned M4 prefix. The 28-source
digest is 922ae61c74a269be534a2a9e1fa0de0f8277723c63ba8049d8aa5028990cfc4c.
The one-core 1 GiB Debian 13 guest used 7.46 CPU / 7.52
wall seconds and peak 254,752 KiB for compilation and
disassembly. The guest was stopped and removed.

| Selected M4 runs | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Bounds, transforms, PTX | 6.07 | 6.45 | 188,825,600 |
| Connected and extreme carry, PTX | 17.59 | 18.88 | 354,140,160 |
| Host cooperative addresses and carry | 4.25 | 4.72 | 212,451,328 |
| Four-arm staging | .79 | 1.01 | 73,236,480 |
| Native audit | .86 | .88 | 85,557,248 |
| Native audit replay | .88 | .90 | 87,558,912 |
| Expanded range replay | 1.07 | 1.19 | 72,859,648 |
| Placement and break-even sweep | .28 | .30 | 46,350,336 |

These are individual runs. Independent signed checks
took .90 and .25 CPU seconds and placement checks .11
and .37. Setup, transfer and pilots are additional.
No GPU or Colab units were used for this experiment.

## Decision

Advance the arithmetic to a protected interval comparison.
First convert the same checked mathematical input into both
bases of field residues, use disjoint input and output parity
arrays and exchange them on every step. Restore both the
field and parity state on every restart. Verify parity,
decoded values and damage controls at all exits. Measure the
additional conversion and recovery charges. Preserve the
[existing folded timing trial](gfn_fold_reuse.md#first-shift-one-allocation)
and its independent replication. Both 59-file manifests
still pass. Campaign saving credited here is **0% (1.000×)**.
The [matched price](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
is 112,704.968230 / 113,828.111210 T4-years at nominal /
.99 density and slightly over 50% modeled discovery and
proof probability. No qualifying prime was found.

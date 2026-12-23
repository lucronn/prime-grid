# Splitting four column tasks on the three-slot GFN boundary

## Protocol before implementation · December 21, 2026

The [placement calculation](gfn_aligned_octet_placement.md#why-a-free-carry-falls-short)
puts two full column tasks on at least one SM in every steady
epoch. The [retimed device trial](gfn_ring_stream_t4.md#measured-t4-result)
added fourteen epochs and a scratch slot. Test a spatial split
at the original 130 epochs, 129 grid synchronizations and three
slots. Retain the original cache policy, root table, arithmetic,
held tile, per-warp row order and 32 carry groups.

Use 40 blocks of 1,024 threads on 40 T4 SMs with two 32 KiB
regions each. The first half of every block processes 16 columns.
Blocks 0–19 invert and 20–39 run forward over the first ten fields.
Upper halves 0–31 run carry, 32–35 invert eight columns each of
field eleven and 36–39 run its forward. The latter eight blocks
use only 256 lanes of their upper halves for arithmetic. All lanes
participate in every grid barrier. Forward roles invert the final
tile at startup. Separate counted barriers protect the two regions.

At the earlier equal-weight instruction counts I=1,022, F=1,039,
C=770 the steady maximum per SM falls from at least 2,044 to
1,809 full half-block units. Even the special blocks charge at
most 1.5 F. Extra root requests, lane mapping and stalls can
reduce or reverse this advantage. Check every transpose address,
bank, shuffle partner and global data sector, tile lifetime, epoch
and output word for both multipliers. Require an independent check
on the mapping. Use the [ordinary host oracle](gfn_ring_duplex_test.h)
and compile both virtual pipelines under Clang. Require no local
accesses or calls and correct synchronization. Check source hashes
and the exponent schedule before allocating a T4.

Use the [three-arm comparison](gfn_ring_hints.md#decision-rule)
on one idle free T4 under the zero-balance supervisor for at most
210 seconds of work. The modified kernel must achieve one resident
block per SM with 65,536 dynamic bytes and at most 64 registers.
Require no stacks or spills, exact dense boundaries, mutations,
28-step prefix, redraw at round eight, all 192 endpoints and all
32 additional ordinary replays. C and D are identical original
kernels. R changes the work placement and necessary address and
barrier operations. Score rounds 12–13 and 14–15, charging complete
33-step mixed and 32-step plain slices. F takes the faster control
per slice. Require at least 1% pooled saving against F, C and D,
at least .5% per phase against F, positive savings in each phase
half and each relative order for each separate control and both
duplicate false-win tests to fail. Limit half drift and control
discrepancies to 2%. Compare launch positions as a diagnostic.
Check release and meter. A pass warrants independent sustained
replication. Limit this pilot to the stated shift-four point.
Retain the [updated prices](gfn_wave_valuation.md) pending
independent validation.

## Local checks and frozen trial

The [split kernel](gfn_ring_split.cuh) maps the upper 256 active
column lanes by \(v=(u\mathbin{\&}119)\mathbin{|}((u\mathbin{\&}8)
\ll4)\mathbin{|}((u\mathbin{\&}128)\ll1)\).
Bit three becomes zero, bit four is preserved for XOR 16 and
the variable bit three moves to bit seven. Given the original
unpermuted transpose word r, use
\(r\oplus(r\gg4)\oplus((r\gg8)\mathbin{\&}24)\).
The additional bank bit comes from register bit three at
stride 256 and lane bit seven at stride 16. Linearity over
XOR preserves the address decomposition into the base and
the register-specific displacement. The highest word is
8,191 in both cases.

The [local checks](gfn_ring_split.py) reproduced 1,536 distinct
warp requests across shape, stride, register and direction.
Every request uses all 32 banks and each data warp needs four
32-byte sectors for either pitch. The old permutation fails
the narrow test. An independent replay confirmed both layouts,
the shuffle partners and the 155,648 once-only tasks across
the 128 tiles. The original three-slot lifetime applies because
the two new quarter-tile pieces partition each old half without
cross-column dataflow. Each upper group uses its own carry
or transpose storage. The counts for barriers 1, 2 and 3 are
512, 512 and 256. The two column paths protect their shared
exchange and the held in-place inverse. The two intervening
grid barriers separate each inverse, carry and forward.

Both multipliers gave bitwise equality with the original
separate signed columns and natural-order carry under UBSan,
**46,137,344 output words** in total. Clang 22 compiled all
four cooperative kernels for sm_75 with placeholder runtime
declarations and a grid barrier stub. Virtual bodies contained
4,325 original and 4,028 split instructions, no calls or local
accesses and three sites for each split counted barrier.
They include mutually exclusive paths. The first host build
stopped on an unused count constant. Expressing the full-piece
count as the original count less two fixed the warning. The
failed and successful runs used 3.23 and 9.12 M4 CPU seconds,
respectively, peak RSS 288,260,096 bytes.

Pin the [driver](gfn_ring_split_t4.py) to sorted JSON source
hash map SHA-256
`58f8f2e3d6130e12cef7b664d728fedc690ff4537606ad8019dea3129c2dbbb5`.
All 18 source digests regenerated identically. The 3,168 mixed
bits matched the independently computed prefix, including 408
scored triples and 14 at slice ends. The pre-allocation meter
showed zero balance, no assignments and zero CU/hour.

## What the load model predicts

For 32 blocks with carry the steady maxima are \(I+C\)
and \(F+C\). Of the eight other blocks, four combine F
with \(I/2\) and four combine F with \(F/2\). At startup
the last tile replaces every forward role by an inverse.
Epoch one omits the forward side, leaving \(I+C\)
as the maximum. At epochs 127 and 128 only forward and
carry remain. At epoch 129 the last forward runs alone.
The corresponding sum of per-epoch maximum loads is
\[
 H=1.5 I+(I+C)+127(F+C)+1.5 F=234626.5 .
\]
This counts the warp work evenly and omits the one-time
bootstrap in both versions. The [original placement proxy](gfn_warp_ring.md#work-and-timing-sensitivity)
has \(H_0=264245\). The modeled fractional saving
\(40\cdot512(H_0-H)/8033501696\) is **7.550716%**
of the original ordinary-step work. Substituting the
other comparison loads 263,203 and 269,033 gives 7.285076%
and 8.771332%. The width change adds root sector requests,
especially for the second run of 16-point butterflies,
where the narrow warps now span four rows instead of two.
The estimate also omits branch, issue, cache and wait costs.
The number of distinct data words and scratch bytes is fixed.
The device measurement determines whether the change pays.

## Pilot result

All 12 native functions compiled without stack or spills. Each
cooperative kernel used 64 registers and zero local storage.
Both split kernels used 65,536 dynamic shared bytes and one block
per SM. The ordinary kernels used 32,768 static shared bytes and
two blocks per SM. All four dense checks, wrap and damage cases,
prefix checks, 384 full comparisons at 192 endpoints and 32
ordinary replays passed. The extra empty-grid probe measured
2.055690 µs per synchronization on the original grid only.

| Scored rounds 12–15 | Original C ms/step | Split R | Duplicate D | Faster F | R time saved vs F |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4.545782 | 4.376787 | 4.530910 | 4.510441 | 2.963227% |
| Plain | 4.540652 | 4.377586 | 4.527588 | 4.506981 | 2.870983% |
| Both | 4.543257 | 4.377180 | 4.529274 | 4.508738 | **2.917832%** |

Over 1,560 scored steps R beat F in 44 of 48 slices, taking
6,828.401306 ms vs 7,033.630844 ms. The difference corresponds
to 135.733821 µs per internal boundary. R saved 3.655446% vs C
and 3.358018% vs D. Both control false-win tests failed. All
phase halves and both orders were positive. The savings against
F when running first, second and last were 1.717875%, 4.154727%
and 2.871970%. The input sets differ across positions.

**The stability gate failed.** Mixed drift for C, R and D was
3.297241%, 5.986230% and 4.432621%. Plain drift was 3.348924%,
5.915858% and 4.266411%. Sampled clocks fell from 495–540 to
465–480 MHz between halves and temperatures rose from 74–76 to
77–79 °C. The second half still saved 2.208122% mixed and
2.072906% plain vs F. An independent integer calculation verified
the counts, receipts, decision and timings. The speed signal
requires a new experiment on thermal and ordering effects.
No discovery time credit.

Attempt 792a1cadc3bb4fbfa4f0549e163a1c42, report SHA-256
b66c4b65d7162ca06484b17598503eac33a057d13e7a5eab4bea7782e27be312.
Build 13.780 s, trial 85.816 s, receipt 112.224 s and release
112.789 s. The supervisor rechecked the original worker after
a polling timeout. All 12 meter checks passed, peak rate 1.32
CU/hour, .041356 CU equivalent and zero billed. Fresh read idle.
M4 controller 5.74 CPU seconds, 119,439,360 bytes peak RSS.
Offline replay .67 CPU seconds, independent compilation 2.8 CPU.

## Reproduction

Run the [local checks](gfn_ring_split.py) and the
[offline verifier](gfn_ring_split_replay.py) with the local archive.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_split.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_split_replay.py 792a1cadc3bb4fbfa4f0549e163a1c42 58f8f2e3d6130e12cef7b664d728fedc690ff4537606ad8019dea3129c2dbbb5
~~~

## Limit on further rearrangement in the steady workload model

Before enumerating assignments, test whether freeing more SM
time by regrouping columns at eight-column granularity can
remove even 1% of whole-step work in the above proxy. Grant
arbitrary assignment of the necessary carry rows, exact balance
between four warp schedulers within an SM and free routing.
Require each eight-column packet to use eight warps and to
place two of those warps on each scheduler. At the measured
shape this gives 44 inverse and 44 forward packets and 512
carry warps on 40 SMs, each with 32 warp slots. The question
is the minimum of the maximum scheduler work in each of the
125 steady epochs. Keep the endpoint epochs fixed. Compare
with a hypothetical cheaper carry priced at 660 as well.
Check the lower bound under these assumptions by a finite
assignment calculation before redirecting effort.

Write \((i,f,c)\) for the numbers of inverse packets, forward
packets and carry warps on an SM. The best scheduler balance
has peak \(2iI+2fF+\lceil c/4\rceil C\), under the limit
\(8(i+f)+c\le32\). At C=770 a peak below \(4I+4C=7168\)
permits at most six column warps per scheduler. Among 160
schedulers, at least 96 must then have four or six column
warps to accommodate 704 column warps in total. Each such
scheduler can use at most seven slots at that peak. This
forces 96 or more idle slots where only 64 are available.

At C=660, a peak below \(2I+2F+4C=6762\) permits no carry
warps on a three-packet SM since \(6I+C=6792\). At least
eight such SMs are needed to cover 88 packets. Their eight
idle slots apiece use the entire slack. Exactly eight must
have three packets and all others must have two packets
and sixteen carry warps. Every such two-packet SM would
need two inverse packets to stay below 6762. The supply of
44 inverse packets rules this out.

| C | Minimum peak | Witness as multiplicity × (i, f, c) | Carry capacity immediately below / at | Headroom |
| ---: | ---: | --- | ---: | ---: |
| 770 | 7,168 | 22×(2,0,16), 12×(0,3,4), 2×(0,2,12), 4×(0,1,22) | 480 / 524 | .541731% |
| 660 | 6,762 | 8×(0,3,0), 20×(1,1,16), 12×(2,0,16) | 472 / 512 | .270866% |

The [finite check](gfn_ring_split.py) tabulated maximum
capacity by number of SMs and numbers of both packets, using
the peak and one below it. Each witness fits 512 carry warps
in 40 SMs. Headroom uses
\(125(4(F+C)-\text{peak})40\cdot128/8033501696\)
relative to the same ordinary-step work. The placement
relaxation even allows a different shared layout for every
SM. Test a reduction in the work per warp before another
pure rearrangement. Reducing C by 110 on the current placement
would expose up to 3.51% of that proxy over 125 epochs.
This is a sensitivity calculation. The 660 example belongs
to a [different candidate grid](gfn_aligned_octet_ring.md)
and requires its own complete arithmetic and price checks.
The two finite checks took .80 M4 CPU seconds, peak RSS
70,008,832 bytes.

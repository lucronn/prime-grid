# Pairing half rows across consecutive carry phases

## Protocol before the paired-layout replay · December 24, 2026

The [lane-local candidate](gfn_family_chain.md) keeps 128
consecutive digits in one lane. Replaying its [address checker](gfn_family_chain_map.py)
gives 32 versus 128 warp instructions at a middle port for
a row and field. Both layouts use 512 sectors but the new
layout requests 512 versus 256 lines. The doubled line count
comes from accessing only a quarter of each 128-byte line
per four-word vector instruction.

Test swapping bit zero of phase t with bit four of the
physical column slot. Store 16 words of phase 2q alongside
the corresponding half of 2q+1. Keep each 16-word column
job intact, retain the 142 epochs including the two seed
reads and leave draw and parity positions in chain order.
Pre-encode the physical plane, half and logical low three
wing bits in the dispatch word. Keep the old logical table
as an independently decoded reference and reject damage
to any of those coordinates. Compare these three layouts
in an identical square and a 1,584-step mixed span.

* Count unique 32-byte sectors and 128-byte lines per warp
  instruction, and per eight-lane service group for four-word
  vectors. Count both column ports, the two middle ports,
  carry loads and stores, both signed predecessor reads,
  parity, draw and conversion requests. The proposed packing
  should cut field-line requests for the steady lane-local
  step from nine to eight per direction per 32 stored words.
  Require equal sector counts against the lane-local case
  and a positive net saving in lines including all overhead.
  Also compare against the ordinary warp-based control.
  Challenge optimality by an independent lower bound.
* Check complete address equivalence through all root masks
  and both directions. Require the field-word, auxiliary,
  negacyclic seam and damaged-input checks for both scalars
  on the existing full-size host control. Independently
  compare the retimed dispatch, both halves and all 5,632
  column access sets. Reproduce the static sm_75 checks on
  the original and proposed kernels. Include load widths,
  shuffles, barriers, integer work and any explicit local
  memory, and retain source and dispatch digests.
* Evaluate the maximum useful gain even under favorable
  operation prices. A traffic change alone cannot establish
  a reduction in time. No cloud or GPU request in this study.
  Use a single low-priority host thread, the existing known
  100,042,392-digit composite and original d=484 common script.
  No new prime labels, candidate rankings or unreleased screens.

### Additional control before the compiler replay

The parity correction is multiplied by the low digit bit.
Make this a uniform branch on the phase before reading either
byte. Compare the conditional paired version with the same
packing and eager loads. Require matching carries, a visible
conditional load path in the virtual assembly, and include
the extra branch and both initial reads in the comparison.
Count the two layouts with eager loads first. The compiler
can fold apparently independent operations together. Inspect
the emitted vector widths before inferring memory requests.

### Two-buffer alternative before its replay

A [separate port analysis](gfn_family_chain_ports_bound.md)
suggests putting the middle and carry in different existing
arrays. The inverse column reads paired input and writes
the single-phase work image. The forward column reverses
the path. The two field arrays are already allocated and
checked for overlap. The first forward and last inverse
use the ordinary work image, with the same two layout moves.
Verify lifetimes and both endpoints of every job including
the two signed predecessor phases. Reject a wrong pointer,
offset, half, wing, root field or dependency. Target seven
regular lines and two per shifted seed instead of eight
and three. Include the pointer arithmetic and the working
set of both images. Use the same host arithmetic replay
when the extracted source agrees byte for byte. Keep
this control independent of the optional parity branch.

### Path accounting before tracing the virtual instructions

Static sm_75 compilation gave 2,585 sites in the ordinary
pipeline versus 2,355 in the two-image variant. The control
has a separate, infrequent seed path. Count issued instructions
on each reachable warp path before interpreting that difference.
Use [the previous accounting](gfn_discovery_twelve_work.py)
with all column jobs, seed warps, gaps, a single signed seam
and the repeated loop branches. Price summed visits and the
sum of the busiest scheduler at each epoch, under warp index
modulo four. Inspect both multipliers. Also price the
[154-half schedule](gfn_family_join_consecutive_bound.md)
with the same paths. Account for opening, inverse and exit
as a fixed profile share and charge both moves. Compare to the
earlier 4.14–5.36% mixed-time targets under proportional
pricing. Treat a missed target as a reason to choose a
different idea before any hardware trial.

### Joint test and sensitivity before combined compilation

The split image exactly matched ordinary steady field-line
requests. Its full variable count including auxiliary reads
rose 1.630291%. The conditional single-image arm proved that
the uniform branch can skip both parity loads on even digits.
Combine these in the actual two-pointer source and check the
emitted paths and both host multipliers again. Predict the
same auxiliary traffic as the conditional arm and the same
field traffic as the split arm. Reject an increase in the
sum or peak visit estimates as evidence for a time saving
under equal pricing. Then give the ordinary carry exchange
an extra price of 16 virtual visits in every ordinary warp,
with no premium on the other layouts. Solve for the premium
required for break-even and for both target reductions.
This tests sensitivity to a shared-memory bottleneck.

## Results

All five variants reproduced the original carry. The best
field layout uses distinct buffers and achieves the seven-line
minimum for a regular step. Adding the parity branch reduced
traffic further. Across an entire 1,584-square span the combined
variant still requested **0.366% more lines** than the ordinary
worker. It also required more virtual instruction visits under
both pricing rules. Retire the proposed hardware trial.

### Address and arithmetic evidence

The [generator](gfn_family_chain_duplex.py) transposes phase
bit 0 and slot bit 4. The resulting vector starting offset
within a row, in words, is

~~~text
(g & 126) * stride + 4 * (g >> 7) + 16 * (g & 1)
+ 8 * (k & 1) + stride * (k >> 1)
~~~

Here g includes the lane exchanges (1,7) and (3,5) and
$k=(i\mathbin{\mathrm{xor}}mask)/4$ for register group
$i=0,4,8,12$. Every masked transfer agrees with the ordinary
logical tag at the same shared word. Each vector lies within
one sector. Across eight lanes the paired vectors touch four
sectors and two lines, versus four and four in the chain.
One field-row port now takes 32 warp instructions, 512 sectors
and 256 lines. The ordinary port takes 128, 512 and 256.
The compiler emitted four 128-bit loads and stores per lane,
with 16 scalar loads and stores in the control.

The [split generator](gfn_family_chain_ports.py) keeps the
paired map for the middle transform in the input buffer. Inverse
columns write single-phase slabs into the work buffer. Forward
columns reverse that transfer after the carry. Encode the wing
in bits 8–10 and the signed difference of logical and physical
phase parities in bits 11–12. Moving that difference times
180,208 words gives the carry pointer. Decoding restored every
logical job, selector, tag and strict deadline, including all
44 seed half-planes. Changes to the half, field, wing and both
difference bits failed. The [independent analysis](gfn_family_chain_ports_bound.md)
found 704 unsafe job pairs if the two field buffers overlap.
The worker checks disjointness before entry. The two existing
88 MiB images suffice. Resident draws and both parity buffers
add 8 MiB to the ordinary arm.

The [independent schedule audit](gfn_family_join_consecutive_bound.md)
recovered all 5,632 jobs and found that 154 simultaneous
32 KiB half-planes is the minimum over its synchronized
142-epoch calendars. One construction reaches this bound,
down from 162 in the pinned chain. The ordinary control peaks
at 89. Both full chain calendars have the same virtual
scheduler maximum summed over epochs. The smaller footprint
has no measured cache or time benefit.

The [host harness](gfn_family_chain_host.cpp) compared the
generated signed step with one uninterrupted natural-order
scan on synthetic residues using the 100,042,392-digit
composite plan. For each variant and each multiplier 1 and 3
it verified 16,384 seed histories, 23,068,672 field words
and 2,097,152 output bits. It detected 40 of 40 injected
errors including the negacyclic signs, owner and parity
partner. Clang UBSan found no undefined behavior. The masks,
dispatch, carry arithmetic and layout are checked separately.
The full linked device trajectory still lacks a native replay.

### Complete variable traffic

The [traffic replay](gfn_family_chain_traffic.py) counts sectors
of 32 bytes and lines of 128 bytes per issuing instruction,
before caches. A middle or column port occurs twice, carry once
in each direction. Below are sums over the entire span. Common
root staging, opening columns, final inverse, exit and unchanged
launch bookkeeping are outside the variable counts.

| Layout | Field lines | Auxiliary lines | Total sectors | Total lines vs ordinary |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 15,988,296,192 | 417,405,440 | 37,053,539,328 | reference |
| Chain | 20,630,218,752 | 633,609,344 | 37,403,776,000 | +29.6124% |
| Paired | 18,339,740,672 | 633,609,344 | 37,403,776,000 | +15.6510% |
| Paired, guarded | 18,339,740,672 | 426,122,368 | 37,196,289,024 | +14.3862% |
| Split | 16,039,553,024 | 633,609,344 | 37,403,776,000 | +1.6303% |
| Split, guarded | 16,039,553,024 | 426,122,368 | 37,196,289,024 | +0.3656% |

The [single-image minimum](gfn_family_chain_duplex_bound.md)
saves 11.102539% of field-line contacts over the initial
chain. Separating the images saves another 12.542095% relative
to paired storage. The [two-image lower bound](gfn_family_chain_ports_bound.md)
leaves excesses of 51,256,832 field lines and 132,143,616 field
sectors over ordinary from seed reads and layout conversions.
Both bounds assume the indicated logical issue groups.

Each normal warp spends three sectors and two lines on draws
and output parity. The two parity reads cost two sectors and
two lines in the ordinary worker and four each in a chain,
since alternating owners use parity streams separated by
$2^{20}$ bytes. Guarding on phase parity skips those loads
in exactly half the normal warps. Even the eager build skips
them in phase 128 because only the six sent words survive.
The ordinary and chain seed costs for the auxiliary arrays
are 1,536/1,536 and 4,096/2,944 sectors/lines per cooperative
launch. The two conversions add 6,553,600/6,488,064 per span.

### Virtual assembly and pricing

[Frontend](gfn_family_chain_preflight.py) and
[warp trace](gfn_family_chain_paths.py). The two multipliers
had identical counts. Each tuple in the first numerical
column gives static instructions, selected integer operations,
shuffles, barriers and branches. Integer counts include add,
subtract, multiply, multiply-add, shifts, Boolean and bitfield
operations. The grid barrier is a frontend stub. The dynamic
counts exclude this stub in every arm, include root copies,
both column paths, idles, every loop branch, seed work and the
one seven-word seam. Count a partially active warp once per
visited instruction. The peak column sums 160 times the largest
scheduler count at each epoch under warp index modulo four.
The middle and moves columns give total visits per middle
launch and per pair of conversions respectively.

| Layout | Pipeline sites | Pipeline visits | Peak | Middle | Moves |
| --- | --- | ---: | ---: | ---: | ---: |
| Ordinary | 2585/1973/23/6/23 | 102,479,062 | 111,733,280 | 97,386,496 | 0 |
| Chain | 2352/1781/16/4/21 | 103,538,262 | 112,592,160 | 96,575,488 | 74,776,576 |
| Paired | 2352/1781/16/4/21 | 103,440,982 | 112,561,440 | 97,161,216 | 81,985,536 |
| Paired, guarded | 2353/1779/16/4/22 | 103,149,654 | 112,197,280 | 97,161,216 | 81,985,536 |
| Split | 2355/1782/16/4/21 | 103,631,702 | 112,685,600 | 97,161,216 | 81,985,536 |
| Split, guarded | 2356/1780/16/4/22 | 103,340,374 | 112,321,440 | 97,161,216 | 81,985,536 |

The ordinary worker issues 462 visits on a normal upper
warp. The combined alternative takes 452 on even phases
and 463 on odd ones. Its two seed visits cost 141 and 236,
with eight extra instructions on the single seam warp.
Forward and inverse jobs rise from 768 and 794 to 779 and
801. Much of the static reduction comes from combining the
ordinary seed and regular code paths. Ordinary, chain and
paired middles have 2,270/1,800, 2,252/1,812 and 2,265/1,825
static/integer sites, all with four barriers, one branch and
zero shuffles. The two move variants take 74/35 and 79/40,
four branches each and no barriers or shuffles. The virtual
assembly contained no explicit local storage or calls. Native
register counts, occupancy and spills remain unmeasured.

Use the [warmup shares](gfn_family_join_stage.md) .653773 for
the pipeline, .345700 for the middle and .000527 fixed. Charge
conversions at the middle's average price per visit. For the
combined arm, mixed time would rise .487884% by summed visits
or .282548% by scheduler peaks. Even adding 16 visits per warp
to the control for two shared stores, two loads, a warp barrier
and a shuffle gives only .179853% modeled savings by summed
visits. The extra price to break even is 11.6583 visits per
regular warp. The earlier 4.14% and 5.36% targets require
118.0552 and 152.2061. These are sensitivities. The profile
had substantial thermal drift. No hardware inference follows
from equal pricing.

### Reproduction

Run from the project root. Use the pinned offline environment
for the generated-source check. The smaller counts use the
standard library. The shared control uses the archived d=484
script. The real fourth-power proof exponent differs.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_family_chain_preflight.py
nice -n 19 python3 -B gfn_family_chain_traffic.py
nice -n 19 python3 -B gfn_family_chain_duplex_bound.py
nice -n 19 python3 -B gfn_family_chain_ports_bound.py
~~~

SHA-256 values for the staged offline sources and dispatch images

~~~text
original sources     fabe4022ee648ededd7a7a02b7c5eb1a6e8dfa77d2d3a3d06ea46f103b804f9f
chain sources        7be96aca014d494f7fbfb899b8655e003d9f1edd1457a56cfae7eb1b0e337a4b
paired sources       3ddecfed7ca2989ace0ea82c56826a4db455322b7b43188fffe8aa939d873297
conditional sources  1f74c9e2d6e360d3d50cd5e14f1b9bf43799e9ca0f9b9f0bac98169ea80b7658
split sources        d3e30cdd32dc510835f52757fe6f0e7f45e6e3af85d9add399e10261117dc1b4
joint sources        6e4fc70630e7b3b924834f108458f7a0dfec49407c64a00ea00be40c3016f4ac
chain dispatch       40145397982fb4e3c744c1ed9254d2ef9beb6307770a874c2d0725efb81737d5
paired dispatch      4539c5cd97c5fa656ea11f09419c24dbe5ba8c1b5eb4b8eb7f13ad9080c22b1d
split dispatch       d4c605ac288a4176f57176ce00a6230e02dc38db872e0e49f3be551849f232ec
~~~

One low-priority M4 thread. Final preflight 27.99 CPU / 30.21
wall seconds, peak 220,626,944 bytes. The traffic replay used
.05 / .07 seconds. Including intermediate compiler and carry
checks and all three independent audits, timed numerical and
compilation work totaled about 75.5 CPU seconds. Zero device
or cloud time. The [active campaign](gfn_family_intervals.md#recount-of-the-existing-schedule)
has 3,603,715 distinct 42-bit records in a different family.
Credit zero time savings, 1× at matched odds. These checks
used no new labels or holdout results.

# Reusing the signed modulus in the generalized Fermat square

## Protocol before device compilation · December 21, 2026

The [fixed octet](gfn_fixed_interval.md) removes four loops
in the middle of a full square. Its NVIDIA assembly still
negates the two-bit shift of individual values when folding
them. The correction by sign uses a shift, mask and add.
Try reusing the negative modulus as a multiplier of the
shift instead. The 18-level forward and 18-level inverse
have 280 candidate corrections per set of three 16-word
threads after excluding the last signed inverse. A saving
of one instruction per correction is 12,615,680 visits
per step or 6.328% of the 199,350,432 counted body visits.
The sign version may raise the number of low multiplies.

* Compare the unchanged fixed row octet with a reusable
  negative modulus for just the two-bit shift, then both
  shifts. Include a second implementation returning a
  negated intermediate where the addition can absorb the
  sign. Preserve the signed split and join, orientation,
  root banks, scale, carry and memory layout. Check both
  directions, shift discontinuities, signed extremes and
  representative damage. Prefer bitwise equality.
* Also evaluate a shorter terminal centering using a biased
  two-bit shift where the absolute coefficient and signed
  join proof permits. Compare an aligned pair of roots per
  load using the same arithmetic and verify every lookup.
  Measure the combined result before inferring any joint
  saving. Drop invalid combinations or conflicting layouts.
* Use NVIDIA CUDA 13.0.88 for sm_75 with original launch
  bounds and g++-13, and check both disassemblers against
  the reference. Require zero spills and stack, room for
  at least two column and three middle blocks, no extra
  barriers and fewer total instructions. Report low, high
  and wide products separately and check for memory changes.
  Validate a surviving combination on all eleven fields at
  full length against the normalized host square, both live
  boundary cases, wrong roots, wrap, and scale controls.
  Charge no timing gain until independently timed at both
  shifts with the complete proof and verification prices.

## First compilation and choice for the full worker

The combined variant twin_both_half has 3,045 instructions
in the three stand-alone transform paths versus 3,430 for
the fixed-index control. It adds 152 plain IMAD and six
wide IMAD sites. The version twin_shift_half has 3,183
instructions with 19 extra plain IMAD and six extra wide.
Both fit the theoretical block counts with zero spills and
the new pair loads appear in the actual assembly.

Integrate twin_both_half first to test the largest visit
reduction. Require the complete original and revised
cooperative rings at both shifts to retain two resident
blocks and zero spills at both multipliers. Keep the
previous control and [timing gates](gfn_ring_interval.md#timing-gates)
including rate transfer, conservative prices, all damage
controls, 24,968 scored steps per arm, free T4 only and
independent allocations. Separate the root banks. Use the
same data buffers, multipliers, draw and scratch. A different
valid representative can result from the terminal half fold.
Require identical initial images, independent six-field
validation at each of the four blocks and bitwise agreement
of each continuous endpoint with its own validated final
image on every visit. The first warmup must also validate
both full exits by decoding against the six fields again.
Require all 17 device resource records and preserve the
780-second cutoff. Measure relative to the original ring
directly, with all earlier unreplicated gains excluded.
Reserve the version with fewer low products as a fallback
if additional product cost or resource limits erase the gain.

## What is exact

Let \(K=2^{30}, R=4K\) and q be any of the eleven primes
of the [oriented transform](gfn_oriented.md). The original
root zero is a header. Its first word stores q. Put \(-q\)
in its unused second word. For any signed word x,

\[
  x+(-q)(x\gg30)=x-q\lfloor x/K\rfloor,\qquad
  x+(-q)(x\gg31)=x+q[x<0].
\]

Use the original signed right shifts and perform the multiply
and add on unsigned low words. The [old range proof](gfn_warp_floor.md#range-proof)
places the final signed value in range. This changes neither
bit pattern. The forward-only comparison forms the negative
of the first fold by subtracting x as the multiply addend,
then absorbs the minus sign in both butterfly outputs.

### Replacing 21 of 24 terminal corrections

The two octets each center eight inputs. The negative octet
also centers eight raw outputs. For positive slots 3–7, all
negative inputs and all negative outputs use

\[
 C(x)=x-q\left\lfloor (x+K/2)/K\right\rfloor .
\]

Keep exact centering on positive input slots 0–2. The three
remaining bins subtract \(-q,0,q\) respectively. At an input
bound \(M<3K/2\), the signed addition fits and the output
magnitude is at most \(\max(K/2,q-K/2,M-q)\). Unlike the
two earlier identities, this can change the representative.

The [independent proof and test](gfn_half_fold_check.py)
start with \(M=q\). A sign correction has both its value
and its difference from q bounded by M. The two-bit correction
has the corresponding bound \(q+\max(q-K,2(K-q))\).
Add \(\lceil M\lfloor q/2\rfloor/R\rceil\) to the chosen
bound for the root-product error at each forward layer.
Use the sign at layer 0 and odd layers through 15. The peak
final bound across all fields is 1,610,053,530, leaving
559,206 units below \(3K/2\).

For input bounds \(X_i\), the rounded wrapped terms are
bounded by \(Z_i=\lfloor(qR/2+X_i\lfloor q/2\rfloor)/R\rfloor\).
For each of the eight rows sum the absolute ordered products
with larger index j using \(Z_j\) on wrapped pairs and
\(X_j\) otherwise. Every partial fits 64 signed bits.
With row sum T, bound the raw output by
\(\lfloor(T+qR/2)/R\rfloor\) before applying any negative
correction. The corrected negative plus raw positive bounds
fit both signs of the join with at least **13,418,879**
units of headroom to \(2^{31}\). All inputs to C,
including raw negative outputs, fit its signed shift.
The join uses the same scale and produces the original
two-bit and weighted output ranges. Thus the later
inverse and signed carry bounds still apply.

Of 256 positive input masks, ten attained 21 corrections
under these sufficient bounds with the eight negative
input folds fixed and exact negative output fallback
permitted. Two more aggressive versions failed on inputs
to the actual final split at q = 1,224,736,769. For root
−472,837,637 repeat each input pair eight times.

| a | b | Failed change | Exact overflowing result |
| ---: | ---: | --- | ---: |
| 612,368,388 | 171,172,381 | C on all 24 words | 2,181,562,272 |
| 612,368,336 | 260,931,048 | Drop negative output correction | 2,183,640,765 |

The signed integer replay matched 80,256 literal polynomial
coefficients and 40,128 joins on 5,016 vectors at 132
physical roots. The [full worker check](gfn_fold_interval_check.py)
fed the inputs and expected outputs into the selected
compiled C++ header. Clang UBSan agreed on all 80,256
signed terminal outputs. It checked both shift boundaries
and signed limits on 440 inputs and detected the missing
or reversed negative modulus. The complete selected host
square matched 23,068,672 normalized outputs, rejected
1,835,008 damaged-root words and passed nine connected
boundaries on the two input shapes with wrap and scale
controls. These tests exercise the primality engine's
arithmetic on full-size inputs.

### Pairing two roots per access

In the [generator and audit](gfn_twinned_roots.py) each run
uses base B in 2, 32, 512 or 8192. For a lane starting
at \(B+i\), the second index is \(B-1-i\). At each index
use one forward and one inverse singleton at depth 0.
The seven 16-byte records hold the following root groups.
The normal and reflected reads of a record are at the
two complementary indices.

| Depth | Forward pair | Inverse pair | In both directions |
| ---: | --- | --- | --- |
| 1 | (0,1) | (0,1) | |
| 2 | (0,1) | (3,1) | |
| 3 | (0,4) | (3,7) | (1,5) |

The depth-one planes use their own prescribed roots.
At depth two duplicate group 1. At depth three use
the shared plane once at each index. Reorder registers to
implement exactly the old forward and inverse orientation.
Sixteen records of eight bytes per base index fit in
the existing space for eighteen. Keep the deep roots and
the base-one pair in their existing positions. Total
allocation remains 71,513,728 bytes for all fields.

An independent natural power enumeration verified 2,883,562
signed root and quotient pairs, exercised all 139,808 early
slots excluding the header and base one, and detected 33
changes. All 74,000 requests over distinct warp starts
fit in one aligned 32-byte sector. The control has 131,072
live early slots per field including header and base one
and the new layout has 139,810. This increases the total
active table footprint from 27.50067 to 28.23349 MiB.

## Stand-alone compilation

Two disassemblers agreed on 36 kernels. All fit the minimum
block counts with zero stack and spills. The [driver](gfn_fold_reuse.py)
counts the three stand-alone paths, one warp each, retaining
all predicated sites. The plain, high and wide columns count
exact IMAD, IMAD.HI and IMAD.WIDE mnemonics. LDG counts
global read instructions regardless of width.

| Variant | Forward | Middle | Inverse | Sum | Plain | High | Wide | LDG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| control | 803 | 1827 | 800 | 3430 | 777 | 315 | 109 | 176 |
| forward | 771 | 1795 | 800 | 3366 | 776 | 315 | 109 | 176 |
| shift | 772 | 1751 | 769 | 3292 | 777 | 315 | 109 | 182 |
| both | 732 | 1687 | 737 | 3156 | 908 | 315 | 109 | 182 |
| half | 803 | 1765 | 800 | 3368 | 796 | 315 | 109 | 176 |
| twin | 800 | 1807 | 781 | 3388 | 778 | 315 | 114 | 120 |
| shift_half | 772 | 1688 | 769 | 3229 | 796 | 315 | 109 | 182 |
| both_half | 732 | 1624 | 737 | 3093 | 929 | 315 | 109 | 182 |
| twin_shift | 765 | 1731 | 750 | 3246 | 780 | 315 | 115 | 127 |
| twin_both | 723 | 1667 | 718 | 3108 | 908 | 315 | 115 | 125 |
| twin_shift_half | 765 | 1668 | 750 | 3183 | 796 | 315 | 115 | 127 |
| twin_both_half | 723 | 1604 | 718 | 3045 | 929 | 315 | 115 | 125 |

The last line saves **11.224490%** of the stand-alone sum.
A separate assembly review found 56 expected paired loads
and one additional merged header load, plus six extra
reloads of the negative constant. The pre-cache model
saves 70.125 MiB of sector requests per ordinary square.
The enlarged live set and device cache policy affect
realized traffic. The cooperative paths below have
different instruction schedules.

## Full worker result

Generated [the two 59-file workers](gfn_fold_interval_t4.py)
from the original cooperative ring with a second transform
namespace and bank for the revised arm. Sorted source-map
SHA256 values follow.

* Shift one 504e018cf8b69190b0ca51fb3ee32479dbd482fdd04d5cc04aea7c938f9a1ea7
* Shift four 5e37418141d451aead970c27fd83aafa26bc9fe2edf631c12e57b7e68a49a6ef

Both Linux executables built with all 17 trial kernels
free of stack and spills. The revised cooperative kernels
and columns use 64 registers and 32 KiB shared per block,
and the middle uses 80 registers and 17 KiB. Three separate
support kernels from the six-field code have the same
12, 12 and 20 byte spills seen in the preceding build.
The decoded instructions through EXIT of all six stand-alone
transform functions agree with their earlier separate builds
on both schedules.

An independent dispatch review found the matching bank at
every launch, with a separate negative modulus on the new
path. The GMP prefix and damage controls use ordinary forks
before the new bank is created. Six-field block validation
and the round-zero and per-visit comparisons exercise the new
transform. The [offline check](gfn_fold_interval_check.py)
verified the timers after bank and namespace substitutions,
all 3,197 exponent bits, 784 and 796 triples, and an isolated
import with both compiler choices for each package.

### Internal arithmetic paths

The [original loop derivation](gfn_direct_sass.md) applies
to the control. The [same participating warp weights](gfn_fixed_interval.md#from-middle-instructions-to-the-repeated-step)
apply to both sides. All four combinations of physical
input and multiplier agree. Offsets below are inclusive
hexadecimal cuobjdump addresses in the new kernel.

| Role | New PC range | Warps | Original sites | New sites |
| --- | --- | ---: | ---: | ---: |
| Carry | 2510–5170 | 65,536 | 679 | 711 |
| Forward | 52d0–8000 | 45,056 | 806 | 724 |
| Held inverse | 8010–ac50 | 352 | 787 | 709 |
| Inverse | ac60–d9a0 | 44,704 | 804 | 725 |
| Middle | 0000–6430 | 45,056 | 2,582 | 1,604 |

Despite identical carry source, the revised binary has
32 extra sites per carry warp. The totals charge these.
There is no new inner arithmetic loop. The converged
shuffle path passes through each BRA.DIV. The columns
and carry total 117,033,120 versus 111,876,608.
Adding the middle gives **233,367,712 versus 184,146,432**
visits, saving **21.091727%** against the original and
**7.626771%** against the fixed octet. Giving the original
388 disabled sites per middle warp zero cost reduces the
first difference to **14.701998%**.

An independent count also included column dispatch.
Active forward, held and ordinary inverse visits change
from 15, 13, 10 to 21, 19, 16 respectively. Include the
four idle slots of 352 warps at 15 and 21 visits. This
gives 234,516,288 versus 185,844,128, saving **20.754277%**
or **14.371182%** with the disabled sites free. Common
entry, grid synchronization and polling, bootstrap, carry
dispatch, host launches and interval ends remain outside
this comparison. The new grid barrier path also contains
one more special-register read per warp per transition.

### Throughput risks

| Count per internal step | Original ×1 | Revised ×1 | Original ×3 | Revised ×3 |
| --- | ---: | ---: | ---: | ---: |
| IMAD low | 37,673,952 | 45,018,080 | 37,694,432 | 44,882,560 |
| IMAD.HI | 17,186,816 | 17,186,816 | 17,186,816 | 17,186,816 |
| IMAD.WIDE | 14,032,896 | 14,303,232 | 14,032,896 | 14,303,232 |
| IMAD.X | 1,356,128 | 1,048,576 | 1,355,776 | 1,114,112 |
| Global read sites | 8,716,288 | 6,508,544 | 8,716,288 | 6,508,544 |

These product counts include unsigned variants. The
additional plain multiplies raise that count by 19.49%
and 19.07%. As an operation-count sensitivity, charge two
units for each of the first three rows, one for all others
and zero for disabled old middle sites. The visit-weighted
savings then fall to 8.471493% and 8.525659%. Equal weights
of 5.168324 and 5.255508 for those three rows erase the
respective proxy gains. These weights are hypothetical.

Global load visits fall 25.328947% but summing instruction
width times lane count before coalescing gives 1,731 versus
1,786 MiB. Wider reads and broadcasts account for the
difference. A reduction in sector requests and an increase
in logical bytes are compatible. Device throughput, cache
hits, register dependencies and thermal rates remain open.

### Receipt and release checks

Using the [shared parser](gfn_fixed_interval_replay.py)
with [the two new pins](gfn_fold_interval_replay.py),
both 190-line synthetic schedules passed with the actual
build logs. A bad replacement of any individual line,
119 further resource changes per schedule, reduced block
counts on each timed kernel, equal timing, an impossible
runtime and five source mutations per schedule failed.
The previous 186-line fixtures with 91 extra resource
controls still passed their positive and negative checks.
Synthetic times receive zero weight.

A [second request for the fixed octet](gfn_fixed_interval.md#second-shift-one-allocation)
failed with HTTP 503 before assignment. No new GPU runtime
or bill. For the next available free T4, prioritize this
combined version against the original and use the approved
separate replication if the first point passes. Hold
[112,729.032848 / 113,852.375993 T4-years](gfn_wave_quantile.md)
at the existing matched probabilities. No measured price
reduction from these compiler experiments. The baseline
charges screening, retries, proof and independent verification.

## Reproduction and resources

Use the [pinned Python environment and CUDA compiler](gfn_direct_sass.md#reproduction).
On the Mac run these scripts with that same low-priority
single-thread Python prefix, using empty task directories
for each staging operation.

~~~text
gfn_half_fold_check.py
gfn_twinned_roots.py
gfn_fold_reuse.py host twin_both_half
gfn_fold_reuse.py stage /tmp/fold-standalone
gfn_fold_interval_check.py stage /tmp/fold-workers
~~~

In the single-core compiler guest use the two scripts
gfn_fold_reuse.py and gfn_direct_sass.py plus the staged
stand-alone directory. Run the following with its path
and the unpacked official CUDA 13.0.88 toolkit.

~~~sh
nice -n 19 python3 -B -u gfn_fold_reuse.py build /tmp/fold-standalone /var/tmp/gfn-cuda
nice -n 19 python3 -B -u gfn_fold_reuse.py audit /tmp/fold-standalone
~~~

For each staged worker use its compile.json command in its
own folder with bin on PATH and the toolkit lib directory
on LIBRARY_PATH. Save standard error as full_compiler.txt.
Run cuobjdump --dump-sass check into assembly.txt and use
gfn_fold_interval_check.py audit /tmp/fold-workers on the
returned directories in the pinned Mac environment.
The first worker comparison uses gfn_fold_interval_t4.py
--point one --run and its released ID with
gfn_fold_interval_replay.py. Only after passing use
--point four --run, then add --replication and the new
ID to the replay. The device receipts remain outstanding.

The one-core 1 GiB Debian 13 guest used 9.27 CPU / 9.46
elapsed seconds for 12 builds and 26.71 CPU / 27.11 elapsed
for the two complete workers. Peak build RSS 370,796 KiB.
It was stopped and deleted. Provisioning and transfer
are additional. Selected M4 measurements follow.

| Operation | CPU seconds | Elapsed seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Natural power and root layout audit | 5.19 | 6.72 | 166,100,992 |
| Independent mask and polynomial replay | .94 | 1.35 | 16,580,608 |
| Stand-alone staging | .62 | .78 | 71,254,016 |
| Stand-alone assembly audit | .14 | .17 | 45,203,456 |
| Full square and connected carry | 31.16 | 33.56 | 371,408,896 |
| Packaged header and schedule preflight | 1.94 | 2.11 | 127,746,048 |
| Both integrated disassembly checks | 1.22 | 2.73 | 127,795,200 |
| Independent integrated paths | .72 | 1.48 | 20,267,008 |
| New synthetic receipts | 1.41 | 1.54 | 77,201,408 |
| Prior synthetic regression checks | 1.27 | 1.30 | 76,529,664 |

These are individual timings. Pilot scripts, setup, early
checks and code review are additional. One early path
inspection spanned a host suspension. A preliminary timer
comparison picked up the next section's leading comment.
The final check delimits the two copies before comparison.

## First shift-one allocation

On December 21 attempt 9251b76762dc487a9e49adcf679d2145
returned HTTP 503 before assignment. No retry interval was
reported. The delayed assignment check closed the budget
in 64.36 seconds. The archived 59-file source map matched
the pinned combined worker. Initial, release and subsequent
meter checks were idle with zero balance and zero metered
CU. There was no assigned endpoint or result. The M4
controller used 1.54 CPU / 66.60 wall seconds and peaked
at 125,501,440 bytes. The first timing remains pending.
Allow the service to recover before another allocation.

# Dense eleven-field trajectory through a protected restart

## Protocol before the physical run · December 21, 2026

The [sparse trajectory](gfn_discovery_direct_chain.md) exercises a
small set of physical positions at the upper endpoint. Test densely
populated inputs, export and import of every coordinate, a fresh
midpoint redraw and continuation from the actual restored image.
Use the smaller S of the [grid endpoints](gfn_discovery_direct_kernel.py)
first, then the larger. At length \(n=2^{21}\) run the shifted
last inverse, multiplier 1 with the cooperative carry, then 3 with
the standalone two-halo carry, a checkpoint and another 1 with the
cooperative carry. Run all eleven transform planes under Clang
UBSan with serialized exchanges, one low-priority CPU thread and
no accelerator or cloud. Reuse the archived arithmetic and prices.

Take \(B=512S,\ M=B^n+1\), K=256. Use Python Random(20261221601)
for a K-digit centered block Q with a positive leading digit.
Repeat it n/K times with position-dependent signed carries from
independent midpoint streams. Use mt19937 with seeds 20261221602
through 20261221606 modulo \(2^{32}\) for the initial recoding,
two squares, restart redraw and last square. Check every stored
coordinate by independent lifts, all eleven congruences and word
ranges. Before each square certify the .495 ST coefficient guard
using the top 18 bits with an auxiliary exact convolution and
an absolute remainder bound. Cross-check selected coefficients by
direct summation. Reject any mismatch, bad range, failed guard,
or ineffective corruption control.

Check the whole represented integer independently by applying
\((1-J^K)^{2^t}\) to the actual digit image after t squares. Use
signed wrap \(J^n=-1\) and compare with short integers
\(D_0=2Q,\ D_{t+1}=512a_tD_t^2\) using exact base-B carries.
The checkpoint must preserve this identity while changing the
representation. Include single-residue corruption, a consistent
one-digit value error, incorrect wrap and equivalent representation
controls. Verify the oracle itself on small rings by direct integer
calculation. Charge zero speedup from a host correctness test.

## Retained-image comparison before measurement

Both dense endpoints passed through three squares and the ordinary
checkpoint. Test whether retaining the verified compact image and
export carry c eliminates the repeated six-field projection on
8160 of 8192 draw indices per digit. First check the same draw
against the import and fresh redraw at every position. Continue
the third square from the retained-image result, allowing signed
representatives to differ. Require identical decoded digits,
all previous guards, a nonzero number of exceptional draws and
changes in the recoded digits. Check exceptional draws at both
neighbors of every midpoint threshold, signs and wrap, including
c at the extremes. Reject a shortcut that needs future draws to
choose its checkpoint image. Measure the actual count of calls
to the projection. Price storage and data movement separately
from the projected savings on arithmetic.

## Host timing protocol before comparison

Compare a full signed redraw from a resident compact image with
the retained-carry implementation. The original uses its exact
midpoint on e. Check the output words for equality on these
fixtures, including the signed seam. Cold-import equality at
thresholds is a separate requirement from matching direct redraw
on e. Use a full 11-plane read, all physical input checks, the
outgoing decision, the neighbor correction and disjoint writes.
Use one M4 thread, Clang −O3, both endpoints and equal streams.
Generate a panel of 8,192 random signed digits at each endpoint
using Python Random(20261221630), augmented by extreme digits
and representatives. Populate the ring by sampling the panel
with replacement. Pay the extra read of the 16-bit carry plane.
The comparison assumes it is already stored by the verifier.

Warm up each method once. Use eight pairs with a fresh midpoint
vector per pair and alternate which method runs first. Report
the median wall time of each, range of paired time ratios,
and the pooled wall and CPU ratios. Require both medians to
improve by at least 10% and every pair to favor reuse to advance
to a device comparison. Keep preallocation,
input generation, status handling and output comparison outside
the paired clocks where common. Timers include all per-position
reads and writes of the redraw. Report the overall driver cost
including compilation and untimed work.

## Second timing protocol

The first test saved 3.70% and 6.52% of pooled wall time. Both
missed the 10% median criterion. Test splitting the decision
from the output, with an extra signed byte per digit. Read
the compact words for decisions only at unresolved coordinates
in the trial and the first six planes at every coordinate in
the control. Use the same contiguous field-by-field adjustments
and all raw input checks in both. Preserve the original baseline
for an additional bytewise check on the warmup. Use identical
panel construction and an independent draw stream seeded with
20261221632 modulo \(2^{32}\). Keep eight alternated pairs and
the previous timing criterion at both endpoints. Account for the
added memory traffic separately. This is a host test.

## Matched confirmation protocol

The separated trial passed every pair. Its exceptional branch
matched the ordinary import, which can choose a different digit
from direct redraw at a rounding boundary. The fixtures had equal
outputs. For confirmation, both arms must implement the exact
resident-image rounding rule on every input. Retain ordinary
import equivalence in the independent three-square replay. Plant
the disagreement at index zero of each timing warmup. Require
the sign of the last carry, distinct cold and resident floors
and byte equality in both timed resident implementations. Use
new seeds 20261221640, 20261221641 and 20261221642 and
add the four-field overlap cell before measuring confirmation
results. Compare contiguous passes at all three radices.
Keep the eight pairs and original timing criterion per radix.

## Why a short integer checks the entire dense trajectory

Write \(E=\sum e_i B^i\bmod M\) for the stored scalar. The
ordinary scalar is \(512E\). The signed cyclic shift J multiplies
by B modulo M. Decorating the initial repeated block with
\((J-B)h\) preserves E. The geometric sum gives
\((1-B^K)E_0=2Q\bmod M\). Any common divisor of \(1-B^K\)
and M divides 2, and M is odd. Consequently
\[
 (1-B^K)^{2^t}E_t=D_t\bmod M,\qquad D_{t+1}=512a_tD_t^2
\]
uniquely specifies the correct scalar for every tested t. The
[integer reference](gfn_discovery_shift_dense.py) needed just 256,
513, 1,025 and 2,049 base-B digits. The reference grows by about
a factor of two per step. The construction checks short trajectories
from this family of inputs.

The [host checker](gfn_discovery_shift_dense.cpp) decodes each
digit with a six-field mixed-radix lift, then checks all eleven
residues, signed intervals and the digit bound. Set
\(\Delta=(1-J^K)^{2^t}e-\operatorname{digits}_B(D_t)\).
The kernel of evaluation at B modulo M is \((B-J)\mathbb Z^n\).
Indeed those columns evaluate to zero, and reducing by the
relations leaves one generator with relation \(B^n+1=0\).
For the three squares \(\|\Delta\|_\infty\le257B\). If
\(\Delta=(B-J)c\), then
\((B-1)\|c\|_\infty\le257B\), so the integer carries have
magnitude at most 257. Start with the centered residue of
\(-\Delta_0\bmod B\) as incoming carry. Divide each difference
plus incoming carry exactly by B and check the last quotient
equals the negative starting carry. Reversing the lag signs
at the seam failed the first carry check on every physical image.

Before each square take \(H_i=\lfloor 2^{18}e_i/B+1/2\rfloor\).
For signed cyclic convolution and \(U=2^{18}\), each product
has rounding error at most \(U+1/4\) in units of \(B^2/U^2\).
With T the product of the six fixed primes, the resulting bound is
\[
 \frac{\|e*e\|_\infty}{ST}
 \le\frac{B^2(\|H*H\|_\infty+n(U+1/4))}{STU^2}.
\]
The [auxiliary convolution](gfn_aligned_octet_second.py) is exact
since \(2nU^2<29\cdot2^{57}+1\). Four direct high-part sums
per square and one full signed sum per transformed plane agreed.

## Exact redraw from a verified carry

The [checkpoint conversion](gfn_discovery_shift_checkpoint.h) uses
the [physical order and scales](gfn_discovery_shift_checkpoint.py).
At each export verify the compact digits, the twelve ordinary
words, \(|e|\le B\), \(|c|\le512\) and
\[
 x=512e-Bc+Jc,\qquad |x|<B .
\]
Freeze and protect the checked e and c before generating any
new draws. The carry at index zero uses the negated last word.
Let \(v=\operatorname{center}_{512}(x)\in[-256,255]\),
\(\ell=(Jc-v)/512,\ k=J^{-1}\ell\). Restoring from ordinary
words produces
\[
 e'=(x-v)/512+S J^{-1}v=e+\ell-Bk .
\]
With fresh \(u=8j+4,\ 0\le j<8192\), ordinary restart rounds
\(h=\lfloor e'/B+u/65536\rfloor\). As \(Jk=\ell\), its result
equals \(e+(J-B)g\) with
\[
 g=h+k=\left\lfloor\frac{e+\ell}{B}+\frac{u}{65536}\right\rfloor
 =\left\lfloor\frac{16c+j+1/2+16(x-v)/B}{8192}\right\rfloor .
\]
Here \(|\ell|\le1\) and \(B>16384\) imply \(|g|\le1\).
Also \(x-v\) is divisible by 512 and has magnitude at most B.
For resident redraw the direct floor on e uses \(Jc\) in
place of v inside the last numerator. Its perturbation has
magnitude below \(16+16/S<16.5\). In both cases put \(b=16c+j\).
For \(16\le b\bmod8192<8176\) the exact result is
\(\lfloor b/8192\rfloor\). The 32 other indices use the existing
projection with exact integer comparison near a threshold.
Resident redraw projects e. Cold-compatible redraw projects
\(e+\ell\), with \(\ell=\lfloor((Jc)+256)/512\rfloor\).

At \(e_{n-1}=-B,\ c_{n-1}=-512,\ e_0=\lfloor-B/16384\rfloor\)
and \(u_0=4\), the resident floor is −1 and the cold-compatible
g is zero. Each timing warmup checks this disagreement. A separate
enumeration of 8,396,800 carry and index pairs confirmed exactly
32 unresolved indices per carry. Independent integer checks
matched on 17,712 coordinates and 131,072 threshold neighbors.
Uniform fresh indices give 8,192 expected projections per ring.
All positions can require projection in the worst case.

## Connected results

All 96 small-ring integer and equivalent-representation cases
passed. All 96 wrong-wrap and 384 one-digit controls failed as
intended. Each endpoint also checked 65,536 directed neighbors
that reached the exact fallback. The coarse floor alone failed
32,768 times per endpoint.

| Endpoint | Pre-square bounds divided by ST | Peak check carries, including restart | Redraw projections | Changed high parts |
| --- | --- | --- | ---: | ---: |
| Low | .138059, .128484, .133804 | 2, 4, 14, 14, 205 | 7,918 | 699,887 |
| High | .167366, .168091, .169793 | 2, 3, 13, 14, 191 | 8,043 | 699,169 |

All 20,971,520 stored digits were nonzero in the ten images.
The six squares passed 138,412,032 inverse word bounds and 66
full signed coefficient checks. At each restart the verifier
checked 25,165,824 ordinary words and 23,068,672 compact words
per stage, detecting 69 injected faults. The retained path
skipped 4,178,343 of 4,194,304 projections (99.61946%).
The remaining projections resolved without exact fallback on
these two trajectories. All retained digits agreed with the
ordinary restart, and the retained output fed the third square.
The repeat reproduced every reported count and bound. Both
endpoints reused the draw seeds.

The [host interface](gfn_discovery_direct_chain.h) serializes
barriers and gathers and scatters natural columns through the
tiled addresses. The ordinary checkpoint used memory. Concurrent
device dispatch, durable recovery and long trajectories remain
open tests.

## Matched host timings

The [driver](gfn_discovery_shift_refresh.py) and
[two-pass implementation](gfn_discovery_shift_refresh.cpp) compared
resident rounding in both arms. The first pilots saved 3.70% and
6.52% interleaved, then 66.03% and 66.93% with contiguous passes.
Those pilots used the cold-compatible exceptional rule in the
trial. The planted seam distinguishes the rules in confirmation.

| Cell | Median control → retained ms | Min–max paired wall ratio | Pooled wall | Pooled CPU | Repeat pooled wall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Low | 44.628 → 15.112 | 2.519–3.558 | 3.011× | 3.051× | 3.179× |
| High | 43.625 → 13.479 | 2.649–3.654 | 3.129× | 3.120× | 3.294× |
| Four-field overlap | 54.304 → 16.915 | 1.796–3.836 | 2.952× | 3.105× | 3.248× |

Each run won all 24 wall and CPU pairs with byte-identical
outputs. Pooled wall savings in confirmation were 66.79%,
68.04% and 66.12%. The repeat used the same inputs. The matched
interleaved control saved just 1.13%, 1.36% and 3.39%, failing
the timing gate in all three cases. The benefit depends on
access order. The panels resample 8,200 constructed digits.
These measurements cover an isolated resident CPU operation.

Each contiguous version reads the 4 MiB draw table, reads
and validates 88 MiB of signed planes, writes a disjoint
88 MiB image and uses a 2 MiB plus one byte sign vector.
Before cache effects, the decision pass replaces 48 MiB of
six-plane reads by 4 MiB of carries and an expected .1875 MiB
of refinements. The common sign vector is read once per plane
with neighboring byte reuse. Sparse reads can fetch whole cache
lines. The paired clocks exclude preparing and protecting c,
draw generation, upload, allocation, publication and comparison.

## Search cost sanity check

Both [archived T4 reports](gfn_ring_materialization.py) matched
their recorded SHA-256 digests. Read the three DRAW lines in
each report, phases −1, 0, 1. The first time is table generation
and upload. The last is the third arm's device refresh including
completion, as in the [timer](gfn_warp_variants.cuh) and
[sustained harness](gfn_ring_sustained_t4.py).

| Prior T4 | Table ms | Third arm refresh ms |
| --- | --- | --- |
| Shift one | 21.316049, 12.508928, 20.905272 | .817636, .807394, .812041 |
| Shift four | 12.639611, 12.037305, 12.791439 | .809192, .807548, .809319 |

The means were 15.366434 and .810522 ms. Refresh accounted for
5.01% of their combined time. The largest of all 18 refreshes was
.905822 ms. These six draws include startup and use the earlier
moduli and kernels. Use them only to assess scale.

Use the [tight counts](gfn_discovery_direct_budget.md#tight-count-and-price-test)
with the [alternative grid](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds).
One millisecond per refresh costs
\((210444N+683\cdot1.05J)/(1000\cdot31557600)\) T4-years
for N jobs and J retry starts. The two exposures are 10.742158
and 10.850679. A hypothetical threefold improvement on .810522 ms
saves **5.805 / 5.863 T4-years** before overhead, about .0052%
of the matched always-split comparison. Adding .540 ms per export
would consume the entire gain. Even zero time at that mean saves
only 8.707 / 8.795 T4-years. Tripling the speed of the entire
23.203218 ms provision would save 166.168 / 167.847 T4-years,
including costs outside this optimization.

The current price floor credits zero savings. The
[shifted projection](gfn_discovery_direct_stress.md#what-the-two-t4-receipts-measure)
of 110,522.648 / 111,611.204 T4-years still requires device
validation and overhead charges. The separate
[bounded-retry budget](gfn_wave_grant_limit.md#result) is
112,535.807783 / 113,653.136004 T4-years at modeled half odds
including screening, proof, independent verification and audit.
It uses different job counts. Prioritize the repeated square and
measure the complete device path including exits, random table
generation, checks and publication before pricing the new arithmetic.

## Reproduction and resources

Append each command tail below to the [one-thread offline Python
prefix](gfn_direct_sass.md#reproduction) ending in python -B -u.
The dense run uses Clang −O2 with UBSan, the timings Clang −O3.

~~~text
gfn_discovery_shift_dense.py
gfn_discovery_shift_refresh.py --planes
gfn_discovery_shift_refresh.py
~~~

The final dense replay used 43.30 CPU / 57.67 elapsed seconds,
peak 373,669,888 bytes. The initial ordinary and retained replays
used 33.40 / 35.89 and 34.43 / 36.72 seconds. The interleaved
and contiguous pilots used 5.99 / 6.90 and 4.01 / 4.97. The
confirmation used 5.67 / 7.14, peak 291,799,040 bytes. The final
interleaved and contiguous checks used 8.60 / 9.24 and 4.77 / 5.12.
These eight drivers totaled 140.17 CPU / 163.65 elapsed seconds
on a low-priority M4 thread. The separate reduced checkpoint
tests used 7.29 CPU seconds. No GPU or cloud allocation.

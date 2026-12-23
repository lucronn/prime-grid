# Tiled middle transform and signed slice endpoints

## Checks selected before compilation

The [sector replay](gfn_aligned_octet_reuse.md#physical-result)
preserves one 88 MiB image through the middle and all
internal boundaries. Test whether the [ordinary slice](gfn_ring_segment.cuh)
can use it without a third image or a copy. The first forward
column reads a separate field-major input and writes tiles.
The middle and internal columns read and write tiles in
place. The last inverse column also stays tiled. Change
only the source of the final ordinary carry to read the
tiled inverse, including both halos. Its destination is the
separate ordinary signed buffer. An in-place transpose
at either boundary would require a different proof.

Use the generated [fixed-shift arithmetic](gfn_aligned_octet_shift.md)
and [packed two-halo carry](gfn_aligned_octet_kernel.py)
for both 1 and 3. Check the generated expressions at every
logical position and all 11 fields. Require the physical
permutation to commute with each read and store. Check
both wings and masks, all middle register contacts,
wrapped halo threads, the two padded ends and every group
of 32 lanes. Require equal counts of 32-byte sectors and
128-byte lines touched per warp instruction. Reject
omitting the field stride, undoing the middle lane map or
interchanging the two middle masks wherever they differ.
Require one-to-one block ownership of every in-place set
and full loads before any conflicting stores.

Check Clang sm_75 virtual code against the original at
both surviving base endpoints. Verify that all data
and root memory counts, barriers and shuffles agree.
Measure additional work by the existing equal-weight
proxy and debit positive changes on the middle every
step and the ordinary endpoints once per slice.
Keep zero native timing credit. Determine the largest
unpriced cost the earlier charge can absorb before
the historical estimate is missed. Hold candidate supply,
sieve depth, density, failure recovery and proof charges
fixed in this sensitivity.

## First correspondence and cost

The [address replay](gfn_aligned_octet_tiles.h) accepted
23,068,672 read/write pairs at each of the entry column,
middle and exit column, all 23,251,712 two-halo carry
reads and 2,097,152 emitted positions. The physical map
permutes aligned lines of 32 words and preserves the
offset within each line, so counts per instruction of
both 32-byte sectors and 128-byte lines are invariant
for every warp and every active subset of lanes. A
missing middle lane permutation damaged 11,534,336
loads, swapped middle masks damaged 17,301,504,
and the old field stride damaged 21,137,920 carry reads.

The first Clang run added six instructions to the
entry forward, three to the last inverse, eight to the
final carry and 34 to every middle. All checked memory,
barrier and shuffle counts agreed. The middle now has
2,416 virtual instructions per lane. Test hoisting the
shared part of each group of four register addresses.
Both masks are multiples of four. Thus
\[
 (i\mathbin{\mathrm{xor}}m)S=
 ((4\lfloor i/4\rfloor)\mathbin{\mathrm{xor}}m)S+
 (i\bmod4)S,\qquad S=8\cdot11\cdot16384.
\]
Use one base pointer per group with constant offsets.
Try a second form using the two high mask bits as
signed increments from a common origin. Require identical
addresses and the same instruction checks. Prefer the
smallest repeated instruction count with exact addresses.
Keep the original tile order for the cache and column
tests. Charge the worse earlier root-aware proxy before
the remaining timing calculation.

## Regrouping result and matched control

The four-register grouping took the tiled middle to
2,402 instructions. Signed increments took it to 2,340,
removing 20 XORs, 22 wide multiplies, two ORs and 16
64-bit additions while adding 18 other instructions
against the original field-major count of 2,382.
The same offset identity applies to the existing
field-major transform by setting S to 256. Compare that
form before attributing any benefit to tile order.
Require generated address equality for every input lane
and both masks. Test both 11-field installations. When
isolating the cost of the tiled permutation, charge the
positive difference relative to the improved control and
give no credit for the common reduction. As an additional
sensitivity compare the original unoptimized middle.
The official prices still use measured rates.

## Address identity and ordinary endpoints

For \(i=4a+b\) and \(m\in\{0,4,8,12\}\) the
base is \(mS\). Add bS, then for each of bits 4 and
8 set in i, add that bit value times S with a negative
sign if the same bit is set in m, positive otherwise.
This toggles exactly those bits of m. Each intermediate
offset is in \([0,15S]\) and the full address is less
than 23,068,672 words. Both layouts therefore admit the
same signed formula. The [generator](gfn_aligned_octet_tiles.py)
checked every generated register offset against the
original permutation or its tile-first image. The
field-major control reached 2,345 instructions, saving
37. Only five of the 42 saved by the tiled form distinguish
it from the control. These are virtual counts. There
are no measured middle-pass times for either form.

The mapping of ordinary index \(i=4096r+32t+c\) in
field f is \((11t+f)16384+32r+c\). For entry and exit
columns, the register step is 32 rows at pitch 32
inside the tiled image, and 32 rows at pitch 4,096
on the original input. The forward entry reads the
ordinary outer wing, while the inverse exit writes
the tiled outer wing. Each half of a tile covers its
8,192 words exactly once in each direction. For the
middle, let l be the outer lane (bits 3 and 5 exchanged).
Within one register group its tile is \(\lfloor l/32\rfloor\)
plus eight times the masked register. The 256 threads
of a block own all 4,096 words of one row and field.
The generated transpose barriers lie between loads and
stores. Each in-place block therefore owns a disjoint
set. Internal boundaries use the separate [shuffled
host replay](gfn_aligned_octet_wide.md#full-host-results).

The ordinary carry reads plane span 16,384 starting
at the tile's first field and local index \(32r+c\).
The signed lift references the index only for its
loads. Quotient, draws, wrap and output retain the
ordinary index. The input and destination here are
disjoint, avoiding a race on the two halos. The checks
verify addresses and the preserved operations. Actual
device synchronization, memory latency, register
pressure and an integrated slice remain open.

## Revised timing test

The [column root bound](gfn_aligned_octet_rootsets.md#sector-results)
allows a maximum extra charge of 126.335300 µs in the
24 matched cases at full conversion. The earlier
standalone proxy gave 339.352597 µs before traffic.
In the [complete kernel](gfn_aligned_octet_dispatch.md)
the compiler hoisted work outside the loop. Compare
against the recurring paths plus their actual startup,
including both shifts and both multipliers. Do not
also debit the standalone setup probes. Use both the
lowest and highest fixed-placement reference loads.
Treat the latter as a sensitivity. Compare full and
quarter conversion. Give no automatic price credit.

Compute matched nominal and .99-density totals with
the 81.773-bit fourth-moment quotas, mixed length 33
and plain length 32. Charge the more expensive phase
on retries and both .62 and full late-screen prices.
Debit the nine extra endpoint column instructions and
eight extra ordinary carry instructions once per slice.
Assume no middle gain first. Test also the advantage
of 42 versus no control optimization. Solve for the
largest extra time per internal launch that still
beats the earlier matched budget. Report negative
headroom. Separately bound any reordering of forty
single-column roles and 32 upper carry roles by a
linear inequality per epoch. Waive startup in this
bound and test whether the same root and traffic
charge could be carried even with free reordering.
A different schedule can change that charge.

## Combined result at fixed discovery odds

The [full-loop counts](gfn_aligned_octet_dispatch.md#full-loop-comparison)
give 225,546.375 for the original cooperative comparison
at the chosen placement, also the lowest of the legal
fixed placements. The highest is 231,268.750. The tiled
kernel gives 212,237.375 at multiplier one and 212,493.4375
at three. Converting the difference at the previously
fixed scale of 4,999.562 µs and paying 16 extra barriers
gives only 144.039694 µs mixed and 147.303340 plain
against the lowest reference. Charge multiplier three
throughout the mixed phase as a ceiling. Use the unit
multiplier in plain. Taking the more expensive phase
on retries gives the plain price throughout the panel.

Let \(\alpha=4999.562/8033501696\) µs per weighted
instruction and \(J=11\cdot2^{17}\). The positive
endpoint charge is
\[
 E=\alpha(9J+8\cdot8257\cdot256)=18.599514\ \mu s
\]
once per slice. This includes no credit for cheaper
ordinary arithmetic. The middle assumption \(m=0\)
charges no difference between the two signed address
forms. Counting the entire gain against the original
unoptimized form gives \(m=42\) or 37.685907 µs per
step. In a slice of length l, with pre-traffic internal
saving g and traffic conversion f, subtract
\[
 \frac{(l-1)(g-126.335300f)-E}{l}+\alpha Jm
\]
microseconds per step from the transferred cooperative
phase rate. The all-root charge is an upper bound on
the trial penalty at fixed data order. It is used as
a stress, with the reference granted free column roots.

The [price replay](gfn_aligned_octet_tile_price.py)
reproduces the unchanged-grid costs of 114,975.848159
and 116,119.266778 T4-years at .62 late pricing. These
include the same [screening, recovery, audit, proof and
replay budgets](gfn_aligned_octet_quota.md#proof-and-survivor-checks).
Use the same 1,600,003 / 1,616,166 primary jobs and
3,187,191 / 3,219,311 retry starts, giving modeled
discovery and proof probabilities .5000883668069 and
.5000885086813. One extra µs at every internal launch
costs 16.466677 or 16.633018 T4-years. Headroom is the
additional internal time keeping the earlier historical
price at nominal density and .62 late pricing. A negative
value is an additional saving still required.

| Original load | f | m | Nominal with .62 | Nominal with full late fee | .99 with .62 | Headroom µs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lowest | 1 | 0 | 114,690.529 | 115,675.048 | 115,831.065 | −141.917 |
| Lowest | 1 | 42 | 114,050.535 | 115,035.055 | 115,184.607 | −103.051 |
| Lowest | .25 | 0 | 113,130.287 | 114,114.806 | 114,255.062 | −47.166 |
| Lowest | .25 | 42 | 112,490.293 | 113,474.813 | 113,608.604 | −8.300 |
| Highest | 1 | 0 | 113,489.539 | 114,474.059 | 114,617.944 | −68.983 |
| Highest | 1 | 42 | 112,849.546 | 113,834.065 | 113,971.485 | −30.117 |
| Highest | .25 | 0 | 111,929.297 | 112,913.817 | 113,041.941 | +25.769 |
| Highest | .25 | 42 | 111,289.304 | 112,273.823 | 112,395.482 | +64.635 |

Neither endpoint placement reaches the historical price
at full conversion. At the specified placement with
.62 late pricing and no middle credit, the nominal time
is 2.079956% higher than historical (0.979624×).
The favorable high-load, quarter-conversion case with
all 42 instructions credited would save .947294%
(1.009564×). No probabilities are assigned to placement
or conversion. The latter case is unsuitable as a new
reference. Even at zero extra traffic, 15.582 µs is
missing in the specified placement with no middle credit.

## Limit on reordering at fixed traffic

Keep 40 lower column roles, up to 32 upper roles in one
complete carry per epoch, and the same compiled role
costs. Let I = 881, F = 899, C = 628 or 630, idle upper
u = 13. Charge one barrier each epoch in equivalent
load units \(b=1.395411/(20480\alpha)\), with the
same convention on the reference side. Put
\[
 x=(I+u+b)/40,\qquad y=(F+u+b)/40,\qquad
 z=C-u-8(y-x).
\]
For i inverse and f forward tasks and flag c for carry,
the maximum SM load plus b is at least \(ix+fy+cz\).
For no carry, a convex combination of the active column
costs including u and b fits below the maximum. With
carry and more than eight columns, at least one column
pairs with carry. For at most eight forwards, the
right side is at most \(40x+8(y-x)+z=I+C+b\).
More than eight forwards forces a paired forward,
and \(40y+z\le F+C+b\). At one through eight columns
the right side is at most \(8y+z<I+u+b\). With no
columns the upper role suffices. The driver checks
all 1,722 count triples per multiplier, including
empty epochs. Waive prologue, bootstrap premium, and
precedence restrictions for this bound.

Summing leaves a minimum of \(2816(x+y)+128z\)
including barriers. Relative to the lowest fixed load
plus 130 barriers, even a completely reordered trial
saves at most 238.422027 / 241.684876 µs before traffic.
Keeping the **same** full 126.335300 µs debit and
granting all 42 middle instructions still gives at
least 112,496.373 nominal and 113,614.745 stressed
T4-years at .62. These miss the earlier prices by
8.669 and 8.646 µs per internal launch. This is a
limit on reordering with a fixed debit. Another
schedule may change the debit, the prologue, the
code generated, or all three. The next discriminating
experiment should change the measured or bounded traffic
alongside the load. The first seam needs just the last
two digits of every row, in eleven final half-columns.
Test a partial early inversion of tile 127, with the
other eleven halves inverted at the end. Check full
work and matched traffic together before device testing.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_tiles.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_tile_price.py
~~~

On one low-priority M4 thread, the final generator and
address run used 9.66 CPU / 11.07 wall seconds with
151,289,856 bytes peak RSS. Including both preceding
runs, 22.72 CPU / 25.97 wall. The final price replay
used .95 CPU / 1.09 wall seconds, peak 78,561,280 bytes.
An initial calculation supplied a placeholder idle lower
cost of 16 in a consistency assertion. Replacing it
with the observed 23 reproduced every number. The
two price runs together used 1.96 CPU / 2.35 wall.
No GPU or cloud allocation.

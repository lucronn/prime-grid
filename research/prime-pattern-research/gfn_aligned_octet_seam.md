# Invert only the seam halves early

## First gate

The [tile-first carry](gfn_aligned_octet_wide.md#address-and-dependency-proof)
uses digits 30 and 31 of the last tile's preceding row for
its bootstrap. Only the second half of each field contains
these two digits. Move the eleven first-half inverses from
epoch zero to the carry on tile 126, which has no inverses
and at most 18 forwards. Merge the initial two noncarry
epochs, now a total of 33 inverses. Each surviving plan
should save one grid wait and 894 units of maximum SM load.
At most eleven fewer whole tasks will suffer the very
long reuse interval to the final carry.

Check both the original FIFO and the adjacent-reservation
order at runs seven through ten, with and without the move.
Fail on any missing bootstrap word, simultaneous reuse,
ordering violation or count mismatch. Use the emitted
[loop-cost model](gfn_aligned_octet_dispatch.md#full-loop-comparison)
and the previously fixed 3.5 MiB fully associative phase
test. Charge the [root bound](gfn_aligned_octet_rootsets.md#bounding-arbitrary-root-order)
at full conversion. Give the trial all 42 saved middle
instructions, charge the endpoints, and use the nominal
.62 late-screen hurdle. Use identical timing assumptions
for both placements of the seam. Report the quarter
sensitivity. Require positive nominal margin at full
conversion before more cache runs, kernel generation
or device consideration. This is a conservative
screening decision. A bound exceeding the allowed
traffic cannot show the actual traffic is excessive.

## Seam timing and original root charge

Use the [paired comparison](gfn_aligned_octet_seam.py).
The bootstrap reads tile 127 at local columns 30 and 31
of the preceding row in each field and uses the ordinary
draw at that logical location. All these column halves
have odd task indices. Each even half has its own 8,192
words. Inverting it in parallel with carry 126 cannot
conflict with that carry or any earlier forward, and the
barrier before carry 127 publishes both halves. The first
33 jobs fit in 40 lower halves. An empty logical epoch
zero keeps the trace's bootstrap at position two and
costs neither a dispatch nor a wait.

All 88 controls removing a required odd half from the
preload failed. Both multipliers lost 894 units of peak
work and one grid wait, saving 12.789892 µs in the
model. The 3.5 MiB phase replay saved eleven pairs of
1,024-sector fills and drains, .6875 MiB or 2.252800 µs.
The most favorable of the 16 plans was the shortened
ten-run with immediate-neighbor reservations. It took
142 nonempty epochs. Relative to the original eight-run
FIFO, it gained 51.159567 µs before traffic. The full
82.468400 µs debit left **−8.024834 µs** headroom, or
+53.826466 at quarter conversion. The other 15 also
missed at full conversion. The first run took 1.93 CPU /
2.16 wall seconds on one M4 thread, peak 79,675,392 bytes.

## Tighter root bound before further replay

The raw request count allows evictions that grid waits
can preclude. For the same 16 plans and the same phase
case replace only the root-fill ceiling. Keep the data
capacity reservation. Let D(e) contain **distinct** data
sectors in epoch e including any bootstrap and draws.
For each field consider the three possible patterns of
root access, namely inverse, forward or either. Every
column task traverses all lanes with a direction-specific
bank schedule fixed by the transform. A root sector of
that field is touched in every active epoch of its pattern.
If a single epoch fits including all 1,430 roots, a root
misses at most once there. Between two consecutive active
epochs charge a possible fill if the union from the start
of the first to the end of the second, plus the roots,
exceeds capacity. Maximize over patterns per field. Take
the lesser of this and the previous bound. This requires
no assumption about the order of root requests within
an epoch. Compare against explicit small traces and check
the bootstrap sector counts and dirty accounting.

Require positive full-conversion nominal headroom at
3.5 MiB phase before the other five associative tests.
Only a plan passing all six can advance to the 18
indexed cases. Use the same three maps and two orders,
first with the old per-set root bound. Track the most
favorable passing plan by minimum headroom. Price it
with zero, five and 42 middle instructions saved,
nominal and .99 density and both screening charges.
A failure due to data alone ends this line at the
assumed issue orders. A favorable upper bound still
needs the independent schedule check and measured
throughput before a price change.

## Indexed result and a further falsification

The [interval test](gfn_aligned_octet_intervals.py) passed
10,000 four-epoch traces including 1,181 attaining the
bound with more than one fill. Every compressed trace at
two rows matched a literal cache, and full-size fills
minus drains equaled 131,584 sectors in each reserved
associative replay. Only the ten-run shortened reservation
passed. Its 3.5 MiB phase root charge fell from 22.022
to 1.131 µs. Its data charge stayed 60.4464 µs. Margins
were +12.866166, +281.878166 and +43.928566 at 3.5, 3
and 4 MiB in phase order and +322.963766, +300.260566
and +336.005366 when striped.

All 18 indexed data-only comparisons passed with the
42-instruction credit. Including the previous per-set
root bounds left 16 successes. Both low-bit 12-way
orders failed. Phase order gave 48.0105 µs for the
data difference, 37.2510 for reserved ways and 29.7594
for root fills. Even eliminating all root fills while
keeping the way reservation would leave a shortfall.
The worst total debit is **115.020900 µs**. This result
only rejects the conservative pricing test.

An independent audit found that charging only the five
middle instructions unique to tile order removes
34.239077 µs of headroom. It predicted that under this
comparison only the shortened eight-run FIFO has any
chance across the 16 schedules at 3.5 MiB in phase order
even with every root free and a full data cache. Repeat
the calculation with no root reservation. For each plan
still passing, test the indexed maps with free roots.
A negative margin even then rejects a matched saving
for that schedule in the full-conversion panel under
the given control. Also price the selected ten-run at
the observed worst-case debit and reproduce the audit's
old-charge result. Retain the distinction between a
matched kernel benefit and a change to both kernels.

## Matched result

The [full replay](gfn_aligned_octet_intervals.py) removed
the 37 common instructions. The nominal weighted change was
34.239076517 µs per internal boundary after accounting for
different slice lengths. With a full data cache and no root
charges, the eight-run shortened FIFO alone survived the
3.5 MiB phase case by .822814 µs using the rounded-down
hurdle. Its low-bit 12-way phase **data alone** cost
56.5723 µs, missing by 54.737486 µs. Thus none of the
16 plans clears all cases at full conversion and matched
middle credit. This is a comparison with the control's
roots also free. The arbitrary-interleaving upper bound
is unnecessary for this rejection.

Use the [same campaign](gfn_aligned_octet_tiles.md#combined-result-at-fixed-discovery-odds)
including endpoint adapters, 81.773-bit screening, retries,
proof, audit and independent replay. The ten-run plan
gives mixed and plain loads of 208,917.4375 and 208,661.375.
Using the 82.468400 µs preliminary charge and granting
42 instructions reproduced the independent 112,485.765250
T4-years. With the 115.020900 µs charge, the figures below
are sensitivities in T4-years at .5000883668069 and
.5000885086813 modeled success under the same conditional
assumptions. The .62 columns discount the late screen only.

| Middle saving | Nominal .62 | Nominal full fee | .99 density .62 | .99 density full fee |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 113,661.790 | 114,646.310 | 114,791.935 | 115,776.454 |
| 5 | 113,585.601 | 114,570.120 | 114,714.975 | 115,699.495 |
| 42 | 113,021.797 | 114,006.316 | 114,145.476 | 115,129.995 |

Five matched instructions at the lower screening price cost
1.096518% more than historical (0.989154×) and 324.054
T4-years more than the replicated cooperative estimate.
These proxies supply no reason to spend device time on
the seam schedules. An unmeasured middle optimization
in the unmodified schedule is a separate question.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_seam.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_intervals.py
~~~

The final interval replay used 10.55 CPU / 11.20 wall
seconds on the M4. Including the preliminary gate and
intermediate tests used 21.40 CPU / 22.77 wall seconds,
peak 124,076,032 bytes. An independent packed-table
audit covered all eight placements of the shortened seam,
the 11,264 seed addresses, both loop costs and the
preliminary campaign. Use the nonempty epochs only in
a table of 40 by 152 words. The compiled loop length
would need to follow that count. The audit and free-root
controls used 2.59 CPU / 2.93 wall, peak 82,083,840 bytes.
No GPU or cloud use.

# Pricing a clipped progression screen on the host

## Protocol before measuring the new screen · December 21, 2026

The [division-free plan](gfn_aligned_octet_supply.md#division-free-screen-keys)
uses 10,313 modular products but 7,000 final keys. The
[host control](gfn_anchor_screen.md#matched-host-benchmark)
uses 15,364 products and 4,800 keys. Fewer seed powers
might pay for the extra probes. Compare the old grouped
arm and the new grid under the same mask, inverse Euler
gate, Montgomery arithmetic, 31-bit tags, bucket chains,
direct confirmation and output checks. Shift the two
progressions by 24 and 22 bits respectively. Use a
second comparison adding one 32-bit bitmap per bucket
to both arms. Bit selection uses the five tag bits above
the bucket. Reject any tuning on the primary windows.

Use Random(20261221994) to select one 8,192-position
aligned window in each band of the old k grid in order
73, 79, 84, 74, 80, 83, with the same upper truncation
as the prior host study. Use the prior per-panel warmup
and ABBA BAAB, starting in reverse order on panel two.
Include all positions and all passes, summing elapsed
seconds in each three-window panel. Report per-pass
prices. For both arms retain the same 2,048 heads and
2,400 links. Query 4,600 left keys for the new grid.
Use the full lists, including clipped cells, and check
the admissible interval before direct confirmation.
Collect every confirmed hit, allowing later host
intersection with earlier live cells. Price setup
separately. Compare the bitmap option on the new grid
to the original grouped time as a secondary observation.

Require both ratios below .680 for the primary matched
paired target and .485 against the faster historical
reference under the cooperative carry scenario. These
are provisional [screen price sensitivities](gfn_aligned_octet_frontier.md)
using virtual arithmetic ratios. Also report whether
the simpler comparison below unity holds. A host pass
cannot establish a T4 rate.

For all windows require agreement with independent
mask, Euler and direct endpoint keys. Audit the complete
joins with full-key sorting at every passing k under
undefined-behavior checks. Plant both signs of a real
root and an incorrect tag. Force overflow and replay.
At the first prime in the shift-22 progression with
\(k\ge 2^{19}\), compare actual confirmed hits with
a reversed join and direct integer powers. Require
at least one real hit. Test clipping using a deliberately
invalid cell. Test a composite forcing all complement
keys to vanish in a separate arithmetic control. Retain
the [direct shallow pass](gfn_aligned_octet_supply.md#product-count-and-complete-shallow-census)
for positions below the range of the high-band kernel.

## Exact checks and timing

The [planner](gfn_aligned_octet_screen.py) and [host key builder](gfn_aligned_octet_screen.h)
share the old mask, gate, index, confirmer, sorted-key
oracle and timing loop. The new key graph contains
139 bases, 394 internal products and 7,000 outputs,
for 10,313 modular products. The two payloads with
masks occupied 665,752 and 205,024 bytes. Measured
setup after imports was .335851 and .021827 seconds.

Each bitmap slot is indexed by the low eleven bits of
the tag. Set the bit indexed by the next five bits for
every right key. Equal tags always set the tested bit,
so a zero bit safely skips the entire chain. A positive
bit still requires the full tag comparison, clip check
and direct power. This costs 8,192 bytes per table.
The CPU test stores complete lists, while a parallel
implementation needs synchronized bit updates.

The first harness generated two matches for a source
anchor. Tightening the anchor allowed compilation. A
subsequent assertion incorrectly equated all exact key
matches with clipped hits. Independent enumeration at
\(q=2199081975809\) gives 16 matches of which seven are
outside the candidate interval. The corrected check
compares the confirmed list with the nine valid hits
and tests that excluding an additional genuine cell
reduces that count. The locations in zero-based X,Y
order were (499,1964), (2375,1250), (3273,466),
(3463,5), (3817,394), (4154,85), (4479,1163),
(4524,1461) and (4592,1687). This discrepancy was
resolved before timing.

Both implementations passed independent mask, Euler,
key, sorted join, planted sign, bad tag, clipping,
overflow and replay checks. At the square of a left
factor all keys vanished as expected. The special
control stops before generating the degenerate join.
The high-window Euler passes all agreed with FLINT.
None of the seven control or twelve new tag matches
at high positions gave a confirmed hit.

| Old bit band | First k | Old passes | New passes | Chain ratio | Bitmap ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 73 | 343600198647808 | 319 | 366 | 1.013399 | .788094 |
| 79 | 27447829419114496 | 280 | 340 | 1.051170 | .862989 |
| 84 | 644862742422413312 | 301 | 306 | .926732 | .705998 |
| 74 | 783945750945792 | 343 | 317 | .697758 | .622306 |
| 80 | 67523163444822016 | 286 | 291 | .813526 | .622708 |
| 83 | 419715161525420032 | 285 | 320 | .992685 | .763077 |

| Panel and method | Old seconds | New seconds | Old µs/pass | New µs/pass | New / old |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 chain | .557743 | .555621 | 154.929 | 137.258 | .996194 |
| 2 chain | .594995 | .489699 | 162.745 | 131.923 | .823031 |
| 1 bitmap | .477477 | .374254 | 132.633 | 92.454 | .783815 |
| 2 bitmap | .743688 | .496908 | 203.416 | 133.865 | .668167 |

Both matched layouts took less elapsed time on both
panels. Neither cleared both paired thresholds. The bitmap
version saved 21.619% and 33.183% (1.276× and 1.497×)
on the two panels. Its first panel still misses even
the revised [late-only threshold](gfn_aligned_octet_frontier.md#high-band-comparison)
of .750483. The secondary comparison of new bitmap to
old plain gave .671015 and .835147. The new bitmap to
new plain gave .673578 and 1.014721. Those comparisons
cross separate timing runs. The wide variation and
different pass counts preclude a portable timing inference.

On one pass over the two panels the bitmap cut control
chain visits from 5,101,070 to 337,028 and trial visits
from 10,458,385 to 692,795. The savings in probes do
not imply a proportional reduction in key arithmetic.
Next test whether a denser grid can cut the number of
keys enough to lower the price at equal supply. Retain
the [historical discovery cost](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
pending actual device and full arithmetic evidence.

## Reproduction and expenditure

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_screen.py
~~~

The M4 final check took 14.93 CPU / 16.30 wall seconds,
peak RSS 154,812,416 bytes. Including both earlier
failures, a syntax probe and the independent clipping
diagnostic the total was 26.32 CPU / 30.66 wall seconds.
No GPU or cloud work for this study.

## Follow-up protocol for the 5,300-key grid

The [fixed-T slice](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
needs 8,716 products and the [ordinary fixed shift](gfn_aligned_octet_shift.md#results-and-reproduction).
Test the bitmap arm against the bitmap grouped reference
on **fresh** panels with Random(20261221995), the same
six bands, widths and balanced orders. Charge the whole
3,350 by 1,950 join, using the canonical mask with
duplicate and repeated-factor exclusions on confirmation.
Use the same full-key oracle, independent direct endpoint
keys, first low prime and control mutations. Require a
nonempty clipped list and exact agreement. Check the
full shift-four elapsed time ratio on both panels below
.75, also report .68 and .53, then compare to the actual
fixed-depth threshold using the smaller population.
Any apparent pass requires a second independent panel
pair with Random(20261221996), also passing .75. No
timing or price credit on a host result.

## Fresh-panel results

The 5,300-key graph needs 116 seed slots and 980 internal
products, so the plan uses 11-bit operand indices. The
[canonical mask](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
adds 817,050 bytes, read only for exact confirmation.
The complete payloads occupied 665,752 and 971,034 bytes
including masks. First setup took .246544 and .056906
seconds, second .180762 and .053225. Each timing panel
includes four timed executions per window after warmup.

| Seed suffix, panel | Passes old / new | Old seconds | New seconds | Old / new µs per pass | Ratio | Saving | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 995, 1 | 926 / 967 | .501331209 | .293830374 | 135.349 / 75.964 | .586100 | 41.390% | 1.706× |
| 995, 2 | 916 / 985 | .495745206 | .305417582 | 135.302 / 77.517 | .616078 | 38.392% | 1.623× |
| 996, 1 | 920 / 882 | .499098416 | .269184708 | 135.625 / 76.300 | .539342 | 46.066% | 1.854× |
| 996, 2 | 940 / 904 | .528816960 | .321577500 | 140.643 / 88.932 | .608107 | 39.189% | 1.644× |

All four panels passed .75 and .68. All missed .53.
All twelve windows were individually faster. Total
times were 2.024991791 and 1.190010164 seconds, a
41.234% host reduction (1.702×). The same k denotes
different moduli. The timing units are matched windows
on the same M4, with repeated executions per window.
The pooled value has no interpretation as a portable
hardware ratio or a bound on the full campaign.

Euler passed 3,702 old and 3,738 new k values with
no disagreement against FLINT. The bitmap joins
walked 689,987 and 710,979 links in a single pass.
Six and fourteen high-band tag matches respectively
failed confirmation. The positive control returned
the same six pairs in both runs, (103,96), (357,1041),
(1895,1718), (2564,1590), (3284,1571) and (3326,146).
Independent integer powers, the complete sorted audit,
nonunit, clip, overflow and mutation controls passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_screen.py --small
~~~

Both seed runs together used 11.91 M4 CPU / 12.73 wall
seconds, peak RSS 154,173,440 bytes.

### Transfer check before compiling the smaller carry plans

The [fixed price](gfn_aligned_octet_quota.md#break-even-screening-price)
requires high-band ratios below .750212480 for forward
and .648904622 for local under nominal density, conditional
on the assumed phase improvements. Recheck the static
counts on the actual 32-bit survivors at both extrema,
a surviving product with the weakest field and one with
the largest denominator certificate among live rows.
Run the GMP fixture on the first two and check all four
with Clang PTX. Require the same or lower counts on
both multipliers. Price a **sensitivity of .62** for
the late component only, rounding up the largest panel
ratio. Include unchanged phase rates as a control.
The carry timing and the high-band T4 ratio both need
independent evidence.

### Matched carry check and sensitivity

The [generated carry](gfn_aligned_octet_kernel.py) at
zero-based X,Y positions (1428,1890), (2660,1809),
(1241,1871) and (2466,0) reproduced 700/701, 650/652
and 641/643 for full, local and forward. The prior
incumbent reproduced 720/721. All 49,152 GMP checks
at the two surviving endpoints passed. The earlier
7,000-key range, denominator and chain audit passed
again after generalizing the harness.

Applying \(H-(f_*- .62)L\) to baseline H, break-even
late ratio \(f_*\) and \(L=2590.840402893\) years gives
the following diagnostic. Both the assumed arithmetic
reduction and host-to-device screen transfer are uncertain.
These totals precede any additional per-candidate setup.

| Density | Carry | T4-years | Saved | Speedup |
| ---: | --- | ---: | ---: | ---: |
| 1 | Unchanged arithmetic | 114,292.636 | −1.7258% | .983035× |
| 1 | Local | 112,278.736 | .06665% | 1.000667× |
| 1 | Forward | 112,016.263 | .30027% | 1.003012× |
| .99 | Local | 113,395.660 | .06633% | 1.000664× |
| .99 | Forward | 113,130.535 | .29998% | 1.003009× |

The actual screen ratios alone cannot beat the baseline
at this depth. The compact carry and wider range shifts
must work together. The [existing measured reference](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
retains the price of 112,353.623 T4-years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_kernel.py --small
~~~

The small carry runs used 8.76 M4 CPU / 11.29 wall
seconds, peak RSS 161,447,936 bytes. Rechecking the
prior design used 4.93 CPU / 5.60 wall seconds, peak
RSS 153,714,688 bytes. No accelerator or cloud work.

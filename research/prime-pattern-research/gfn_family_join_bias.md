# Removing a constant load from inverse root recovery

## Protocol · December 23, 2026

The [fourth-power comparison](gfn_family_join_residue.md) reduced
instruction spacing but added a uniform load in the restored path.
The middle kernel reads a 64-bit rounding bias at instruction 1,194.
It feeds four uniform multiply-adds. Test whether a cheaper bias
or retaining some root values removes this load. Use the same
linked sm_75 compiler, terminal formula, paired roots, direct
five- and six-term carry, occupancy, and four public inputs.

Write $R=2^{32}$ and $t=\operatorname{round}(Rw/q)$ for a
centered root $w$ modulo an odd transform prime $q$. We have
$|tq-Rw|\le h=\lfloor q/2\rfloor$. Thus every integer bias
$h\le A<R-h$ gives $\lfloor(tq+A)/R\rfloor=w$. Try $q$,
the unsigned low word of $2-q$, and $R/4$. The first can
also be written as the signed high product of $t+1$ with $q$.
Keep $t$ for the butterfly. Compare retaining full outer
or inner values with recovering both at the original bias.

* Rebuild the public control and all four alternative formulas
  for the outer level alone and for both levels. Include retaining
  all four values in just one of the two levels. If a one-level
  version qualifies, try retaining only a pair of the four outer
  values, varying which pair in all six ways. Check each choice
  against the control using the original article's two scalar
  extremes and two exits. Use one successful grid poll per round.
* Require the original load and store counts by type or lower,
  counting uniform constant loads too. Allow the paired vector
  layout from the previous comparison at identical bytes per
  lane. Track bank 2 references and vector and uniform wide
  instructions separately. Require strict visit and spacing
  gains over the previous fourth-power implementation, no
  extra wait sites, no spills or stack, unchanged dispatch,
  other kernels and eligible residency. Prefer lowest spacing
  among qualifying arms, then visits and wait sites.
* For the selected change check the actual inputs and compare
  the total to the incumbent B, the direct chained finish and
  the prior restored path. Verify the stored values for every
  eligible field independently and check a full connected
  replay on the matched composite with host dispatch recording.
  Compare the fixed-delay model, sensitivity to the price of
  wide operations and hypothetical elapsed time. Preserve the
  original discovery estimate without device measurements.
  One low-priority CPU thread per run and a temporary one-core
  compiler guest. No new candidate outcomes.

## Follow-up before mixing retention with the new bias

The initial 17 builds identified the shift by one on both levels
as the lowest qualifying spacing. Its middle wait counts are 50
and 49 per warp, two higher than the original fourth-power middle.
Keeping the outer pair indexed 1, 3 at the old bias had 41 and 40
wait sites but retained the additional uniform load. Test all
six pair choices with the shift by one on both levels. Admit a
replacement for the selected trial only if it clears the original
checks and improves the complete interval spacing without raising
the selected trial's total waits or instructions. Evaluate both
versions if there is a replacement. If none qualifies, retain
the shift by one as the sole finalist.

## Device protocol before requesting a free T4

Two mixed builds spilled and the faster spill-free pairs added
wait sites. Select the shift by one at both levels. Use the
[eight-pair protocol](gfn_family_four_timing.md) unchanged on the
same two composites with the identical bit script and paired
draws. The updated [driver](gfn_family_join_timing.py) pins the
linked instructions of all 14 timed kernels, the field constants
and both dispatch tables before the first launch. The integrated
Linux build passed all three checks. Require the connected host
check and four-input audit before using a device. Permit one
supervised request with zero balance, an idle meter and automatic
release. Use the previous phase and clock thresholds, the 18
ordinary checks and the 48 deliberate faults. If successful,
retain the measured rates as a pilot until replicated.

## What the new decoder does

The compiler eliminated the extra uniform load when both inverse
levels used `oriented::high(t+1,q)`. It kept the original quotient
$t$ for the next multiplication. Across a complete interval the
selected build uses 1.34% less encoded instruction spacing than
the old fourth-power implementation. Hardware speed remains open.

### Exact recovery

Let $e=tq-Rw$. Every integer bias $A$ works for all centered
words if and only if $h\le A<R-h$. Sufficiency follows from
$0\le e+A<R$. Both extremes $e=\pm h$ occur because multiplication
by $R$ permutes residues modulo odd $q$. Take the centered
representative of $w\equiv-eR^{-1}\pmod q$. The rounding rule then
produces that error. Thus reducing the lower endpoint by one or
including the upper endpoint fails on an actual word.

The 64 eligible moduli range within $810024961\le q\le1103626241$.
In particular $h\le q<R-h$, so

$$
\left\lfloor\frac{(t+1)q}{2^{32}}\right\rfloor=w.
$$

For $|w|\le(q-1)/2$, the unrounded magnitude is at most
$2^{31}-2^{31}/q<2^{31}-1.5$. Thus $|t|\le 2^{31}-2$.
The increment fits a signed word and the product fits 64 bits.

The [independent scalar replay](gfn_family_join_bias_check.py)
generated fields by trial division and exponents by reversing bits.
It reconstructed 65,536 outer and 1,048,576 inner roots, representing
2,228,224 inverse uses. All 4,456,448 comparisons across the four
biases passed. Omitting the bias corrupted 32,565 outer and 524,134
inner values. Using $-q$ failed on every root. All 320 endpoint
checks passed and all 128 biases just outside the interval failed.

### Compiled and physical checks

The [generator](gfn_family_join_bias.py) produced 11 initial builds,
six retained pairs, six mixed trials and three further radix checks.
Of the first 23, eight passed the resource, load, visit, spacing
and wait limits. Both `plus_03` and `plus_13` spilled eight bytes
each way. All six retained pairs at the old bias kept the load.
Retaining the entire outer set gave lower spacing at 489,531,369,986
but raised waits to 13,451,459,917. The [binary audit](gfn_family_join_bias_audit.py)
verified `plus_both` at the public radix, both endpoints and the
matched composite. It checks both disassemblies, the linked images,
dispatch and eight scalar schedules per input.

| 1,584 steps, final multiplier 3 | Warp instructions | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Incumbent B | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| Old fourth power | 230,686,116,240 | 498,989,671,330 | 12,951,768,394 |
| Direct with chained finish | 226,116,628,792 | 496,798,001,666 | 12,523,666,765 |
| Direct with restored roots | 228,056,559,928 | 493,456,648,706 | 12,705,332,557 |
| Direct with incremented quotient | 226,778,411,320 | 492,295,285,250 | 12,919,438,669 |

A final multiplier of 1 removes 396,318 spacing units from each
direct version. Against the old fourth power the selected version
changes visits, spacing and waits by −1.693949%, −1.341588% and
−0.249616%. Against B the respective changes are −1.578229%,
**+0.599866%** and −2.259048%. Relative to the restored version
spacing falls 0.235353% and waits rise 1.685167%.

The two middle paths handle 20,480 and 24,576 warps per step.
Their (visits, spacing, waits) are (1,383, 2,920, 50) and
(1,278, 2,712, 49). Each reads two fewer explicit global
instructions than the old fourth power at the same 516 or 508
requested bytes per lane. The extra uniform load disappears.
An independent register trace verified all eight increments and
the subsequent uses of the original quotients on both paths.
Across an interval the middle saves 71,368,704 signed wide products,
71,368,704 uniform wide products and 259,522,560 bank 2 references
against the old fourth power. The direct carry adds 1,350,030,632
signed wide products. At equal prices for both types, an additional
5.545 spacing units per net extra wide product erases the gain.

In the [single-warp delay model](gfn_family_middle_pairs_waits.py)
the weighted middle wins 314 of 400 settings against the old
fourth power and 191 against restoration. With equal global delays
it wins 64 and 43 of 80 respectively. With root, data, shared and
release delays (512, 32, 8, 1), earlier root waits push the two
paths from 4,226 and 3,761 on restoration to 4,660 and 4,327.
These settings have no probability weights.

Two full-size host squares with multipliers 3 and 1 matched ordinary
long division on the [100,042,392-digit composite](gfn_family_four_connected.md#a-balanced-control-for-the-next-timing)
$(4\cdot596303557241^4)^{2^{21}}+1$ with divisor 167,772,161.
The host checked 49,158 edge cases, caught 295 injected faults and
restored 2,097,152 digits from cold state three times. The redraws
changed 1,047,575 and 697,385 parity values. An SDK recorder
separately traced 2,098,476 launch requests over 662 intervals
of a 1,048,576-step proof prefix.

## Cost sensitivity

The [pricing replay](gfn_family_join_price.py) assumes arithmetic
time scales exactly with encoded spacing, including retries.
It retains the [campaign costs](gfn_family_four_step_margin.md)
for screening, proof, recovery and independent verification.
The shallow census contains 4,093,353 distinct survivors.
Rational and independent Decimal calculations agreed on all 588
charges across three builds, 49 depths, two yields and two screens.
These rows use the incremented quotient and the original common
height assumption at modeled delivery .500089126765061.

| Relative yield | Screen | Depth in bits | Jobs | Conditional T4-years | Saving vs B | Speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Panel | 84.5 | 1,548,385 | 92,119.257051 | 1.466935% | 1.014888× |
| 1 | Width | 84.375 | 1,550,678 | 92,237.311647 | 1.340661% | 1.013589× |
| .99 | Panel | 84.5 | 1,564,025 | 93,032.926939 | 0.489651% | 1.004921× |
| .99 | Width | 84.375 | 1,566,342 | 93,152.387948 | 0.361873% | 1.003632× |

On the costlier screen the projected saving falls from 1,253.393511
to 338.317210 T4-years for a 1% drop in relative yield. The
[inverse-height study](gfn_family_four_height_floor.md) uses other
rates and a fixed depth. Its savings cannot be added to these.
The reference remains **93,490.705158 conditional T4-years**.
Adoption requires representative device timings, independent
replication, screen cost and evidence for the assumed yield.

## Device request

The local preflight passed 8,192 coefficient checks, 4,733 ordinary
transitions with four independent comparisons and all 38 entry
checks. The scorer rejected 40 damaged logs. The integrated Linux
build matched all 14 kernel digests, constants and both dispatch
tables. The sole zero-balance request for this version returned
Service Unavailable during assignment. The archived source hashes
match all 11 payload files. The supervisor recorded 64.372 seconds
from request to release, an elapsed estimate of 0.023603 CU and
**zero metered CU**. The active slot cleared. Both the release
meter and the subsequent live check showed zero balance, rate and
assignments. The device phase produced no timing or endpoint data.

| Check | SHA-256 |
| --- | --- |
| Ordered spill-free middle images, first 23 builds | f0d7cf50781587d592c1ac1f376c7d85a5f5ecae19ca6561148d5edca67d1d8f |
| Selected middle | 117179b54405b7360de512dcaff1c949f418aaaad6443c968ebad63a76799075 |
| Timing source manifest | 9e7af9a6a3ab4f0af33bae503382cc9c65a8f1adc4696c5a17f5159869371e71 |

## Reproduction

Use the [pinned environment](gfn_direct_sass.md#reproduction) with
the Python prefix named `run_native`. Use fresh output paths.

~~~sh
python3 -B gfn_family_join_bias_check.py
run_native gfn_family_join_bias.py connected --mode plus_both
run_native gfn_family_join_bias.py initial initial
run_native gfn_family_join_bias.py pairs pairs
run_native gfn_family_join_bias.py mixed mixed
run_native gfn_family_join_bias.py confirm confirm --mode plus_both
run_native gfn_family_join_timing.py --stage timing
~~~

Transfer the four build directories and [linker](gfn_fourth_link.py)
to the [same Debian ARM64 guest](gfn_family_join_residue.md#reproduction)
with NVCC 13.0.88, g++ 13.3.0 and target sm_75. Run the first
command for each directory, replacing `initial` with its name.
For the integrated build, enter the staged `timing` directory,
with the toolkit on PATH, its libraries available and libgmp-dev
installed. Run the second command there.

~~~sh
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B -u gfn_fourth_link.py build initial --toolkit "$toolkit"
python3 -B gfn_family_join_timing.py --build-only
~~~

Return the four compiled folders. Use `built` and `fourth` from
the prior linked study and the [40-bit census](gfn_family_four_even_census.md#replay).
The following checks run offline.

~~~sh
run_native gfn_family_join_bias_audit.py initial pairs mixed confirm built fourth
run_native gfn_family_join_price.py live.bin ranks.bin check-ranks.bin
run_native gfn_family_join_timing.py
~~~

| Apple M4, one low-priority thread | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| Independent scalar replay | 0.89 | 0.90 |
| Connected squares and dispatch trace | 13.93 | 14.89 |
| Pinned binary audit | 6.47 | 6.99 |
| Pricing | 10.50 | 11.03 |
| Local timing preflight | 7.48 | 8.80 |
| Request including preflight | 8.20 | 73.65 |

The four compiler batches used 111.48 child CPU seconds and
114.03 elapsed seconds on one Linux core with 1 GiB of memory.
This excludes the separate integrated timing build. The connected
M4 test peaked at 325,271,552 resident bytes.

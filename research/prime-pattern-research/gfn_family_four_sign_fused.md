# Full-size test of the folded filter, direct wrap and inverse rounding

## Protocol · December 23, 2026

Test whether [moving the filter](gfn_family_four_sign_preweight.md)
into the transforms actually makes a connected square cheaper.
Hold the [previous vector path](gfn_family_four_sign_vector.md),
midpoint table, transfer and carry fixed as the reference.
Use three independent changes and evaluate their combination.

| Arm | Change |
| --- | --- |
| Base | Existing vector operations |
| Fold | Change the five filtered transforms and their terminal coordinate |
| Wrap | Put the terminal wrap on the upper four inputs in all eleven fields |
| Fold+wrap | Both, feeding the last unreduced sum into the folded correction |
| Center | Center the inverse sum alone using the tree range check |
| All | Fold, direct wrap and single centering together |

* The primary contrasts are Fold and All against Base, and
  All against Center. Fit nothing to timing results. Use depth
  eight, capped by the number of available layers. Charge
  preparation of the table separately. Report actual table
  payload and the logical visits to the new constants. Never
  treat logical accesses as measured memory traffic.
* Take the [same three signed inputs and their three matched
  scalar controls](gfn_family_four_sign_match.md). Run three
  connected steps with bits 1,0,1 starting with the rotated
  fraction. Require identical output in every field and
  identical low bits. At 32,768 words rotate through the six
  arms six times per input. At 2,097,152 words rotate the
  starting arm over the six inputs. Confirm with the order
  of each comparison reversed. Time the complete squares
  including transforms, filters, transfers and carries.
  Show projection, decode, draws and plan setup separately.
  Measure setup crossover. Require lower CPU and elapsed
  square totals on each family at both lengths in both
  orders to retain a change as a host improvement.
* Compare every arm on short rings against integer
  schoolbook convolution with the original carry checks.
  Include zero-radix projections, all filtered fields,
  both signs and damaged constants. Use optimized and
  undefined-behavior sanitizer builds. Preserve the
  primary and verifier conventions. No new labels,
  cloud jobs or full prime powers. Use one low-priority
  M4 thread. The priced candidates and GPU kernels have
  their own arithmetic and timing constraints.

## Implementation and checks

The [six-path experiment](gfn_family_four_sign_fused.cpp)
keeps projections, draws and carry identical. Fold stores
the eight input and output scales for each quarter and
changes the twiddles where a scale is still pending.
The [implementation](gfn_family_four_sign_fused.h) reuses
the original batch inverses. When the projected radix
$\delta$ is nonzero it computes the correction from

$$
1+\delta^7\,\frac{\delta}{t-\delta^8}=\frac{t}{t-\delta^8}.
$$

When the projected radix vanishes it skips the prefix.
Wrap uses [eight dots](gfn_family_four_sign_octet_reduce.md)
with the last one feeding the prefix directly on the folded
path. It uses the ordinary wide reciprocal and a separate
constant multiply. Center uses the
[checked tree bounds](gfn_family_four_sign_single_center.md)
for the eleven specific primes. The first inverse sum is
unsigned. Later sums and all differences use signed lanes.

The initial extended check exposed a limitation in the old
short witness. The fraction starts at denominator 1,000,003.
After three squares the denominator can exceed the radix
and the one-pass estimate failed its exact identity check.
The new check uses two passes. Let $D$ and $p$ be the
current denominator and numerator, $U$ the product of
the first five fields, $s$ the seed, $f$ the rotated
state and $b=DJf-Up s$. Start with $w=0$. Twice, round
$(b+Jw)/\Delta$ coefficientwise using the conjugate
and the integer norm. Require the exact integer polynomial
identity $(\Delta-J)w=b$ in the negacyclic ring.
The rounding procedure only proposes a witness.

Each build passed 486 integer schoolbook squares, carry
and fraction checks on lengths 64, 128, 256, covering
both orientations and all three weight choices plus
three scalar controls. The tests also compared 225
field cases with the canonical transform and filter,
including 90 with one zero embedding. All 810 deliberate
changes to scale rows, adjusted twiddles, wraps or
corrections changed the answer. At the timed lengths
each of 42 groups of six visits agreed in all eleven
arrays and every parity bit after three squares.
These longer checks compare endpoints of the same
arithmetic problem. They do not certify a candidate.

### Space and access counts

At target length $m=2^{18}$ octets, each of five fields
adds $2\times1024$ rows of 64 bytes, $m/2$ wrap records
and $m$ correction records of eight bytes each. This
retains the old filter. Total extra table payload is
**16,384,000 bytes (15.625 MiB)**, excluding metadata
and allocator overhead. At 32,768 words it is 901,120
bytes. Both totals are checked against the constructed
tables. The earlier paper count suppressed the identity
lane and replaced the old correction table. The measured
version includes both. It executes 16 explicit lane
products per boundary octet across the two directions
including the identity, 81,920 across the five fields
at full length. This gives 9,093,120 fewer modular
products against the earlier unweighted filter count,
before any credit for Wrap or the prior deferred scale.

At depth eight the first 2,048 words per branch visit
each adjusted row 256 times per square at full length.
Across the five fields that is 655,360 distinct scale
and twiddle bytes, or 167,772,160 bytes if loaded on
each use. Each sibling pair shares a root but the loop
indexes it twice. Root and correction lookups together
index 20,971,520 bytes with 15,728,640 distinct bytes.
These counts exclude the old tables and data streams.
Actual cache traffic was not measured.

## First comparison

The two families together take 108 squares per arm at
32,768 words and 18 per arm at target length. Times
below are seconds. Each row sums the two family totals
rounded to microseconds.

| Words | Clock | Base | Fold | Wrap | Fold+wrap | Center | All |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32768 | CPU | 0.380559 | 0.372922 | 0.366961 | 0.358535 | 0.378045 | 0.354765 |
| 32768 | wall | 0.381418 | 0.375143 | 0.368757 | 0.359621 | 0.380921 | 0.356020 |
| 2097152 | CPU | 4.470577 | 4.309564 | 4.327725 | 4.170256 | 4.365582 | 4.092178 |
| 2097152 | wall | 4.484648 | 4.310219 | 4.340202 | 4.174540 | 4.372755 | 4.096101 |

At target length the combined path saved **8.464% CPU**
and **8.664% elapsed** on squares relative to Base. Adding
the other changes to Center saved 6.263% CPU. Against Base,
the signed inputs saved 10.749% CPU and the scalar inputs
6.037%. Center alone was slightly slower on the small scalar
elapsed measurement. Total time including the measured
edges fell 6.412% on CPU at full length.

| Clock | Arm | Setup | Extra plan | Draws | Encode | Squares | Decode | Total |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | Base | 0.105630 | 0.000000 | 0.017350 | 0.230606 | 4.470577 | 0.990994 | 5.815157 |
| CPU | All | 0.098514 | 0.011365 | 0.017369 | 0.214972 | 4.092178 | 1.007895 | 5.442293 |
| wall | Base | 0.105637 | 0.000000 | 0.017350 | 0.230648 | 4.484648 | 0.993221 | 5.831504 |
| wall | All | 0.098512 | 0.011363 | 0.017365 | 0.214971 | 4.096101 | 1.011979 | 5.450291 |

A plan is built for each three-square visit. In units of
one square the extra setup crosses over at three times
the summed extra plan cost divided by the summed square
saving. All versus Base took .090 and .342 squares to
amortize on CPU at full and reduced lengths respectively.
The total includes preparing the resident machine, including
its initial draw buffer, and replacing it with the matched
draw table. Input generation, allocation of the destination
integer vector, validation, teardown, checkpoints, general
products and proof work sit outside these visit timers.

### Reproduction

Use the [single-thread environment](gfn_family_four_flags.md#reproduction)
on arm64 with GMP and clang++. The [driver](gfn_family_four_sign_fused.py)
checks the field bounds again before building.

~~~sh
probe gfn_family_four_sign_fused.py
probe gfn_family_four_sign_fused.py --reverse
probe gfn_family_four_sign_vector.py --check-only
probe gfn_family_four_sign_interval.py --check-only
~~~

The first run including both builds, input construction
and all checks took 45.53 CPU / 46.13 wall seconds on one
low-priority M4 thread, peak resident memory 561,414,144 bytes.
Development runs cost extra. The [T4 audit](gfn_family_four_sign_device_delta.md)
finds that the priced scalar kernel already skips this filter.
The matched scalar controls here use the host field set.

## Reversed comparison

Reversing the six trials on each input **failed to confirm
All against Base** at full length. The first result was
8.464% less CPU time. The reverse used 0.925% more.
Signed inputs used 10.148% more CPU and scalar inputs
8.865% less in the reverse. The extra plan cost never
crosses over for that signed comparison. Fold alone and
Wrap alone also failed against Base. The other primary
contrast, All against Center, passed every family,
size, order and clock, with the closest at 1.134%
on the reversed full-length signed wall time.

| Words | Clock | Base | Fold | Wrap | Fold+wrap | Center | All |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32768 | CPU | 0.406562 | 0.394946 | 0.390455 | 0.380457 | 0.400975 | 0.377470 |
| 32768 | wall | 0.406745 | 0.394986 | 0.390471 | 0.380505 | 0.400998 | 0.377652 |
| 2097152 | CPU | 5.037750 | 5.714011 | 5.981717 | 5.311951 | 5.263698 | 5.084362 |
| 2097152 | wall | 5.039471 | 5.740604 | 6.007389 | 5.368894 | 5.264193 | 5.089961 |

| Clock | Arm | Setup | Extra plan | Draws | Encode | Squares | Decode | Total |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | Base | 0.118208 | 0.000000 | 0.019497 | 0.249190 | 5.037750 | 1.139812 | 6.564457 |
| CPU | All | 0.125164 | 0.014277 | 0.021193 | 0.286072 | 5.084362 | 1.165232 | 6.696300 |
| wall | Base | 0.118206 | 0.000000 | 0.019494 | 0.249199 | 5.039471 | 1.141773 | 6.568143 |
| wall | All | 0.125224 | 0.016884 | 0.021192 | 0.289778 | 5.089961 | 1.165313 | 6.708352 |

Pooling the two orders, 36 full-length squares took
9.508327 versus 9.176540 CPU seconds, a descriptive
3.489% saving. Including the measured edges gives 1.947%.
The pooled full-length signed comparison lost .321% on
CPU. At 32,768 words All used 6.973% less pooled square
CPU than Base and passed both clocks for both families
in each order. The reversed run took 55.09 CPU / 55.60
wall seconds including setup, builds and checks. All
endpoints and short controls agreed. Both legacy drivers
passed their short checks. The tree, octet and device
replays reproduced their integer counts.

### Follow-up fixed after the reversal

Test a narrower question. Once a common machine and the
extra tables are resident, can the combined formula save
time over the previous vector square on the same state?
Use all six full-size inputs. On each, alternate the order
of Base and All inside eight connected pairs after two
warm-up pairs. Start Base first for the signed input
and All first for its scalar control. Repeat bits 1,0,1.
Keep the draw table fixed. Save and restore the incoming
state for the other method and check every output residue
and low bit after every pair, including the warm-up.
Keep copies and equality checks outside each square timer.

Report every pair, sums by family and by order, CPU
and elapsed costs, median paired percentage saving and
wins. Retain a resident improvement only if both clock
totals fall in all four family and order cells, and
at least 17 of 24 pairs in each family cost less on
each clock. Report whole replay time including all
copies separately. No exclusions, no extra runs based
on timing and no replacement of the original decision.
This uses known fractions and the same host.

## Resident comparison

The [paired walk](gfn_family_four_sign_pairs.cpp) met its
narrower criterion. Over 48 full-length paired squares on six
inputs, the combined method won **45 pairs** on both clocks.
CPU time fell from 13.049999 to 12.298675 seconds, a saving
of **5.757%** or 1.061× speedup. Elapsed time fell 5.730%.
The smallest saving for a family and order was 3.529% on
elapsed time. All 60 full-length states matched, including
the twelve warm-up states. The sanitizer build also matched
all 60 pairs at 256 words.

The two calls use the same machine, restore the same input
before each operation and share the same resident tables.
The earlier test constructed a separate machine for each visit
and ran three squares without intermediate state copies.
Only the paired test establishes a gain under this specific
state restoration and table access pattern. Successive pairs
on a candidate share inputs and hardware conditions. The
win count is descriptive. Neither experiment measures a
full primality test. The original reversal remains a reason
to require a sustained run before adopting this path.

| Clock | Family | Order | Pairs | Base s | All s | Saved % | Median saved % | Wins |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | signed | Base-first | 12 | 3.299715 | 3.067700 | 7.0314 | 7.7949 | 11 |
| CPU | signed | All-first | 12 | 3.286468 | 3.084229 | 6.1537 | 6.0196 | 12 |
| CPU | signed | both | 24 | 6.586183 | 6.151929 | 6.5934 | 6.9709 | 23 |
| CPU | scalar | Base-first | 12 | 3.221436 | 3.104328 | 3.6353 | 6.3561 | 11 |
| CPU | scalar | All-first | 12 | 3.242380 | 3.042418 | 6.1671 | 6.7710 | 11 |
| CPU | scalar | both | 24 | 6.463816 | 6.146746 | 4.9053 | 6.6118 | 22 |
| CPU | pooled | Base-first | 24 | 6.521151 | 6.172028 | 5.3537 | 6.9384 | 22 |
| CPU | pooled | All-first | 24 | 6.528848 | 6.126647 | 6.1604 | 6.4289 | 23 |
| CPU | pooled | both | 48 | 13.049999 | 12.298675 | 5.7573 | 6.8345 | 45 |
| wall | signed | Base-first | 12 | 3.300004 | 3.067915 | 7.0330 | 7.7934 | 11 |
| wall | signed | All-first | 12 | 3.286548 | 3.084462 | 6.1489 | 6.0175 | 12 |
| wall | signed | both | 24 | 6.586551 | 6.152377 | 6.5918 | 6.9693 | 23 |
| wall | scalar | Base-first | 12 | 3.221869 | 3.108159 | 3.5293 | 6.3562 | 11 |
| wall | scalar | All-first | 12 | 3.242510 | 3.042562 | 6.1665 | 6.7661 | 11 |
| wall | scalar | both | 24 | 6.464378 | 6.150721 | 4.8521 | 6.6094 | 22 |
| wall | pooled | Base-first | 24 | 6.521873 | 6.176075 | 5.3021 | 6.9431 | 22 |
| wall | pooled | All-first | 24 | 6.529057 | 6.127024 | 6.1576 | 6.4297 | 23 |
| wall | pooled | both | 48 | 13.050930 | 12.303098 | 5.7301 | 6.8365 | 45 |

Use the same environment with the [paired driver](gfn_family_four_sign_pairs.py).

~~~sh
probe gfn_family_four_sign_pairs.py
~~~

One low-priority M4 thread used 38.51 CPU / 39.28 wall
seconds including both builds, both lengths, input generation,
setup, copies, comparisons and warm-up. Peak resident memory
was 498,532,352 bytes. No additional timing runs.

<details>
<summary>All pairs in execution order</summary>

For each row the columns are k of the matched signed input,
scalar flag, zero-based step, All first, Base CPU µs, All CPU µs,
Base elapsed ns and All elapsed ns. Steps 0 and 1 warm the machine.

~~~text
0 0 0 0 246816 232579 246851583 232755583
0 0 1 1 245382 227800 245389042 227834167
0 0 2 0 245622 225907 245647041 225906416
0 0 3 1 244998 227500 245002292 227505208
0 0 4 0 245022 226003 245030959 226012291
0 0 5 1 243093 226259 243092292 226274208
0 0 6 0 245364 228644 245374709 228654042
0 0 7 1 243030 228387 243028334 228398917
0 0 8 0 245529 225311 245538458 225326584
0 0 9 1 242323 228351 242331291 228359125
0 1 0 1 240328 223727 240326875 223733291
0 1 1 0 240413 223639 240433625 223638083
0 1 2 1 240788 224878 240795875 224884458
0 1 3 0 241011 223345 241018042 223362542
0 1 4 1 240294 225275 240301333 225278750
0 1 5 0 240827 224319 240847959 224329000
0 1 6 1 240395 223378 240410042 223384584
0 1 7 0 240122 225344 240134666 225350458
0 1 8 1 254808 227238 254825625 227249542
0 1 9 0 260904 248156 260910583 248173291
1 0 0 0 285563 275420 285580666 275459417
1 0 1 1 298290 277236 298295750 277240666
1 0 2 0 300015 281152 300045500 281177250
1 0 3 1 297822 279911 297833000 279917041
1 0 4 0 310037 280876 310142125 280874625
1 0 5 1 289427 275227 289432791 275233792
1 0 6 0 283142 262057 283171625 262061125
1 0 7 1 283339 262598 283346583 262602000
1 0 8 0 282643 260267 282667625 260266667
1 0 9 1 274875 259673 274886458 259688750
1 1 0 1 270151 249156 270158167 249180292
1 1 1 0 272234 253872 272246833 253878458
1 1 2 1 274071 250759 274083625 250771833
1 1 3 0 278456 360353 278754167 364047500
1 1 4 1 323620 332682 323636625 332710583
1 1 5 0 304419 274459 304425375 274479959
1 1 6 1 284865 268907 284887792 268923250
1 1 7 0 276872 257783 276895584 257790417
1 1 8 1 270730 251835 270733417 251840125
1 1 9 0 269637 253369 269660042 253380667
2 0 0 0 270127 251697 270146542 251704333
2 0 1 1 269493 254682 269500959 254688375
2 0 2 0 272116 252624 272121625 252637917
2 0 3 1 272270 253165 272285917 253170834
2 0 4 0 272367 275109 272381083 275186917
2 0 5 1 314217 296738 314223000 296875167
2 0 6 0 308745 283268 308769125 283320750
2 0 7 1 296858 279905 296863667 279910333
2 0 8 0 289113 266482 289114042 266490542
2 0 9 1 284216 266515 284221875 266526875
2 1 0 1 268027 247115 268036833 247121458
2 1 1 0 265015 249989 265048917 250005833
2 1 2 1 271657 251694 271664708 251697709
2 1 3 0 272166 254753 272172417 254760291
2 1 4 1 273708 255599 273712666 255617667
2 1 5 0 276278 259006 276289458 259042833
2 1 6 1 288676 268683 288683125 268702750
2 1 7 0 283864 264044 283875125 264042417
2 1 8 1 278768 261490 278774667 261500333
2 1 9 0 276880 259397 276885333 259400084
~~~

</details>

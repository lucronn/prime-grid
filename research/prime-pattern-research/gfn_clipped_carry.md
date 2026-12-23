# Aligning six carry columns with a 48-bit shift

## Protocol · December 21, 2026

The [clipped product list](gfn_clipped.md) only
beats the preceding projection at four screening
units if primary overhead is below 1.66651%.
Try to keep the old number of short products by
moving the six CRT column starts to 0, 24, 48,
75, 102 and 129. This aligns the first four
input chunks with column boundaries. Require
five unsigned 32-bit quotients and remainders
per split, a single correction per quotient,
the original six fields and 32-bit stored digit
highs. Allow a signed 64-bit high sum during
packing and recentering.

* Use ordinary and lazy fields with multipliers 1
  and 3, signed centered division, unchanged
  parity lift and bias exponent 24. Bound every
  column, top estimate, division prefix, output
  word and sign over the whole strip. Use an
  independently derived formula for bias words.
  Challenge the old top shift and signed-add
  overflow with counterexamples.
* Use the smallest and largest eligible D and
  the product of the middle axis entries (indices
  1,850 and 1,463). Require the [same sanitized
  GMP and bridge controls](gfn_rectangle_carry.md)
  as the prior test with 4,096 outputs plus
  both halos and 517-digit comparison rings.
  Exercise negative and positive recentering,
  folded scalar placement, parity and malformed
  inputs. Reject on any mismatch or invalid
  bound. Compare against an independent retile
  calculation and rerun the original mirror.
* No cloud, GPU or full search. Count changed
  operations, keep device throughput unpriced
  and maintain prior projections pending a
  measurement on the target hardware.

## Retiled split

All three host specializations passed. The
[driver](gfn_clipped_carry.py) reuses the
[earlier GMP harness](gfn_rectangle_carry.py)
and regenerates the six columns of every
\(Q/q_i\), Q and bias in temporary headers.
The field weights keep the ordinary multiplier
inside each modular weight. The lazy path first
selects the lift by parity and then scales the
signed integer. The result also works for the
folded ordinary inputs with their 1,024 scale.

The top column begins at 129, so estimating
the lift at 165 now requires shifting by 36.
For the integer coefficient one, retaining 32
would select lift 48 instead of 3 for ordinary
and 64 instead of 4 for lazy. For valid inputs
the truncation error is at most
\((7+\sum q_i/2^{36})/\lfloor Q/2^{165}\rfloor\).
The numerator drops less than one plus the
lost low columns, and the denominator contributes
less than six since the unrounded lift is in
[0,6). Adding this error to the load leaves the
ordinary case below half and the parity case
below one. The lazy bound requires correct parity
at input. A parity fault lies outside this proof.

| Bound | Ordinary | Lazy |
| --- | ---: | ---: |
| CRT load below | .143938 | .983814 |
| Lift error below | .000005712 | .000462616 |
| Maximum unscaled top | 517,785,603,064,987,648 | 6,312,931,805,364,224 |
| Absolute signed column below | 1,034,245,465,917,848,152 | 1,348,575,091,070,198,386 |
| Maximum absolute third digit | 12,582,912 | 3,145,728 |
| Maximum absolute signed top limb | 44,434 | 22,217 |

For \(s=D^2\) and \(t=\lfloor s/128\rfloor+
2^{18}(s\bmod512)\), the six bias words are
\[
 0,\quad 2^{23},\quad \lfloor D/2\rfloor\bmod2^{27},
 \quad \lfloor D/2^{28}\rfloor+2^{20}(s\bmod128),
 \quad t\bmod2^{27},\quad
 \lfloor s/512\rfloor+\lfloor t/2^{27}\rfloor.
\]
These come from \(D2^{47}+s2^{95}+s2^{120}\)
and agree with direct extraction. For
\(R=3L(K/B)^2+1/2+1/(2B)\), the same digit bounds
K give \(R<2^{24}\), \((R+2^{24})D<2^{60}\)
and \(R+2^{24}<2^{27}\). Hence for biased Y
and \(X=\lfloor Y/B\rfloor\), both prefixes
\(Y\mathbin{\gg}156\) and \(X\mathbin{\gg}75\)
are below D. The first four [unsigned 27-bit
divisions](gfn_clipped.md#arithmetic-and-price-limits)
consume one column each, from high to low.
Feed bits 48 through 74 of X to the fifth.
The 48-bit low parts are centered by subtracting
\(2^{47}\), the high remainders by subtracting
\(\lfloor D/2\rfloor\) before signed narrowing.

That restores five 32-bit high products and five
32-bit low products per split, with five conditional
corrections. Shift 44 needed wider products for
the remainders and four cross-column joins.
The stored high parts fit signed 32 bits. Their
sum can reach \(D-1\), beyond signed 32 bits.
Widen before adding and keep signed 64 bits for
the lazy correction and ordinary packing. Pack
16 low and 16 high bits in the middle word and
shift the remaining high part by 16. The bridge
uses \(D2^{16}\) for the radix above bit 31.

## Host checks

At D = 2,468,413,385, 2,679,704,201 and
2,911,999,925 the 18 sanitized GMP controls
matched 73,764 splits and 442,368 residues with
8,971 lazy crossings and 9,537 recenterings.
Among 216 explicit edge combinations there were
48 negative, 120 zero and 48 positive corrections.
Forty-eight high sums exceeded signed 32-bit
range. The bridge matched 1,551 main conversions,
192 comparisons and all 90 malformed inputs,
plus the signed limits and shift-48 edge vectors.
An independent implementation matched 900
splits and 1,380 encodings, also reproducing
the column bounds. Generated source SHA-256

~~~text
755f721251e1192a8a402339cb2ea06684dec6f9a8b1d49ae165b793e88392ae
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped_carry.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangle_carry.py
~~~

Two shift-48 runs including additional signed
controls and one shift-44 regression used 9.64
CPU and 10.31 wall seconds, peak RSS 271,908,864
bytes on one low-priority M4 thread. Independent
retile and quota checks used .020 CPU seconds.
The [prior projection](gfn_clipped.md) of
123,831.96 T4-years assumes 1% extra primary
cost and four units per screen position. No
device timing or new target labels. Actual
register use, parity reliability and the primary
premium remain open. Next check shared screening
at the full proposed modulus widths.

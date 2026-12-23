# Matched screening overhead for the two GFN rectangles

## Which work can change the comparison?

The [joint control](gfn_joint_seeds.md) already removes 714 out of
3,700 left keys and 424 out of 2,926 right keys. Its arithmetic
credit covers those cuts. Its early and fixed charges still use
6,626 keys. The [shift-one comparison](gfn_disjoint_grid.md)
gave the 4,798-key plan the entire potential reduction from 6,626
for its alternate price. That tests a change to a single invoice.
For a common model the two working lists differ by only **690**
keys. The [shift-four plan](gfn_shift_four.md) differs from the
joint control by 688 keys.

Use the [original tariff](gfn_doubled_screen.md#projected-50-price).
The early band charge E is 58.67499813 T4-years. The high band's
fixed term H is 1,774.22018147. Keep every other charge including
the already credited modular arithmetic, verification, retries and
audit from the full-width adverse comparisons. A key-count credit
may apply only to the part of E or H that actually follows the
live keys. The present host checks provide no time estimate for
those parts. All calculations below are sensitivities at the same
conditional 50% discovery budgets.

Let \(K,J,R\) be original, joint and replacement key counts. If
fractions \(f_E,f_H\) of the original early and high charges
scale equally per key on both designs, the extra saving is
\[
 (E f_E+H f_H)(J-R)/K.
\]
This follows by subtracting the two complete charges. For the
2,399 by 2,399 grid it is \(6.11013 f_E+184.75882 f_H\)
T4-years. At full scaling the joint method itself saves 314.79546
of the previously quoted 505.66441 years. The difference is
**190.86895 years**.

| Design | Largest adverse deficit over two densities in T4-years | Fraction needed with one plan scaled | Matched fraction needed | Matched fraction if high only |
| --- | ---: | ---: | ---: | ---: |
| Shift one | 148.71969 | 29.41% | 77.92% | 80.49% |
| Shift one with cached prefixes | 101.41974 | 20.06% | 53.14% | 54.89% |
| Shift four with cached prefixes | −130.14224 | 0% | 0% | 0% |

The percentages are rounded break-even values. The [earlier
price model](gfn_seed_join.md#equal-odds-pricing) assigns .80
to modular calls and allows .05 extra for new costs. This gives
the high-band term .25 = 1 − .80 + .05. If the early bands and
the .05 allowance stay fixed and all remaining overhead scales
with keys, the gain for shift one is 147.80705 years. The original
plan still loses .91264 years at 99% density. Cached shift one
gains 46.38731 years in that scenario.

Shift four starts
with a positive margin. If the per-side overhead is any common
nondecreasing function of each of the two key counts, that margin
can only increase, since both sides shrink. A different cost per
key can invalidate the comparison. At full linear scaling a relative
increase of 3.176% in the new per-key overhead would exhaust the
original shift-one margin. With cached prefixes the corresponding
thresholds are 6.740% for shift one and 24.135% for shift four.
These percentages apply solely to the scalable overhead term.
The shift-four adverse margin at fixed overhead is erased by only
7.33 microseconds per arithmetic step in the 99% density case.

## Two sensitivities to scheduling

Charge the same integer number of tiles for each side of each
design, normalizing the tariff to the rounded original. Use
\(\lceil x/t\rceil+\lceil y/t\rceil\) instead of \(x+y\).
Each entry below is the smaller of the two adverse margins after
full scaling, in T4-years.

| Tile | Shift one | Cached shift one | Cached shift four |
| ---: | ---: | ---: | ---: |
| 1 | 42.15 | 89.45 | 320.46 |
| 32 | 53.96 | 101.26 | 332.82 |
| 128 | 62.77 | 110.07 | 341.63 |
| 256 | −12.95 | 34.35 | 265.91 |

For 256-key tiles the old and new right lists all require ten
tiles. This erases the entire right-side saving. With unrounded
keys and different rates for the two sides, the 2,399 grid saves
290.78634 years if all overhead follows left keys and 64.52092
if all follows right keys. A fully scalable mixture needs a left
share above 37.21% for the original route or 16.31% for cached
shift one. The right side alone cannot cover either deficit.

## Checks and next measurement

The [driver](gfn_matched_overhead.py) uses frozen adverse prices
from [the first rectangle](gfn_disjoint_grid.py) and [the two
cached runs](gfn_shift_four.py). It checks all three tariff
slopes against the shared price function and recomputes both
invoices separately at zero, half and full scale, including
the break-even markups. A separate calculation matched the early
and high components, per-side coefficients and 32-entry rounding.
A separate sum of the shift-four valuation histogram using
cumulative counts reproduced the two adverse projections to
within 0.000001 T4-years. These are accounting checks on the
same data. The census and price replay used 4.12 CPU seconds
with 303,972,352 bytes peak RSS. The three overhead runs took
1.82 CPU seconds together, all at low priority on one M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_matched_overhead.py
~~~

Keep the fixed charges in the main estimates. A paired hardware
comparison needs the 2,986 by 2,502 control at the same positions
as the alternatives, including writes, irregular lookups, padding,
setup, conversion and recovery. The most sensitive unmeasured
quantity for the shift-four design is still the sustained arithmetic
time per step.

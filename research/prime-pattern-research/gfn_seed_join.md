# Reusing small prime components in full-width GFN screening

## Protocol · December 21, 2026

An independent axis-only count suggests a way
to reduce the 164,871 Montgomery products per
position in the [clipped-list join](gfn_scaled_join.md).
For a component occurring in many axis entries
evaluate its Lth power once, then assemble the
entries multiplicatively. The agent estimates
91,604 products using sorted prefixes. This
experiment uses complete unresolved lists and
no training labels.

* Factor the 6,626 clipped axes. If an axis has
  any prime unique to that axis, use that whole
  axis as a seed. Otherwise use the constituent
  primes and share product prefixes in ascending
  order with multiplicity. Evaluate one extra
  shifted unit and fold it into the left scale.
  Use the same rule on the 5,532 shift-44 axes.
  Count input seeds, distinct product nodes, maximum
  dependency depth, reuses, working bytes, total
  modular products and parity-matrix rank. State
  the scope of any lower bound.
* Before testing correctness, refine both plans
  by greedily caching the most frequent unordered
  pair of components shared by at least two
  lists. Count one vote per list with lexicographic
  tie breaking. Replace one copy in every matching
  list. Finish via sorted prefixes. Count each
  distinct internal product once. Compare with
  the plain prefix plan, charging setup. Verify
  each reconstructed integer and both rankings
  of all keys independently.
* Compare complete axis powers and scaled keys
  against the [reference C++ host code](gfn_scaled_join.cpp)
  and exact Python integers at the two earlier
  full-width primes for their respective families,
  an interior prime per family and a composite
  with a nonunit y on each. Include every repeated
  key. Charge a direct confirmation per provisional
  hit. Reject a plan on any mismatch. Require
  at least a 40% reduction in modular products
  on the clipped list. This concerns arithmetic
  work only. Do not infer device performance.
* Keep the original two-debit costs, 1% clipped
  and 2% rectangular primary premiums. At four
  screening units, determine the minimum fraction
  of screening time that must scale with arithmetic
  to save 5% against 129,761.73 T4-years. Stress
  extra costs of 0%, 5% and 10% of the complete
  original screen. Also project at 80% scaling,
  keeping every candidate, quota and proof cost
  on its original grid. No device or cloud run.

### Additional control after the first cost replay

At the assumed 80% scaling the selected clipped
depth moved from 76 to 77. Replay both component
plans on every clipped key at the same largest
77-bit prime used for the other family. Require
full agreement and add any confirmation cost.
Resize the 77-bit clipped proposal under the
earlier combined supply, dispersion and rate
stress with 5% extra screening costs. Keep the
selection grid and primary premiums fixed.

## Counts and exact reconstruction

For any q, powering a product gives the product
of the powers, including for nonunits. The
[planner](gfn_seed_join.py) factors the small
axis integers once, emits earlier-node indices
for each multiplication, and verifies that the
resulting integers reproduce the entire ordered
list. The [host evaluator](gfn_scaled_join.cpp)
uses one Montgomery conversion and 22 squares per
seed. It powers \(2^s\) separately and multiplies
that result into P once, so every final left and
right key has the original scale. Each provisional
hit still requires a direct power check.

| Shift and plan | Odd seeds | Cached products | Depth | Max uses | Value bytes | Program bytes | Calls per position |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 48 original | 6,626 | 0 | 0 | — | — | — | 164,871 |
| 48 prefixes | 3,254 | 4,265 | 5 | 195 | 90,228 | 73,640 | 91,604 |
| 48 frequent pairs | 3,254 | 4,202 | 4 | 178 | 89,472 | 73,136 | 91,541 |
| 44 original | 5,532 | 0 | 0 | — | — | — | 138,295 |
| 44 prefixes | 4,599 | 1,520 | 5 | 41 | 73,428 | 52,684 | 118,380 |
| 44 frequent pairs | 4,599 | 1,457 | 4 | 35 | 72,672 | 52,180 | 118,317 |

The original rows count one directly shifted
input per x. With S odd seeds, J cached products
and m by n axes the new count is
\(23(S+1)+J+3n-5+m+1\). Shift 48 has 2,578
single-axis seeds and 676 shared primes. Shift
44 has 4,291 and 308. The frequent-pair schedules
use 149 and 197 rounds. Their call reductions
are **44.4772%** and **14.4459%**. Only the
clipped plan passes the arithmetic gate. The
improvement over plain prefixes is just 63
products in either case. An independent smallest
prime factor implementation and occurrence-set
planner matched all clipped counts.

Each value takes 12 bytes in the host version,
which retains every seed and intermediate.
The program stores 32-bit seed integers, two
indices per product and one index per output.
These figures exclude the reference copies of
x, y, the right prefix, output and lookup table.
The full clipped value array alone exceeds
64 KiB. The value count is a property of this
implementation. A memory-efficient schedule can
evict entries after their last use.

### Scope of the rank bound

The odd prime exponent matrices have ranks
3,254 and 4,599 modulo two, equal to their
respective column counts. A nonzero minor modulo
two is nonzero over the rationals. Thus the
odd-axis seed counts attain the minimum for
a fixed collection of rational multiplicative
generators assembled by products and inverses.
The statement does not cover arbitrary modular
identities or algorithms with other operations.

In the clipped graph, every consecutive x pair
has overlapping y intervals, and their union
covers all y. Isolating two incident edges by
division gives a within-side ratio. Connectivity
then gives all within-side ratios. Their exponent
differences alone have rank 3,254 modulo two.
Adjoining any one full B adds an independent
2-adic coordinate, so the 3,255 seeds including
the shift also attain this rank for the raw
clipped products. The shift-44 difference rank
is 4,598, so this last strengthening applies
only to the clipped grid. These are statements
about the full lists before screening.

### Checks on every key

The full clipped checks used k = 9,007,199,254,740,926,
6,755,399,441,055,750, 6,755,399,441,055,753 and
18,014,398,509,481,971. The last was the
additional 77-bit control. The rectangular
checks used 18,014,398,509,481,971,
13,510,798,882,111,521 and 13,510,798,882,111,523.
Each third position contains a nonunit y. Across
the seven positions every one of **43,100 axis
keys** and its underlying power matched in both
plans against the original implementation and
Python arithmetic. There were zero provisional
pairs. The [planted-hit regression](gfn_scaled_join.md)
still recovered all 80 positives and rejected
all six aliases. No new primality labels.

## Equal-odds pricing

For a modular call saving r, let f be the fraction
of the four-unit screen time that scales with the
call count, and e the new costs as a fraction
of that whole original screen. Replace its price
by \(1+e-fr\) times the original. This includes
the cost of assembling and reading the schedule
in e. Reuse the same 6,151,504 shallow survivors,
the [two-debit quota and proof model](gfn_clipped.md),
and 1% premium on the complete primary slot.
Reoptimize depth over 70 through 82. At the
assumed f = .80 the clipped optimum moves from
76 to 77. The threshold column is the minimum f
to save 5% against the 129,761.73 pooled plan.

| Extra screen cost | Required f | Clipped T4-years at .80 | Shift-44 T4-years at .80 and 2% premium |
| ---: | ---: | ---: | ---: |
| 0% | .479756 | 122,764.24 | 124,291.51 |
| 5% | .592173 | 122,943.06 | 124,440.80 |
| 10% | .704591 | 123,121.88 | 124,590.10 |

At 77 bits, **1,704,130 tests** give net
.50008768420618 against .50008748014404 for one
fewer. The central case at 5% extra costs
120,345.72 primary, 2,482.66 screen and 114.68
fixed years including proof and independent
replay. The implied full rate is .65637 ns per
axis-position. A separate 57-digit calculation
matched the adjacent scores, threshold and total.
At fixed rates the 5% saving requires at most
.74377 ns per axis-position at 1% primary premium
or a maximum 1.27744% primary premium at the
central screening price. The .80 assumption and
5% overhead still need hardware validation.

Against the same clipped list reoptimized without
component reuse, this saves **.718% or 1.00723×**.
It saves 5.255% or 1.05546× against the pooled
sensitivity and 8.686% or 1.09512× against the
134,637.07 reference. Plain prefixes give
122,944.15 years, within 1.10 years of greedy.
Combined stress at .80 supply, V = 200 and .99
rate at fixed depth 77 gives 1,721,660 tests,
.50008768327970 and 124,181.03 years. That misses
the nominal pooled 5% target. Retain the earlier
reference until device throughput, deep supply
and conditional prime rates are established.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_seed_join.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scaled_join.py
~~~

Three component replays and one reference run
used 3.81 CPU and 4.06 wall seconds, peak RSS
100,040,704 bytes on one low-priority M4 thread.
Setup of both plans took .034 s clipped and
.023 s rectangular in the final run, covered
by the existing generation hour. Independent
rank and plan checks used .11 CPU seconds, with
.07 wall seconds for the additional cost replay.
No cloud or accelerator use. Next schedule
the clipped powers in bounded storage with
last-use eviction, counting extra products,
index traffic and the simultaneous collision
table before any device timing.

# Comparing two generalized Fermat grids on the same device

## Protocol · December 21, 2026

The [doubled screen](gfn_doubled_screen.md) would save 1.835% if the
packed power had the same two-term rates as the clipped power. About
1.985% extra primary cost removes that advantage. Meanwhile the older
device trials put the mixed phase before the plain phase, so temperature
or clocks might explain part of the [suffix price difference](gfn_suffix_stream.md).
Measure grid and phase together on one T4. Keep the ordinary two-term
square and its final canonical carry on every step, including for the
packed radix. The signed converter is a separate experiment.

* Use the surviving products in the table below. Use each actual prefix
  through bit 413 including the leading one and division by W on the
  doubled grid. Verify each entire exponent schedule on two small moduli
  before timing. Validate the initial value, step 27 against exact GMP
  powering and step 28 against a separate GMP square, then take copies
  of the same step-28 state for both phases. Check both phase copies
  against the 31-bit engine at the fork and at every measured boundary.
  Require detection of field and parity damage. Use an independent
  31-bit engine for each of the four trajectories.
* For each block time 48 steps for each of clipped mixed, clipped plain,
  packed mixed and packed plain. The mixed arms consume their respective
  next 48 bits. The plain arms do only squaring, starting from the same
  small prefix as their mixed partners. Give each arm every position
  once, and every directed adjacency once, per group of four blocks.
  Reverse each order for the second group. Measure the four controls
  separately. Check device, measured work, command, input, receipt,
  sources, exact orders and release. Cap a request at 145 seconds.
* First test the higher D in each grid. Only replicate at the lower
  inputs, reversing the orders, if the projected doubled-grid saving
  survives both supply scenarios, both halves and the pooled timing
  rule. For each phase take the largest of the prior rate, absolute
  packed peak and prior rate multiplied by either packed/clipped mean
  ratio or peak ratio, over all inputs. In each half separately use
  the mean ratio floored at one. Charge 2,727.51 screen years, the
  previous absolute premium, check, retry, order and proof budgets.
  Show sensitivity to a further 2% primary increase. Keep the current
  reference until deep supply, rates and sustained throughput are verified.
  Report the plain versus mixed contrast separately. An eight-block
  comparison is a short benchmark, with only one initial state per radix.

## Full bit schedules

| Grid | D | x | y | Mixed steps | Plain steps |
| --- | ---: | ---: | ---: | ---: | ---: |
| Clipped high | 2,911,999,663 | 58,673 | 49,631 | 131,866,246 | 201,326,591 |
| Clipped low | 2,468,413,481 | 58,337 | 42,313 | 130,866,214 | 201,326,591 |
| Packed high | 3,536,515,844 | 68,183 | 51,868 | 249,306,678 | 83,886,079 |
| Packed low | 3,256,033,660 | 62,876 | 51,785 | 248,306,646 | 83,886,079 |

The packed points each admit a unique pair on the specified axes and
survive all 4,882 eligible primes through 40 bits. The lower point
is 93 above the closed lower limit. Set \(M=(256D)^{2^{23}}\).
For the [order certificate](gfn_doubled_order.md), W is
\(41^7 1663^4\) on the high point and \(11^{11}1429^4\) on the low.
Both have \(v_2(D)=2\). Divide the verified odd power by W exactly
before streaming. Round full-power interval endpoints outward through
division to obtain the [413-bit GPU prefix](gfn_packed_schedule.py).
Shifting by the trailing zeros preserves that prefix.

The [scheduler](gfn_long_rows.py) drives the compiled C++ transition
and symbolic comparison routines using the exact bits. Independently
extract chunks from the other end of each interval and weight the
latest chunk by one in each row. Hash C0 then C1 as 288 little-endian
bytes apiece per interval. Check every reconstructed row at both
small moduli. For H, the Euler sign and the side tests, compare
\(H^{W/t}\) to a separate power of three using the integer quotient
\((M\bmod 2t(p-1))/(2t)\) for each \(t=W,1,w_r\).
These checks validate the schedule and its endpoints on the two
control moduli. They do not compute H modulo a candidate.

| Grid | Intervals | Transitions | Rows | RHS squares | RHS products | Tripled squares |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Clipped high | 318 | 214,382 | 636 | 1,085,493 | 15,159 | 241,753 |
| Clipped low | 317 | 213,752 | 634 | 1,081,379 | 15,051 | 239,483 |
| Packed high | 318 | 212,030 | 636 | 1,181,777 | 21,543 | 455,878 |
| Packed low | 317 | 211,400 | 634 | 1,177,752 | 21,434 | 454,597 |

All 5,080 scalar row comparisons passed. Both packed digests, endpoints,
and operation counts agreed independently. The original shift-53
regression retained 214,802 transitions and its earlier digest. The four
replays took 29.77 CPU / 29.70 wall seconds on a single low-priority M4
thread, peak RSS 879,181,824 bytes. The old regression took 5.98 CPU /
6.21 wall seconds. Separate packed input selection and extraction used
10.09 CPU seconds, peak RSS 202,031,104 bytes.

The [packed source adapter](gfn_packed_sources.py) uses the radix
\(D^2 2^{16}\) for both GMP and six-field reconstruction. For
\(R=2^{16\cdot 2^{22}}\), the bound \(32N<R^5\) covers five successive
quotient digits in both GMP checks. A separate host replay covered
49,176 splits and 294,912 residues and included 5,906 crossings. Reduced
GMP checks covered 412 pairs, including both multiplier branches and
quotients requiring all five digits. Both full-width validator pairs
compiled, and mismatched base macros failed. The independent checks
took 5.50 CPU / 6.78 wall seconds at 229 MB peak on one M4 thread.

## Trial preparation and controls

The [device comparison](gfn_grid_pair.cu) uses the shared two-term
transform, different carry functions, and independent wide arithmetic
for both grids. It checks the phase copies byte for byte and requires
both corrupted inputs to fail the wide equivalence test. Timing uses
device events around the primary arithmetic only. The [packager](gfn_grid_pair_t4.py)
links four validators. Before timing, both 33-file payloads reproduced
their offline worker configuration using the standard library alone.
The four validators linked together and rejected null inputs. Clang 22
accepted both CUDA sources against temporary CUDA declarations.
High-input sm_75 code generation gave 418 and 419 instructions for
the clipped lazy carry at multipliers one and three. The packed versions
gave 408 and 409. Instruction counts do not determine elapsed time.

The [receipt replay](gfn_grid_pair_replay.py) pins both payload manifests
and reconstructs the prefixes from the full powers. Eighteen synthetic
corruptions of device fields, GMP status, timing, orders, bits, counts
and completion markers failed. The [price replay](gfn_grid_price.py)
handles half-block groups, pooled phase maxima, valuation reversal,
cross-trial maxima and a separate sensitivity to slower retries.
At the prior rate floor, the rounded screen tariff gives 110,691.454835
nominal and 111,795.647837 stressed T4-years. Adding 2% to the first
primary bill produces 112,776.450550 and 113,901.993466 respectively.

The high-input attempt `f8222b17444547b19e76a093c5036ef8` stopped at
the initial balance query. The Colab CLI timed out reading the saved
login from Keychain, then the independent status query timed out at
the same stage. The supervisor never requested an assignment. Only the
source archive exists. The last successful meter check showed idle.
The timing gate is open.

| Local M4 check | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Final syntax, device code and host syntax | 8.96 | 9.45 | 161,284,096 |
| Combined linkage and worker import | 1.56 | 1.99 | 88,358,912 |
| Synthetic reports and prices | .52 | .56 | 67,862,528 |
| Archived receipt and synthetic regression | 1.76 | 1.81 | 346,832,896 |

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_long_rows.py --clipped --packed
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_long_rows.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_grid_price.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_grid_pair_t4.py --point high
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_grid_pair_t4.py --point low
~~~

The default packager runs locally. Use `--status` to query assignments
and `--run` for the supervised high trial. Pass its receipt ID to
`gfn_grid_pair_replay.py`. On a passing replication gate only, run
the low point and include its receipt via `--low` in the replay.

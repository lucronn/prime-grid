# Full-length parity carry and protected restart

## Protocol before the first joined square · December 21, 2026

The [grid test](gfn_discovery_parity_grid.md) verified the transform
and short-ring carry separately. Join the physical length, eleven
planes, carry and output parity on the maximum surviving base at
d = 484. The five variable indices in descending order are
0, 1, 10, 16 and 21. This multiplier allows a dense input near
one twenty-second of C whose square genuinely needs the extra bit.
Use the first two multipliers 1 and 3, checked independently by
integer convolution formulas. No prime labels enter the choice.

* Require correct signed residues, actual digit parity and scale at
  each step. Change the transfer by one modulus, test opposite
  input parity errors, corrupt the wrap and check both halo edges.
  The sequential reference and the tiled schedule must agree on
  every word, including the generated parity of the final exit.
  Exercise all 142 epochs, bootstrap and alternating warp slots.
* Use disjoint parity maps and swap on every step. Check the CUDA
  launches including odd and even slice ownership. Compile the
  actual device bodies and compare with the earlier shifted path
  under the same Clang frontend. Keep host and device timings
  separate. Reject any mismatch or signed overflow.
* Export the final result into ordinary residues and re-import with
  the multiplier-specific low bits. Verify redraw and compare to the
  independent oracle. Require explicit detection of a stale bit even
  if its opposite bit cancels the diagonal error. Use physical fields
  and low-priority single-thread execution.

The [campaign thresholds](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
apply to elapsed phase time. Static counts and CPU tests earn zero
GPU-time credit. A device trial must verify arithmetic, launches and
matched work before reporting any timing claim.

## T4 protocol before allocation

Use one supervised free assignment, a 180-second window, and the
same three-arm order as the [shift trial](gfn_discovery_shift_trial.cu).
C and D use the standalone path. R uses cooperative internal steps
and a standalone final exit. First test the independent dense oracle
on each execution path. Start both timing phases from the shifted
witness 3/d and the first 28 multipliers of the actual mixed
exponent, with independent draw tables per phase. Use 33-step
mixed slices and 32-step all-square slices. The plain phase measures
the multiplier-one path starting from that warmed image.

Run all six orders per phase in each of six alternating rounds.
Keep the first two rounds for warmup. Carry the same output into
the next slice after comparing every signed word and parity byte of
the three executions. Require all corruption controls, the native
resource limits, timing and device records. Apply [the earlier
stability and duplicate tests](gfn_ring_chain_replay.py) to scored
rounds. Require at least 1% pooled advantage against each duplicate
and their per-slice minimum, positive comparisons in both phases
and halves, and before and after each separate control. Compare
absolute cooperative times against the [parity-grid budgets](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
using both pooled and worst scored round rates. Require both densities
and adverse screen and bridge charges before advancing to replication
on a different plan. A single device receipt can only qualify a pilot.

## Joined CPU results and extra checks before allocation

The [dense oracle](gfn_discovery_parity_dense.py) uses an input of
\(C/22+1\) doubled on the first eighth. If that step shape is V
and J is the negacyclic shift, the first carry gives
\((22+J)^2 V^2\). The next gives \(1452(22+J)^4 V^4\).
Direct integer products agreed through length 128, including 5,456
inverse words. The first raw square reaches a bound of .803309 times
the combined modulus Q. There are 141,398 terms below −Q/2 and
494,894 above Q/2. Even allowing the projection error, at least
634,195 nearest lifts must fail on this input.

The [physical CPU chain](gfn_discovery_parity_chain.py) passed Clang
undefined-behavior checks at length 2,097,152 with eleven planes.
Each of the four inverse or carried stages matched 23,068,672
words modulo its fields and the expected parity. Odd counts were
262,144 at each of the first three stages and zero at the fourth.
The nearest lift missed 636,298 times. All five deliberate changes
by a field modulus were detected. The shuffled 142-epoch replay
matched 46,137,344 inverse and carry words. The [streamed restart](gfn_discovery_parity_restart.h)
checked 25,165,824 ordinary words, rejected three changed bits and
matched the final result again after redraw. The physical test
covers d = 484. The 128 small restart rings changed 3,930 of
4,960 digits and 65 wraps, with all 384 corruptions rejected.
The full CPU run used 11.55 CPU / 12.42 elapsed seconds and peaked
at 351,797,248 bytes.

The [host launch recorder](gfn_discovery_parity_launch.py) passed
9,994 launches, 3,298 transitions and 39 negative controls.
Relative to the earlier shifted kernel, Clang PTX instruction sites
fell from 2,340 to 1,945 for the middle, 2,777 to 2,606 for each
pipeline and 1,045/1,041 to 912/936 for forward/inverse. Standalone
exits rose from 496 to 536/537. The [exponent schedule](gfn_discovery_parity_schedule.py)
matched 1,217 bits by interval checks and independent MPFR evaluation.
The warmup ends at 0x15E064A8, with 604 triples in 1,188 subsequent
mixed steps. A small-ring trial checked 42,592 inverse words.

The all-even final carry leaves a gap in device parity coverage.
Before timing, require both executions to match the entire first
carry bit map left in the inactive buffer. Also check the first
witness square in isolation. Draws 1212 and 1220 straddle 9/484
on the 16-bit grid. Verify the two ends, every interior zero and
all bits against the known wrap, then restore the initial state.
The [receipt verifier](gfn_discovery_parity_receipt.py) rejected
24 damaged inputs and an unstable synthetic timing. The [device
pilot](gfn_discovery_parity_t4.py) compiled with Clang CUDA stubs.
The 18-file source manifest SHA256 is
`5ab4af47341d85091964259b2f0b72ae317498aaacabd1e94d5ff69443595edc`.

The C and D arms control for scheduling on the new arithmetic.
The [earlier campaign prices](gfn_discovery_direct_stress.md#what-the-two-t4-receipts-measure)
of 6.480089 and 6.519933 ms include margins over older observations.
Passing absolute price thresholds can justify a matched comparison
with the earlier method. Crediting a gain requires that comparison
under equivalent sustained pricing, including restarts and shorter
exits. Recompute the largest phase bill over all 61 multipliers
and price retries at the slower measured rate.

## Allocation and physical wrap check

Colab returned Service Unavailable on the assignment request for
attempt 1d46db9f (local file `budget.json`).
The archived 18 files matched the pinned manifest. The supervisor
closed after 64.817 seconds with zero metered CU, zero assignments
and zero CU/hour. A fresh account read confirmed the idle state.
No device endpoint, native CUDA build or timing report was issued.

The [extended CPU chain](gfn_discovery_parity_chain.cpp) replayed
the original two squares, then squared the actual shifted witness
at physical length. The two legal draws yielded respectively
\((1,0,\ldots,0,475S)\) and \((0,0,\ldots,0,-9S)\).
Their difference in radix C is \(1+C^n\), so they represent the
same number. Changing the draw on restart from 1212 to 1220
converted the first representation to the second, including the
parity change at position zero. All 23,068,672 words and 2,097,152
bits matched on each check. The initial build needed an explicit
long argument for GMP. The passing sanitized run used 12.71 CPU /
13.03 wall seconds at 350,814,208 peak bytes.

## Comparison with the revised survival estimate

The [survival replay](gfn_discovery_survival.md#joint-support-and-revised-50-price)
reproduced the 157-job reduction at each density. It charges less
for uncertainty in the surviving population. The [parity pricing
replay](gfn_discovery_parity_price.py) checked the new achieved scores
at the selected quota and one job below. The same parity quotas of
1,600,004 and 1,616,168 clear the new targets. Compare both the
ordinary and stressed parity costs against the nominal revised
control in each column.

| Conditional comparison | Nominal | .99 density |
| --- | ---: | ---: |
| Revised control, T4-years | 112,524.691365 | 113,642.000729 |
| Parity at inherited prices, T4-years | 115,983.717368 | 117,127.188281 |
| Phase time reduction to tie | 3.142137% | 3.134238% |
| Reduction to tie with higher screen and restart costs | 3.772024% | 3.758052% |
| Hypothetical total saving at 5% phase reduction | 1.817585% | 1.825624% |
| Same saving with higher screen and restart costs | 1.201353% | 1.215231% |

The two pricing runs used 5.99 and 3.39 M4 CPU seconds respectively.
All runs used low priority. To reproduce offline, run the following
from the project directory with the [same prefix](gfn_discovery_survival.md#reproduction-and-resources).

~~~text
gfn_discovery_parity_kernel.py
gfn_discovery_parity_chain.py
gfn_discovery_parity_launch.py
gfn_discovery_parity_schedule.py
gfn_discovery_parity_t4.py
gfn_discovery_parity_receipt.py --self-test
gfn_discovery_survival.py
gfn_discovery_parity_price.py
~~~

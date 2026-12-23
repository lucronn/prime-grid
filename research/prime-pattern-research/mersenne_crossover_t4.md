# Testing the shorter transform beyond its predicted crossover

On December 20, 2026 a Colab T4 ran **49,280 steps per
plan** at the width of a 117-million-digit candidate.
The 10M transform with three checks took **425.082 s**
against **442.590 s** for 11M with one ordinary check.
The saving was **17.508 s, or 3.956%** (1.0412×).
The comparison covers 12.97% of the first proof span
and 0.01266% of a full probable-prime test. The candidate's
primality remains open.

## What the T4 ran

The [previous six-block experiment](mersenne_direct_checks.md#price-at-the-native-proof-spacing)
priced an additional block of 1,024 steps at 8.35255 s
on 11M and 7.91382 s on 10M after updates. The estimated
fixed penalty for 10M was 16.175 s. That put the first
cheaper length at 37 blocks, or 38,016 steps including
the 128-step start. At 48 blocks the forecast was
412.14 versus 407.25 s, a 4.88 s advantage for 10M.

The [resident driver](mersenne_crossover_t4.hpp) used
the same exponent, 389,151,821. The Mersenne number has
117,146,371 decimal digits. Two separate-buffer plans
share the GPU. The 11M plan uses one stream, CUDA graphs
and one ordinary check. The 10M plan uses two streams,
graphs disabled and [three checks](mersenne_direct_checks.md#one-known-unit-certifies-the-earlier-points).
The timings cover these complete configurations. The
previous comparison inferred the single-check duration
from a plan running additional work. This time each plan
executed just its own scheduled updates and checks.

From the common dense seed at step 30, both plans ran
128 initial steps and then eight visits of 6,144 steps.
Each visit comprised six blocks. Each pair advanced the
two plans along the same trajectory without resetting
them. The first plan in each pair was 11M, 10M, 10M,
11M, 10M, 11M, 11M, 10M. The two sets of lead indices
have equal counts, sums and sums of squares. Run
durations can vary, so this balance in visit index only
partly controls for changes in clock speed over time.

The primary time is the sum of FIRST, VISIT, END and ROW
durations. FIRST includes the seed upload and readback,
initial steps and product copies. VISIT includes all 47
updates per plan, copying the step-6,302 checkpoint once,
queue drains and clock sampling every 128 steps. The
earlier forecast excluded seed loading, sampled every 64
steps and used different drains. END times the terminal
read. ROW includes computation and comparison. The common
build, GMP warmup, extra diagnostic reads, cross-plan
comparisons and file writes are outside this comparison.

## Measurements

| Stage | 11M ordinary | 10M triple |
|---|---:|---:|
| Main milliseconds per step | 8.750094 | 8.009926 |
| Milliseconds per product update | 13.844 | 64.822 |
| Initialization, seconds | 1.523 | 1.460 |
| Eight visits including updates, seconds | 430.876 | 396.895 |
| Terminal read, seconds | 0.373 | 0.461 |
| Final checks, seconds | 9.818 | 26.266 |
| **Total active seconds** | **442.590** | **425.082** |

The 10M plan saved 33.980 s during visits and spent
16.448 s more on final checks. Independent Decimal
summation from the raw records matched the totals.
Excluding the seed load gives 3.957% saved. Summing
block and update timers in place of the visit timers
gives 3.958% saved.

Both plans matched GMP at steps 27 and 30 and on an
unequal product. The seed, product and step-6,302
digests matched the earlier experiment. Both plans
also agreed on the full step-49,310 value and first
product accumulator. All four final comparisons passed.
The independent GMP reference stops at step 30. The
later checks compare two implementations of the same
trajectory. A hit still requires a deterministic proof
and independent confirmation.

### Clock and order effects

The 10M plan won 42 of 48 main blocks and seven of
eight visits. Its visit savings in order were −6.47%,
10.72%, 7.76%, 9.53%, 11.37%, 11.27%, 9.72% and 6.78%.
When 11M led, 10M saved 6.54% of visit time. When 10M
led, it saved 9.21%. Mean processor clocks changed from
631 to 529 MHz between halves on 11M and from 721 to
709 MHz on 10M. All memory clock samples were 5,000 MHz.
The 11M plan slowed more, so the larger relative saving
over the earlier trial coincides with longer absolute
times for **both** plans.

Use each subset's average visit cost after subtracting
updates, then add 47 updates at the corresponding subset
mean for a hypothetical 48-block run. Retain the same
initialization, terminal read and final checks. The two
halves give 1.89% and 5.93% saved, and the two lead orders
give 2.61% and 5.27%. These are sensitivity estimates
from one GPU, one trajectory and one measurement of each
final row. The exact first cheaper length is still open.

## Full-test projections

The power-10 proof schedule has 1,024 spans, each with
371 full blocks and 370 updates. Use the same cost model
as above, scaling only the initial squaring time by
127.0751953125/128. The projected mean span is 3,342.11 s
versus 3,096.29 s, saving 7.36% (1.0794×). Independent
Decimal reconstruction agreed. Using only the first
and second halves gives 5.32% and 9.30%. The two lead
orders give 6.01% and 8.67%.

Apply the [proof and independent replay prices](mersenne_proof_power.md#serial-and-overlapping-schedules)
to a clean negative test. Use 380,032 final squares,
1,013 combinations and seven odd levels. Shared native
proof work at the measured 11M square price adds 5,217 s.
Independent serial replay adds 308,431 s at 0.789887 s
per folded square and 196.405 s per GCD. Those CPU prices
come from other workloads. Charge one additional terminal
GCD on 10M only.

| Model for one negative test | 11M days | 10M days | Saving |
|---|---:|---:|---:|
| Screen and terminal condition | 39.610 | 36.699 | 7.350% |
| Including native proof | 39.671 | 36.759 | 7.338% |
| Including serial independent replay | 43.240 | 40.329 | 6.733% |

The last row gives a projected saving of 2.91 days
(1.0722×) relative to the concurrent control. Its
40.329 days exceed the earlier 38.751-day projection for
the same 10M configuration. Proof of a PRP computation
and the deterministic primality proof on a hit have
different costs. The latter lies outside this table.

### Limits on extrapolation

With independent Poisson faults and a full span replay
after each detected event, the modeled gain disappears
at roughly one extra retry per 4.98 million steps on 10M,
assuming zero retries on 11M. For a constant rate at
that threshold, the probability of no event in this run
is about 99%. A one-sided 95% bound below the threshold
with zero detected events would require about
−ln(0.05) × 4.98 million = 14.9 million comparable steps.
Even that model cannot rule out systematic or undetected
[reconstruction errors](mersenne_radix_five.md#reconstruction-limits).
A fallback to 11M has a simple cost bound. Let A and B
be the modeled costs of a span on 11M and 10M respectively,
including the amortized terminal charge on 10M. If a
fraction q of 10M spans requires one reliable 11M rerun
from a trusted checkpoint, the price is B + qA. This
assumes a full charge for every failed span and zero
switching overhead. The margin vanishes at q = 1 − B/A,
or 7.35% in the pooled model. If a fault instead forces
an entire test to restart on 11M, this is the allowed
fraction of failed **tests**. For Poisson arrivals the
corresponding mean fault spacing increases by a factor
of 1,024 to 5.10 billion steps. Distinguishing faults
caught at the next checkpoint from those caught only
at the end matters more than refining a clock estimate.
The next low-cost test is to inject localized errors in
the checkpoint replay and measure the rollback distance.

If the projected 7.350% pre-proof saving carried over to
all [788,011 eligible tests](mersenne_radix_five.md#checked-base-3-intervals),
their 41.79–41.93% cost share would imply **3.07–3.08%**
less modeled Mersenne main work at fixed odds. Evidence
for that transfer is missing. This trial supplies no new
candidate ranking or discovery odds. The
[reciprocal search](prime_norm_window_queueprice.md) uses
different arithmetic.

## Reproduction

The [report](<../experiments/short-transform-332268407/race/cuda-389151821-crossover/report.json>)
and release receipt (local file `budget.json`)
are archived together. PRPLL revision
`1f58cbc624bc8659f01ee556398bf164f32a500d`.
The 572,780-byte package regenerated byte for byte.
SHA-256 digests are

- Source archive `ed2ac20e0866054309fe9029987315c6c065144e1b9d0cc6637e372dbe6136cc`
- Worker `687127cbef0b5dcd6fa0fa7f23377a1376c91b707705edac8b22d0a4e846185d`
- Report `54d8e25ade3fa71a24044c8c2e878b84d8e2cc5ed96fe16fac547f36ff67abdb`

The [verifier](mersenne_crossover_t4.py) checks the
event order, checkpoint digests and all four comparisons.
The [controller](mersenne_native_t4.py) validates the
archived source, worker and report before replay.

~~~sh
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --crossover --verify
~~~

The Tesla T4 used driver 580.82.07 and g++ 13.3.0.
Compilation took 88.925 s and the resident process
920.157 s, including 13.604 s for GMP references.
Allocation through confirmed release took 1,031.975 s
at 1.32 CU/h. The elapsed estimate was 0.37839 CU.
The balance fell by 0.32165 CU to 283.44732 CU at release.
A fresh read confirmed zero assignments and zero CU/h.

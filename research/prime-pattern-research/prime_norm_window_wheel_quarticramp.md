# Starting the GPU before the deepest trial division is ready

## Protocol · December 20, 2026

The [independently rebuilt panel](prime_norm_window_wheel_quarticrecheck.md)
has 159 active multipliers with native six-bit
recoding. Keeping this exact panel, test whether
screening an initial interval less deeply can
hide the 1,991-year initial delay and allow
a main run through TF58. This addresses a new
density regime. The earlier [adaptive floor](prime_norm_window_wheel_quarticfloor.md)
limits the opportunity for the earlier panel.

Hold all [physical prices and probability debits](prime_norm_window_wheel_quarticdense.md)
fixed. Use disjoint consecutive intervals with
separate queues at each depth. Require the same
mean and variance law on each used prefix of
each queue relative to its own initial bin.
Unused survivors never cross a depth boundary.
Allow arbitrary dependence of all supply counts.
Use each batch's own lower conditional prime
rate and charge each prime generation, setup,
slot, idle gap and the 108-unit proof. The
schedule must be fixed before observing any
deep counts or primary threshold randomness.

* Compare terminal depths 57 and 58. Try no
  startup, one initial release at TF52 through
  one below the terminal depth, or two at
  increasing depths in this range. First widths
  1, 2, 4 or 8 bins. A second width is one of
  2, 4, 8 and 12 bins. Use the same utilization
  .88, .92, .96 or .98 everywhere. For the main
  run take the largest next width fitting current
  GPU slack, clipped to at least two bins and at
  most 12, 16, 24 or 32. Include a fixed-width
  16 control. Stop at the smallest final slot
  count crossing .50 without relaxing its full
  shortage quota. Compare against the frozen
  133,710.14-year TF57 schedule at .8 ns.
* Bound cross-depth losses using the agent's
  sorted exponential argument. Check against
  enumerated joint laws, reversed order and
  explicit adversarial dependence. Verify the
  selected score by direct decimal failure
  products and a second loss calculation.
  Independently replay its reverse calendar and
  test the .99 prime rate, .88 nominal survival,
  doubled dispersion and 1 ns phase sensitivities.
* Require a saving above 1% at .50 against the
  frozen calendar to carry this direction further.
  No new labels. Reuse the temporary six-panel
  histogram and one low-priority CPU thread.

### Cross-check fixed before the schedule run

Use summation by parts and convexity within a stream
to charge each prefix's exponential shortage at the
first slot's hazard, multiplied by the current-to-first
hazard ratio. Use the agent's one-quadratic upper
envelope on the positive shortfall. Check it on
unequal two-point laws including zero supply, and
bound the joint expectation by sorting the normalized
stream losses. Compare the frozen mixed winner to
uniform depth with the same strengthened bound.
A false shortcut using the largest single weighted
shortfall fails already at two releases. Preserve the
counterexample and handle all cross terms.

## Result

Two opening releases at TF52 and TF56, then 17
at TF58, give **130,134.30 modeled years** at
.50000010845. The same panel with the frozen
TF57 queue takes 133,710.14 years. The 2.674%
saving or 1.02748× exceeds the study gate.
This is a projection with a narrower CPU margin.
A 1 ns phase costs 151,831.65 years on this
schedule. The 19 new intervals require their own
timing check and conditional survival assumptions.

### A sufficient loss bound under arbitrary supply dependence

Condition on all sieve information used across the
three queues and the fixed candidate order. Assume
each filled slot given earlier misses has probability
at least \(k e^\gamma/(4a_{\rm end}+1)\) of being
prime at its own depth and upper exponent. The
earlier independent conditional flags suffice.
Multiplying the conditional miss bounds gives the
hazard calculation. Separate stream marginals alone
would leave this product unjustified.

Use the earlier running shortage identity within
each fixed-depth stream. At release \(j\) let
\(X_j\) be its cumulative deep supply and \(r_j\)
the planned cumulative quota. Put
\(Y_j=(r_j-X_j)_+\) and \(D_j=\max_{i\le j}Y_i\).
Use the full quota for the last prefix even if
the final slot count is smaller. In that case the
result bounds the loss from above. For decreasing
slot hazards \(h_j\) in one stream, the lost hazard
is bounded by
\[
 U=\sum_j h_j(D_j-D_{j-1})
   =\sum_j(h_j-h_{j+1})D_j,\qquad h_{J+1}=0.
\]
Also cap the actual loss by the reserved stream
hazard \(H\). Using only the largest \(h_jY_j\)
would fail at quotas \(2,4\), supply \(1,2\)
and hazards \(2,1\). The loss is three while
that maximum is two. Instead use convexity with
weights \((h_j-h_{j+1})/h_1\). Bound a maximum
of nonnegative terms by their sum and interchange
the order to get
\[
 e^U-1\le\sum_j\frac{h_j}{h_1}
                       (e^{h_1 Y_j}-1).
\]

For one prefix suppose \(E X=\mu\ge m>0\) and
\(\operatorname{Var}X\le v\mu\). Scale to
\(X'=mX/\mu\le X\) with mean \(m\) and variance
at most \(vm\). Put \(\Delta=m-r,\ d=\sqrt{\Delta^2+vm}\),
\(h=h_1\) and \(c=(e^{hr}-1-hr)/r^2\) for \(r>0\).
For \(z=(r-X')_+\in[0,r]\), the power series gives
\[
 e^{h z}-1\le hz+cz^2\le A(r+d-X')^2,
 \qquad A=\max_{0\le y\le r}\frac{hy+cy^2}{(d+y)^2}.
\]
The second inequality at \(X'>r\) uses a zero left
side. Otherwise the denominator matches the square.
Differentiating gives the maximizing argument
\(r\) if \(h\le2cd\), and
\(\min(r,hd/(h-2cd))\) otherwise. Thus
\(E(e^{hY}-1)\le A[vm+(d-\Delta)^2]\).
Zero quota costs zero. This charges both powers
of the shortfall with a single quadratic envelope.
The replay checked 2,122 two-point cases.

For stream \(i\) take the resulting expected excess
bound \(W_i\), capped by \(b_i=e^{H_i}-1\). Drop
zero-hazard streams. Order by decreasing
\(q_i=W_i/b_i\). For actual lost hazard \(U_i\),
\(V_i=(e^{U_i}-1)/b_i\) lies in the unit interval.
In the expansion of \(\prod_i(1+b_i V_i)\) any
mixed moment of the \(V_i\)'s is at most the
smallest participating \(q_i\). Grouping by last
index yields the loss in discovery probability
\[
 P_{\rm loss}\le e^{-\sum_i H_i}
                \sum_i W_i\prod_{j<i}(1+b_j).
\]
A common uniform draw with \(V_i=1\) precisely
below \(q_i\) attains this bound given only the
caps and individual mean bounds. This argument
and the single-quadratic envelope came from the
prime-researcher agent. All 255 uniform nonempty
subsets of the three-dimensional binary cube
obeyed the bound. Multiplying individual means
understated the loss on 109 of them.

For a fixed last full quota, increasing the final
slot count increases the last stream's reserved
hazard with fixed uncapped expected excess bound.
In any fixed product order the normalized failure
bound is nonincreasing. To see this, couple the
normalized Bernoulli excesses by the common uniform
draw. The varying stream's normalized factor is
one below its threshold \(q_i\), and \(e^{-H_i}\)
above it. Both the threshold and the latter value
are nonincreasing. This proves monotonicity for
the sorted bound even when the order changes.
Binary search therefore suffices. A separate
decimal calculation used direct failure products,
enumerated all stream orders and verified both
sides of each winning final slot boundary.

### Frozen calendars

| Terminal depth | Earlier releases | Utilization | Total releases | Slots | Years |
|---|---:|---:|---:|---:|---:|
| 57 | 0 | .88 | 11 | 2,290,964 | 133,710.99 |
| 57 | 1 | .88 | 11 | 2,295,194 | 132,030.44 |
| 57 | 2 | .88 | 11 | 2,293,850 | 131,939.75 |
| 58 | 0 | .88 | 8 | 2,250,944 | 144,050.40 |
| 58 | 1 | .88 | 9 | 2,267,363 | 130,650.51 |
| 58 | 2 | .92 | 19 | 2,262,988 | 130,134.30 |

These minima are over the small prespecified
grid. The main adaptive rule opens with two bins
when there is no startup. The wider uniform grid
in the preceding study found 135,769 years at
TF58 with additional starting widths. The original
TF57 reference uses a different
.90 utilization. Its fixed slot count scores
.500021621 under the new loss bound. The
strengthened bound alone accounts for little
of the improvement.

The first two batches cover two and four bins
respectively, consuming 186,136 and 371,098 TF17
positions and reserving 50,385 and 93,278 slots.
The 17 subsequent releases cover 8,745,935 TF17
positions, at cumulative bin ends 11, 16, 22,
28, 34, 41, 48, 56, 64, 72, 81, 90, 99, 107,
113, 117 and 119. Each depth uses a new queue.
The main quota is \(\lfloor.92\cdot.90(17/58)N_j\rfloor\)
for its own prefix of \(N_j\) TF17 candidates.
Its last quota of 2,122,547 is charged in full
for shortages, with 2,119,325 actual slots reserved.
These disjoint-interval moment assumptions cannot
be obtained by subtracting the global prefix bounds.
Postulate the lower mean relative to TF17 even
given the available TF18 observations. Replacing
the reference by each observed TF18 stream tests
a distinct remaining-exposure assumption.

The [replay](prime_norm_window_wheel_quarticramp.py)
charged all 19 prime regenerations. Total CPU
publication time is 128,451.84 years. Primary work
is 753,925,801,140,452 squares or 130,065.62 years
at 5.44424784 ms. Unhidden delay is 68.32 years.
All remaining costs total .35468 years, including
the complete deterministic base-six proof. The
shortage penalty is .00095143521 in addition to
the .002002 and carry debits. Holding this plan
fixed, .99 of the assumed prime rates gives .496517,
.88 nominal survival gives .499680 and twice the
variance allowance gives .499065.

### Reproduction

Use the histogram generated by the six-panel study.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticramp.py
~~~

One low-priority M4 run used .40 CPU and .42 wall
seconds with peak RSS 34,471,936 bytes. No GPU,
cloud or new prime labels. Next check the mixed
plan by independent loss majorization, actual
TF18 counts on each stream and measured times
for all 19 intervals.

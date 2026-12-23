# Required speed for the one-bit Mersenne screen

At **13.28 seconds per candidate**, a hypothetical evaluator of the
[total parity](grid_inspector_mersenne_total.md) would leave time
for two full confirmation runs and just over one day of overhead
at the tightest point of the schedule below. A zero rejects a candidate
rigorously. A one calls for confirmation. The measured implementations
still require exponentially long series. This is a performance target.

[Offline replay](grid_inspector_mersenne_budget.py) · [December 20 cohort](grid_inspector.md) · [Probability assumptions](grid_census.md#costs-and-assumptions)

## Selection for a uniform screening cost

Reuse the 2,329,787 untested candidates from the December 20 reconstruction
and its independent prime probabilities \(u_p=(d-1)/(\gamma p s_p)\).
Here d is the trial depth, \(\gamma\) is Euler's constant and \(s_p\)
is the modeled survival of the reported P−1 stage, or one when absent.
The forecast credits completed public work for free.

If each screen has the same guaranteed runtime, select by decreasing
\(u_p\) to maximize total negative log failure probability at each count.
The largest 2,032,619 probabilities give a 0.499999975521 chance.
The largest **2,032,620** give 0.500000124861. The threshold exponent
is 435,028,471 with \(u_p=2.9867954\cdot10^{-7}\). The cutoff
exceeds both \(76/(450000000\gamma)\) and \(81/(480000000\gamma)\),
the bounds for lower-depth uncollected candidates within the reported
coverage. The selected set includes 727,173 in the measured transform
range. Its endpoints are 332,237,683 and 500,000,117. The
[direct schedule](grid_inspector.md) ranks by expected discovery
per remaining step and uses 2,032,622 tests.

The model's margin above half is tiny. Reducing every selected hazard
\(-\log(1-u_p)\) by a relative \(3.61\cdot10^{-7}\) already puts
the estimate below half. A forecast close to the threshold carries
substantial uncertainty from the prime model.

## Time for proof and independent repetition

Process the chosen candidates by **decreasing exponent**. On the
first one bit, stop screening for two independent implementations
of Lucas–Lehmer, with exponents verified prime. Start each from four
and check for a zero residue after \(p-2\) iterations. The calculation
below charges p steps per run. A disagreement requires further work.

Let i start at one, let \(a=27.401922131/4096\) seconds per step
and \(Y=365\cdot86400\) seconds. For every possible position
of the first positive, a constant screening time t must satisfy
\[
                      it+2ap_i\le Y .
\]
A larger p has an earlier deadline. Swapping adjacent candidates
that violate the stated order preserves feasibility. The tightest
deadline occurs at the last item, giving **13.327976389 seconds**.
Since the set includes the smallest exponent in the reconstructed
pool and no smaller set reaches half in the model, this also bounds
any uniform-cost schedule in that pool requiring two runs at a
possible last hit. With t set to 13.28 seconds the minimum slack is
97,517 seconds. Setup, transfers, exponent checks, independent
implementation overhead and retries must fit in any remaining time.

| Confirmation cost in full passes | Deadline schedule, seconds per screen | Reserving the largest cost throughout |
|---:|---:|---:|
| 2 | 13.327976 | 12.223670 |
| 3 | 12.234484 | 10.578029 |
| 4 | 11.140990 | 8.932389 |

The [T4 measurement](../../broad-screen/cuda/summary.json) timed a
checked residual computation at 337,223,773. Two complete Lucas–Lehmer
implementations at these sizes still need timing. Scaling the assumed
per-step cost by \(\max(1,p/369177120)^c\) with \(c=1,1.5,2\)
leaves the same last deadline binding for two runs. Earlier positions
have enough slack in these models. A general slowdown that also
affects small exponents tightens the deadline.

## Composite positives

The [pair proof](grid_inspector_mersenne_cutoff.md) shows that a
composite giving a one must equal \(r s^2\) for prime r and \(s>1\).
Thus some \(q^2\) divides the candidate. Use the reported depth d
as excluding \(q<2^d\). Archived PrimeNet records for 332,237,713
and 337,223,773 explicitly give the cutoffs \(2^{81}\) and \(2^{84}\)
at depths 81 and 84. Every selected depth is at least 76.
[Record cross-check](../../broad-screen/refresh-8m/audit.py) · [Trial-depth convention](../../../../prime-candidate-shortcut/20261215/pm1prob.c)

For a forecast **only**, suppose each potential prime divisor q
satisfies the random-lift bound
\[
   \Pr(q^2\mid M_p)\le\frac{\alpha}{q}\Pr(q\mid M_p)
\]
in the screened population model. The vertical bar denotes divisibility.
This is a heuristic about the extra congruence needed for a repeated
factor. Each actual divisibility statement at fixed p and q is
deterministic. The number of distinct prime divisors is at most p/d.
Summing the bound over q and the chosen exponents therefore gives
\[
   \Pr(\text{any composite positive})\le
       \alpha\sum_p (p/d_p)2^{-d_p}
       <1.323\cdot10^{-10}\alpha .
\]
The union bound needs no independence of the lift events. Even
charging the whole search as lost on any composite positive gives
modeled success at least 0.500000124728 at \(\alpha=1\), or
0.500000005818 at \(\alpha=900\), with the original discovery odds.
A completed Lucas–Lehmer proof has no dependence on this heuristic.

## Reproduction

The sorted descending selection as little-endian unsigned 32-bit
exponents has SHA-256
~~~text
d1c3855102ee0641881d99ec36c6972f6af4c98a8290bc9663478664fac4b03e
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_budget.py
~~~

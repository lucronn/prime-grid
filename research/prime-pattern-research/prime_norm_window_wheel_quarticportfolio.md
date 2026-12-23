# A mixed search using two directly timed T4 plans

## Protocol and scope · December 20, 2026

The [archived Mersenne pool](mersenne_radix_five.md) has 727,173
candidates within the 9M transform limit. Their aggregate heuristic
discovery chance is 23.67%. The faster observed rate suggested using
these first and dropping the last 780,000 quartic slots. An exploratory
suffix bound estimated 50.75% joint odds and about 227,422 years
before further allowances. A separate six-release calculation placed
the joint score at 50.83% after charging the quartic execution debit
outside the product. Test this fixed mix against the [single-comparison
quartic schedule](prime_norm_window_wheel_quarticsingle.md#equal-odds-projection).
The [all-Mersenne projection](mersenne_radix_five.md) can be faster
under extrapolated rates. The comparison here asks what is achievable
using two plans timed inside their respective range.

Keep the original quartic sixth quota and the first five releases.
Retain the full schedule's CPU delay and all its ancillary charges.
Deduct only the omitted primary work. Require all three nominal scores
after charging execution risk separately to reach the original floors.
Use 23.66% as the conditional Mersenne success credit on quartic misses.
Show the required conditional credit, the effect of a 1% relative
rate reduction on both families, and the consequence of knowing
only the two marginal probabilities. Recheck the prefix with
the existing failure-product and shortage code. Use the older
coarse suffix bound as an independent check.

In separate scenarios apply each observed 9M price to every Mersenne step,
no credit for partially completed work. Use serial native power-10
proof and independent CPU replay on every test with a worst-width
span and the higher 196.405 s GCD scenario. Report the additional
budget available before losing a 10% reduction, including the
break-even step price. Also stress with 1% extra Mersenne main work,
one hour for setup and transfer on every Mersenne candidate,
100 serial years for a positive result including deterministic
proof and independent confirmation, and a separate .0020021
Mersenne failure allowance. These are explicit sensitivity budgets.
The archive is historical, no part of the pool is reserved, and
public screening is credited for free.

## Probability calculation

The [replay](prime_norm_window_wheel_quarticportfolio.py) rebuilt the
December 20 inventory using the [schedule reader](mersenne_transform_schedule.py).
The 2,329,787 exponents matched the stored digest. The 727,173 entries
at or below 369,177,120 have 255,120,574,039,043 steps from scratch
and modeled chance .236740879030. The original quartic plan's 2,182,725
opportunities fall to 1,402,725. Use 436,175 of the sixth release's
582,773 slots. This removes 259,403,512,991,904 primary squares and
leaves 466,210,907,598,543. The combined count is **2,129,898**.

Let \(Q\) be the truncated quartic score after debit
\(D=.002002+2^{78}\exp(-80)\). Assume the Mersenne pool can deliver
a hit with probability at least \(c=.2366\) conditional on quartic
misses before execution losses. With Mersenne debit \(d\), charge
both losses outside the product. The joint score is
\[
 1-(1-c)(1-Q-D)-D-d.
\]
This conditions on a possible outcome of the two fixed lists and
also applies if Mersenne runs first. The marginal probabilities
alone support only a .356524 lower bound. The conditional credit
needed to recover every original score floor is .223803015 nominal
and .226924106 under stress.

| Calculation | Exponential | Rational TF17 | Rational TF18 |
|---|---:|---:|---:|
| Original floors | .500087572 | .500077664 | .500078354 |
| Six-release prefix | .356523687 | .356523722 | .356524160 |
| Joint nominal | .508296509 | .508296536 | .508296870 |
| Joint stress | .506294409 | .506294436 | .506294770 |
| Stress and 99% of both rates | .502591319 | .502591345 | .502591677 |

The last row uses 99% of each quartic slot rate and 99% of
the aggregate Mersenne credit. The independent review checked
the two rational calculations separately. In the coarse check,
each omitted slot had modeled probability at most
\(p=61(1.781072425)/332192809\). Keep the old stream permutation
and all retained quotas. In the expansion of the failure bound
each nonnegative term multiplies a product of failure factors.
Deleting the suffix drops some terms and raises any remaining
product by at most \((1-p)^{-780000}=1.2905947694\). Capping a
shortage penalty against a smaller stream hazard can only reduce
that penalty. Reordering optimally cannot worsen the bound.
Applying the multiplier before the debit gives a quartic score
of at least .355384821, hence joint stress .505424999. This
inequality compares the model's upper bounds on failure.

## Price and adverse checks

Take one T4 and one M4 CPU thread, with 31,557,600 seconds per year.
Start at 259,378.68278 elapsed years. Charge every quartic delay,
ancillary cost and reservation to the retained prefix, preserving
the start times of its tests. Subtract just 92,629.65533 primary
years. Add serial Mersenne work to the resulting 166,749.02745 years.
Use both 4,096-step timing means, then apply the slowest observed
2,048-step segment throughout as an additional adverse check.

For each Mersenne test use a 360,525-square upper span, at most
10 odd terms, and 96 × 1,033 combination equivalents. This charges
459,703 native proof steps and 1,024 s of point I/O above the
primary. Use .7898870832577813 s per independent square and
196.405 s per GCD, from the [proof sensitivity study](mersenne_crossover_t4.md).
The independent verifier adds 293,032.424 s per slot or 6,752.26
serial CPU years. This assumes the [power-10 proof workflow](mersenne_proof_power.md)
works throughout. The 100-year stress reserve is for a winning
Lucas–Lehmer proof, audit and separate confirmation. Its adequacy
has yet to be measured.

| 9M input cost, ms | Nominal years | Stress years | Stress saving | Stress speedup |
|---|---:|---:|---:|---:|
| 6.689922395 | 227,678.98 | 228,402.77 | 11.9424% | 1.13562× |
| 7.261895029 | 232,309.03 | 233,079.05 | 10.1395% | 1.11284× |
| 7.317886384 | 232,762.27 | 233,536.82 | 9.9630% | 1.11065× |

The nominal 10% boundary is 7.401710284 ms and the stress boundary
is 7.306143272 ms. The slower mean leaves 361.76 years of margin
under stress. The slowest segment exceeds the boundary by 96.01
years. The independent calculation reproduced both means and
identified that adverse segment. This is a conditional reduction
relative to the quartic plan. Earlier all-Mersenne models projected
192,230 years with CPU overlap and 211,748 with serial verification
using extrapolated wider transform timings, a 365-day year and
different proof allowances. They remain faster under those assumptions.
The next comparison needs matched broader transform rates and
verification budgets.

Two local replays took 4.60 and 4.57 CPU seconds, 4.68 and 4.62
wall seconds, peak RSS 247,676,928 bytes. No new GPU work was
needed for the portfolio calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticportfolio.py
~~~

# How much calendar time can scheduling alone save?

## Protocol · December 20, 2026

The [staggered calendar](prime_norm_window_wheel_quarticfifo.md)
tested a small family of 20-release plans. Bound the
entire remaining opportunity from scheduling, including
variable depths, overlapping scans, arbitrary contiguous
lengths, fractional depths, after-sieve selection and
perfect CPU/GPU overlap. Use the existing 9M prices
and .8 ns per phase. Include the 102 reference and
linear sensitivities. Limit the conclusion to the
specified price and probability model.

* Rebuild the TF17 histogram and confirm the 20-release
  reference price and score. For the floor grant free
  setup outside the deep-sieve price, free replay,
  zero failures and testing at the cheapest exponent.
  Use the homogeneous rate as an **upper** bound on
  every conditional next-test probability given the
  full information available to the scheduler. Permit
  any depth \(k\ge17\) and credit every eligible
  TF17 survivor as a possible slot. Include free TF17
  options. Derive a sharp continuous two-resource
  relaxation and its integer-depth version. Check
  mixtures of two different depths against enumeration.
* Tighten by bin-specific exponent costs and supply.
  Separately consider disjoint intervals assigned
  before any deeper sieve outcomes, granting expected
  deep survivors up to the nominal \(17/k\) per TF17
  position. Justify passage from expected loads
  to discovery probability. Prove which model allows
  endogenous selection and which needs preassignment.
  Include the additive score debit as a separate
  comparison and show what happens without it.
* Give the most optimistic one-year odds bound in
  this model. A residual opportunity below 10% versus
  137,362.43 years in the adaptive model retires
  release tuning as a leading route to the stated
  one-year objective. This is a sensitivity to fixed
  throughput and homogeneous odds. A new candidate
  family, arithmetic, sieve or ranking signal can
  change the inputs.
* Independently check the support line and the effect
  of a free shallow option. Check supply charging
  for all pairs of bin endpoints, the clipped
  boundary argument, the expectation inequality
  on small enumerated survivor laws, and a failure
  of applying a preassignment bound after selection.
  Use one low-priority M4 thread, target four CPU
  seconds. No target powers, GPU or cloud.

### Independent check after the primary run

The primary supply bound gave 126,072.79 and
131,404.02 years in the two models. Rebuild the
TF17 histogram through the independent period
driver with an empty extra band. Replace the
per-bin tangent search by a common exponential
minorant and the reciprocal by a global supporting
line. Use rounded-down square speed in seconds,
rounded-up prime probability and explicit resource
prices. Also replace the published prime-count
budget by the weaker \(x/\log x\) lower bound
when paying per actual prime. Check whether
charging every slot as a full-exponent trial
and allowing arbitrary depth choices still leaves
less than 10% potential in the adaptive model.

## Result

Within the stated homogeneous model, **any adaptive
schedule needs at least 126,072 years** for .50
on one M4 thread and one T4 at the 9M prices.
This grants perfect overlap, costless independent
verification, no failures and an optimistic
conditional probability bound at every decision.
It leaves at most 8.22% to gain on 137,362.43
years from scheduling. A disjoint preassigned
policy with nominal survival has a stronger
131,404-year bound, leaving at most 4.34%.
Both figures are lower bounds in a model.
Neither establishes attainable odds or a physical
limit on other prime searches.

### Scope of the comparison

The [prior schedule](prime_norm_window_wheel_quarticfifo.md)
used a conditional **lower** prime-rate assumption
to score a particular queue. Here take
\(p_i\le k_i e^\gamma/(4a_i+1)\) as a conditional
**upper** bound for the next chosen test given all
information used to choose it, including sieve
history and preceding misses. These are distinct
hypotheses. Equal homogeneous rates meet both
when the conditioning is consistent. A genuine
ranking signal could violate this ceiling. Do
not infer the upper bound from the earlier lower
one. Pricing the full Euler path for every charged
test also leaves cheaper early rejection outside
this comparison.

Let \(h_i=-\log(1-p_i^{\rm cap})\). Even with
adaptive choices, if the sum of these hazards
is at most \(H\) on every path, discovery probability
is at most \(1-e^{-H}\). Indeed the indicator of
no success through step \(j\), times the exponential
of cumulative hazard, has conditional expected
next value at least its present value. Pad with
zero hazards after stopping. Its final expectation
is at least one and at most \(e^H\) times the miss
probability. The attempt count is bounded by the
calendar. This argument from the prime-researcher
agent avoids assuming independence of choices.

For the preassignment comparison, freeze the
intervals and depths before deep sieve outcomes,
and condition first on the sieve plus any policy
randomness. Bound hazards along the hypothetical
all-miss path for those outcomes. Require the
rate cap conditional on those details. Then
\(\Pr(\mathrm{miss})\ge E e^{-H}\ge e^{-E H}\)
by Jensen, so a bound on expected hazard suffices.

### An interval charge with overlapping scans

Let \(N_i\) be the TF17 count in bin \(i\) of
width 4,096. Give each of its labels weight
\(w_i=4096/N_i\) for \(N_i>0\). A contiguous
length \(L\) meets labels of total weight at most
\(L+8192\). Only the two ends can cost more
than their intersection lengths. Thus the
modeled setup of 10,000 ns per prime per interval
covers both ends at .8 ns per position. This
uses actual aggregate bin counts across all
multipliers, allowing every label in a touched
piece to be useful. The [main check](prime_norm_window_wheel_quarticfloor.py)
covered 131,328 bin pairs. The largest TF17 bin
held 25,838 positions.

Write \(F(k)=2^k/(k\log2-1.1)\) and \(k_0=17\).
Under the existing continuous prime-count budget
a label screened through \(2^k\) can be charged
at least
\[
 c_i(k)=.8\cdot10^{-9}w_i(F(k)-F(k_0))
\]
CPU seconds. The old list is free. For any
overlapping scans assign each label to just one
covering interval per depth layer. Sum the interval
inequality against the charged increments of \(F\).
Duplicate scans only add slack. This covers reuse
when each additional band pays its setup and
phase work on its contiguous intervals. A new
scan sharing one setup across arbitrary disjoint
pieces would require its own accounting. The
published budget rounds the prime count up and
also charges 5 ns per integer. We drop these
extras. A depth of 80 already exceeds the entire
reference calendar even on prime setup alone.
It suffices to consider \(k_0\le k\le80\).

The budget uses an upper estimate for prime count
as an explicit price. The separate actual-prime
sensitivity instead uses the [Rosser–Schoenfeld
lower bound](https://doi.org/10.1215/ijm/1255631807)
\(\pi(x)>x/\log x\) at \(x\ge17\) and subtracts
\(2^{16}\) for all possible earlier primes.
A negative lower charge near the free start is
harmless. This variant charges .8 ns and the same
setup on each actual prime in each interval.

For the preassigned comparison assume expected
survivors in each assigned bin portion at most
the original count times \(k_0/k\). Use disjoint
assignments, one depth per raw label. Thus in
expectation each tested survivor can be charged
\(c_i^*(k)=(k/k_0)c_i(k)\) and consumes \(k/k_0\)
units of raw supply in its bin. The charge follows
by multiplying the exposure bound by \(k/k_0\)
before summation. There is no requirement of
independent survival. The 642 small checks include
complementary masks with perfectly dependent
occupancies. A free look at two positions where
exactly one uniformly survives selects one with
certainty, versus .5 for a single preassigned
position. This invalidates extending the nominal
supply charge to arbitrary post-selection.

### A balanced continuous relaxation

Grant every label the cheapest exponent
\(a_0=83048202\), the weight of the fullest bin,
and free replay. At price \(s\) seconds per square
let \(G=s(4a_0-1)\),
\(h(k)=-\log(1-\alpha k)\) and
\(\alpha=e^\gamma/(4a_0+1)\).
Let \(C\) be either CPU charge at that weight.
The sharp continuous fluid bound without a supply
cap occurs at \(C(k_*)=G\).

To see this, put \(z=k\log2-1.1\).
Then \(F'/F=\log2(1-1/z)>.62\) is increasing,
so \(F''/F'>.62\). For the preassigned charge,
\(C''/C'=(2F'+kF'')/(F-F(k_0)+kF')>.62\)
as well. In contrast \(h''/h'=\alpha/(1-\alpha k)
<6\cdot10^{-9}\). Hence \(h\) as a function of
\(C\) is concave. Its tangent at \(k_*\) gives
\[
 h(k)\le\lambda C(k)+\beta G,\quad
 \lambda=h'(k_*)/C'(k_*),\quad
 \beta=h(k_*)/G-\lambda>0.
\]
Positivity follows from \(h/h'\ge k(1-\alpha k)\)
and \(C'/C>.62\). Sum against the two budgets,
each at most \(T\), obtaining \(H\le T h(k_*)/G\).
Constant depth achieves equality in this relaxation.
For integer depths the secant through the adjacent
integers majorizes all the discrete choices and
their balanced mixture attains the discrete bound.
Enumerating every single and paired depth from
17 to 80 gave the same rates. The free option
at 17 was included.

| Square model | Balanced depth | Relaxed years at .50 | Integer-depth years |
|---|---:|---:|---:|
| 9M, adaptive | 58.97550 | 125,514.60 | 125,533.61 |
| 9M, preassigned | 57.17967 | 129,456.63 | 129,563.16 |
| 102 normalized, adaptive | 58.50518 | 92,079.54 | 92,211.62 |
| Linear, adaptive | 59.17277 | 142,934.75 | 143,042.42 |

For 9M the cheapest primary already costs 20.9133
days. The adaptive integer relaxation puts 96.657%
of tests at depth 59 and the rest at 58. Even
granting fractional tests and free verification,
the one-year probability is at most **.000553%**
in this model. The 102 and linear rows vary an
unmeasured square price.

### Using the actual supply and exponent bins

In each bin grant the smallest exponent \(a_i\)
and \(G_i=s(4a_i-1)\). For \(\alpha_i=e^\gamma/(4a_i+1)\)
put \(b_i=\alpha_i/(1-80\alpha_i)\), so
\(h_i(k)\le b_i k\). For arbitrary positive
resource prices \(\lambda,\beta\) choose
\(\sigma_i\ge0\) so that all depths satisfy
\[
 b_i k\le\lambda C_i(k)+\beta G_i+m(k)\sigma_i,
\]
where \(m=1,\ C_i=c_i\) for adaptive and
\(m=k/k_0,\ C_i=c_i^*\) for preassigned.
The interval and supply bounds give
\[
 T\ge\frac{H_{\rm required}-\sum_iN_i\sigma_i}
               {\lambda+\beta}.
\]
Use \(H_{\rm required}=\log2\) for the no-loss
comparison. For the earlier additive score only,
replace this by \(-\log(.5-\mathrm{debits})\).
The latter is a score target, not a mandatory
physical loss.

Choose prices at a candidate marginal bin near
the relaxed supply crossing. In each bin take
a tangent minorant of the convex CPU charge near
the largest excess. After substitution the excess
divided by \(m(k)\) is affine in \(k\) or in
\(1/k\). The two endpoint checks therefore cover
every real depth regardless of numerical optimizer
accuracy. The main run evaluated these at 44-digit
decimal precision. The initial price estimate and
tangent search use floats. Rounding conclusions
down to whole years leaves room for numerical error.

| Assumptions | No-loss years | With score debit |
|---|---:|---:|
| Adaptive releases | 126,072.79 | 126,805.54 |
| Disjoint preassignment | 131,404.02 | 132,175.79 |

Giving all TF17 labels free information through
18.5 changed the adaptive result by less than
.00001 years. The earlier 20-release plan was
reproduced at 137,362.43235 years and .50000007825,
including its independent 102 replay and reserve.

### Independent check and cost

The [second implementation](prime_norm_window_wheel_quarticfloor_check.py)
rebuilt the histogram with the other C driver.
Use \(F(k)\ge F(t)\exp(r(k-t))\) from convexity
of \(\log F\), \(r=F'(t)/F(t)\), with a single
\(t=59\) or 57.18 for every bin. Upper bound the
hazard by the secant from zero to 80. For
preassignment also use \(-1/k\le k/t^2-2/t\)
after dividing by \(m\). The remaining maximum
of \(Ak-B\exp(r(k-t))\) over the real line is
\(A(t+(\log(A/(Br))-1)/r)\). This gives 126,072.82
and 131,404.03 years with the nominal charge.
With the weaker actual-prime lower bound the
figures are 125,982.79 and 131,316.69 years.
Even the first leaves less than 8.29% to save.
Retire schedule tuning as the leading route.
A larger gain needs changed throughput, screening
cost or conditional odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticprice.c -o /tmp/prime_norm_window_wheel_quarticprice
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticorbit.c -o /tmp/prime_norm_window_wheel_quarticorbit
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticfloor.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticfloor_check.py
~~~

Reused both earlier builds. The primary census and
bound used 4.36 CPU seconds, above the four-second
target. The second certificate used .86 more.
Total 5.22 CPU and 5.35 wall seconds on one
low-priority M4 thread, peak RSS 61,718,528 bytes.
No GPU, cloud, target powers or new prime claims.

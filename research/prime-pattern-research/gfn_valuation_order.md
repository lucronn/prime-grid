# Ordering the doubled grid by the cost of an initial power

## Protocol · 2026-12-21

The [doubled order certificate](gfn_doubled_order.md) charges the
largest possible sum of valuations among 6,413,294 shallow survivors.
A preliminary calculation with that census suggested 287 and 268
T4-years of headroom at nominal and stressed supply. Test this
allocation change independently of the proposed [suffix stream](gfn_suffix_stream.md).
Keep the T4 rates, proof, retry, terminal and independent verification
prices. Charge another hour for ordering. Keep the [79-bit screen](gfn_doubled_screen.md)
and all five screening sensitivities. Use no accelerator.

* Fix the order before deep screening. After that screen take the
  cheapest surviving prefix within the initial job budget and at most
  n jobs. Break ties by increasing D. First use only the valuation
  \(a=v_2(D)\), then charge both a and the actual bit length using
  16-second bins rounded up. Keep the older maximum check lengths
  and give no credit for the division by the side-test product W.
  Verify both physical endpoints in each occupied bin per valuation.
* For each cost increment use the expected minimum supply of cheaper
  jobs rounded down and capped at n. Charge the sum of individual
  expected positive-part bounds. Use the prior full-list law and test
  the assumptions needed on prefixes. Preserve a deterministic
  fallback using the most expensive n jobs. Give counterexamples for
  unsupported extensions and compare to exhaustive tiny allocations.
* Reproduce the previous projected prices. Recompute adjacent quotas,
  retry caps and pressure under both incident laws. Require at least
  200 modeled T4-years saved in both supply cases at the new allocation.
  Report separate exposure to the archived phase gap. Retain all
  sampling, lookup, witness and execution debits.
* As an independent shallow check, sample 4,096 from the cheaper
  half by joint price, excluding the earlier doubled-order pilot.
  Use Python Random(20261221479) without replacement in increasing
  D frame order. Require simultaneous one-sided 95% lower bounds
  above .90 times 32/b at b = 36 and 40, assigning no survivors to
  excluded inputs. This can challenge the modeled mean in one
  subset. It cannot establish deep supply or conditional prime rates.

## Results

The [driver](gfn_valuation_order.py) reproduced the original non-screen
bills of 107,963.944835 and 109,068.137837 T4-years. The independent
upper screen with the mask-density allowance costs 2,727.500696 years.
All comparisons charge both execution debits, lookup and sampling risk,
the inconclusive-witness debit, and the original proof and replay costs.

| Initial job pricing at 79 bits | Nominal T4-years | Stressed T4-years |
| --- | ---: | ---: |
| Maximum length plus worst valuation sum | 110,691.45 | 111,795.64 |
| Worst n joint prices, previous order | 110,560.85 | 111,663.43 |
| Valuation priority, maximum lengths | 110,404.28 | 111,527.67 |
| **Joint price priority** | **110,242.02** | **111,366.78** |

Joint pricing saves **449.42 T4-years**, .40601% or 1.00408×
nominally, and 428.86 years, .38361% or 1.00385× under stress.
The worst-list line saves 130.60 and 132.21 years at the original
quotas and order, using only the published inventory and rate model
for this change. The additional 318.83 and 296.65 years on the last
line rely on the prefix supply and conditional discovery assumptions
below. The [aggregate-budget approach](gfn_cost_order.md) uses the
total count to bound how many expensive jobs can be avoided and
does not need price-prefix moments.

### Price construction

Write \(L=2^{23}\), \(a=v_2(D)\), \(m(D)=\lfloor L\log_2D\rfloor\).
The unshortened per-job exposure is \(m(D)-aL\) mixed steps and
\(8L-1+aL\) plain steps. The full exponent has leading bit one,
which initializes the state. The odd divisor W used by the
[certificate](gfn_doubled_order.md) preserves the trailing-zero
count and can only reduce the mixed steps. Retain the original
upper charges on all 318 intervals, including the terminal stages.
For the archived mixed and plain seconds per step \(r,s\), use

\[
  p=L(s-r)=1{,}507.730627\ {\rm s},\qquad
  P=2{,}018{,}587.701741\ {\rm s}.
\]

P is the initial charge at \(m_{\max}=266{,}083{,}974\), \(a=0\).
It includes setup, the absolute premium, two direct checks and three
copies of the terminal calculation. The valuation-only schedule uses
\(P+pa\). For joint pricing put \(l=265{,}083{,}942\), the lower
endpoint value of m. Charge

\[
 F=P-(m_{\max}-l)r,\qquad
 b(D)=\left\lceil\frac{(m(D)-l)r+pa}{16}\right\rceil,\qquad
 F+16b(D).
\]

The base F is 2,012,699.691418 seconds. The displayed prices are
rounded for reading. The calculation uses 55-digit arithmetic.
Rounding a job up by less than 16 seconds adds at most .851 years
across either quota for a given selected list.

The inventory matches the published live SHA-256. Within each fixed
valuation the price is nondecreasing in D. Compute proposed bins
with binary64 logarithms, reject any decrease, then recompute the
first and last price of each equal-bin run using 128-bit MPFR
logarithms rounded both up and down. Both floors must agree and
both endpoint prices must fall in the proposed bin. By monotonicity
this certifies the entire run. There were 7,071 occupied
valuation/bin pairs, and the maximum bin was 2,948. The SHA-256 of
all bins in ascending D order as little-endian uint16 is

~~~text
0ef49751b589228b92b2b14f7e0dc89e3cbf5da6251fcee6d2f99dc25da283cf
~~~

## A hard initial budget

For either schedule let the job price be \(F+u b\). The valuation
case uses \(F=P,u=p,b=a\). Sort the surviving jobs by increasing b
then increasing D. Let S be the total survivor count. At each integer
threshold \(1\le j\le\max b\) let \(C_j\) count shallow inputs
with \(b<j\), and \(S_j\) count their deep survivors. The k cheapest
survivors cost

\[
  Fk+u\sum_j (k-S_j)_+,\qquad k\le S.
\]

This follows by counting the k jobs that pay for the jth increment.
Replacing a selected expensive job by a cheaper available one cannot
decrease the number that fit. The maximum price of any n jobs is
\(Fn+u\sum_j\min(n,C-C_j)\), where \(C=6{,}413{,}294\).
Take the n largest bins to achieve all maxima simultaneously.
A separate array partition verified this price at each original
quota. This gives the worst-list line above even when deep survival
depends arbitrarily on cost.

For the lower hard budget fix \(t_j\) in \([0,n]\) before the screen.
Fund at most n jobs and initial work at most
\[
 B=Fn+uA,\qquad A=\sum_j(n-t_j).
\]
Let \(K=\min(n,S)\) and T be the number actually packed, stopping
before the first unaffordable job. The K cheapest exceed B by at
most \(u\sum_j(t_j-S_j)_+\). Removing one job saves at least F.
Thus
\[
 n-T\le(n-S)_++\left\lceil\frac{u}{F}\sum_j(t_j-S_j)_+\right\rceil.
\]
Charge one whole extra missing job for rounding. Retry capacity is
separate. Each initial job consumes its full nominal price even if
it finishes early, so the intended list is fixed by the deep screen
and cost order before any proof attempt.

### Assumptions behind the discount

Use \(\alpha=.90\cdot32/79,V=100\) nominally and
\(\alpha=.80\cdot32/79,V=200\) under stress. For the full list
and each fixed prefix of size c used in the sum, require
\(E X\ge m=\alpha c\) and \(\operatorname{Var} X\le V E X\)
for the survivor count X. The [doubled multiplicative model](gfn_doubled_order.md#supply)
gives a common survival probability and a variance coefficient below
39.32 for any fixed subset. Restriction cannot increase its bound
on the exceptional neighbors of any input. Translating the linear
forms by the known valuation preserves that bound. The model still
needs the survival probability floor. The aggregate empirical mean
and variance assumptions alone do not supply the prefix moments.

For \(m>0\), replacing X by \(mX/E X\) only increases the positive
shortfall and gives variance at most \(Vm\). Cauchy–Schwarz on its
absolute deviation from t bounds \(E(t-X)_+\) by
\[
 H(t,m)=\min\!\left(t,\frac{\sqrt{(m-t)^2+Vm}-(m-t)}{2}\right).
\]
Take \(t_j=\min(n,\lfloor\alpha C_j\rfloor)\), so an empty prefix
contributes zero. Without any independence between counts,
\[
 E(n-T)\le H(n,\alpha C)+1+\frac uF\sum_j H(t_j,\alpha C_j).
\]

Require a prime probability of at least
\(p_0=1.781072417990198\cdot79/333192839\) at each selected job,
multiplied by .99 under stress, conditional on the screen counts,
the selected list and order and the preceding misses. This is the
[prior hazard requirement](gfn_witness_budget.md#shortage-proof)
applied to the new order. Validity for the old order alone does
not establish it for cheaper jobs. Given that floor, the conditional
chance of a hit is at least \(1-(1-p_0)^T\). Its chord on \([0,n]\)
gives the lower bound \((1-(1-p_0)^n)(1-E(n-T)/n)\).
Subtract \(2(.0020021)+2\cdot10^{-8}+10^{-10}\). Keep the incident
assumptions conditional on job identities, true labels and history,
including the first true prime in this order. Keep 39 extra replay
pairs, 273 reserved clean retries and eight attempts per interval.

### Failed shortcuts and controls

* Among a million shallow inputs, choose one of two equally sized
  price classes with equal probability, then choose 400,000 deep
  survivors uniformly in that class. Every marginal is .4, and the
  aggregate survivor count is constant. The cheap count is equally
  likely zero or 400,000. The expected shortfall at 200,000 is
  100,000. Using the unsupported prefix variance coefficient 100
  would give an upper bound below 2,300.
* Let the surviving pairs AB, AC and BC be equally likely with
  ascending prices A, B, C. Give the two listed jobs success
  probabilities in tenths of (1,2), (1,1) and (0,1), respectively.
  Every job has probability .1 conditional on its own survival.
  Testing the cheapest gives only 1/15.
* All 8,896 tiny allocations on prices 3,3,4,4,5,5 matched exhaustive
  subset optima and the rounded bound. Expensive-first order lost
  capacity in 664 cases. Dropping the ceiling failed in 419. A
  single job costing 4 against budget 3 loses one slot even though
  the price excess divided by the minimum job charge is only 1/3.

## Conditional 50% prices

The driver checks adjacent integer scores against .500087571661.
The extra shortfall below includes rounding, separate from the
aggregate shortage. Both incident scenarios fit the .0005 allowance
for first-prime loss, quarantine and overflow. The independent
[retry budget calculation](gfn_clipped_pool.md#hard-cap-derivation)
uses the other .0005.

| Schedule | n | A | Extra shortfall | Score one fewer | Score at n | Retry cap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Valuation | 1,660,998 | 1,500,088 | 14.574 | .5000875512015 | .5000877605728 | 3,304,589 |
| Valuation, stress | 1,678,037 | 1,938,195 | 23.262 | .5000873786126 | .5000875857078 | 3,338,449 |
| Joint | 1,661,000 | 432,329,199 | 16.410 | .5000874126933 | .5000876220608 | 3,304,593 |
| Joint, stress | 1,678,048 | 481,418,301 | 30.319 | .5000875366594 | .5000877437549 | 3,338,471 |

Joint initial budgets are 3,350,011,454,630 and 3,385,109,384,602
seconds rounded up. Joint first-prime, quarantine and overload sums
are below .000212371 and .000256446. The combined costs include an
additional hour for selection and ordering.

| Shared screening assumption | Screen years | Joint T4-years | Stressed joint T4-years |
| --- | ---: | ---: | ---: |
| Prior half price | 2,701.19 | 110,215.72 | 111,340.47 |
| Block estimate | 2,634.20 | 110,148.73 | 111,273.48 |
| Independent upper | 2,718.11 | 110,232.63 | 111,357.38 |
| Upper with density | 2,727.50 | **110,242.02** | **111,366.78** |
| Every kept position joins, upper density | 4,550.53 | 112,065.05 | 113,189.81 |

The valuation surcharge in the original budget is 360.26 or 362.70
years. The [phase trials](gfn_suffix_stream.md) confound plain versus
mixed timing with device order. Pricing both phases at the same mixed
rate for both schedules and rebuilding the bins and quotas leaves a
length-only saving of 194.48 or 182.68 years. This sensitivity falls
below the 200-year gate. At the original rates an extra .433% or
.409% on the revised primary work alone would erase the corresponding
gain. There is no device timing credit from this allocation model.

## Price sensitivity to candidate quality

Keep each comparison budget fixed. Recompute the prefix charges,
shortfall bound, retry cap and incident pressure at every trial count.
Binary search for the largest affordable n. The hard charge increases
with n because each increase pays F and each \(n-t_j\) is nondecreasing.
For total missing-slot bound U and required score including all risk
debits A, solve for the minimum conditional prime rate at that count

\[
 p_{\min}=1-\left(1-\frac{A}{1-U/n}\right)^{1/n}.
\]

The percentages are reductions relative to the corresponding assumed
per-job rate. Each line holds the comparison bill fixed and changes
only the rate for the new selection. The aggregate method also chooses
cheap jobs, so a shared rate change would require repricing both plans.
Use the published aggregate budgets minus an additional .01 T4-year
to cover display rounding.

| Budget | Nominal jobs | Relative drop | Stress jobs | Relative drop |
| --- | ---: | ---: | ---: | ---: |
| Original maximum-length bill | 1,667,941 | .416106% | 1,684,668 | .392704% |
| Original order, actual lengths | 1,665,924 | .295551% | 1,682,627 | .271976% |
| Aggregate guarantee | 1,664,028 | .181961% | 1,681,275 | .191841% |

Under the original order with actual length pricing, the nominal bill
allows a minimum rate of \(4.21044065\times10^{-7}\) per selected
job. The shallow pilot observes screening survival. It cannot resolve
a .296% change in the conditional probability of primality.

An independent implementation used repeated, outward-rounded integer
squaring with 128-bit mantissas at both adjacent D values for 9,990
price cutoffs. Threshold search reproduced the 6,413,294 individual
16-second bins and their SHA-256. A rationalized shortfall formula and
a separate log1p/expm1 bisection reproduced both billed prices within
two hundred-millionths of a T4-year, all six maximum job counts,
their next unaffordable counts and all rate margins within .000000006
percentage points. The extended primary replay used 3.64 CPU / 3.84
wall seconds at 387,678,208 bytes peak. The extended independent
replay took 1.56 CPU / 1.61 wall seconds at 467,288,064 bytes peak.

## Fresh shallow pilot and reproduction

The cheaper half had 3,206,647 inputs. Removing the earlier sampled
inputs left 3,204,561. A one-sided Hoeffding radius
\(\sqrt{\log(40)/(2\cdot4096)}\) per depth and a union bound give
simultaneous 95% lower limits after multiplying by the retained-frame
fraction. Through the 4,858 additional primes, 3,656 and 3,258 test
inputs survived at 36 and 40 bits. The lower limits .87079 and
.77369 exceed .80 and .72. The 40-bit point estimate .79541 was
below the local product .81024. This single shallow subset leaves
the deep prefix assumptions and hazard open. The sampled D values
and first-strike indices, little-endian uint64 and uint32, have
SHA-256 digests

~~~text
d694a7b44261827be1440b9db98deb6a1ff8ae4c909b55c09ea8f0997ac6bc4c
3957358d1120c22783e0c7709a7cc56074bb9b0c1acd86622985d4fdf59a2817
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_valuation_order.py
~~~

The final replay used 3.15 CPU seconds, 3.23 wall seconds and
387,891,200 bytes peak RSS on one low-priority M4 thread. The
preliminary census used 2.72 CPU and 2.85 wall seconds. The first
combined replay used 4.69 CPU and 4.77 wall seconds, peaking at
687,243,264 bytes before switching to in-place sorting.

# Cost ordering with unrestricted dependence within price prefixes

## Protocol · December 21, 2026

The [aggregate calculation](gfn_cost_order.md) permits arbitrary
survivor identities. The [price-prefix plan](gfn_valuation_order.md)
also assumes variance bounds on every cheaper subset. Test an
intermediate hypothesis using only the expected count at each
price cut and the aggregate variance, including perfect correlation
inside price classes. Keep the conditional discovery and incident
laws on the selected list. No additional candidate data or device
timings enter this test.

* Use the same 6,413,294 inputs, 32-to-79-bit sieve, ordered
  16-second price bins and full proof and recovery costs. Rebuild
  both comparison budgets on these bins. Use the nominal and
  stressed mean fractions .90 and .80 times 32/79 with total
  variance at most 100 or 200 times the respective actual mean.
* At quota n fund the n cheapest shallow entries. Bound the
  positive increment over this budget with the prime-researcher
  agent's decreasing weights (t minus price increment, clipped
  below at zero). Choose t by equating the charges at full
  population and floor of mean supply. Charge the residual via
  one-sided moment bounds on increases in the price slope.
  Bound the discovery loss separately for count shortage and
  price loss, including the ceiling in missing jobs.
* Test every subset and every quota through each reference
  supply on small lists with ties, flat prices and jumps.
  Check the pointwise inequality, both loss chords and greedy
  packing. Count failures from omitting the residual or rounding.
  Verify adjacent discovery scores and incident risks. Require
  at least 40 projected T4-years of savings over matched aggregate
  pricing in both cases. Measure remaining exposure to dependence
  against the prefix-moment bill. Retain all negative results.

An additional pre-run control uses a fixed count equal to the
ceiling of the supply floor and a mixture of contiguous windows
starting at the left and packed from the right. Check the
prefix-mean inequalities at every possible slope change, then
compute exact affordable counts and success probabilities for
the mixture. This tests how much of the loss can occur even
with zero aggregate variance.

## A deterministic bound on the price paid

There are C shallow jobs with ordered integer increments
\(b_1\le\cdots\le b_C\) and charges \(F+u b_i\) in seconds,
where \(u=16\) and \(F>0\). Write \(P(j)=\sum_{i\le j} b_i\)
and \(W(j)=P(j+n)-P(j)\). Fund at most n jobs with
\(B=nF+uW(0)\). Choose the cheapest survivors first until the
next job would exceed B. Write R for the survivor set, S for
its size, f for the sum of the cheapest \(\min(n,S)\) surviving
increments, and \(A=(f-W(0))_+\).

For each prefix ending at a price change, assume an expected
surviving count at least \(\alpha\) times its size. For the
full population assume \(\mu=E S\ge m=\alpha C\) and
\(\operatorname{Var}S\le V\mu\). Set \(s_0=\lfloor m\rfloor\),
\(k=C-s_0\), and take \(n\le s_0<C\). Define
\[
 \lambda_i=(t-b_i)_+,\quad \Lambda(j)=\sum_{i=1}^j\lambda_i,
 \qquad \Lambda(k)=W(k)-W(0).
\]
The [driver](gfn_marginal_order.py) solves this piecewise linear
equation exactly on the price runs. The expected weight of
missing jobs is at most \((1-\alpha)\Lambda(C)\) by summation
by parts, because the nonnegative weights decrease only at
price changes. This step needs no marginal bound within a tie.

Suppose first that \(S\ge n\) and the nth survivor occurs at
rank \(n+j\). Then \(0\le j\le C-S\). Comparing the first n
surviving jobs with the full initial segment through rank \(n+j\)
gives
\[
 A-\sum_{i\notin R}\lambda_i
 \le P(n+j)-P(n)-
    \sum_{\substack{i\notin R\\i\le n+j}}\max(t,b_i)
 \le W(j)-W(0)-\Lambda(j).
\]
There are exactly j terms in the subtracted sum and the cheapest
possible j are the first j. The right side starts at zero and
returns to zero at k. Its successive increments are
\(b_{n+j}-\max(t,b_j)\), nonpositive until \(b_{n+j}\ge t\)
and nonnegative thereafter. Its maximum through k is zero.
Past k, each further increment for \(j=k+\ell\) is at most
\[
 d_\ell=(b_{n+k+\ell}-\max(t,b_{k+1}))_+,
 \qquad 1\le\ell\le s_0-n.
\]
These upper bounds are nondecreasing. Put \(d_0=0\). For
\(S<n\), adding any absent jobs to reach n can only increase
f and reduce the missing weight. Thus the following also covers
short supplies, since the right side increases as S decreases.
\[
 A\le\sum_{i\notin R}\lambda_i+
 \sum_{\ell=1}^{s_0-n}(d_\ell-d_{\ell-1})
                   (s_0-\ell+1-S)_+.
\]
Only changes of slope need to be charged. For any nonnegative h
replace each expected positive part by
\[
 H(h)=\min\{h,(\sqrt{(m-h)^2+Vm}-(m-h))/2\}.
\]
Indeed \((m/\mu)S\le S\) has mean m and variance at most Vm.
Apply Cauchy–Schwarz to its absolute deviation from h.
This gives an upper bound U on \(E A\) even for perfectly
correlated survivors within any price class.

## Two ways to lose tests

Let T be the number packed. Write \(Z=\lceil uA/F\rceil\)
and \(M=\lceil u[W(C-n)-W(0)]/F\rceil\). Even for \(S<n\),
the total before dropping jobs is at most
\(B-F(n-S)_++uA\). Each dropped job saves at least F. Thus
\[
 n-T\le\max((n-S)_+,Z),\qquad Z\le M,\qquad E Z\le1+uU/F.
\]
For a conditional prime floor p on each intended job after
prior misses, write \(g(n)=1-(1-p)^n\). The lost probability
\(g(n)-g(n-z)\) increases convexly with z. Bound it by chords
on \([0,n]\) for count losses and \([0,M]\) for price losses,
then sum the nonnegative bounds. Both production menus have
\(0<M<n\). The resulting score before debits is at least
\[
 g(n)(1-H(n)/n)
 -\frac{g(n)-g(n-M)}{M}\left(1+\frac{uU}{F}\right).
\]
No independence between price loss, count shortage or prefix
counts is required. The conditional discovery assumption still
has to apply to the chosen list and the prior misses.

## Results

On the [same 16-second bins](gfn_valuation_order.md#price-construction)
the full moment calculation reproduces the earlier prefix bills.
Recomputing the [aggregate budget](gfn_cost_order.md) on these bins
saves about .20 T4-years relative to the earlier 23.558-second
rounding. All entries below include the same 2,727.50069602-year
screen, one hour of ordering, proof, capped retries and independent
replay including 39 extra recovery pairs. Apply both .0020021
execution debits, two \(10^{-8}\) lookup and sampling allowances
and the \(10^{-10}\) witness debit. No new sampling assumption
enters the price calculation.

| Supply assumption | Nominal T4-years | Stress T4-years |
| --- | ---: | ---: |
| Total mean and variance | 110,437.91 | 111,575.65 |
| Plus expected counts at price cuts | **110,333.10** | **111,472.64** |
| Plus variance bounds at price cuts | 110,242.02 | 111,366.78 |

The intermediate model saves 104.81 T4-years (.094905%,
1.000950×) nominally and 103.01 years (.092321%, 1.000924×)
under stress. The gaps to the full prefix plan are 91.08
and 105.87 years. The [fixed-sign case](gfn_sign_prefix.md)
changes the assumed population law and has its own sampling risk.

| Quantity | Nominal | Stress |
| --- | ---: | ---: |
| Quota | 1,663,976 | 1,681,608 |
| Price pivot t | 385.407419 | 403.960327 |
| Missing-weight bound in units | 374,905,630.21 | 448,903,638.46 |
| Additional slope bound in units | 2,000,490.41 | 3,736,492.44 |
| Mean count loss bound | 86.706 | 261.818 |
| Mean price loss bound | 2,997.224 | 3,599.273 |
| Maximum price loss M | 6,617 | 6,651 |
| Initial budget in seconds rounded up | 3,352,816,432,160 | 3,388,367,446,959 |
| Retry cap | 3,310,507 | 3,345,545 |
| First-prime, quarantine and overflow risk below | .00021951 | .00026669 |
| Score one fewer | .5000873684833 | .5000873826765 |
| Score at quota | .5000875774240 | .5000875892250 |

The nominal and stress parameters are respectively
\((\alpha,V)=(.90\cdot32/79,100),(.80\cdot32/79,200)\).
Use \(p=1.781072417990198\cdot79/333192839\) and .99 times
that value. The adjacent scores straddle .500087571661.
These are sufficient budgets. The bound includes conservative
chords, the slope relaxation and one whole rounding loss.

## Counterexamples and independent checks

All 17,920 finite controls passed. Leaving out the slope
allowance broke the pointwise bound 1,214 times. Omitting
the ceiling in Z failed 5,017 times. The controls enumerate
all survivor subsets, possible reference counts below C,
and quotas at most those counts on the five lists in the driver.

For a fixed-count adverse example put \(s=\lceil m\rceil\),
\(C=bs+r\) with \(0\le r<s\). Use windows of length s.
Give the window starting at zero weight \(s/C\), the one
starting at r weight \(r/C\), and each starting at \(C-is\)
for \(1\le i<b\) weight \(s/C\). Prefix supply is at least
\(sc/C\) for every prefix length c. Through s the first window
suffices. Between s and \(s+r\) the excess is
\((s-r)(s+r-c)/C\). Thereafter equality holds. The driver checks
all knots, then computes the affordable count in each window.

Nominally the counts in that order are 1,663,976, 1,662,012
and 1,659,309. With the modeled prime hazard at equality,
averaging the failure powers and applying the same debits gives
.5002741040771. Under stress the four counts are 1,681,608,
1,681,318, 1,676,358 and 1,679,135, giving .5003920741119.
This example has constant aggregate supply and large price
fluctuations. Optimizing the mixture could tighten the gap
between this example and the conservative budgets.

A separate prime-researcher replay reproduced the bin digest,
the pivots, residuals, adjacent scores, retry caps and both
prices using horizontal sums over price levels and 64-digit
arithmetic. The hardware, conditional prime rate, higher
residue distribution and target proof behavior retain their
earlier uncertainties. No candidate gained a primality label.

## Follow-up protocol before adversarial repricing

Move the overlapping pair through every possible block in the
fixed-count construction. For each choice determine the first
quota reaching the comparison score using exact affordable counts
and fixed incident debits. Take the most adverse threshold as
a lower bound for this particular menu and scoring convention.
Report both gaps and the corresponding prices. A cap n+1
can always fit the same jobs as n because its budget increases.
Use no pilot labels or new search data.

## Adversarial thresholds and monotonicity

Place the length \(s+r\) segment containing the overlapping
windows after a whole number of s-blocks. Give each disjoint
s-block mass \(s/C\). At segment ends the expected cumulative
count equals the linear target \(sc/C\). Within the overlapping
segment the original proof applies relative to its start.

For each feasible mixture, take independent Bernoulli successes
at the stated conditional floor. Every smaller quota has weakly
lower success because increasing n raises the cap and the budget
on the same ordered list. Using the fixed comparison debits,
the adjacent scores at the largest required quotas give the
following bounds.

| Law | Segment positions in blocks | First quotas by position | Score below largest | Score at largest |
| --- | --- | --- | ---: | ---: |
| Nominal | 0, 1 | 1,663,085 and 1,663,037 | .5000875477117 | .5000877571298 |
| Stress | 0, 1, 2 | 1,680,137, 1,680,142 and 1,680,098 | .5000873956173 | .5000876029414 |

For the prescribed budget \(nF+uW(0)\) and fixed debit convention,
the nominal lower bound is 110,275.52 T4-years to two decimal
places, within **57.58 years** of the sufficient price.
Under stress the adverse price is 111,377.90, leaving 94.75
years. The gaps use unrounded bills. These lower bounds are
specific to the assumed hazard, budget family and scoring rule.
Actual incident losses could be smaller than the charged allowances.

The sufficient score is increasing through both crossings.
Below 1.5 million jobs even gross success is below .5.
On [1.5,1.7] million jobs, for \(q=1-p\) the two stated rates
satisfy \(q^n>.48\) and \(g(n)/n<.75p\), checked at the
respective endpoints. The latter ratio decreases with n.
The count hinge grows by at most .5 per job since its threshold
is below m. Thus the count-adjusted success rises by at least
\((.48-.375)p\) per job.

Let \(b_*=2948\). The pivot's required weight at k increases
by at most \(b_*\) per job since the change is
\(b_{k+n+1}-b_{n+1}\). The corresponding increase in full
weight is at most \(C/k\) times as large, by comparing slopes
of the two clipped sums as t increases. Since
\((1-\alpha)C\le k\), the expected missing-weight bound
increases by at most \(b_*\). To see the slope allowance in
horizontal layers, let \(N_j\) count increments below j and
\(T_*=\max(t,b_{k+1})\). For each integer j from 1 through
\(b_*\) its coefficient
\((j-T_*)_+-(j-1-T_*)_+\) is nonincreasing with n.
It multiplies \(H(\min(s_0,C+n-N_j))\), which grows by at
most .5. Hence the mean price loss bound grows by at most
\(1.5ub_*/F<.036\) slots per job. M stays fixed or rises
by one because \(n<C/2\) and \(ub_*<F\). The price chord
slope is the average of \(p q^j\) from \(j=n-M\) to \(n-1\),
so it is nonincreasing and at most p. Price loss can therefore
reduce the score increase by at most \(.036p\). This establishes
the first sufficient crossings for the stated inequality.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_marginal_order.py
~~~

The final low-priority M4 replay used 1.65 CPU / 1.67 wall
seconds, peak RSS 371,163,136 bytes. The first control run
used 1.67 CPU / 1.71 wall seconds. The independent audit
used 1.154 CPU seconds, peak RSS 283,869,184 bytes. There was
no new accelerator trial, deep screening or target proof.


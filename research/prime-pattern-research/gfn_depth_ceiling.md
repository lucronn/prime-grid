# How far can improved sign estimates or a new cutoff move the GFN forecast?

Under the nominal harmonic model, ideal sign exposure at the current
cutoff saves **136.98 T4-years (0.122%)** on the nominal forecast.
Even optimizing the cutoff continuously gives a ceiling of **153.50
T4-years** under that model. Better estimates alone change the reserve.
They leave the actual surviving rows of a fixed screen the same.

## Fixed comparison

Use the [joint exposure campaign](gfn_joint_exposure.md#matching-the-earlier-scores)
and its exact score in each column. Start with 3,271,642 measured
44-bit survivors and the conditional mean supply floor of 1,677,600
through 79 bits. Keep the original prime and lift models, width credits,
recovery, screening premium, all debits, three extra days, proof and
independent verification. The earlier mixed / plain rates are 6.450033048 /
6.313053088 ms per step. All figures are modeled full budgets.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Intended 79-bit positions | 1,654,046 | 1,670,831 |
| Discovery and proof target | .500088250030704 | .500088407581535 |
| Original paid cap | 1,570,382 | 1,586,320 |
| Original T4-years | 112,353.622917 | 113,470.930130 |
| Ideal quarter score at **original** cap | .500117825800604 | .500117088303312 |
| Ideal quarter cap at original target | 1,568,428 | 1,584,348 |
| Ideal quarter T4-years | 112,216.641011 | 113,332.686277 |
| Saved T4-years | 136.981906 | 138.243853 |
| Reduction and speedup | .121920%, 1.001221× | .121832%, 1.001220× |

Let \(A=2^{24}\), \(X=2^{79}\), \(Y=AK'=2^b\) for an integer raw
cutoff \(K'\), and \(x=2^{b-83}-1\). The current screen takes
\(x=1/4\). Relative to it, the [screening price](gfn_progression_price.py)
changes by \(1516.5913975481(x-1/4)\) T4-years. This charges
\(1.25\cdot .278581776\) seconds per \(2^{22}\) positions. The
positive-handling cost at full scale remains uncertain.

For the ideal cases suppose the harmonic mass is \(2\log(b/79)\)
and half is compatible on each row. Use the removal floor \(1-79/b\),
rounded down to \(10^{-12}\). In the sign-only case give each row half
of the [count-only lower mass](gfn_quarter_band.md#simultaneous-mass-bound)
.10446180626232. Each listed cap meets the original score and the
preceding integer misses it. Discrete recovery limits can vary locally.

| Assumption | Removal floor | Nominal cap | .99 cap | T4-years saved nominal / .99 |
| --- | ---: | ---: | ---: | ---: |
| Ideal signs, count-only floor | .050890310859 | 1,570,046 | 1,585,982 | 23.555 / 23.695 |
| Ideal through 83 | .048192771084 | 1,574,498 | 1,590,480 | 90.603 / 87.518 |
| Ideal quarter | .051870236247 | 1,568,428 | 1,584,348 | 136.982 / 138.244 |
| Ideal through 84 | .059523809523 | 1,555,794 | 1,571,585 | −114.776 / −104.470 |

Against ideal 83, the first quarter can absorb a 12.2325% / 13.3789%
surcharge before breaking even. The remaining three quarters cost
1,137.443548 T4-years and need a 22.1336% / 21.3386% discount to
break even against the ideal quarter.

## A ceiling over all cutoffs from 79 to 86 bits

This bound applies to the [cyclic omission certificate](gfn_cyclic_cap.md#an-upper-bound-on-expected-excess)
on the same padded list of n intended positions. Suppose the mean
compatible mass is at most \(s\log(b/79)+\epsilon\). For \(k\ge2^{55}\)
the difference between \(-\log(1-1/k)\) and \(1/k\) is at most
\(1/[2k(k-1)]\), summing to less than \(2\cdot10^{-17}\).
On each fixed row use independent higher lifts across distinct
progression primes. By Jensen's inequality, mean survival is at least
\((79/b)^s\exp(-\epsilon-2\cdot10^{-17})\).

Every prefix probability is at most the original gross probability.
Even granting zero incident pressure, subtracting the fixed debits
and target leaves omission room smaller than \(L=.000036740\) or
.000036027 respectively. The cyclic certificate charges at least
\((E[T]-C)/C\) for a padded survivor count T and cap C, by convexity
of positive excess. Hence the charged cap satisfies
\[
 C\ge c(x)=\frac{n(79/b)^s e^{-\epsilon-2\cdot10^{-17}}}{1+L}.
\]

At the earlier prices both [discounts](gfn_progression_budget.py)
subtract positive multiples of positive parts of affine functions.
The [retry threshold](gfn_clipped_pool.py) at C adds 3,814 to the
ceiling of
\[
 \frac{272+318Cp+a+\sqrt{a^2+2zp(318C+272)}}{1-p},\qquad
 p=1-e^{-.00622298},\quad z=-\log(.0005),\quad a=z(p+1/3).
\]
This follows by solving the quadratic Bernstein inequality with 273
reserved retries. Dropping the ceiling gives an increasing concave
price including the discounts. One retry costs less than .00037423
T4-year. Subtract this from each integer quote at 1,300,000, 1,376,902,
1,531,651, 1,640,989 and 1,680,000 jobs. The chords between consecutive
knots lower-bound the smooth price and have positive slopes.

The relaxed c falls inside the knot range throughout. For the applicable
chord, substituting c for C and adding the screen charge gives a convex
function of x. Its variable terms are a positive multiple of
\((83+\log_2(1+x))^{-s}\) and a linear fee. The replay uses bisection
to select one tangent for each chord, then evaluates the tangent at both
ends of the entire depth interval with 192-bit balls. The smallest of
all these values is a price lower bound, including between integer cuts.

| Assumption on compatible mass | Depths | Nominal saving ceiling | .99 saving ceiling |
| --- | --- | ---: | ---: |
| Nominal, half compatible | 79–86 | 153.498456 | 155.288310 |
| RH and GRH, \(\epsilon=.000113\) | 79–83 | 118.699402 | 116.117745 |
| RH and GRH, \(\epsilon=.000072\) | 83–86 | 161.412995 | 163.281820 |
| Nominal total, every position compatible | 79–86 | 6,432.820028 | 6,514.038891 |

The first three rows use s=1. The last grants s=2 as an extreme
sensitivity. The nominal relaxation puts the lowest prices near
x=.25495 / .26725. Under the same nominal model, the most room
left beyond the ideal quarter is 16.52 / 17.05 T4-years, including
the additional allowance from relaxing the reserve.

## Conditional upper mass

Use the [quarter-band character projection](gfn_quarter_band.md#conditional-check-under-grh)
under its RH and GRH hypotheses. The averaged weight is nonnegative.
Put \(h=.00036,\ t=Xe^{-h}\). The outward ramps \(R_t-R_Y\) cover
the full interval with weight one. Keep the nonnegative prime powers
in the upper bound. After scaling by A, the pole contributes at most
\(\log(b/79)+h(1/\log t+1/\log Y)/2\) by the two ramp triangles.
The [zero bounds](gfn_quarter_grh.py) add at most
\[
 \sum_{u=t,Y}\left(\frac{133.981428 A}{\sqrt u\log u}
             +\frac{A}{u\log u(1-u^{-2})}\right).
\]
Multiply by \(X/(X-1)\) to bound \(A/(q-1)\) from \(A/q\).
The error terms decrease with Y, and the conversion charge can use
the largest main term at 86 bits. This gives the two stated allowances
uniformly for every row. The resulting conditional ceiling is below
.144% of each budget across the full depth range.

## Reproduction

The [offline replay](gfn_depth_ceiling.py) used 2.48 M4 CPU / 2.60 wall
seconds, peak RSS 78,249,984 bytes. A separate Decimal calculation
reproduced the matched quarter caps, original totals and all eight
depth bounds. The calculations used zero cloud compute.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_depth_ceiling.py
~~~

# How dependent can the prime labels be after the 79-bit screen?

## Protocol · December 21, 2026

The [sign-aware supply model](gfn_sign_prefix.md) gives a nominal
50% projection of 110,229.85 T4-years. Each job previously needed
a conditional prime floor even after seeing every earlier miss.
Test two replacements on the intended packed list, with the exact
same fixed costs, recovery, independent replay and supply model.
Use no fresh physical screen or target labels.

* In a local model with actual quadratic characters, replace
  one progression prime at a time by independent strikes of the
  same marginal probabilities. Bound the error in the probability
  of at least one survivor using a pair from the candidates that
  pass every other gate. Test an actual shallow rectangle supplied
  by an independent prime-researcher, including a dependent
  four-cycle, and compare small joint laws exhaustively. Require
  the accumulated error to be below 1e-12 and verify whether the
  same quotas still pass. Separate the model's marginal calibration
  from the proof of this replacement bound.
* As a second test assume only one-sided inequalities on the
  unconditional binomial moments of the number of intended primes.
  Use orders 2, 4, 6, 8 and 10. Check sharpness by inversion on
  small cases and construct a pairwise independent counterexample
  at the physical quota. Reprice exact moments and relative error
  of .0001 on each moment. Check quotas on both sides of the
  threshold. For order two also give a ceiling over all available
  supplies, using a feasible adverse law if possible.
* Independent planning suggested a sharp transition around orders
  six to eight. Require at least one moment plan through order
  eight to stay within 10 projected T4-years of the sign-based
  reference under both prime rates. Report the largest common
  moment error tolerated at the matched aggregate-only bills.
  Benchmark the differences on the same menu. Any positive result
  is conditional on the rare-prime model and physical prices.

## Replacing one progression prime at a time

Fix the intended test list after deep screening and price
selection, including jobs that would be skipped after an early
success. Extend the [prescribed-sign model](gfn_sign_prefix.md)
past 79 bits. At each progression prime \(q=1+2^{24}k\) with
\(k\ge K=2^{55}\), a compatible row is struck with probability
\(1/k\). A pair is struck with probability at most \(169/k^2\)
by the gcd of the two-row minors. Different q use independent
randomness. Cutoffs may differ by row, and each row may have
its own independent terminal thinning. The marginal probability
of surviving everything must be supplied separately.

Replace the joint strikes at just one q by independent ones with
the same marginals. Conditional on every other gate, let R be
the rows still alive. The event of zero winners now requires q
to strike **every** member of R. If R has size zero or one the
probability is unchanged. Otherwise pick a pair in R. Under
either law the all-strike probability lies in \([0,169/k^2]\).
The difference is at most the length of this interval. Repeating
over the finite set of remaining factors gives an error in the
probability of at least one winner bounded by
\[
 \sum_{k\ge K}\frac{169}{k^2}\le\frac{169}{K-1}
 <4.691\cdot10^{-15}.
\]
There is no list-size multiplier. This particular event bound
is much smaller than a bound on the probability of any change
in the entire output vector. The same argument permits arbitrary
fixed signs, translations, and sublists chosen from the earlier
screen, provided the remaining coordinates are fresh.

**A concrete dependence.** Take the four products from
\(x=(64513,64553)\), \(y=(52009,52021)\). These prime axes
produce distinct eligible D inside the strip, all surviving
the first 24 primes. At the prime \(604462909807314721570817\)
we have \(k=2^{55}+8\) and all four signs match. The four
equations on the two row and two column logarithms satisfy
one alternating-sum relation. Their constants are compatible
because the dyadic term is common and the parity corrections
split over the axes. Any three form a tree, so the chance of
four strikes is \(1/k^3\), versus \(1/k^4\) for independent
strikes. All 80 target masks at cyclic orders 3, 4, 5, 7 and 8
matched this law. Their status at the 79-bit screen is unknown.

With a marginal floor \(p=1.781072417990198\cdot79/333192839\),
or .99 times p, multiply the old full-quota discovery probability
by the old expected fill bound and subtract the replacement
error once. Both earlier quotas still pass. This uses a joint
model for the prime labels. A product of local probabilities
through the square-root cutoff by itself has a calibration
problem. The usual Mertens heuristic would give about \(2b/H\)
from depth b up to half the H-bit length, while the conventional
prime-rate model uses \(e^\gamma b/H\). The additional factor
\(e^\gamma/2\) and its dependence across inputs need justification.
No proof of actual prime density follows from this replacement.

## A finite alternative using prime counts

Let T be the number of intended tests before stopping, X their
number of primes, and n the cap. For even degree d consider
the unconditional one-sided conditions on the joint screen
and label law
\[
 E {X\choose j}\ \begin{cases}
 \ge(1-\epsilon)p^j E{T\choose j},&j\text{ odd},\\
 \le(1+\epsilon)p^j E{T\choose j},&j\text{ even},
 \end{cases}\qquad 1\le j\le d.
\]
These use expectations of counts of tuples. Averages of ratios
on lists of different lengths would give different weights.
By Bonferroni the probability of any prime is at least \(E f_d(T)\),
where
\[
 f_d(t)=\sum_{j=1}^d [(-1)^{j+1}-\epsilon]{t\choose j}p^j.
\]
The first forward difference is p times the sum through \(d-1\)
with signs \((-1)^j-\epsilon\) starting at zero. It is positive
since \(np\le.73\) and \(1-np-\epsilon e^{np}>0\) throughout
the quoted range. The second difference is \(-p^2\) times
the corresponding alternating sum through \(d-2\) with
\(+\epsilon\), also positive inside the sum. Hence the chord
gives \(E f_d(T)\ge f_d(n)(1-U/n)\), with U the inherited
[expected shortage bound](gfn_valuation_order.md#a-hard-initial-budget).

The Bonferroni step is sharp for any fixed law of T here.
Given \(T=t\), put \(M_0=1\) and
\(M_j=(1+(-1)^j\epsilon){t\choose j}p^j\) for positive j.
Take
\[
 \Pr(X=i\mid T=t)=\sum_{j=i}^d(-1)^{j-i}{j\choose i}M_j,
 \qquad 0\le i\le d.
\]
For \(i>0\) the right side is at least
\({t\choose i}p^i(1-np-\epsilon e^{np})\) by alternating
summation and the binomial theorem. The zero mass is
\(1-f_d(t)\ge1-np\). Inversion recovers the specified moments.
Choose i marked jobs uniformly among t. With zero error,
every set of at most d positions has independent Bernoulli
labels, but for \(t>d\) the last conditional success rate
following \(t-1\) misses is strictly below p. Conversely a
lower hazard until the first success leaves the number of
subsequent successes unrestricted. Neither assumption
automatically implies the other.

The [driver](gfn_prime_dependence.py) checked 140 exact
rational laws, 980 reconstructed moments and all 35 strict
last-job violations in the zero-error cases with \(t>d\).
The count-law sharpness does not imply sharpness of the
separate fill chord.

### Why pairs are insufficient even at full supply

With only the inherited prefix moments, choose a uniform subset
of size \(s=\lceil.3712\cdot6413294\rceil=2380615\).
Hypergeometric prefix counts have variance at most .6288
times their mean. Set \(\mu=sp,\ v=s(s-1)p^2\) and
\(j=\lceil v/\mu\rceil\). Place prime-count masses
\(\mu-v/j\) at j and \((v-(j-1)\mu)/(j+1)\) at \(j+1\),
with the remainder at zero. Uniform marked positions give
pairwise independence on the entire surviving list, hence
on every predetermined sublist. For any nonnegative integer X,
\[
 1_{X>0}\ge \frac{2jX-X(X-1)}{j(j+1)}
\]
because \((X-j)(X-j-1)\ge0\). This law attains equality.
The nominal gross probability is .501767039662 and the fixed
debit score .497762819462. At the lower rate they are
.499988983159 and .495984762959. Even granting all those
tests, the moment-only scenario can miss the score floor.
At the original nominal quota the pair-only fill-chord score
is .4514040396085. These examples use the inherited moment
constraints on supply. They do not impose the stronger joint
random-unit law on the full screen and prime labels.

## Projection at the same discovery threshold

Retain the 6,413,294 shallow candidates, sign-aware prefix
mean .3712, variance coefficient .769, the 79-bit screen at
2,727.50069602 T4-years and 16-second price order. Charge the
ordering hour, terminal certificate, independent proof replay,
39 recovery pairs and the recomputed retry limit. Keep both
.0020021 execution debits, two \(10^{-8}\) allowances for
lookup and screening, and two \(10^{-10}\) allowances for the
sign estimate and inconclusive witness. The local replacement
and finite moments are alternative scenarios.

| Moment degree | Nominal jobs | Nominal T4-years | 99% rate jobs | 99% rate T4-years |
| --- | ---: | ---: | ---: | ---: |
| Local replacement | 1,660,855 | 110,229.85 | 1,677,632 | 111,315.97 |
| 4 | 1,667,010 | 110,628.31 | 1,683,849 | 111,718.47 |
| 6 | 1,660,928 | 110,234.57 | 1,677,705 | 111,320.70 |
| 8 | 1,660,856 | 110,229.91 | 1,677,632 | 111,315.97 |
| 10 | 1,660,855 | 110,229.85 | 1,677,632 | 111,315.97 |

The zero-error degree-six premium is 4.73 years (.00429%
nominally), and degree eight costs one extra nominal job.
Allowing .0001 relative error per moment gives the following
sensitivity. All displayed quotas were checked on both sides
of .500087571661. The [replay](gfn_prime_dependence.py)
rechecks both incident scenarios and prints each retry cap.

| Degree | Nominal T4-years | 99% rate T4-years | Nominal tolerable ppm | 99% rate tolerable ppm |
| --- | ---: | ---: | ---: | ---: |
| 4 | 110,660.55 | 111,750.97 | Infeasible | Infeasible |
| 6 | 110,266.04 | 111,352.49 | 644.61 | 799.67 |
| 8 | 110,261.38 | 111,347.76 | 659.62 | 814.72 |
| 10 | 110,261.31 | 111,347.70 | 659.73 | 814.83 |

For the last two columns use the largest affordable quotas
1,664,068 and 1,681,643 within the [aggregate-only bills](gfn_marginal_order.md)
of 110,437.91 and 111,575.65. The score is affine in the
common error, so solve for its threshold at each of those
quotas. The bills are budget comparisons only. They impose
different supply assumptions. These computations produce
no measured enrichment or device speedup.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prime_dependence.py
~~~

The low-priority M4 run used 1.95 CPU / 2.14 wall seconds and
372,129,792 bytes peak RSS. Independent calculations reproduced
the physical rectangle, the replacement bound, the bin digest
and all four nominal zero-error thresholds. The separate
inversion check recovered 660 moments on 110 laws, enumerated
20,470 labeled masks and found 20 last-job failures. Independent
work used about 1.35 CPU seconds. No accelerator or cloud work.
The next test uses the shorter actual candidate heights to
replace the worst-height marginal throughout the calculation.


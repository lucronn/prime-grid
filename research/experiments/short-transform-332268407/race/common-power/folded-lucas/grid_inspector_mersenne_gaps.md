# Can gaps between Mersenne primes predict the next exponent?

A fitted Weibull waiting time gave **0.9203 times the held-out likelihood** of
a calibrated memoryless process. The fitted model gave each prime exponent
from 332,192,831 through 999,999,999 less than 0.995 times its baseline
prior odds. Within this model,
even a generous 95% confidence set and the transfer assumptions below give
a one-T4-year success probability below **0.00633%**. A 50% chance would
require more than **7,904 T4-years**. This lower bound applies to direct
testing of a fixed selection from the December 20 archive. The existing
point estimate is 165,480 T4-years. [Schedule](grid_inspector.md)

## Retrospective test

Use the archived GIMPS list, starting at rank 10, exponent 89. Fit on the
first 20 gaps through rank 30, exponent 132,049. Score the next 21 arrivals
through rank 51, exponent 82,589,933. An odd Eratosthenes sieve enumerates
all 4,811,716 eligible prime slots. Exclude 136,279,841 from the gap series
because its ordinal rank is provisional. Its primality still supplies a
known starting event for prediction. [Archived list reader](grid_exponent_curves.py)
· [GIMPS](https://www.mersenne.org/primes/)

At each prime exponent \(p\), use the Lenstra–Pomerance–Wagstaff heuristic

\[
 D=e^\gamma/\log 2,\qquad
 u_p=D\log(a_p p)/p,\qquad h_p=-\log(1-u_p),
\]

where \(a_p=2\) for \(p\equiv3\bmod 4\) and 6 otherwise. Accumulate
\(h_p\) into an age \(s\) that resets to zero after a hit. The single
alternative tested has survival probability \(S(s)=e^{-\rho s^k}\).
The hazard per unit of age decreases for \(k<1\) and increases for
\(k>1\). At
\(k=1\) age has no effect, with \(\rho=1\) recovering the uncalibrated
baseline.

For each observed gap \(i\), sum increments after the previous winner up
to but excluding the next winner to get \(a_i\). Include its increment
\(h_i\) to get \(b_i\). The discrete likelihood contribution is exactly
\(S(a_i)-S(b_i)\). The replay solves the training score equation for
\(\rho\) by bisection and numerically optimizes \(k\) on \([0.1,3]\).

| Model | Shape | Rate | Train log likelihood | Test log likelihood | Test likelihood ratio |
|---|---:|---:|---:|---:|---:|
| LPW | 1 | 1 | −129.642071 | −278.103478 | 1.288543 |
| Calibrated exponential | 1 | 0.933370498 | −129.593420 | −278.356990 | 1 |
| Weibull | 1.024913850 | 0.921743388 | −129.583493 | −278.440099 | 0.920251 |

## Marginal prediction when intervening results are unknown

Start at \(L=136279841\) and average over all unobserved outcomes through
the slot preceding the target \(332192831\le p<R=10^9\). For \(q>L\),
\(h_q<58/q\). Apply the Rosser–Schoenfeld bounds
\(x/\log x<\pi(x)<1.25506x/\log x\) in this range. Partial summation
bounds the total age even with zero resets by

\[
 58\left(\frac{1.25506}{\log R}-\frac{1}{\log L}
    +1.25506\log\frac{\log R}{\log L}\right)<8.
\]

In the interval \(0.6p<q<p\), every slot has \(h_q>D\log(p)/p\).
The prime-count bounds give a sum greater than
\(D[1-1.25506(0.6)\log p/\log(0.6p)-\log p/p]>1/2\).
Also \(h_q/h_p\le\log(3.6p)/[0.6\log(2p)(1-58/L)]<2\).
Both inequalities are weakest at the lower endpoint.

Write \(A\) for the random age just before \(p\) and \(h=h_p\).
Given \(A\), the hit probability is at most
\(\rho[(A+h)^k-A^k]\). For \(k\ge1\) this is at most \(\rho kh8^{k-1}\).
For \(1/2<k<1\), the increment is bounded by \(h(A+h)^{k-1}\)
before multiplying by \(\rho\), since \(z^k\ge z\) on \([0,1]\).

For \(h\le t\le1/2\), the event \(A+h\le t\) requires a hit in the
preceding block of slots with post-slot age sum through \(p-1\) at most
\(t-h\). This block lies above \(0.6p\) and its total width is at most
\(t-h+2h\le2t\). By concavity, whatever the entering age, the probability
of a first hit within the block is at most \(\rho(2t)^k\). Integrating
the tail for \(r=1-k\) gives

\[
 E[(A+h)^{-r}]
 \le 2^r+r\int_h^{1/2} P(A+h\le t)t^{-r-1}\,dt
 \le 2^{1-k}\left(1+\frac{\rho(1-k)}{2k-1}\right).
\]

Thus the marginal hit probability divided by \(h\) is at most

\[
 G(k,\rho)=
 \begin{cases}
 \rho 2^{1-k}(1+\rho(1-k)/(2k-1)) & 1/2<k<1,\\
 \rho k8^{k-1} & k\ge1.
 \end{cases}
\]

## Confidence set and numerical envelope

Take the calibrated exponential trained on the first 20 gaps as a
reference with test log likelihood \(\ell_0=-278.35699028\). Retain
parameters with test log likelihood \(\ell\ge\ell_0-\log20\). Under
the specified renewal law, conditional on training, the ratio of the
reference likelihood to the true likelihood has expectation at most one
by summing over possible sequences of the next 21 arrivals. Markov's
inequality gives at least 95% coverage for this fixed experiment. This
model-based statement depends on the renewal assumption and the fixed
split. The historical test supplies no prospective validation.

Let \(n=21,\ C=\sum_i\log h_i,\ B(k)=\sum_i a_i^k\), and set \(x_i=a_i\)
for \(k<1\), \(x_i=b_i\) otherwise. Bounding the two factors of the
Weibull density separately on each gap interval gives

\[
 \ell\le C+n\log(\rho k)+(k-1)\sum_i\log x_i-\rho B(k).
\]

The maximum over \(\rho\) occurs at \(n/B(k)\). The resulting upper
bound is concave on either side of 1 by concavity of \(\log k\) and
convexity of log-sum-exp. At \(k=0.56\) its value relative to \(\ell_0\)
is −3.130823 with slope +22.343914. At \(k=1.45\) the relative value is
−3.424318 with slope −14.113011. Both tails lie below \(-\log20\).

Divide the remaining shape interval into 2,048 bins \([x,y]\). In each
bin replace \(B\) by its lower bound \(\sum_i\min(a_i^x,a_i^y)\),
replace \(\log k\) by \(\log y\), and maximize each
\((k-1)\log x_i\) over the four corners of
\([x,y]\times[a_i,b_i]\). For a given rate, \(G\) decreases toward
\(k=1\) from the left and increases to the right. Solve \(G=9.98\) at
the applicable outer endpoints and take the smallest required rate.
Maximize the likelihood upper bound for rates at least that large. The
largest relative upper bound across bins is −3.02814334, below
\(-\log20=-2.99573227\). These are floating-point calculations.

Consequently the surviving parameters have \(G<9.98\). Since baseline
odds equal \(e^h-1\ge h\), the odds multiplier is at most
\(9.98/(1-9.98\cdot58/332192831)<10\).

## Conversion to a direct-search budget

Assume the same per-exponent public-screen likelihood ratios apply under
both priors and transfer the odds multiplier to the archived schedule.
Then each screened hit probability is at most ten times its baseline.
This assumption concerns marginal odds for individual labels. Conditioning
jointly on other screens or adaptively learning from additional tests
would require another analysis.

The 14 highest baseline hazard-per-step entries have cumulative hazard
\(H_0<-\log(1-0.00000624)\) and cost \(C_0\le1\) T4-year. Even giving
all 14 entries the existing partial checkpoint yields
\(C_0\ge14(332192831-19575)\,0.0066899/(365\cdot86400)>0.9865\).
By fractional knapsack, any fixed selection at budget \(C\ge1\) has
baseline hazard at most \(CH_0/C_0\), since all subsequent ratios are
at most the average for the first 14. Each baseline probability is at
most its hazard. The union bound gives success probability at most
\(10CH_0/C_0\) regardless of dependence across selected tests.
[Ranking implementation](grid_inspector_effort.py)

## Offline replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_gaps.py
~~~

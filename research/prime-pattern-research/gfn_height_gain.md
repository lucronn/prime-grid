# Inverse bit length and the sign-aware GFN price order

## Protocol · December 21, 2026

All earlier [fixed-sign prices](gfn_sign_prefix.md) use a prime
floor at the longest bit length H. Test the sensitivity to a
marginal floor proportional to inverse actual bit length after
the same 79-bit screen. Use the [post-screen local coupling](gfn_prime_dependence.md)
for the joint law. An independent prime-researcher calculation
estimated 102.87 years of possible credit from cost bins and
about five more years from valuations. The driver below will
reconstruct the estimates and test the extra assumption.

* Keep all price bins, the 32-bit inventory, the exact selected
  order, sign-based supply and incident budgets. Use a monotone
  lower bound on height savings in each bin, summed over price
  prefixes. Bound expected extra log success with the one-sided
  shortage and variance terms. Compare with direct small-model
  enumeration including shortages and ties.
* Price the uniform floor, the monotone credit, and the additional
  valuation credit for all shallow entries through bins 222 and
  223 respectively for the nominal and lower-rate cases. Prove
  they fit on every screen. Use the existing sign test's lower
  bound .1490 on each individual marginal survival. Recheck all
  adjacent quotas, retry caps and aggregate costs. Require a
  reduction of 100 modeled T4-years in both rate cases.
* Treat inverse height as a sensitivity. Quantify how small a
  relative loss of prime density could remove the benefit and
  the ceiling on further gains from replacing H by the smallest
  possible bit length throughout. Use the longest and shortest
  rates on identical lists. Claim no empirical prime enrichment,
  new hardware rate or independent multiplication of gains.

Follow up on a second, independent proposal before the price run.
For each bin cutoff with nonnegative unclipped height credit,
lower-bound the valuation sum on its surviving jobs by the minimum
of the full surviving sum and the sum of the lowest possible
valuations among the number of jobs certain to fit if enough
survive. Bound the expectation with the weighted covariance row.
Compare against the preselected prefix, checking cutoff 265 and
maximizing the deterministic bound over all eligible cutoffs.

## Length information already contained in the price

Use the [price construction](gfn_valuation_order.md#price-construction)
and let \(H=333192839,\ G=1000032\), with candidate bit length
\(B_i\in[H-G,H]\). The mixed rate is r and the excess price per
unit of dyadic valuation \(a_i=v_2(D_i)\) is \(P=1507.730627\)
seconds to six decimal places. With \(u=16\), the price bins
satisfy
\[
 u b_i\ge r(B_i-H+G)+P a_i .
\]
Thus \(H-B_i\ge w(b_i)=\max(0,G-u b_i/r)\).
For \(b_i\le368\) this is the untruncated expression, and one
may add \(P a_i/r\) to the guaranteed bit saving.

Let p be the benchmark marginal at height H. In this sensitivity
the assumed marginal at width B is at least \(pH/B\). Under
the [independent-across-q replacement model](gfn_prime_dependence.md)
the probability of any prime on a packed list of T jobs is at
least
\[
 1-(1-p)^T+(1-p)^n h\left(\sum_{i\ {\rm packed}}\delta(H-B_i)\right)
 -\frac{169}{2^{55}-1},
 \quad h(x)=1-e^{-x},\quad
 \delta(w)=\log\frac{1-p}{1-pH/(H-w)} .
\]
Here \(T\le n\). The old fill chord handles the first term.

## Guaranteed gain on cheap prefixes

Let A be the initial budget in seconds, F the minimum price,
\(C_j\) the shallow count with \(b<j\) and \(S_j\) its number
of deep survivors. At least \(\min(S_j,\tau_j)\) such jobs
are packed, where \(\tau_j=\min(n,\lfloor A/(F+u(j-1))\rfloor)\).
Write \(m_j=.3712C_j,\ v_j=.769m_j\) and shrink \(S_j\) to
\(Z_j=m_j S_j/E S_j\), taking zero for an empty prefix.
This gives \(Z_j\le S_j\) of mean \(m_j\) and variance at most
\(v_j\). Define
\[
 d_j=\delta(w(j-1))-\delta(w(j)),\quad
 z=\sum_{j=1}^{369}d_jm_j,\qquad
 L(m,v,c)=\frac{\sqrt{(c-m)^2+v}-(c-m)}2 .
\]
Summation by parts gives a lower bound on total extra log
hazard of \(\sum d_j\min(Z_j,\tau_j)\). Before clipping,
the standard deviation of the sum is at most
\(\sum d_j\sqrt{v_j}\), even for dependent prefixes.
Since \(h''\ge-1\) on the positive axis and h is 1-Lipschitz,
the expected monotone gain inside the factor \((1-p)^n\)
is at least
\[
 h(z)-\tfrac12\left(\sum d_j\sqrt{v_j}\right)^2
       -\sum d_j L(m_j,v_j,\tau_j).
\]
The last term bounds the expected amount lost by clipping.
There is no multiple-testing selection among observed labels.

## Additional credit for the power of two

The existing [sign enclosure](gfn_sign_prefix.md) gives each
individual a survival probability at least
\(\beta=.1490<\exp(-1.901667-1/510)\) within the model, even
with every sign compatible. For a fixed cutoff \(b\le368\),
let \(W=\sum_{b_i\le b}a_i I_i\) be the total surviving
valuation and \(a_*=\max_{b_i\le b}a_i\). Its mean is at least
\(m=\beta\sum_{b_i\le b}a_i\). The same symmetric covariance
row bound, now using \(2(a_i p_i)(a_j p_j)\le
(a_i p_i)^2+(a_j p_j)^2\) for survival probabilities \(p_i\),
gives
\[
 \operatorname{Var}W\le\sum a_i^2p_i\le a_* E W .
\]
If the entire shallow prefix fits then every one of its
survivors is packed, giving expected valuation at least m.
Otherwise take c equal to the sum of the lowest
\(\min(C_{b+1},\tau_{b+1})\) valuations on that shallow prefix.
Either all survivors fit or enough fit to force valuation at
least c. Thus the selected sum is at least \(\min(W,c)\).
Rescaling W down to mean m gives expected selected valuation
at least \(m-L(m,a_*m,c)\). Take the best of these deterministic
bounds over the cutoffs, denoted by V. This uses the previously
bounded moments and the known inventory only.

Since \(\delta'(w)\ge p/[H(1-p)]\) and the total extra log
hazard credited at the benchmark rates is at most \(n\delta(G)\),
add
\[
  e^{-n\delta(G)} \frac{pPV}{H(1-p)r}
\]
to the monotone gain before multiplying by \((1-p)^n\).
The derivative bound applies on the whole interval of credit
even when selected count, valuation and bin are dependent.

## Measured inputs and conditional projections

The [driver](gfn_height_gain.py) matched the archived 16-second
bin digest. All 5,760 finite packing controls passed, including
1,103 cases where some surviving valuation was left behind.
The two best cutoffs use the following counts in order of
valuations 0 through 3.

| Rate | Last bin | Shallow counts | Guaranteed fit if available | Valuation cap c | V |
| --- | ---: | --- | ---: | ---: | ---: |
| Nominal | 296 | 1,417,827, 927,802, 301,484, 19,786 | 1,658,568 | 240,741 | 236,883.01 |
| 99% | 299 | 1,430,604, 944,382, 311,750, 24,461 | 1,675,317 | 244,713 | 244,194.65 |

The fixed cutoffs 222 and 223 fit entirely and give 101,048.82
and 102,572.494 expected valuation units. The independent
audit used residue-class multiplicities and a horizontal sum
over valuation levels. It found the same optima and next-best
bounds of 236,385.56 at bin 297 and 241,971.72 at bin 298.

| Rate model | Nominal jobs | Nominal T4-years | 99% jobs | 99% T4-years |
| --- | ---: | ---: | ---: | ---: |
| Constant at H | 1,660,855 | 110,229.85 | 1,677,632 | 111,315.97 |
| Bin length credit | 1,659,266 | 110,126.98 | 1,676,043 | 111,213.10 |
| Plus fixed valuation prefix | 1,659,189 | 110,121.99 | 1,675,964 | 111,207.99 |
| Plus best valuation bound | 1,659,085 | **110,115.26** | 1,675,855 | **111,200.93** |
| Optimistic shortest rate everywhere | 1,655,871 | 109,907.20 | 1,672,597 | 110,990.01 |

The two valuation rows are alternative bounds. Against the
original fixed-sign projections the best bound saves 114.59
T4-years (.103952%, 1.001041×) and 115.04 (.103348%, 1.001035×).
Assigning the shortest rate to every job caps this particular
source of projected savings at 322.65 and 325.96 years on
the same fill calculation. At the original quotas, a relative
decrease of 1,065 ppm in the nominal marginal rate still passes
and 1,066 ppm fails. At 99% rate the adjacent figures are
1,058 and 1,059 ppm. This small difference in conditional
probability is unresolved on actual primes.

The weighted nominal scores one job below and at quota are
.5000875424387 and .5000877518581. At 99% rate they are
.5000873947311 and .5000876021191. The initial budgets round
up to 3,346,055,708,689 and 3,379,926,698,946 seconds, and
the retry limits are 3,300,787 and 3,334,113. Both incident
pressure tests pass. Keep the 2,727.50069602-year screen, one
ordering hour, proof, 39 recovery pairs, independent replay,
the .0040042202 total risk allowance and the additional local
replacement error. This result changes a modeled marginal.
The full-scale rates, actual prime distribution and terminal
calibration still need validation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_height_gain.py
~~~

One low-priority M4 run used 1.51 CPU / 1.53 wall seconds,
peak RSS 397,623,296 bytes. An earlier replay stopped during
the optimistic shortest-rate control because it also required
the unused fixed prefix to fit. Restricting that check to the
pricing case using that prefix resolved the issue. The first
run used 1.35 CPU / 1.38 wall seconds. Independent calculations
used 3.31 CPU seconds including both the initial sensitivity and
the weighted replay. No GPU, cloud work or new prime verdict.


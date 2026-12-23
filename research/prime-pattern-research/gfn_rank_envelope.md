# Could a persistent ranking signal cut the full-test budget tenfold?

## Retrospective protocol · December 21, 2026

The [constant intensity study](gfn_conditioned_signs.md)
asked whether *every* candidate experienced the same
persistent shift. Here each of 3.6 million 40-bit
survivors may have a different preassigned intensity.
A prime-researcher proposed a Jensen test using only
the observed 40–44 survival count, a budget on the
sum of the prime propensity scores and an upper bound
on how each score transfers past the deep sieve.
Its pilot with a one-sided sign allowance suggested
that a tenfold saving was unlikely within that model.

Test a sharper tangent allowing arbitrary association
between a candidate's intensity and its actual quadratic
signs. Reuse the measured 24,576-row sample. Fix
population limits .000080 for mean signed error,
.00032 for mean positive error, and .000008 for mean
square, on the scale \(h-x_i\) of the old sign data.
Use stakes 10, 10 and 100 respectively, caps at
intensity 1.5 and simultaneous debit \(3\cdot10^{-7}\).
Use an upper-tail test at .05. Include the old crude
allowance as a control. Stress the total score budget
and exhibit a counterexample to interpreting shallow
survivor counts without such a budget.

Use the shortest prior test length and the faster
phase price. Grant every service other than testing
for free. Evaluate 15 jobs and one tenth of the
[revised nominal price](gfn_joint_exposure.md#matching-the-earlier-scores).
Bracket the largest rejected budget by checking
adjacent integers. Require independent arithmetic
and small finite controls for the tangent inequality.
No new labels, no device work and no heuristic
exclusions. This uses the same historical evidence
as the proposed model and is a sensitivity test.

## Scope of the test

Let \(C=3600000,\ H=332192807,\ p=40e^\gamma/H\),
\(L=-\log p,\ \mu=Cp=.77206496584554\).
Here \(\gamma\) is Euler's constant. Use
\(b=83+\log_2(5/4)\) and
\(\theta=-\log(pb/40)/L=.95220931012236\).
Test a joint set of modeling assumptions.

* Assign \(a_i\ge0\) to each 40-bit survivor before
  observing the fresh 40–44 lifts. Allow arbitrary
  dependence on every fixed sign. The score
  \(\pi_i=p^{a_i}\) obeys \(\sum\pi_i\le B\mu\),
  with \(B=1\) in the primary comparison.
* Keep the [measured signs and thinning law](gfn_conditioned_signs.md#measuring-the-actual-signs)
  in the two observed bands. For compatible positions
  the adjusted strike marginal is
  \(1-(1-1/k)^{a_i}\). Preserve common higher lifts,
  independent across q, with independent row-specific
  thinning of strikes or of survivors. Each row thus
  survives with probability \(e^{-a_i\ell_i}\) with
  its actual compatible log exposure \(\ell_i\).
* Given all evidence available before the chosen full
  tests, including the deeper sieve and ranking data,
  each survivor's prime probability is at most
  \(\pi_i^\theta=(pb/40)^{a_i}\). This is a transfer
  hypothesis linking prime propensity to the earlier
  strike law. The score is an envelope parameter.
  No identity between a sieve and primality is assumed.

Allow any k tests on the grid. Condition on the pretest
evidence and all selection coins. With binary prime or
miss feedback the all-miss path specifies at most k
indices. Any discovery implies a prime on this list,
so the union bound applies without independence of the
labels. This argument does not cover informative extra
results from failed jobs used to change the list.
If the k largest original scores sum to \(\alpha\mu\),
concavity gives
\[
 \Pr(\text{at least one prime})\le
 k^{1-\theta}(\alpha\mu)^\theta.
\]
Reaching .5 therefore requires at least
\(\alpha_*=[.5/k^{1-\theta}]^{1/\theta}/\mu\).
This gives the selector credit even for favored rows
that may have been lost to actual divisors.

## Three exposure moments

Reuse the [24,576 observations](gfn_conditioned_signs.md#measuring-the-actual-signs),
where \(x_i\le\ell_i\) is the sum of rounded-down
reciprocals. Let \(h=-\sum_q\log(1-1/(2k))=
.09558901153328594\) to the digits shown. Put
\(e_i=h-x_i\). All \(|e_i|\le h\) since
\(x_i\le\sum_q 1/k\le2h\). In the sample all
\(|e_i|<.01\). Write \(d=\bar e\), \(v=\overline{e^2}\).
For \(Y=e,e_+,e^2\) respectively use the following
sample estimates, limits and stakes.

| Y | Sample mean upper | Second moment upper | Population limit | Stake | Log product lower |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed | .000004672311 | v | .000080 | 10 | 18.1634 |
| Positive part | .000251985302 | v | .00032 | 10 | 16.2351 |
| Square | .000000249299 | v/10000 | .000008 | 100 | 19.0359 |

Use \(\overline{e_+}\le(\sqrt v+d)/2\).
Under mean at least m, each factor \(1-t(Y-m)\)
has expectation at most one and is nonnegative on
the full population. On the sample the subtracted
term is at most .1. Bound the log from below by
\(-t(Y-m)-t^2(Y-m)^2/1.8\) and use the displayed
second moments plus \(m^2\) for the centered squares,
since the three empirical means are nonnegative.
Each log bound exceeds \(\log(10^7)\). Thus the
three population means are bounded by the displayed
limits with a total sampling debit .0000003 under
the iid model. This is a retrospective reuse of the
sample with the stated fixed parameters.

## A uniform bound for concentrated scores

Cap intensities above \(R=1.5\). Under the common
lift and thinning coupling this can only increase
the survivor count. It increases total score by
at most \(Cp^R=\mu\sqrt p\) and preserves the
lower bound on the favored k scores. For a proposed
minimum \(\alpha\) and \(f=k/C\), define group
reference intensities \(t_0,t_1\) by
\[
 p^{t_0}=p\,\alpha/f,\qquad
 p^{t_1}=p\,(B+\sqrt p-\alpha)/(1-f).
\]
Check \(0<t_0<t_1<R\) at every evaluation. The mean
survival in the absence of sign errors is at most
\(f e^{-ht_0}+(1-f)e^{-ht_1}\) by Jensen. For
precision retain the gap below the two tangents.

Let \(\delta=h/L,\ z=a-t,\ t=t_0\) or \(t_1\),
and \(a\in[0,R]\) a capped intensity. The tangent
to \(\pi^\delta\) at \(\pi=p^t\), evaluated at
\(p^a\), is
\(T_t(a)=e^{-ht}(1-\delta+\delta e^{-Lz})\).
After dividing its gap above \(e^{-ha}\) by
\(e^{-ha}\) we obtain
\[
 (1-\delta)(e^{hz}-1)+\delta(e^{-(L-h)z}-1).
\]
Use \(e^x\ge1+x\) on the first term and
\(e^{-y}\ge1-y+y^2/(2+\max(y,0))\) on the
second. The latter follows by the exponential
series for \(y\le0\) and by comparing with
\((2-y)/(2+y)\) for positive y, using the log
derivative up to 2 and positivity thereafter.
Linear terms cancel. Thus \(T_t(a)-e^{-ha}\ge c z^2\)
for
\[
 c=\frac{e^{-Rh}\delta(L-h)^2}{2+(L-h)(R-t_0)}.
\]

On the nonnegative exposure interval the second
derivative in exposure of \(e^{-ax}\) is at most
\(R^2\). The function \(r(a)=ae^{-ha}\) is increasing
and 1-Lipschitz here. Taylor expansion, followed by
\(|ze|\le cz^2+e^2/(4c)\), gives
\[
 e^{-a\ell_i}\le e^{-ax_i}\le
 T_t(a)+r(t)e_i+\left(R^2/2+1/(4c)\right)e_i^2 .
\]
The first tangent has the smaller positive score
slope. Moving mass from the second group into the
first beyond the required minimum can only lower
the tangent sum. Using the limits on the three
population moments, the mean of all capped survival
probabilities is at most
\[
 s_* = f e^{-ht_0}+(1-f)e^{-ht_1}
   +r(t_0)\,.000080+[r(t_1)-r(t_0)]\,.00032
   +(R^2/2+1/(4c))\,.000008 .
\]
This holds for every assignment of rows to the
favored group. The coarse control uses just the
first two terms plus \(R\cdot.00032\).

## Testing against the observed inventory

Let s be the actual mean capped survival probability.
The [integrated covariance calculation](gfn_conditioned_signs.md#integrating-the-covariance-at-the-measured-primes)
applies row by row. Conditional means can differ across
rows and the future survival factors are row-specific.
Positive pair covariances only decrease under independent
thinning, and the diagonal telescopes separately. Thus
the upper Doob increment is at most \(d_*=CR/65548\)
and predictable variance at most
\(V(s)=C[(1-s^2)/2+.005503556136405813893836]\).
For \(I=3271642,\ g=I-Cs>0\), apply the upper
Freedman bound
\[
 \exp\big[-g^2/(2(V(s)+d_*g/3))\big]+3\cdot10^{-7}.
\]
Use \(s_*\) when it lies below \(I/C\). The exponent
magnitude decreases with s because \(2V(s)-sg>0\)
by \(I<C\). The three moment events and this count
comparison give a single one-sided limit on the same
mean for all rankings under this model.

Grant only 332,192,433 steps at 6.313053088 ms each.
Using 365.25 days per year, one year allows 15 jobs
and 11,235.3622916978 years allow 169,068 jobs.
Give screening, preparation, recovery, proof and
independent replay zero cost in this test.

| Free-overhead jobs | Fraction needed | Mean ceiling at that fraction | Upper-tail bound | Fraction limit at .05 | Gross union limit |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | .5459847613 | .9046796748 | <.000000301 | .1202656885 | .118395 |
| 169,068 | .3418338753 | .9075104618 | <.000000301 | .2060794415 | .308812 |

The coarse comparison rejects 312,660 jobs at .05.
With the tangent the tail bounds at **462,188 and
462,189** are .049999752737 and .050001102832.
All smaller budgets can be padded up to the former
one. Within the tested model a 50% ranking strategy
that escapes this check needs at least **30,714.597
T4-years** of initial jobs. That limits the reduction
against the common 112,353.623 price to about
**3.658×**. At the next integer the test loses its
power to reject the ranking. No such ranking is known.

## Dependence on the assumptions

Allowing B to increase to about 1.114820 for 169,068
jobs, or 1.421850 for 15 jobs, removes the respective
.05 rejection at \(\alpha_*\). The observed count alone
cannot determine this score budget. For instance choose
any fixed \(2k\) rows and give them intensity
\[
 a_*=\log(1-2^{-1/k})/\log(pb/40).
\]
This is .848391 at 169,068 and .211854 at 15. If
k favored rows survived and independently attained
their marginal ceilings they would give .5 gross.
For the remaining rows vary a common intensity between
0 and R. At zero the expected count exceeds I even
using \(\ell_i\le2h+.000000563\) on the favored rows.
At R its mean fraction is at most
\(2f+(1-2f)e^{-Rh}+R\cdot.00032<I/C\).
Continuity gives an assignment matching this single
count in expectation without the total budget.
This construction leaves late supply and true labels
unspecified. A signal first appearing after 44 bits,
a different transfer law or an entirely different
candidate family also lies outside this stress test.

## Reproduction

The [driver](gfn_rank_envelope.py) recalculates the
66,689 progression positions, moments and integrated
covariance, then evaluates 5,040 pointwise controls.
On the initial run the strict test failed to certify
equality at the tangent point because the interval
for h was wider than the numerical tolerance.
The revised check requires zero containment on the
15 exact equalities and a strictly positive gap on
every other input. Independent 60-digit arithmetic
reproduced the crossings and both gross limits.
The independent check used a KL tail on the squared
sign deviation. Both square tests pass the same risk.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rank_envelope.py
~~~

The two low-priority M4 runs used 1.83 CPU / 1.97
wall seconds, peak RSS 91,799,552 bytes. No new
accelerator use, search credit or prime discovery.
The [full-cost projection](gfn_joint_exposure.md#matching-the-earlier-scores)
remains 112,353.623 T4-years at the specified rates.

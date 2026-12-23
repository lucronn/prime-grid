# What a learned Mersenne selector would have to demonstrate

A selector that scores the [December 20 group cohort](grid_inspector_mersenne_packet.md#which-groups-to-ask-about)
in **0.573 seconds per input** leaves time for nine full tests and
one independent repeat at the largest exponent, using the projected
T4 rate. Under the independent prime model, a threshold with 95%
recall and two false alerts per million composite inputs gives at
least **52.0496%** success when testing flagged labels in random
order. A prespecified 5% significance test of these two rates can
pass with zero errors on 59 independent positive controls and
1,497,865 independent negative controls. The historical archive has
zero known positives at the target size. These are performance and
validation requirements for a hypothetical predictor.
[Offline replay](grid_inspector_mersenne_validation.py)

## Requirements on any ranking

In this cohort of \(N=2328329\) labels let \(u_i\) be the modeled
prime probabilities. The expected count is \(\lambda=0.77998879\)
and the probability of any hit is \(A=0.541588909816\). Success
means naming a genuine hit within the full-test budget. A model
with a 50% discovery probability must succeed in at least
\(0.5/A=92.3209\%\) of nonempty cohorts. The probability of
exactly one hit under independence is
\[
 P_1=(1-A)\sum_i\frac{u_i}{1-u_i}\ge(1-A)\lambda .
\]
Even succeeding whenever multiple hits exist, it must succeed on
at least \(1-(A-0.5)/((1-A)\lambda)=88.3685\%\) of one-hit cohorts.

With at most K distinct final tests, the expected number of tested
hits must be at least 0.5. Thus expected false final selections per
million composite labels cannot exceed
\(10^6(K-0.5)/(N-\lambda)\). At nine tests this is 3.651. This
limit applies to the final list, including any cap or adaptive
stopping. It permits arbitrary dependencies among prediction errors.
If each full test instead has the same independent success probability,
nine tests require at least \(1-2^{-1/9}=7.4125\%\) per test.

## T4 budget and false alerts

Allow a 365-day year with 27 hours reserved for overhead. Charge a
complete first pass per selected label and one extra pass for the
winner. With step time \(s=27.401922131/4096\) seconds, a width p
gives a scoring budget of
\((365\cdot86400-27\cdot3600-(K+1)ps)/N\) seconds per input.
The table gives both endpoint scenarios. The large-width column
charges all passes at 449,999,947, and the small-width column at
332,237,683. The T4 rate above 369,177,120 is an extrapolation.
Using only the measured transform range gives just 23.67% modeled
coverage even with perfect prediction. [Timing and scope](grid_inspector.md)

The last three columns are approximate false-alert cutoffs **per
million composite inputs** for 50% success at the stated recall.
They apply to the threshold model below. Rounding is for display.

| K | Seconds, large width | Seconds, small width | 90% recall | 95% recall | 100% recall |
|---:|---:|---:|---:|---:|---:|
| 1 | 10.917 | 11.594 | 0.009 | 0.045 | 0.080 |
| 3 | 8.331 | 9.684 | 0.316 | 0.621 | 0.804 |
| 5 | 5.745 | 7.775 | 0.857 | 1.394 | 1.693 |
| 7 | 3.159 | 5.866 | 1.491 | 2.225 | 2.623 |
| 9 | 0.573 | 3.957 | 2.173 | 3.084 | 3.572 |
| 13 | Infeasible | 0.138 | 3.622 | 4.846 | 5.495 |

Even the smallest width cannot fit 14 first passes with this
confirmation policy. For mixed widths use the actual sum of the
tested exponents and the repeated exponent. Scoring time includes
all work charged to this search outside the stated reservations.

## Finite-cohort threshold calculation

Assume a frozen binary classifier flags each prime with probability
r and each composite with probability f, independently conditional
on the labels, with these same rates throughout the cohort. Test
up to K flags without replacement, stopping on success. If fewer
than K are flagged, test only those. Even with no false alarms
the probability of no true flags satisfies
\[
 \prod_i(1-ru_i)\ge (1-A)^r
\]
by concavity of log. Thus recall must reach at least
\(\log(2)/[-\log(1-A)]=88.8663\%\).

First use a common prior \(\rho=\lambda/N\), and write
\(x=r\rho,\ y=f(1-\rho),\ g=x+y\). With random priority among
flags, the total flag count is binomial and each flag is a hit
with probability \(x/g\), independent of that count. Summing the
probabilities that the first true flag is in position j gives
\[
 S_K=\sum_{j=1}^K \frac{x}{g}
   \left(1-\frac{x}{g}\right)^{j-1}
   \Pr\{\operatorname{Bin}(N,g)\ge j\}.
\]
For an arbitrary ordering of the flags, a sufficient event is at
least one true flag and fewer than K false flags. Its probability is
\[
 B_K=\sum_{b=0}^{K-1}\Pr\{\operatorname{Bin}(N,y)=b\}
 \left[1-\left(1-\frac{x}{1-y}\right)^{N-b}\right].
\]
A score that ranks flags by additional information may improve
on random priority. The table's thresholds are specific to random
priority. With 95% recall at \(K=9\) the random-priority crossover
lies between 3.08449 and 3.08454 ppm. For an ordering-independent
example, 95% recall at 1.5 ppm gives at least 51.8255% success.

Both formulas transfer to the heterogeneous archive with absolute
error below \(6\cdot10^{-7}\) for their respective events. Conditional
on the number of hits, each event has the same probability under
both priors. A Bernoulli variable of mean u and a Poisson variable
of the same mean have total variation \(u(1-e^{-u})\le u^2\).
Coupling the two hit counts through the common Poisson law bounds
the error by
\[
 \sum_i u_i^2+\lambda^2/N
 \le 2[-\log(1-A)-\lambda]+\lambda^2/N .
\]
The replay also allows \(10^{-12}\) error in A and \(10^{-8}\) in
\(\lambda\), adding the latter to couple the two Poisson means.
It checks both formulas by direct multinomial enumeration and a
hypergeometric draw in 198 small cases.

## A finite-sample decision rule

Freeze the model, threshold, test policy, validation distributions,
sample counts and error allowances before inspecting the holdout.
Assume independent controls within each true class from the relevant
target distribution. Prespecify performance limits \(r_*,f_*\)
for which the success lower bound exceeds 0.5. Let \(a,b\) be
the allowed misses among \(n_+\) positive controls and false flags
among \(n_-\) negative controls. Require both
\[
 \Pr\{\operatorname{Bin}(n_+,1-r_*)\le a\}\le0.05,\qquad
 \Pr\{\operatorname{Bin}(n_-,f_*)\le b\}\le0.05 .
\]
Pass only if both observed error counts meet their allowances.
Under the null \(r\le r_*\) **or** \(f\ge f_*\), at least one
of these tests has pass probability at most 0.05. Requiring both
gives a level-0.05 test of that union, without claiming simultaneous
95% confidence intervals for both rates.

| Prespecified target | Random-priority success lower bound, K = 9 | Zero misses | Zero false flags | Allow one miss | Allow one false flag |
|---|---:|---:|---:|---:|---:|
| 90%, 1 ppm | 50.4369% | 29 | 2,995,731 | 46 | 4,743,863 |
| 95%, 1.5 ppm | 52.2843% | 59 | 1,997,154 | 93 | 3,162,575 |
| 95%, 2 ppm | 52.0496% | 59 | 1,497,865 | 93 | 2,371,931 |
| 95%, 3 ppm | 50.2531% | 59 | 998,576 | 93 | 1,581,287 |

The counts are separate positive and negative sample sizes.
These tests check marginal error rates. Applying the success formula
also assumes conditional independence and common class-specific rates
across candidates. With
zero errors the exact requirements use
\(r_*^{n_+}\le0.05\) and \((1-f_*)^{n_-}\le0.05\).
For selection among 100 fixed rules tested on one holdout, a
Bonferroni level of 0.0005 per rule changes the zero-error
95% and 2 ppm example to 149 positives and 3,800,448 negatives.
Adaptive tuning using the answers requires fresh evidence or a
valid sequential design.

Without class-rate assumptions, an end-to-end test could use
independent, representative whole search cohorts. Five successes
on five prespecified cohorts have probability at most \(2^{-5}\)
under a 50% null. Repeated rankings of the same integers do not
supply independent cohorts.

## Historical evidence

The replay checks the [archived GIMPS list](../../ll-prefix/primes.html.gz)
and counts prime exponents through the last confirmed rank,
82,589,933. The next known prime at 136,279,841 has provisional
rank in the saved list. It falls below the prize threshold too.

| Lower exponent | Known prime labels through rank 51 | Other prime exponents in range | One-sided 95% lower recall if every positive passed |
|---:|---:|---:|---:|
| 5 | 49 | 4,811,689 | 94.07% |
| 10,000,000 | 13 | 4,147,148 | 79.42% |
| 40,000,000 | 6 | 2,378,080 | 60.70% |

These are nested historical counts. The last column uses
\(0.05^{1/n_+}\) in the favorable hypothetical case of untouched,
representative, independent positives. Even with zero false alarms,
26 perfect independent positives would be needed to exceed the
88.8663% recall floor at this significance level. The historical
examples differ in size and prior screening, and several have
already been used in [retrospective model selection](grid_select_conditional.md).
No target-size positive controls were available. The negative
counts are raw historical opportunities before matching public
screening histories. Generating 1,497,865 new negative labels by
one full test apiece at the smallest modeled prize width would
itself cost about 105,569 T4-years.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_validation.py
~~~

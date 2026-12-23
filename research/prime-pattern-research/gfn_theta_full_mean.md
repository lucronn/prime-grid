# Occupancy of the complete shift-48 inventory

## Protocol before calculation · December 21, 2026

Use the [same 32-bit information](gfn_theta_occupancy.md#replacing-the-columns-on-a-random-slate),
including the existing conditional mean, prescribed signs, independent
fresh columns and terminal thinning. Ask whether checking the entire
6,151,504-row inventory can support a conditional lower bound within
\(4\cdot10^{-8}\) of the equal-rate independent hit probability at
nominal and .99 density. The previous sampling lemma loses its
positive coefficient once the expected count exceeds one.

* Thin mean mass to the floor T and use the power series for the
  log independent miss, with Jensen weights proportional to the
  individual marginals. Require an available coefficient above .34
  against the second moment in pair normalization, throughout
  \(0<T\le1.06\). Reprice the earlier pair, triple and four-row
  charges at the enlarged T. Reject if the total coefficient
  exceeds the available one or the matched hit loss exceeds target.
* Check small unequal and concentrated marginals by direct
  multiplication with rational exponential bounds. Include the old
  union estimate, an excessive mass and fully correlated labels as
  negative controls. Cross-check the projected floors by decimal
  exponentiation and a separate finite alternating sum. A gross
  hit requires selection, execution, proof and independent replay
  before it can count toward a prize. No estimated speed credit
  for a probability bound.

## A product estimate beyond expected count one

Once the signed information is fixed, let \(M=6{,}151{,}504\),
\(p=1.781072417990197\cdot32\rho/333192839\) for \(\rho=1,.99\).
This rounds the earlier calibrated rate down. The assumption
\(\sum_i\pi_i\ge T=Mp\) is on the entire frozen list. Independently
thin the terminal outcomes further to attain equality, retaining
the same symbols for these smaller marginals. A hit on the thinned
list implies a hit on the original list. This device is valid for
the existence event. A randomized detector using parity must bound
its success on every nonempty **actual** support, since increased
support can change a particular parity in either direction.

Let \(S=\sum_i\pi_i^2\). In the independent comparison, if every
marginal is less than one, the log miss deficit from the Poisson
approximation is
\[
 D=-\log\prod_i(1-\pi_i)-T
   =\sum_{j\ge2}\frac{\sum_i\pi_i^j}{j}.
\]
Jensen with probabilities \(\pi_i/T\) on the values \(\pi_i\)
gives \(\sum_i\pi_i^j\ge S(S/T)^{j-2}\). The ratio of consecutive
coefficients \(1/j\) is at least \(2/3\), hence
\[
 D\ge\frac{S/2}{1-2S/(3T)},\qquad
 1-e^{-D}\ge\frac{D}{1+D}
 \ge\frac{S/2}{1+S(1/2-2/(3T))}\ge\frac{S}{2}
\]
for \(0<T\le4/3\). If a marginal is one the same miss bound
holds directly since \(S\le T<2\). Consequently
\[
 \prod_i(1-\pi_i)\le e^{-T}(1-S/2).
\]
The coefficient \(e^{-T}\) in front of \(S/2\) stays above .34645
for \(T\le1.06\). By contrast, \(1-T\) from the previous sampling
argument is negative at both full-list prices.

## Repricing the signed gates

For this complete list every inclusion factor \(f_j\) is one.
Use the [same pair minor bound](gfn_theta_pair_gate.md#independent-check-at-the-original-quotas)
and [triple and four-row bounds](gfn_theta_pair_gate.md#charging-nonunit-terms-to-the-pair-budget)
on the change in miss when replacing the fresh progression
columns. The pair term uses the common divisor partition in
the upper bounds on the joint strike and log survival excess.
The pair index is taken from the primitive odd exponent vectors
of the **screened products only**. Extending their row sums
to an arbitrary enlarged interval is unnecessary for this
existence bound. The [driver](gfn_theta_full_mean.py) reuses
the integer divisor sums and the progression sieve through
40 bits with the earlier integral tail.

With z the unit cubic weight and W the weighted third-neighbor
sum, the charges are at most \(aS/2+b\), where
\[
 a\le .279595597273+\frac{1.06 W}{3(1-z)}
       <.282864196390<.283,\qquad
 b\le\frac{512}{511}\frac{z}{1-5z}\frac{1.06^4}{24}
       <7.21\cdot10^{-9}.
\]
Here the cubic excess sums over triples whose three pairs
all have unit index. The four-row remainder covers the unit
part because three rows of unit triple index give no change
by themselves. The bound permits different fixed cutoffs
and arbitrary dependence among the enabled rows in one
column through the stipulated shared lifts. Independent
columns and independent terminal decisions are essential.

Subtracting these fees, then using \(S\ge T^2/M\) with its
positive net coefficient, gives a conditional gross hit floor
\[
 G=1-e^{-T}+(e^{-T}-.283)\frac{T^2}{2M}-7.21\cdot10^{-9}.
\]

| Density | T | Equal-rate independent hit | Conditional floor, rounded down | Loss ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.052245817665 | .650847296860207 | .650847264181342 | 3.268e-8 |
| .99 | 1.041723359489 | .647153954070871 | .647153921898836 | 3.218e-8 |

For the ceiling use \((1-p)^M\ge e^{-T}(1-Tp/[2(1-p)])\)
from the log series and \(e^{-x}\ge1-x\). The rational
26th and 27th partial sums of the exponential sandwich
\(e^{-T}\). A 48-place decimal check used direct powering
of the equal marginal miss and evaluated G separately.

## Controls, scope and reproduction

The driver checked all 1,842 sorted six-row vectors with
marginals in twentieths and \(0<T\le1.05\), including 612
where \(1-T\le0\). Direct products met the rational lower
enclosure of the proposed upper bound. For 24 marginals
equal to \(1/8\), \(T=3\) violates the product estimate.
For a fully correlated common Bernoulli label of rate p
the whole-list mean still meets target yet the hit chance
is only p. This example violates the fresh-gate law.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_full_mean.py
~~~

One low-priority Apple M4 run took .12 CPU / .13 elapsed seconds,
peak RSS 24,100,864 bytes. No new physical labels or fitted
features. The information set ends at the 32-bit screen.
As in the earlier study, incorporating subsequent observations
would require the corresponding conditional model.
An interval containing this list inherits the hit floor with
no density assumption on its extra rows. False nominations
from those rows need separate control. The [one-proof tariff](gfn_theta_occupancy.md#thresholds-including-independent-replay)
still reserves 5,190,747.013 or 5,481,887.417 seconds for
fixed work, retries, proof and replay, and .0040042001
for execution risk. An aggregate evaluator and detector must
fit the remaining time and charge all error events. The hit
estimate alone earns zero time savings.

# Can adaptive partial information reorder enough fourth-power candidates?

## Protocol before checking the bounds · December 23, 2026

The [fixed-order comparison](gfn_family_four_profile.md#one-field-for-all-the-observed-powers)
leaves varying orders open. Work with synthetic probabilities for the
remaining screens after the [84.375-bit cut](gfn_family_four_marginal.md).
Use the two current quota sizes 1,548,532 and 1,564,182, at most
4,093,353 distinct rows and the public signs. Hold the eligible list
fixed. Condition on the [independent generator model](gfn_family_four_even.md)
and on fully known public marginal probabilities for the comparator.
Allow the new ranking to use one joint random signal per fresh gate,
with its law selected from previous replies. Information is free.

* Take distinct gate indices $t\ge T=2^{60}$. Require the prior
  single and pair strike bounds $1/t$ and $256/t^2$, and corresponding
  posterior bounds $D/t$ and $256D^2/t^2$ with $D=2^{20}$. Let the
  terminal coins be independent and hidden. Verify concentration of
  the log survival ratios at exponent 42. An initial estimate suggests
  under 8.75 ppm simultaneously except with probability below
  $5\cdot10^{-12}$. Audit the effect of dependence on gross success.
* Compare an adaptive selection with the same number of highest
  public marginal probabilities. Also allow fewer trials. Bound
  the expected benefit by centering the selected indicators and
  controlling the second moment of each row's survival ratio.
  Use exact prior intervals $[4,5]$ and $[4.4,4.6]$ in units of
  $10^{-7}$ as sensitivities. Check whether the narrower interval
  rules out omitting even two jobs. Distinguish this condition from
  the actual funded scores and from a post-signal bound.
* Exhaust a three-row example with three independent gates of
  sizes 4, 5 and 6, correlated strikes, adaptive binary signals
  and independent terminal coins. Use all six gate orders and all
  selected subsets. Require exact agreement between direct events
  and conditional marginals, a nonzero ranking benefit in at least
  one test, and a failure of independent substitution without
  an error allowance. Check finite concentration inputs, correlation
  and centered selection inequalities with rational arithmetic.
  Use only synthetic data and published counts. Run one low-priority
  CPU thread, offline.

## Conditional limit on avoided trials

In this model, at either quota, the extra signals can save **at
most one full test** at equal expected gross discovery probability
if every prior lies in $[4.4,4.6]\cdot10^{-7}$. Widening the range
to $[4,5]\cdot10^{-7}$ gives a ceiling of two tests. The comparator
already has the public marginal probabilities and takes the highest
ones. The alternative gets all signals and ranking work free.

| Public quota | Assumed prior range in $10^{-7}$ | Bound in test equivalents | First excluded saving | Gross probability deficit at least |
| ---: | ---: | ---: | ---: | ---: |
| 1,548,532 | 4.4–4.6 | 1.979350 | 2 | $2.61\cdot10^{-9}$ |
| 1,564,182 | 4.4–4.6 | 1.983203 | 2 | $2.07\cdot10^{-9}$ |
| 1,548,532 | 4–5 | 2.366633 | 3 | $5.71\cdot10^{-8}$ |
| 1,564,182 | 4–5 | 2.371242 | 3 | $5.48\cdot10^{-8}$ |

The quota sizes come from the two funded scenarios. The prior
ranges are extra assumptions for both sizes. A funded score
brackets a campaign calculation with supply, retries and proof
costs. It gives neither the true row probabilities nor their
order. In particular, a lower bound on a row probability cannot
serve as the upper bound used here. The funded price order could
differ from this comparator. No actual prime or cost saving is
inferred. Signals outside the probability caps below are open.

## Synthetic law and scope of adaptation

Fix an eligible list of $M$ distinct candidates with
$K\le M\le M_0=4,093,353$, where $K$ is the public quota.
The physical fourth-power family is $P=(4z^4)^{2^{21}}+1$.
Beyond 84.375 bits the remaining progression primes have
$q=1+2^{24}t$ with $t\ge2^{60}$. Use any finite set of these
indices. Condition throughout on the public screen history,
signs, prior rates and independent policy coins. Each index
represents a random gate that can exclude several candidates.
The gates are independent. Within one gate the indicators may
be dependent. For distinct rows $i,j$, let $p_{it}$ and
$p_{ijt}$ be single and joint exclusion probabilities. Use

$$
 p_{it}\le 1/t,\qquad p_{ijt}\le B/t^2,\qquad B=256.
$$

These are the [primitive-row and two-row bounds](gfn_family_four_twist.md#inventory-and-independence-checks)
under the uniform generator assumption. An inactive row at a
gate has probability zero. A row succeeds if it survives every
gate and its own hidden terminal coin succeeds. The coins are
independent of each other and all gates. Write $\theta_i$ for
this success probability before the signals, with
$0<\ell\le\theta_i\le h$. The comparator $B_0$ consists of
the $K$ largest $\theta_i$.

At each step choose an unused gate and its signal law from
past replies. Conditional on that history the reply depends
only on the new gate and fresh independent randomness. Give
unvisited gates constant replies. Require the posterior
probabilities after any possible reply to satisfy

$$
 a_{it}\le D/t,\qquad a_{ijt}\le BD^2/t^2,\qquad D=2^{20}.
$$

The signal alphabet can have any size subject to these
probability caps. They permit a different law at
every index. For a fixed transcript, the choices become fixed
and its likelihood factors over the gates. Thus conditioning
on the whole transcript preserves independence across gates
and each one retains its immediate posterior. In particular,
before the next reply the conditional expectations of
$a_{it},a_{ijt}$ are $p_{it},p_{ijt}$. The proof uses no
independence across rows. Joint signals mixing future gates or
disclosures of terminal coins need a different argument.

Permit an arbitrary ranking from the transcript and binary
success feedback. Follow the branch with every trial declared
a miss. The event of a success along this list equals discovery
before stopping on the actual outcomes. Even interleaved
queries can be simulated along that branch, without conditioning
the gate law on actual misses. Pad the list to $k=K-d$ distinct
trials, which can only increase its chance of success. The
comparison concerns this cap, averaged over the replies.

## Variation of a single row's survival probability

Write $L_i=\prod_t(1-a_{it})/(1-p_{it})$. Then
$\theta_i L_i$ is the conditional success probability. The
running product is a mean-one martingale. At a gate, suppress
the subscripts and take expectations conditional on the past.
Since $E a^2\le(D/t)p\le D/t^2$, the next multiplier has
second moment at most $1+D/[t^2(1-1/T)^2]$. Divide the
squared running product by the product of these predictable
bounds to get a supermartingale. The finished denominator is
independent of order. As $\sum_{t\ge T}t^{-2}\le1/(T-1)$,

$$
 E(L_i-1)^2\le V=
 \exp\left(\frac{D}{(T-1)(1-1/T)^2}\right)-1
 <9.095\cdot10^{-13}.
$$

For a simultaneous bound put $\rho=D/T$ and $Y=-\log(1-a)$.
The centered increment $Y-EY$ has absolute value at most
$b=\rho/(1-\rho)$. Its conditional variance is at most
$D/[t^2(1-\rho)^2]$. Convexity and the log series give
$0\le EY+\log(1-p)\le D/[2t^2(1-\rho)]$.
Set $v=D/[(T-1)(1-\rho)^2]$. The two-sided
[Freedman bound](https://doi.org/10.1214/aop/1176996452)
at exponent 42 gives a simultaneous event $G$ with

$$
 \begin{aligned}
 |\log L_i|&\le \sqrt{84v}+28b+\frac{D}{2(T-1)(1-\rho)}
             <\epsilon=8.75\cdot10^{-6},\\
 \Pr(G^c)&\le 2M_0 e^{-42}<\beta=5\cdot10^{-12}.
 \end{aligned}
$$

The first expression is below 8.740596 ppm. On $G$, all
posteriors are at most $u=10^{-6}$. For comparison the
[swap inequality](gfn_family_four_swaps.md#derivation)
applied to a single such transcript, **assuming independent
outcomes**, gives a ceiling of 27 tests at either quota:
use $\delta=(e^{2\epsilon}-1)/(1-u)$ and
$d\le K\delta/(1+\delta)$. The stronger table above averages
over transcripts and allows the stated within-gate dependence.

## Cost of replacing correlated outcomes

Condition on a transcript. Compare any chosen list with a law
in which each gate hits rows independently at the same marginal
probabilities. Replace one gate at a time as in the
[earlier dependence argument](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time).
Fix the rows surviving every other gate and the terminal coins.
With fewer than two such rows the change is zero. Otherwise
the absolute change is bounded by the sum, over remaining pairs,
of $a_{ijt}+a_{it}a_{jt}$, since an all-hit event needs both
hits on each pair. This works for lists selected after all replies.

For any other gate $s$ the actual joint survival divided by
the product of the marginals is at most
$1+BD^2/[s^2(1-\rho)^2]$. The independent version has ratio
one. Multiplying and removing the two survival terms for gate
$t$, the probability that a particular pair reaches this
comparison on a transcript in $G$ is at most

$$
 W(D)=\frac{u^2}{(1-\rho)^2}
      \exp\left(\frac{BD^2}{(T-1)(1-\rho)^2}\right).
$$

This step conditions on a transcript in $G$, so it does not
condition any unseen gates on actual success. Bound the sum by
all $M_0$ choose two pairs and drop the good-event indicator
from the remaining nonnegative hit terms before averaging.
Then $E a_{ijt}\le B/t^2$ and
$E(a_{it}a_{jt})\le (D/t)E a_{it}\le D/t^2$.
The integrated absolute error on $G$ is at most

$$
 R(D)=\binom{M_0}{2}W(D)\frac{B+D}{T-1}.
$$

For the unobserved public comparator apply the same calculation
to the prior law with $D=1$, $\rho=1/T$ and all transcripts
good. Together $R(D)+R(1)<8\cdot10^{-12}$ in absolute
probability. This allowance applies specifically to the
event of at least one success.

## Why the average comparison is tighter

Let $A$ be the adaptive list with indicators $I_i$ and
$m=\prod_{i\in B_0}(1-\theta_i)$. In the independent comparison
use hazards $g(x)=-\log(1-x)$. Before the signal, the sum for
$A$ falls short of the comparator by at least $d\ell$ since
the latter has the largest priors. On $G$, Taylor expansion
and the tangent of the concave function $1-e^{-x}$ at the
public hazard bound the gain in discovery probability by

$$
 m\left[-d\ell+
 \sum_i I_i\frac{\theta_i}{1-\theta_i}(L_i-1)
 +\sum_i\frac{h^2(L_i-1)^2}{2(1-u)^2}\right].
$$

Call the linear sum $Z$. In its unconditional expectation
replace $I_i$ by $I_i-k/M$, since $E L_i=1$. Their squared
norm is $k(M-k)/M$. Cauchy–Schwarz and the second moment give

$$
 E Z\le\frac{h}{1-h}\sqrt{k(M-k)V}
 \le\frac{h}{1-h}\sqrt{K(M_0-K)V}.
$$

The last step uses $k\le K<M_0/2$. On bad transcripts
$Z\ge-M_0 h/(1-h)$ while the actual probability gain is at
most one. Restoring those transcripts, including both
replacement errors and using $m\ge 1-Kh>1/5$, gives

$$
 \begin{aligned}
 \frac{\Pr(A\text{ succeeds})-\Pr(B_0\text{ succeeds})}{m}
 &\le -d\ell + U,\\
 U &=\frac{h}{1-h}\sqrt{K(M_0-K)V}
 +\frac{M_0 h^2 V}{2(1-u)^2}\\
 &\quad+\beta\left(K\ell+\frac{M_0 h}{1-h}\right)
 +\frac{\beta+R(D)+R(1)}{1-Kh}.
 \end{aligned}
$$

Thus matching the comparator requires $d\le U/\ell$.
The table rounds that quotient up and the deficit
$(1-Kh)(d\ell-U)$ down at the first excluded integer.
Achievability of even one saved test remains open.

## Exact finite controls and reproduction

The [replay](gfn_family_four_adaptive_rank.py) bounds all square
roots by integer squares and small exponentials by $1/(1-x)$.
It checks the tail against the positive series for $e^{42}$
through degree 90. The inequalities use rational arithmetic.

In the toy law each gate of index $t=4,5,6$ has $2t$
equiprobable states. One hits all three rows, three hit one
each and the rest hit none. A binary reply splits the states
equally. The group containing the triple hit also contains
one singleton whose identity depends on previous replies.
Here $D=2$, $B=3$. Each terminal coin is fair. All three
priors equal $1/4$. Exhausting the $8\cdot10\cdot12$ gate
outcomes and eight terminal outcomes in each of six orders
gave the following results.

* The best fixed pair succeeded with probability $107/256$.
  Adaptive pairs reached $1717/3840$, $43/96$ or $287/640$,
  depending on order. All six orders improved.
* Independent substitution changed 176 of 384 conditional
  subset probabilities. Each difference fit its pair allowance.
  All 960 subset and quota comparisons passed, as did the
  conditional marginal, moment and centered norm checks.

The single M4 run used .0524 CPU and .0525 elapsed seconds
inside Python. Including startup it used .08 CPU and .09
elapsed seconds, with 18,825,216 bytes peak resident memory.
No candidate labels or accelerator work entered this calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_adaptive_rank.py
~~~

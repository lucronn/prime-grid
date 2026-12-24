# When can two screening depths beat one?

## Protocol before the finite checks · December 24, 2026

Use the [released fourth-power grid](gfn_family_four_even_census.md)
as motivation. For n tested rows compare a common upper
survival-conditioned log hazard $h_j$ at depth j with a
primary price per row and an increasing concave screening
charge per band, including setup. Derive a lower price
bound allowing any adaptive depth and unknown attrition.
Test the pathwise bound on all shallow/deep counts up to
16 rows, clipping the hypothetical uniform count to the
available input. Check whether replacing an observed
entry count by its conditional mean can fail.

Predict that unequal primary prices permit a strict gain
from using two depths. Try four independent rows priced
1, 1, 100 and 100, budget 107. The cost to screen m rows
is 0, 3, 5, 7 or 8 in order. Use shallow prime probability
1/4, 3/16 and $2^{-22}$, double the log hazard after survival,
and choose survival to preserve marginal primality exactly.
Compare screening the two expensive rows, keeping at most
one survivor and testing both cheap rows shallow, with the
best strategy required to use one terminal depth. Include
the option of deciding that depth after seeing screen
outcomes but before the first full test. Allow adaptive
interleaving, immediate stops, choice of subsets, and pay
only the incremental cost of increasing total screen count.
Enumerate Bellman optima both with and without the uniform
depth restriction. Reject the counterexample if none of the
three policies beats uniform. Check budgets around the
crossing at 3/16 and repeat with all prices 1 at budget 4.

This is a finite probability model with free external proof
overhead. No target labels, unseen outcomes, timing data
or device allocation. Use exact rational arithmetic on one
low-priority thread. No ranking, training or fitted predictor.

## A bound even for adaptive schedules

On a realized all-miss path write $n_j$ for the number of
distinct primary tests ending at depth j, $h_j>0$ for an
upper bound on the conditional negative log miss rate there,
and $H=\sum_j n_jh_j$. Assume a primary costs at least p.
Let $C_l(m)$ lower-bound the total cost of band l when it
covers m distinct rows out of N. Require a nondecreasing
concave function on $[0,N]$ with $C_l(0)=0$. This allows
a fixed positive charge on activation. The charge may
incorporate a cost proportional to the square root of active
area if the axis-work model warrants it.

For $H>0$, set $x_j=n_jh_j/H$. All rows tested at depths
$j\ge l$ have passed band l. Its entry count is at least

$$
\sum_{j\ge l} n_j\ \ge\
\sum_{j\ge l} x_j\min(N,H/h_j).
$$

The missing weight is placed at zero. By concavity the
primary and screening cost on that path is at least

$$
\sum_j x_j\left[p\,H/h_j+
 \sum_{l\le j} C_l\big(\min(N,H/h_j)\big)\right].
$$

Taking the cheapest bracket gives a lower bound, allowing
all failed rows to be identified for free. The clipping
keeps infeasible comparison depths from invalidating Jensen's
inequality. This does not establish that a uniform policy
can attain the bracket. To account for unequal prices $p_i$
replace p by any $\lambda\ge0$ and subtract
$\sum_i(\lambda-p_i)_+$ once. Every distinct test incurs
its own price, and the correction grants every possible
discount even if that row never survives.

A hard budget bounding H by $H_{\max}$ on every all-miss
path bounds gross success by $1-\exp(-H_{\max})$. Generate
the transcript with the actual conditional observation laws
given prior misses and force every test to miss. Its true
probability of carrying all misses is weighted by the
product of the conditional test miss probabilities. Each
product is at least $\exp(-H)$. This argument permits
adaptation but requires hazard caps valid even **after**
all prior observations. A statement about average priors
alone is insufficient.

### Charging stochastic attrition

Suppose one can also bound conditional survival at the next
band by $s_l$ given the whole preceding history, with
$s_l v_l\le v_{l-1}$ for positive credits $v_j$. Take
$h_j\le Rv_j$. One example uses $v_j$ equal to the prime
probability, $s_l=v_{l-1}/v_l$ and
$R=\max_j[-\log(1-v_j)]/v_j$. This avoids confusing a
probability with its log hazard.

For an entered batch of m rows the expected terminal
log-hazard mass Z of its tested descendants is at most
$Rm v_{l-1}$, conditional on the information at entry.
Indeed after each gate the sum of credits still available
and credits already used is a supermartingale. Omitting a
row only lowers it. If $H\le M$ on all paths, also $Z\le M$.
Put $d_l=\min(N,M/(Rv_{l-1}))$. The chord from 0 to $d_l$
and monotonicity give

$$
 C_l(m)\ge C_l(d_l)\,E[Z\mid\text{entry}]/M.
$$

Sum over batches if each pays its own fee, or take a single
batch declared before observing the band's results. Under
these assumptions, with $H_*$ the required log hazard, the
hard budget must be at least

$$
 H_*\min_j\left[\frac{p}{h_j}
              +\sum_{l\le j}\frac{C_l(d_l)}{M}\right],
$$

since $E H\ge H_*$ by Jensen. A cheap initial cap M is
budget times $\max h_j/p$. The previous pathwise bound can
tighten it. Pooled fees charged retroactively on an adaptive
entry count require another argument. In the tiny geometric
control the expected fee is $219/64$, below $439/128$ at
the mean count. An unconditioned attrition fraction cannot
be substituted path by path.

## The same cohort with deterministic fractional retention

In a second comparison suppose U rows already at $b_0=82$
retain the deterministic fraction $r_j=b_0/b_j$ at terminal
depth $b_j$, including in every chosen price class.
Model a surviving row's hazard as $\kappa_i b_j$ with any
fixed positive $\kappa_i$. Assume every retained fraction
is tested. The original row's total hazard contribution is
then always $\kappa_i b_0$. This is a fractional population
calculation. Real gate outcomes are integer and random.

Let c denote the price of testing a row, J its assigned
depth index and $q_l=\Pr(J\ge l)$ for a uniform original
row. The price range is $\Delta c$. Compare with a lottery
over uniform schedules on the **same input cohort** with
the same depth frequencies. All have the same hazard. The
lottery's primary bill minus that of the assignment is

$$
-U\operatorname{Cov}(c,r_J)
=U\sum_l (r_{l-1}-r_l)
   \operatorname{Cov}(c,\mathbf 1_{J\ge l})
\le U\Delta c\sum_l (r_{l-1}-r_l)q_l(1-q_l).
$$

The last inequality follows by subtracting the conditional
means above and below each cut. A half-and-half split at
the two extreme prices and depths attains the covariance
bound. Without setup this limits any price-sorting benefit
to $U\Delta c(1-r_{\rm last})/4$.

At each active band l a common setup $a_l$ costs
$a_l(1-q_l)$ more in the mixed assignment than in the
lottery. A concave variable charge for the fraction sent
also has nonnegative excess. Consequently

$$
 a_l\ \ge\ U\Delta c(r_{l-1}-r_l)
$$

at every band suffices for at least one uniform depth to
match or beat the mixture. This proof allows randomization
over assignments, with the same fixed starting cohort and
price distribution. Sorting only works through price
dispersion. Whole-cohort changes, differing class retention,
a change in the terminal-rate law or a more-than-proportional
reduction of variable work may change the comparison.

### What the fourth-power tariff permits

The [exact replay](gfn_family_four_selective_exchange24.py)
uses the [step prices](gfn_family_four_even_order_check.py)
at the [static B multiplier](gfn_family_join_warm.md)
$492295285250/489359784594$ and the
[per-span checkpoint bill](gfn_family_four_even_margin.md).
The upper length ranges between 332,192,594 and 333,190,935,
the lower span count is 316 or 317 and the radix valuation
is 2 through 26 by fours. The step price is affine in
length for fixed span count and valuation. Check both
length endpoints even when a combination is infeasible.
The arithmetic range is below 9,774,249.209 ms and the
checkpoint range is 246,950.071906 ms. Maximizing over
ambiguous counts or taking a running maximum in price order
does not increase this range. Thus $\Delta c<10,021,199.281$
ms. Common additive per-test fees drop out.

Use the [three-bit setup floor](gfn_family_four_trio_price.py)
of 353.919623 ms per activated group of 64 windows. On
the [49 supported ticks](gfn_family_four_filter.md) the
first optional sixteenth-bit step covers at least 47,538,611
complete groups. For $U=2,000,000$ that step allows a spread
of 11,045,512.241 ms. The other 47 steps allow more. The
test passes up to 2,204,429 initial rows. The approximation
$4,093,353\cdot40/82=1,996,757.56$ illustrates the scale of
U. The public 40-bit count by itself gives no 82-bit
retention guarantee. Even waiving every setup entirely
allows only **5.603871 T4-years** of price-sorting benefit
at two million 82-bit rows and a final depth at most 85.

There is also a bound for any whole-window endpoints.
Here $b=46+\log_2W$ with $W\ge2^{36}$. The change in r
over any 64 consecutive windows is at most
$64/(82\cdot .69\cdot2^{36})$ by differentiation and
$\log 2>.69$. At $U\le2,000,000$ the dispersion coefficient
for a whole group is below 329.904 ms. Each group after
the first pays setup excess $a(1-q_{\rm first})$, where
$q_{\rm first}$ is the fraction reaching its first window.
This covers the entire preceding group's dispersion because
$q_l(1-q_l)\le1-q_{\rm first}$ there. Only the last active
group remains uncovered, with $q_l(1-q_l)\le1/4$. Thus
**less than 82.476 ms** of possible advantage survives
across the entire fractional schedule. If every depth ends
at a group boundary each active group's own setup suffices,
leaving zero. The initial $2^{36}$ boundary is aligned to 64.

All these comparisons require the same cohort to be
affordable and admissible at the comparison depths. They
cover the additive bill and any common fixed proof and
replay costs. Nonlinear retry grants, integer rounding,
quota-dependent incident probabilities, availability of
whole axes, and real survival variation require separate
control for an end-to-end claim.

## Why a general uniform-depth theorem fails

Let the probability of primality be p before an optional
screen and $d=1-(1-p)^2$ on survival. Each row independently
passes with probability $s=p/d$ and then wins with
probability d. A failed screen always identifies a composite.
The log hazard thus doubles exactly on passage. Count
each screen by the total incremental tariff declared above.
Maximize recursively over screening one available shallow
row, testing a row, and stopping. Conditional on test failure
the other rows keep their laws. For the uniform comparator
the first full test locks the terminal depth of all further
tests. This grants all observations before that choice.
Randomization cannot increase the maximum at a state.

At prices 1, 1, 100, 100 and budget 107, screen the two
expensive rows, test at most one survivor and test both cheap
rows shallow. Success is $1-(1-p)^2[1-d(1-(1-s)^2)]$.
The Bellman calculation agrees that this is optimal at
all three planned probabilities and always beats uniform.
At $p=3/16$ mixed achieves $30831/59392=.5191103$ versus
$1899/4096=.4636230$. In fact 105 suffices by screening
one expensive row and using its peer shallow on a failure.
The first budget reaching half is 109 for uniform.

The original all-one-price control ties at a budget of
four. A follow-up with four equal prices of four exhibits
an integer effect even with identical candidates. At
budget 15 screen one row, test it deeply on passage and
test two others shallow. On failure test three shallow.
The best uniform policy can sometimes afford to screen
a fourth row after other screens fail. Exact maxima are

| Budget | Uniform terminal depth | Mixed depths |
| ---: | ---: | ---: |
| 14 | 1899/4096 | 25263/53824 |
| 15 | 1702515/3444736 | 30831/59392 |
| 16 | 36975/65536 | 36975/65536 |

The mixed half-chance cap drops 6.25% from 16 to 15
in this toy experiment. With a large homogeneous cohort
the fractional calculation has no such gain. The gate
comparison passed 456 pathwise cases and 486 fractional
assignments, including zero and positive activation fees.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B gfn_family_four_selective_exchange24.py
~~~

One low-priority M4 thread. Final run .07 CPU / .10 wall
seconds, peak RSS 18,563,072 bytes. Pilots and earlier checks
added .15 CPU seconds. Zero GPU and cloud usage. These
are model bounds and exact finite tests. No lower full-test
quota or reduction to the [working 93,490.705158 T4-years](gfn_family_intervals.md#recount-of-the-existing-schedule)
follows. The next decisive comparison would include stochastic
finite stock with actual terminal pricing and bounded retries
before considering a timing trial.

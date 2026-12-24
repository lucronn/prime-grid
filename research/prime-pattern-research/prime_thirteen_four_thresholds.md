# How much can changing the cutoff rescue the 13-point rankings?

## Protocol before optimizing thresholds · December 24, 2026

A half-list can hide an advantage restricted to another
fraction. Give the [13-point spacing rules](prime_thirteen_four_gaps.md)
and the [early-sign table](gfn_family_four_early_words.md)
every possible cutoff in either direction. Allow random mixtures
of these policies. Charge one full test per selected row and
give away all ranking costs, including the early power. Find
the most full tests this could have saved **on the observed
panels**, even with knowledge of every outcome. This is a
retrospective bound on a class of policies, with no inference
from a fitted maximum to future primes.

Use the [published inventory and reduced proofs](gfn_family_four_yield.md).
Keep the old sign training rows at n = 2, odd zero-based source
indices. Reproduce the table digest. Evaluate n = 2 on indices
2, 4 and 6 modulo eight and n = 4 on multiples of eight.
Use the same 14-bit screens as before. Verify the positive
digests. Rebuild neighbors within each evaluation list,
trimming six centers per end for all three scores. Require
disjoint seeds and odd parts between the three sets. These
outcomes appeared in earlier studies. No new target labels.

Use span, normalized mirror discrepancy and descending
trained sign score. Use the same height and valuation strata
as before. Break ties by one PCG64 shuffle per stratum in
ascending stratum order with seed 20261224400+n. Reverse
each complete order to test the opposite direction. Assign
one common quantile to all strata, sampling the fractional
last row in expectation. Mixture weights are common to the
strata. For the pooled diagnostic keep each panel's rankings
separate and apply the same policy to both. Weight each
known prime equally.

Use recall $1548532/4093353$ as a scale comparison from
the [fourth-power quota](gfn_family_four_roots.md) and the
[40-bit supply](gfn_family_four_even_census.md). This is the
fraction of positives expected under uniform selection at
that quota if the entire supply were available. Also report
5%, 50% and 99% recall. Optimize for each panel and both
together. Compare the two geometric scores alone with all
three scores. Certify every result with integer inequalities
at every slope change and direct evaluation at the touching
thresholds. Check small examples by exhaustive two-point
mixtures. No winner from this ceiling alone can change
the search queue. Run offline with one low-priority thread.

## Follow-up fixed after the first ceilings

The optimistic pooled saving at the comparison quota was
.66721% from spacing and .98143% with signs. The latter
used the **reverse** of the learned sign ranking. At this
single recall, transfer each of the two fitted mixtures
from n = 2 to n = 4 and vice versa. Keep both fractional
cutoffs and the mixture weights fixed. Compare hits with
the matched uniform mean at the same test fraction. Use
the exact conditional variance under uniform assignments
of each stratum's positive count to its ranks. Require
positive net savings and a three-standard-deviation excess
in both directions before investigating a family further.
These diagnostics reuse public outcomes.

Also ask for the smallest added price on each rejected
sign row that places both sign curves under the spacing
certificate at that recall. In units of one full test,
use $(v-1)/(162n)$ as a conservative prefix charge, with
$v=n(2+4v_2(z))$. Continue retained rows for free from
that prefix. Keep all other feature costs free. Average
by row, and for the pool use the smaller of the two
panel averages as an additional check. Verify the charge
by integer comparisons at all sign breakpoints.

## Results on the observed ranks

With full knowledge of all 43,558 primes, the best common
policy at the comparison recall saves at most **.66721%**
of expected tests using spacing alone. The ceiling rises
to **.98143%** with free signs. These maxima include using
the *opposite* of the original rankings. They describe the
room to fit these data, including chance variation.

| Power | Eligible centers | Proven primes | Largest stratum |
| --- | ---: | ---: | ---: |
| 2 | 442,183 | 34,846 | 4,297 |
| 4 | 220,978 | 8,712 | 2,183 |
| Both | 663,161 | 43,558 | 4,297 |

The table gives the greatest possible percentage reduction
in expected full tests versus matched uniform selection at
each recall. Each column has its own optimized mixtures.
“All” allows either direction of all three scores.

| Recall | 2 spacing | 2 all | 4 spacing | 4 all | Pooled spacing | Pooled all |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5% | 2.55419% | 2.55419% | 6.64783% | 6.64783% | 2.81518% | 2.92954% |
| 37.830405% | 0.85120% | 0.99657% | 2.05558% | 2.05558% | 0.66721% | 0.98143% |
| 50% | 0.65464% | 0.86112% | 1.87420% | 1.87420% | 0.54904% | 0.90922% |
| 99% | 0.06099% | 0.09137% | 0.16516% | 0.16516% | 0.04607% | 0.08043% |

At the comparison recall the pooled spacing solution uses
the least symmetric windows first, mixing cutoffs 114/3556
and 1215/2957 with .907322 weight on the second. It selects
37.577996% of the rows in expectation. The free-sign
solution uses that first cutoff and the lowest learned
scores first at 3003/4297, with .513695 weight on the
second. It selects 37.459124%. The exact certificates give
the following points. Divide the last two columns by the
denominator to obtain test fraction and expected hits.

| Policy | Denominator | Test numerator | Hit numerator |
| --- | ---: | ---: | ---: |
| Both, reverse mirror | 3,556 | 114 | 5,174,898 |
| Spacing, reverse mirror | 2,957 | 1,215 | 53,263,506 |
| All, reverse sign | 4,297 | 3,003 | 131,918,048 |

At 5% recall the larger apparent percentages come from
targeting a smaller group and foregoing 95% of the known
primes in expectation. At 99% recall even the best
pooled policy with free signs saves only .08043%.

## Certificate for all cutoffs

Let $t$ be a common cutoff in $[0,1]$. For a stratum of
size m take the first $\lfloor mt\rfloor$ rows and sample
the next row with probability $mt-\lfloor mt\rfloor$.
This selects fraction t in expectation in **every**
stratum. A known prime with zero-based rank r contributes

$$
h(t)=\min(1,\max(0,mt-r))
$$

expected hits. Sum this over the H known primes for each
ranking. The only possible bends occur at $r/m$ and
$(r+1)/m$. Each bend adds or removes a slope m and
adjusts the intercept by $-r$ or $r+1$. A sweep gives
the whole curve. The pooled sum uses each row's original
stratum size and rank.

For a target recall R the [replay](prime_thirteen_four_thresholds.py)
finds a straight line $(a+bt)/d$ above every hit curve
with $b,d>0$. With bend coordinates written as
$(x/e,y/e)$, the certificate checks $dy\le ae+bx$ in
integer arithmetic at **every** bend and both endpoints.
Between bends this follows by linearity. Hence every
mixture attaining at least RH expected hits has expected
test fraction at least

$$
t_*=(dRH-a)/b.
$$

Two points on the line with hit counts bracketing RH
attain that fraction by randomization. The code rechecks
both directly from the individual ranks and verifies the
mixture identity by rational arithmetic. Floating point
proposes an order and contacts. Integer tests check the
order, arithmetic range and final bound. Six small cases
also agree with exhaustive two-point optimization.

Uniform selection needs fraction R, giving a maximum
fractional saving $1-t_*/R$. This measures expected full
tests at equal expected recall. Keeping the same expected
number of positives can still change the probability of
finding at least one. A mixture chooses among complete
ranking policies. A score built from their interaction or
a different threshold per stratum lies outside this bound.

## Price of computing the signs

Normalize a complete candidate test to one unit. At the
reduced powers, $z<2^{40}$ gives $n\log_2(4z^4)<162n$.
Use the number of main squarings as a price proxy. Even
allowing free continuation for a positive selection,
computing the early power on a rejected row costs at least
$(v-1)/(162n)$ on this scale. This approximation assumes
equal prices per squaring. Real device times, arithmetic
for the signs and variable test weights would need separate
measurement.

Since v is fixed in each stratum and every stratum retains
fraction t, a sign policy uses at least $t+p(1-t)$ units
per input for mean prefix charge p. Take the supporting
line of the spacing optimum above. Both sign rankings are
dominated by the same line in the cost coordinate if

$$
p\ \ge\ \max\left(0,\ \max_{x<e}
\frac{dy-ae-bx}{b(e-x)}\right)
$$

over their bend points. This follows by substituting the
charged cost for t. At $x=e$ every ranking takes every row,
a point already covered by the spacing certificate.
The code compares all these fractions by integer cross
products. Since the spacing solution remains feasible,
passing this check proves the exact combined optimum at
that recall under the proxy.

| Panel | Charge sufficient to remove all sign benefit | Conservative prefix charge |
| --- | ---: | ---: |
| 2 | .59142% | 5.32451% |
| 4 | 0% | 5.48377% |
| Pooled | .76843% | 5.32451% |

Even the smaller panel-average charge exceeds the pooled
threshold by a factor of 6.9. After charging the prefix,
the pooled ceiling at the comparison recall is therefore
**.66721% for all six rankings together**. This allows
any choice of cutoff after seeing all outcomes. The
result uses the observed reduced numbers and the specified
rankings and price model.

## Transferring the fitted cutoffs

Let $p_i$ be a row's probability of selection after mixing
both fixed cutoffs. Within a stratum of size m containing
h primes, random placement of those h labels gives mean
$h\bar p$ and variance

$$
\frac{h(m-h)}{m(m-1)}\sum_i(p_i-\bar p)^2
$$

for the expected hit count. Singletons contribute zero
variance. Sum these quantities assuming independent
strata. This conditions on the trained policies and measures
variation under reassignment of the outcome labels.
Shared grid factors may induce dependence. Hits here are
probability-weighted, so fractions are expected. Savings
compare the cost with the uniform cost for the same
expected number of primes on the destination panel.

| Fit → evaluation | Choices | Hits | Matched mean | SD | Deviation in SD | Free saving | Charged saving |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 → 4 | Spacing | 3,234.62 | 3,267.73 | 29.44 | −1.125 | −1.0235% | −1.0235% |
| 2 → 4 | All | 3,261.57 | 3,262.94 | 29.87 | −.046 | −.0419% | −1.4600% |
| 4 → 2 | Spacing | 12,919.90 | 12,911.41 | 70.79 | +.120 | +.0657% | +.0657% |
| 4 → 2 | All | 12,919.90 | 12,911.41 | 70.79 | +.120 | +.0657% | +.0657% |

On n = 4 the hindsight optimum used only spacing, so its
two transfers are identical. The signs were trained once
on 587,518 separate n = 2 rows. Neither family meets
the transfer criterion. Retire cutoff tuning on these
scores. The ordinary 13-prime line inspired the features.
These labels concern small fourth-power candidates, and
the target exponent's terminal outcomes remain unknown.

## Reproduction

Build the [two inventories](gfn_family_four_even_census.md#replay)
and use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe prime_thirteen_four_thresholds.py live.bin
probe prime_thirteen_four_thresholds.py check-live.bin
~~~

| M4 run | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Original ceilings | 52.04 | 52.52 | 344,801,280 |
| Repeat with price and transfer checks | 49.42 | 49.75 | 351,436,800 |

The second run used the separately generated inventory.
All six rank digests, both row and hit counts, and all
24 solutions including their contacts and weights matched.
The code checks the frozen survivor and prime digests on
each run. In the repeat, recovering the two prime lists
took 20.50 and 12.21 CPU seconds, training took 5.84 and
ranking took 4.35 and 4.24. Both runs used a single
low-priority thread offline. No GPU time or search credit.

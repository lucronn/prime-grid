# Can a cheaper sieve validate a powerful ranking?

## Protocol · December 21, 2026

The [finite count study](gfn_count_capacity.md) required
a change in the aggregate counts of prime increments
between 44 and 65,536 bits. Those counts are inaccessible
at the annual budget. Measure the smallest change this
would force on data that might actually be collected.
All experiments below are information bounds for
hypothetical selectors. No prediction rule has been
given access to real prime labels at physical scale.

1. Keep the [3,271,642 observed 44-bit survivors](gfn_progression_holdout.md#holdout-results)
   and the prior and gross objective in the
   [one-winner comparison](gfn_late_window.md#one-independently-verified-winner).
   Give the observer every modeled increment in
   the band from 44 to b on every row. First permit
   arbitrary joint selection from iid rows. Require
   the observed sieve and the whole ordering together
   to have the same law as a uniform independent
   ordering. Find the maximum discovery chance and
   the first b for which the objective forces a
   detectable departure. Include a direct exact
   test on small finite populations.
2. Add the transfer assumption that the positions
   of the X increments through 65,536 remain iid
   log-uniform conditional on X after selection.
   Thus the visible count Y is a binomial thinning
   of X. Independent pilots suggest that an oracle
   reaching the 11-job goal could alter the visible
   count distribution by less than .001 in total
   variation through the quarter-band cutoff. Test
   b=48,64,79, \(83+\log_2(5/4)\), 128 and 256.
   Require primal witnesses, finite-inventory lower
   bounds and independent calculation.
3. Build a stricter alternative using independent
   classifications across rows. Tag all primes,
   choose purity .074 and retain every tagged row
   up to quota 11 by uniform priority. Check the
   gross target at both endpoint heights under the
   nominal and .99 masses. Minimize the chi-square
   discrepancy at b=48 and the quarter endpoint.
   Charge the full marked and unmarked population
   in the test. Bound power at size .05 for one
   inventory and the number of independent inventories
   required for .80 power. The two classifiers may
   differ by b. Check also one fixed rule across
   nested bands. If the maximum guaranteed power at
   both cutoffs is below .20, retire validation by
   this diagnostic alone for such unrestricted scores.
4. Use 256-bit or higher directed arithmetic for
   the physical numbers. No GPU allocation, large
   physical calculation or claim of calibration.
   Include a positive control where a changed
   intensity persists throughout the observed band.

### Follow-up after the count and power pilots

The prime-researcher obtained a dependent-position
counterexample through 256 bits with uniform single
positions conditional on X in both tag classes.
Test the following sharper conjecture. For a fixed
independent classifier with all primes tagged and
purity U, exact invisibility extends to the elementary
limit \(44/b=U\) in the ideal Poisson model.
At this endpoint assign every positive count
\(Y=j\ge9\) to \(X=j\), balance that X row with
Y=1 and fill X=7,8 from the remainder. Verify every
cell cap including the infinite tail. Optimize U
using the gross target across all four scenarios,
then test the adjacent integer depths and the
.074 classifier. Check the construction with a
second implementation before using it.

Also check the endpoint against any iid continuous
scalar score ordered from small to large and
independent of visible records. Its conditional
prime probability is at most \(44/b\) everywhere.
Test whether the step function saturating this
bound on the earliest possible interval dominates
all competing score distributions conditional on
the prime indicators. This extension uses a single
fixed ordering rule, with random tie breaking.

## Joint ranking with no transfer assumption

Use \(N=3271642\) independent inventory rows, a
gross objective \(T=.504091771761\), and a list
of k distinct rows, extended to a full ordering.
With binary outcomes the list is the order taken
on the all-miss path. The hidden state can contain
the answer. The observer gets the full ordering
and **every** modeled increment from 44 to b on
every row. The null orders uniformly, independently
of the records. This experiment compares laws of
hypothetical oracles. Computing such an ordering
from the labels would already require solving the
search.

Let \(p_b\) be the [conditional singleton rate](gfn_size_conditioning.md#conditioning-on-total-size),
\(\pi=\delta p_{44}\), \(\delta\in\{1,.99\}\).
The stress moves missing prime mass to composites
with no increments through 65,536. A row is clean if
its visible record is empty. Its probability is
\(s=p_{44}/p_b\), essentially \(44/b\). All primes
are clean. Given the entire record, its \(M=m\)
clean rows independently carry prime probability
\(\pi/s\). The occupation probability and the chance
that a uniform list intersects the clean rows are
\[
 O_m=1-(1-\pi/s)^m,\qquad
 A_m=1-\frac{\binom{N-m}{k}}{\binom Nk}.
\]
The largest gross discovery probability compatible
with the null joint law is exactly
\[
 V=E\min(O_M,A_M),\qquad M\sim{\rm Bin}(N,s).
\]
To see the upper bound, success requires both events.
Couple the two events with the maximum possible
intersection. Conditional on the list intersecting,
draw its number of clean slots from the positive
part of the hypergeometric law. If occupied, put a
uniformly chosen prime into those slots, filling
the rest by sampling other clean rows uniformly.
Averaging over the prime indicators makes the
distinguished row uniform among the clean ones.
Thus every clean subset of the given size has equal
probability. Fill the dirty slots uniformly, use
uniform choices in all other strata, and randomly
order both the list and its complement. This realizes
the bound even when the entire permutation is revealed.

For \(T\le E O_M\), the least possible total variation
(TV) from the null on these joint observations is
\((T-V)_+\). Moving the conditional chance of a
clean intersection by h costs at least \(|h|\) in
conditional TV and buys at most that much discovery
probability. Conversely the same construction allows
any increase up to \((O_m-A_m)_+\) at exactly its
TV price, keeping the choices uniform within either
stratum. The record marginal is fixed. The
[exact enumeration](gfn_rank_visibility.py) verified
the null, intermediate and saturated choices for
102 conditional laws, enumerating every marked set
and selected subset on four or five rows.

### Numerical boundary

If \(\pi/s\le1-(1-1/N)^k\), then for all m
\[
 1-A_m\le (1-m/N)^k\le(1-1/N)^{mk}\le1-O_m .
\]
This holds through 512 bits for all four scenarios
and k=11,12,13. Full occupancy, .533173508 to
.537823780, can be attained while the ordering looks
exactly random against the joint record.

Near the opposite boundary, \(V\le E A_M=1-(1-s)^k\).
For \(m_0=\lceil N(s+.01)\rceil\), verify
\(m_0\log(1-\pi/s)<k\log(1-m_0/(N-k+1))\).
Since \(\log(1-m/(N-k+1))/m\) decreases and
\(1-A_m\ge(1-m/(N-k+1))^k\) in this range,
\(O_m\ge A_m\) through \(m_0\). The error in using
the upper bound is below \(\exp(-2N(.01)^2)<10^{-284}\)
by Hoeffding. The check covers the two adjacent depths,
4,096 and 65,536. Revealing more increments cannot
improve the optimum under exact invisibility.

| k | Last integer b admitting T | V there | V at b+1 | Required TV at 4,096 | At 65,536 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 712 | .504251787 | .503747775 | .392074208 | .496731260 |
| 12 | 775 | .504106868 | .503645095 | .382535334 | .496064815 |
| 13 | 837 | .504412343 | .503985595 | .373098929 | .495398817 |

All four scenarios agree to the displayed digits.
A positive TV lower bound only asserts a distributional
difference. It gives no guarantee of high power in one
inventory. As a positive control choose all 11 rows
clean through 65,536, including a prime when possible.
There are 2,196.537 such rows in expectation and the
exponential moment at −4 bounds shortage by
\(8\cdot10^{-920}\). At the quarter endpoint
\(b_q=83+\log_2(5/4)\) the all-clean event has
null probability \(s^{11}=.000890486\), compared to
.383995231 at 48 bits. This extreme oracle would be
easy to detect at the deeper cutoff.

## Cost of assuming independent locations

Now use the ideal process with independent increments
of intensity \(dt/t\) over [44,65536]. Denote the
full count by X, its mean by \(\lambda=\log(65536/44)\),
and its probabilities by \(P_x\). Conditional on X,
retain iid log-uniform locations **after** selection.
The visible count Y then has kernel
\(K_{xj}=\Pr({\rm Bin}(x,p)=j)\) for
\(p=\log(b/44)/\lambda\), with reference
\(q_j=\Pr({\rm Pois}(\lambda p)=j)\). All visible
positions given Y are ancillary under this assumption.

This approximation has a small explicit error inside
the size-conditioned prior. Given the full point
pattern through d=65,536 with sum z and X below 180,
the ratio of conditioned to ideal pattern densities
is
\[
 \frac{\omega((H-z)/d)}{\omega(H/44)} .
\]
Indeed the residual sum has density
\(\exp[-\log(H/d)]\,\omega((H-z)/d)/d\) at \(H-z\),
and the full density is \(\omega(H/44)/H\).
Both arguments exceed 100. The [factorial bound](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals)
gives relative error at most
\(2/(101!\exp(-\gamma)-1)\). Add the ideal
Poisson tail starting at 180 by charging the positive
part of ideal minus conditioned measure. Marking the
same probability \(\pi\) of primes inside the empty
pattern preserves this TV bound. The product bound
for the entire inventory is **below \(1.24\cdot10^{-153}\)**.
Applying the same randomized rule to the two priors
cannot increase TV. Exact equalities below refer to
the ideal process. The estimate says nothing about
the accuracy of either prior for real integer bases.

### Least visible marginal signal

Sample a uniformly random slot of the selected
11-list over all inventories. Its full count law y
must satisfy
\[
 y_0\ge a=T/11,\quad 11y_x\le NP_x,\quad
 \sum y_x=1,\qquad r_j=\sum_x y_x K_{xj}.
\]
The first inequality follows because success requires
a selected zero. Minimize TV of r against q.
The [directed calculation](gfn_thin_test.py) uses
the following positive-X support S, matching cells J
and positive excess cells E. It fixes \(y_0=a\)
and solves the normalization and \(r_J=q_J\) equations.
All weights fit their supply. All signs are checked,
including the negative tail beyond the last support.

| b | S | J | E | Minimum TV, rounded |
| ---: | --- | --- | --- | ---: |
| 48 | 6,7,13,14 | 0,1,2 | 4–8 | .000000102835 |
| 64 | 6,7,14,15 | 0,1,2 | 4–10 | .000047113314 |
| 79 | 6,7,15,16 | 0,1,2 | 4–13 | .000346973406 |
| \(b_q\) | 6,7,16,17 | 0,1,2 | 4–14 | .000519911298 |
| 128 | 6,7,14 | 0,4 | 2,5–10 | .004774344523 |
| 256 | 5,6,11,25 | 3,4,9 | 0,2,5,6,10–25 | .015638712818 |

For a dual certificate set f=1 on E and zero off
\(J\cup E\). Solve for \(0<f_j<1\) on J and c
by imposing \(K_x f=c\) at every x in S. The checks
give \(f_0>c>0\) and \(K_xf\ge c\) on integers
1 through 77. Beyond that range use nonnegativity.
Thus
\[
 {\rm TV}(r,q)\ge a f_0+(1-a)c-qf
 -c(N/11)\Pr(X\ge78).
\]
The first three terms equal the displayed witness
distance. The tail charge is below \(5\cdot10^{-46}\).
This uses the physical inventory size even for
extremely rare counts.

For iid inventory rows let G require eleven copies
of every positive support value except 25. Each has
expected count over 2,900 and \(\Pr(G^c)<10^{-1200}\).
On G choose one prime with conditional probability
\(T/\Pr(G\cap\{\text{occupied}\})\) when occupied.
For the 256-bit row also choose one count-25
candidate, when present on G, with probability
\(11y_{25}/\Pr(G\cap\{\text{25 present}\})\).
The denominator exceeds .42. Both draws fit,
including when both succeed. Fill remaining slots
from common nodes in proportion to their y weights
using distinct candidates. Use arbitrary distinct
rows on the exceptional event. This achieves at
least T and changes the intended marginal by at
most \(\Pr(G^c)\). Selections use counts and prime
labels alone. One-slot TV cannot by itself establish
a power bound on tests using the whole population.

## Power using every row and every tag

Consider iid rows and an oracle tagging all primes,
at frequency \(t=\pi/U\), with prime purity U=.074.
Its law y for X among tags has \(y_0=U\) in the
witnesses. It tags each positive-count row with
probability \(ty_x/P_x\) and no empty composite.
Choose at most 11 tags by uniform priority. For
\(J\sim{\rm Bin}(N,t)\), gross success is
\(1-E(1-U)^{\min(J,11)}\). This accounts for a
possible shortage even though the quota is small.

| Height in bits | Density | Mean tags | Gross success |
| ---: | ---: | ---: | ---: |
| 332,192,807 | 1 | 10.429851 | .508798922415 |
| 332,192,807 | .99 | 10.325552 | .506536699634 |
| 333,192,839 | 1 | 10.398547 | .508126285960 |
| 333,192,839 | .99 | 10.294561 | .505852844787 |

Fix the tag frequency and maximize the difficulty of
detection by minimizing \(C=\sum_j r_j^2/q_j-1\)
among feasible count laws with \(y_0\ge U\). Define
\(G_{xz}=\sum_j K_{xj}K_{zj}/q_j\).
Solving \((Gy)_x=\eta\) on the positive support
with \(y_0=U\) and normalization gives the following
witnesses. The displayed masses are rounded.

| b | Positive nodes | Respective masses | C |
| --- | --- | --- | ---: |
| 48 | 7,8,18,19 | .368765883, .530765276, .024252877, .002215963 | \(5.7892797461\cdot10^{-8}\) |
| \(b_q\) | 7,8,15,16 | .494365424, .378208898, .040319592, .013106086 | .000124910061 |

Maximum positive-count tag probabilities are below
.000210 and .000028. Verify \((Gy)_0>\eta>0\)
and \((Gy)_x\ge\eta\) through 77. For any competing
law expand the quadratic about y. Its second-order
term is nonnegative. Nonnegativity of Gy above 77
then bounds any improvement by
\(2\eta\Pr(X\ge78)/t<10^{-45}\). The independent
agent used a numerical support solve followed by
rational weights with denominator \(10^{12}\).
The resulting C values agree to the figures shown.

Under the null the same tag frequency is independent
of the record. For each j write \(v_j=r_j/q_j\).
The tagged likelihood ratio is \(v_j\), the untagged
ratio \((1-tv_j)/(1-t)\). Thus the joint chi-square
for all N labeled rows including their untagged
records is
\[
 D=\left(1+\frac{tC}{1-t}\right)^N-1 .
\]
Cauchy–Schwarz applied to a level \(\alpha=.05\)
test centered at its null mean bounds its power by
\(\alpha+\sqrt{\alpha(1-\alpha)D}\).
For a separate lower bound on required inventories
put \(s_0=4/5\) and
\[
 R=\sum_j q_j\left[tv_j^{s_0}
 +(1-t)\left(\frac{1-tv_j}{1-t}\right)^{s_0}\right].
\]
Include the entire tail with \(v_j=0\). Concavity
increases this affinity under coarsening to a binary
decision. For desired power \(\beta=.80\) the binary
affinity is at most
\(A=\alpha^{1-s_0}\beta^{s_0}+(1-\alpha)^{1-s_0}(1-\beta)^{s_0}\).
Consequently m independent inventories require
\(m\ge\log(A)/(N\log R)\).

| Observation and tag rule | Maximum power bound over scenarios | Minimum required inventory copies, low nominal |
| --- | ---: | ---: |
| 48, fitted at 48 | .050169356 | 6,673,982 |
| \(b_q\), fitted at \(b_q\) | .057869130 | 3,010 |
| 48, same \(b_q\) rule | .050338325 | 1,614,308 |

The first two requirements increase to 6,761,690 and
3,050 in the high stressed case. These are necessary
sample counts for these particular alternatives.
The fixed quarter rule covers every shallower nested
band jointly by data processing. This fails the .20
power gate for universal validation by visible counts.
The true campaign has a single inventory, and the
quarter band itself was costed for the long campaign.

## Sharp boundary for iid scores with dependent locations

Allow dependent locations, retaining a log-uniform
marginal for **each** increment conditional on X
and either tag state. Assume iid triples comprising
a scalar priority, the record and prime status.
With independent tie breaks, transform priority
to uniform \(S\in[0,1]\), smallest first.

Even observing just the full ordering and records
suffices. If they have their null joint law, for any
positive-probability record event A let \(F_A\)
denote the conditional priority CDF on A. Row three
ranks last among three with probability 1/3 given
A for both the first two rows or only conditioning
the first row on A. Independence of triples gives
\(\int_0^1 F_A(s)^2\,ds=\int_0^1 sF_A(s)\,ds=1/3\).
Therefore \(\int_0^1(F_A(s)-s)^2\,ds=0\).
This proves independence of the priority and record.
It need not hold for the earlier joint selector.

In particular \(f(s)=\Pr(\text{prime}\mid S=s)\)
is at most \(U=44/b\) almost everywhere. Then
\(\int_0^s f(v)\,dv\le\min(Us,\pi)\).
Given the (k+1)st order statistic s, the first k
unordered priorities are iid uniforms below s.
Their miss probability is
\[
 \left(1-\frac1s\int_0^s f(v)\,dv\right)^k .
\]
The step function equal to U on \([0,\pi/U]\)
and zero thereafter maximizes success simultaneously
for every s. This proves the sharp upper bound
given by the tag formula, even if a competitor may
leave some primes untagged. Increasing b lowers the
bound. The [finite check](gfn_blind_score.py) also
enumerated all 16 quarter-step posteriors with fixed
mass on four ordered bins. Concentrating probability
at the front uniquely maximized success over all
1,024 priority vectors for five rows, two tests.

### Attainment including single-position uniformity

At the endpoint \(b=44/U\), let \(\mu=-\log U\)
and \(p=\mu/\lambda\). The baseline cell probability
for \(X=x,Y=j\) is \(B_{xj}=q_j\Pr({\rm Pois}(\lambda-\mu)=x-j)\)
for \(0\le j\le x\). Construct a law W conditional
on tag with **exact** column sums q. Put the entire
Y=0 column of mass U at X=0. For every \(j\ge9\)
put \(q_j\) at \((j,j)\) and balance with
\(q_j c_j\) at \((j,1)\), where
\[
 c_j=\frac{j(1-p)}{jp-1},\qquad w_j=q_j(1+c_j).
\]
These rows have conditional mean \(pj\). Use
\[
 w_7=8(1-U)-\lambda+\sum_{j\ge9}(j-8)w_j
\]
at X=7, split between Y=2 and 3 in proportions
\(3-7p,7p-2\). Put all remaining column masses
at X=8. The choice of \(w_7\) fixes \(E X=\lambda\).
Since \(E Y=\mu\), row eight also has conditional
mean \(8p\). All split cells are positive. Across
the five endpoints \(w_7\) lies between .10892 and
.12895 and the Y=1 remainder exceeds .18459.

Use the untagged law \((B-tW)/(1-t)\).
Every cell satisfies \(tW/B<.000351376\).
For \(j\ge9\) the diagonal ratio is
\(t\exp(\lambda-\mu)\), and its Y=1 companion
ratio is this value times
\((p/(1-p))^{j-1}(1-p)/(jp-1)\), decreasing in j.
For finite cells the script checks the bounds
directly, enclosing the omitted sums from 80 by a
geometric first-moment bound. The untagged law also
has \(E[Y\mid X]=pX\) by subtraction. Given X,Y,
randomly assign the Y visible indices and draw
locations independently log-uniformly within each
side. Each individual location is log-uniform given
X and tag status. Combining the two laws recovers
the full baseline process. Since W has column sums q
and the correct positions given Y, the entire
visible point pattern is independent of the tag.
Assign prime status exactly to tagged X=0 rows,
which have mass \(tU=\pi\). Randomly order the two
tag strata internally.

The same rule hides all shallower records jointly.
At fixed purity .074 the endpoint is 594.594595
bits and 595 is excluded for that purity. Optimizing
purity to reach T with 11 jobs gives the sharper
bound for any iid scalar ordering in this model.

| Height | Density | Minimum purity | Last continuous depth | First excluded integer |
| ---: | ---: | ---: | ---: | ---: |
| 332,192,807 | 1 | .0715631731795 | 614.841378 | 615 |
| 332,192,807 | .99 | .0726478402474 | 605.661501 | 606 |
| 333,192,839 | 1 | .0718710915561 | 612.207204 | 613 |
| 333,192,839 | .99 | .0730053233472 | 602.695776 | 603 |

The independent check summed the tail probabilities
of tag counts times \(U(1-U)^{r-1}\) for positions
r=1 through 11, used 120 bisections and truncated
the construction after 100. It agrees with the
parent's failure-probability recurrence and cell
bounds. Each scenario uses its own calibrated frequency.
Under this construction every level-.05 test on
ordering and visible records has power at most .05
through its endpoint, even across independent repeats
of the ideal model. Conditional independence of
positions was doing real work in the earlier bounds.

## Reproduction and decision

Run each script from the project root in place of
the last filename on this line.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rank_visibility.py
~~~

The other scripts are [gfn_thin_test.py](gfn_thin_test.py)
and [gfn_blind_score.py](gfn_blind_score.py). Seven
low-priority M4 runs at 300-bit Arb precision including
the exact controls and refinements used 4.54 CPU /
4.93 wall seconds, peak RSS 72,810,496 bytes.
Independent TV pilots and validation used .49 CPU
seconds. The tag fit and validation used .42, and
the dependent-position pilot and boundary check
used .16. These exclude untimed exploratory arithmetic.
No GPU, cloud billing or new physical labels in this
study.

The [11-job schedule](gfn_late_window.md#one-independently-verified-winner)
already reserves 39 retries and one independent
confirmation at the slower paired price. It leaves
.306853938 seconds per input for scoring. No oracle
here earns a compute saving. Retain the [joint
campaign estimate](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
For a specific cheap feature, require a mechanism
linking its conditional prime probability to what
can be observed, or test directly against verified
held-out labels. A generic screen for correlation
with shallow hits can miss the entire effect.

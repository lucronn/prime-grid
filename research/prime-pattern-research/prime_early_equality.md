# Can equality checks reject composites cheaply?

## Protocol before the main checks · December 21, 2026

The [accepting-witness count](prime_high_leverage.md#branch-choice-and-discovery-probability)
leaves open cheap rejections. The [generic path](probe.md#transcripts-and-arithmetic-cost)
counts exceptional primes while permitting proper gcd
answers. Test whether **whole-modulus equality alone**
could eliminate enough composites before a conventional
test to save time. Allow a different next instruction
after every modular comparison.

* Use the [random binary block](overlap.md#an-explicit-budget-for-a-working-evaluator)
  for either sign, 100 million raw positions, with a
  common sieve through 2^26. Use the 4,972,340-test
  conditional plus plan, one complete replay and
  26.11 days per power. Charge 6.6899224 ms per product
  on the generic path, even giving away all linear
  operations, comparisons and work on every deviating row.
  Compare a separate pretest with a fresh full test on
  every generic survivor. Give the screen even the benefit
  of choosing the most favorable quota after inspecting
  the entire block. Require strictly positive expected
  net savings on translates with sufficient supply.
  Preserve all primes and a fixed quota for the matched
  comparison. Separate any value of the row selector itself.
* For at most 915 products try to bound the probability
  of any deviation in the whole block by 2^−1500000.
  Test the independent researcher's sharper divisor
  split. Permit fixed dyadic scales, with up to 2^40
  linear operations, constants and tests of the bounded
  sizes below. A pilot exposed a missing factor from
  repeating a large fixed scale. Use log height at most
  2^(t+123) for the product of comparison numerators
  at t products. Bound deviations on composites as well
  as on primes. Check how much menu selection is allowed.
* For **every** positive t up to 83 million products,
  test a centered second moment for the logarithmic
  mass of common prime powers under the same sieve.
  Check a first and mixed moment at larger t if useful.
  Try to prove even a 50% chance of positive savings
  impossible on this block experiment. Reject the
  argument on a missed multiplicity, invalid dependence
  assumption, unpaid rejection or violated inequality.
  No restrictions on the number of off-path branches.
  Distinguish the outcome when prior work can be reused.
* Independent pilot on s=5–8 and 9–12, both signs,
  used x=k+a+1/2 for a=1 through 8 and up to four
  squarings per seed, stopping at either sign of one.
  It found five raw deviations and 63 divisibilities
  by the product bound. Reproduce using a different
  rational implementation. Add an adaptive identity
  with a real zero, changing signs after unequal
  probes and a deliberately planted composite or prime.
  Check equality with direct residues, every prefix,
  repeated prime powers, the arithmetic progression
  counting errors and both moment envelopes at small
  scales. Use an independent trial sieve through 17
  and trial labels. Test a case where choosing per-row
  constants bypasses the argument. No fitted ranking
  or target powers. Priority-19 M4 single thread,
  target a few CPU seconds, no accelerator or cloud.

## Screen and result

Fix a sign, \(s=166096404,\ M=2^s,\ E=s-2,\ X=2^E\).
There are X odd multipliers k in the upper half of
\([0,M)\). Write \(N=kM+\epsilon\), so
\(\log_2 N>B=2s-1\). The raw N form a progression of
step \(2M\). For each odd d, the probability of
\(d\mid N\) on a uniform row differs from \(1/d\)
by less than \(1/X\). Every position of a uniformly
translated circular block has this marginal.

Allow a predeclared menu of up to \(2^b\) algorithms.
Condition on any independent coins first. Each algorithm
starts from fixed dyadics, k and N modulo N, uses
addition, subtraction, fixed dyadic scaling and products
of registers, and branches on equality of residues
modulo the **entire** N. A zero test is an equality.
Allow a different algorithm per block position and any
choice within its menu, even using the row's digits.
An adaptive transcript of other observations can also
select a menu member if the tree after freezing those
observations fits these limits. Count only the incremental
value of the equalities for a given selection policy.

The price comparison uses a common t on each default
path, where the algorithm sends the row to a separate
full test. It covers
\[
 1\le t,\qquad 0\le b\le10{,}000{,}000,\qquad
 t+b\le83{,}000{,}000 .
\]
The screen may reject on a deviation. Even allowing
every deviation to remove both the entire screen
and the whole subsequent test for free, **the expected
credit is below 42.8% of the screen bill**. The chance
of any net saving is below 42.8% under the same
assumptions. This is an upper bound for one random
block with sufficient supply, at the stated prices.
It applies even to an oracle choosing the most
favorable quota of survivors within that block.

For one fixed 915-product screen, the probability
of even one deviation among all 100 million raw rows
is below \(2^{-1575817}\). A default that discards
every row can find a prime only on an exceptional
path. If the default instead keeps some rows based
on the menu index, any gain from that selection has
to be assessed separately. The argument gives no
guaranteed exclusion on a specific input.

## First disagreement with rational arithmetic

On one generic path evaluate the same instructions
over the rationals starting at \(k=-\epsilon/M,\ N=0\).
All denominators are powers of two, units on every
candidate. Reduction therefore respects all arithmetic.
A formal identity stays equal. At the **first**
disagreement, a nonzero difference numerator must
be divisible by N, even if N is composite. Multiply
all nonzero comparison numerators on the generic
path, using one for an empty product. Multiply again
over the predeclared menu for the given position,
obtaining a nonzero integer A. Thus any deviation
requires \(N\mid A\). A menu changes the log-height
budget through b. The number of branches off the
generic path is irrelevant.

Take \(L=2^{40}\). For each constant allow numerator
magnitude at most \(2^L\) and denominator exponent at
most L. Allow up to L linear operations, L comparisons
and L constants on the generic path. To bound each
register track both its reduced denominator exponent
and the logarithm base two of the larger of one and
its absolute value. Their common bound starts at L.
An addition or subtraction increases it by at most
one, a fixed scaling by at most L and a product at
most doubles it. Thus it stays below or equal to
\(C=2^t(L+L^2)\). The log magnitude of any nonzero
comparison numerator is at most \(2C+1\). Hence
\[
 \log_2|A|\le 2^b L(2C+1)<H=2^h,\qquad h=t+b+123.
\]
The linear-operation budget matters. Repeated scaling
by an L-bit constant can add order \(L^2\) bits
before squaring. Charging just a single starting
constant for all those operations can underestimate H.

A prime that deviates costs more than B bits of A,
so the probability of **any prime deviation** in
the block is at most \(10^8 H/(BX)\). This covers
default rejection even at the largest h. Bounding
deviating composites needs another argument since
many rows can share the same small prime divisors.
The following estimates use [smooth divisors in a
progression](prime_norm_window_resolvent.md) and a
centered moment, respectively. A is a counting device.
No implementation has to build it.

## How rare is a departure at 915 products?

Use \(h=1038,\ Y=X^{1/80}\). If an odd prime of A
above Y divides N, the union bound costs at most
\(H(1/Y+1/X)\) since A has at most H distinct primes.
Otherwise on \(N\mid A\) multiply prime factors of N
with multiplicity until the product reaches \(X/Y\).
The resulting divisor d is at most X, and has row
probability at most \(2/d\). With \(\delta=1/96\)
the sum over such divisors is bounded by
\[
  2(X/Y)^{-\delta}
  \prod_{\substack{p\mid A\\p\ \mathrm{odd}}}
  (1-p^{-1+\delta})^{-1}.
\]
For \(x=p^{-1+\delta}<1/2\), use
\(-\ln(1-x)\le x+x^2\). The i-th odd prime is at
least \(2i+1\). Integrating these two decreasing
bounds starting at zero gives natural log product
at most
\[
 ((2H+1)^\delta-1)/(2\delta)+1/(2(1-2\delta)).
\]
Since \(2H+1<2^{1040}<1844^{96}\) and
\(\ln 2>2/3\), the base-two log is below 132697.5.
The large-prime and divisor terms have log bounds
−2075166.025 and −1575845.218 respectively, rounded
toward zero. Summing and allowing all positions gives
the stated block bound. This uses all raw rows, so
sieving first cannot create an exception.

## Charging menus with millions of bits

When \(t\le600000,\ b\le10^7\) set
\(q=10600203,\ y=2^q,\ \delta=4/q\).
The large-prime term is at most \(2^{-79}\).
For the remaining rows take D between \(X/y\) and X
by the same greedy construction. Define multiplicative
\(g(1)=1,\ g(p^a)=p^{a\delta}-p^{(a-1)\delta}\)
for positive a. Since \(\sum_{d\mid D} g(d)=D^\delta\),
the sum of \(g(d)\) over y-smooth divisors of N up
to X is at least \((X/y)^\delta\) on this event.
Taking expectations gives the upper bound
\[
 2(X/y)^{-\delta}\prod_{3\le p\le y}
 \frac{1-p^{-1}}{1-p^{-1+\delta}}.
\]
The product is over primes. Positivity allows extending
the reciprocal sum after applying the row estimate only
to divisors at most X. The numerator removes the large
ordinary harmonic factor.

For \(F(z)=\sum_{p\le z}(\log_2 p)/p\) and dyadic
\(z=2^a\), \(F(z)\le a+2\). Indeed, each prime
contributes at least \(z/p-1\) copies to \(z!\).
The sum of \(\log_2 p\) up to z is at most \(2z\)
by bounding the primes in each dyadic half with the
central binomial coefficient. By convexity
\(p^\delta-1\le15\log_2 p/q\). The first-order
terms of the natural log of the Euler product are
therefore at most \(15(1+2/q)\). The remainders
sum to less than one by
\(\sum_{n\ge3} n^{-2+2\delta}\le
\int_2^\infty x^{-2+2\delta}\,dx<1\).
Here the preceding log inequality applies to each
odd prime. Using \(\ln2>.69\), the log base two of
the whole divisor term is below −34.488. Thus the
raw probability is below \(2^{-34}+2^{-79}\).

## A centered moment after the common sieve

For the larger t, restrict to odd primes \(p>2^{26}\)
and put \(w_p=\log_2 p\). Use
\[
 W=\sum_{p^a\mid A,\ a\ge1} w_p\,1_{p^a\mid N},\qquad
 \mu=\sum_{p^a\mid A,\ a\ge1} w_p/p^a .
\]
On a deviating sieve survivor W is exactly
\(\log_2 N>B\). In an ideal divisibility calculation
give each intersection of divisor events mass the
reciprocal of the lcm. Then distinct primes have
zero covariance. For a single prime the full second
moment of its exponent is
\(\sum_{a\ge1}(2a-1)/p^a=(p+1)/(p-1)^2\),
bounding the truncated second moment as well.

For all real \(z\ge2\), \(F(z)\ge \log_2 z-6\).
Indeed, with \(n=\lfloor z\rfloor\), compare
\(\ln(n!)/n\ge\ln n-1\) with the full prime-power
sum. Higher powers cost at most
\[
 \sum_{j\ge2}\frac{\ln j}{j(j-1)}
 =\sum_{j\ge2}\frac{\ln(j/(j-1))}{j-1}
 \le\sum_{i\ge1}i^{-2}<2 .
\]
The floor costs at most one bit. Partial summation
at \(H=2^h\) now gives
\[
 \sum_{p\le H} w_p^2/p
 = h F(H)-\int_0^h F(2^v)\,dv
 \le h^2/2+8h .
\]
For \(p>H\) in A the tails of the two sums are at
most 1 and h because \(\sum_{p\mid A} w_p\le H\)
and \(\log_2 p/p\) decreases there. Thus
\[
 \mu\le(h+3)/(1-2^{-26})<h+5,\qquad
 \operatorname{Var}_{\rm ideal} W
 \le1.0000001(h^2/2+9h).
\]

To transfer the calculation use Bonferroni directly
on the nonnegative \((W-\mu)^2\) times the indicator
of passing the common sieve. Truncate after subsets
of 128 odd trial primes, an upper bound. For any
such product r all divisors appearing in the square
are coprime to r. Replacing each joint frequency by
its ideal mass costs less than \(1/X\) per expanded
term in absolute frequency. The sum of absolute
coefficients of the square is at most
\((H+\mu)^2\le4H^2\). Encode each subset by a padded
sorted list of 128 numbers of 26 bits. The total
rounding cost is at most
\(2^{3328+2h+2-E}<2^{-90000}\).

The ideal main term factors as the ideal variance
times the upper inclusion sum. The latter exceeds
the [full sieve product](overlap.md#an-explicit-budget-for-a-working-evaluator)
by at most \(19^{129}/129!<10^{-50}\), using
\(\sum_{p\le2^{26}}1/p<19\) and the adjacent odd
truncation. The product is below .068. Consequently
the **raw** probability of a surviving deviation
is at most
\[
 f(h)=.0681\cdot.500001\,(h+10)^2/(B-h-5)^2 .
\]
The slack covers both the rounding error and the
prime-power terms. No independence of actual prime
divisibility events, neighboring rows or prime
labels is required.

## Matched cost and probability of saving time

Use the [binary plus schedule](relations_lift.md#price-and-a-small-prime-in-every-affordable-subgroup)
on one unsearched randomly translated block. Supply
of 5.6–6.9 million TF26 survivors has probability above
.999319. Condition on sufficient supply. For
\(J=4972340\) matched jobs a raw surviving deviation
bound f gives an expected selected fraction at most
\(D=10^8 f/(.999319 J)\), by counting **all** deviations
in the block. The selector may see the entire block.
This inference would not extend to a block picked
among many fresh translations by a favorable score.

Let \(m=26.11\cdot86400/.0066899224=337209292.592\ldots\)
products be the price of one complete power. Pay a
separate screen on each generic row and a full test
from scratch there. A deviation saves at most \(m+t\)
against paying for both on every selected job. Even
letting an oracle identify the right action for free
on every deviation, the expected fraction of the
\(Jt\) extra product bill recovered is at most
\[
 R(t,b)=D(1+m/t).
\]
Markov gives the same upper bound on the probability
of a positive net saving. This is a fixed-volume
comparison, including independent verification of
one success in both arms. The candidate generation,
common sieve and all unaffected costs cancel. All
linear work, menu construction and extra overhead
on the new arm are free in the bound.

For \(1\le t\le600000\) substitute \(2^{-34}+2^{-79}\)
for f and take \(t=1\) in the price factor. The result
is below .396. Next use the centered bound f at
\(h=\min(t+10000123,83000123)\). Up to 73 million
products the relevant function is proportional to
\[
 (t+a)^2(1+m/t)/(c-t)^2,\quad
 a=10000133,\quad c=B-10000128 .
\]
It is convex. Expanding the numerator gives nonnegative
multiples of \(t^2,t,1,1/t\). Multiplying by the positive
power series for \((c-t)^{-2}\) leaves only powers −1
and nonnegative integers, all convex for positive t.
The maximum is at an endpoint. Above 73 million the
height cap is fixed and the price factor decreases.

| Generic products | Menu bits | Bound on selected fraction | Credit relative to screen bill | Extra T4-years at least |
| ---: | ---: | ---: | ---: | ---: |
| 915 | 0 | 6.821e−12 | .000002514 | .96449 |
| 600,000 | 10,000,000 | .00074450 | .419164 | 367.35 |
| 10,000,000 | 0 | .00066014 | .022921 | 10,299.30 |
| 73,000,000 | 10,000,000 | .07602214 | .427192 | 44,076.81 |
| 83,000,000 | 0 | .07602214 | .384883 | 53,816.37 |

The table uses the centered bound even when the
divisor bound is stronger. Rates are projections.
The 50% interpretation of the 355,449.208789 T4-year
reference before overhead uses independent conditional
probability \(e^\gamma26/(2s)\) on each survivor
and one replay. The credit bound itself requires
no such prime-density model. Select the same quota
in each arm to compare discovery odds. The monetary
and time value of any ranking using additional inputs
is a different question.

Predeclare t before the block is seen. A different
t on different rows, reuse of the screening arithmetic
in the subsequent power, an algorithm that learns
from full numerical residues outside the specified
menu or direct selection of a special translate can
change the cost argument. A proper-divisor response
also has different support from whole-modulus equality.
In the free-prefix case the selected fraction column
still bounds the fraction of full tests averted by
these deviations. The separate screen bill then needs
a new accounting.

## Finite checks and reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_early_equality.py
~~~

The [checker](prime_early_equality.py) compares direct
residues to rational reduction at each reached prefix.
The independent researcher's homogeneous numerators
were \(((2a+1)M-2\epsilon)^{2^j}-b(2M)^{2^j}\),
where b here is the tested sign. Both implementations
got the following census.

| s | Sign | Raw | Actual hits | Rows dividing A | Surviving hits | Surviving rows dividing A |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 5–8 | + | 120 | 3 | 12 | 0 | 2 |
| 5–8 | − | 120 | 0 | 11 | 0 | 1 |
| 9–12 | + | 1,920 | 0 | 16 | 0 | 2 |
| 9–12 | − | 1,920 | 2 | 24 | 0 | 0 |

There were 261,021 prefix checks. Of 1,475 survivors,
563 were prime by trial division. All five surviving
rows dividing A were composite. None satisfied a single
tested equality. Distinct comparisons can contribute
different prime powers to A. Treating product divisibility
as an actual hit would overstate the effect. No new
prime label was inferred from the absence of a hit.

In a second control the identity \(Mk+\epsilon=0\)
modulo N led to a positive translation, followed by two
unequal probes and negative translations. A final
corrected half-difference from a predeclared multiplier
was squared up to three times. Both planted multipliers
triggered in each of 16 sign and size cells. The
checker saw 8,160 identities, 16,320 inequalities and
32 planted hits without another hit in these controls.
Copying each row's multiplier into its own constant
forced a deviation on **all 4,080 rows**, illustrating
why external choices need a size limit.

A separate exact moment control used divisors of
\(19^3 23^2 29^2 31\cdot43\) and integer weights
equal to the bit length of each prime. Twenty-two rows
had a repeated common prime. On every cell, expansion
by lcm and the direct centered count agreed, as did
the diagonal variance and every even Bonferroni upper
bound with its progression rounding allowance. The
target cost inequalities were checked with exact
rational arithmetic. An independent numerical audit
reproduced all three endpoint credits and the small-t
bound. No fitted model, ranking holdout, accelerator
or cloud work entered these tests.

## Additional protocol for local witnesses

Try to remove the requirement for an actual ring
solution. A nonlifting [exceptional system](prime_high_leverage.md#an-explicit-bound-on-exceptional-primes)
may be soluble separately at each prime dividing N,
with unrelated witnesses and no lift to the repeated
prime powers. Predict the same cost ceiling if each
divisor can pick its own system from the stated menu.
Recheck the size of the expanded moment sum.

Use both signs and s=4 through 8. For each odd prime
through 47 multiply it into a squarefree integer D.
Take \(z^2=k+a,\ z^2=k+a+D\) with z a unit,
\(1\le a\le 8\). Compare local field support against
the projection of all unit squares modulo N onto
classes modulo the product of its distinct primes.
Contrast this to a direct ring solution and find a
strict gap on repeated prime powers. Check a lifting
counterexample on the minus family. These tiny
unsieved arithmetic controls test the support theorem,
without a prime-frequency inference.

### Different certificates at different prime divisors

For each fixed system with no point over the algebraic
closure of the rationals, take its nonzero integer
\(\alpha_j\) in the ideal as in the [arithmetic height
bound](prime_high_leverage.md#an-explicit-bound-on-exceptional-primes).
Use all the same equation, coefficient, unit and degree
limits. A solution at p forces \(p\mid\alpha_j\).
Let an exceptional event require only that **each**
\(p\mid N\) admit some such solution, possibly for a
different menu entry and with independent witnesses.
Then
\[
  \operatorname{rad}(N)\mid A=\prod_j\alpha_j,\qquad
  \log_2 |A|< 2^{t+b+122}.
\]
No simultaneous solution modulo N is needed. Both
divisor arguments require only membership of the
prime factors in the support of A. In the centered
moment take all \(p^a,\ 1\le a\le2s\) for each
eligible prime of A. This recovers \(\log_2 N\)
on every surviving event since \(N<2^{2s}\).
All ideal moment estimates already allow unbounded
exponents. The coefficient sum before centering is
at most \(2sH<2^{29}H\). With the extra 58 bits the
rounding error is still below \(2^{-90000}\).
Thus the event bounds hold for arbitrary witnesses
and this weaker local requirement. To transfer the
price conclusion one must still charge t products
on ordinary rows. The equation count alone supplies
no such runtime lower bound.

The [lifting test](relations_lift.md#a-subgroup-that-every-lifting-branch-must-allow)
gives one sufficient hypothesis. If a local system
excludes every sufficiently large prime congruent
to **plus one** modulo M, a characteristic-zero
point is impossible, because its subgroup would
contain the identity. Exclusion just in a finite
target interval does not give this implication.
For minus, even \(z^2=-1\) or \(z^2=-2\) excludes
all primes \(7\bmod8\) by quadratic reciprocity
while both systems lift. In \(143=9\cdot16-1\)
the two prime divisors 11 and 13 admit respectively
\(3^2=-2\) and \(5^2=-1\) in their fields. This
is a local counterexample to extending the hypothesis
by changing the sign.

Of 1,984 prescribed unit-square systems, 20 admitted
solutions in every divisor field, agreeing with the
projection of the unit squares. Twelve admitted actual
ring solutions. All eight further cases had a repeated
prime and failed \(N\mid D\) despite
\(\operatorname{rad}(N)\mid D\). The common support
argument covers these eight cases as well.

An independent square-set and CRT calculation gave
local/ring counts 8/6, 3/3, 1/0, 7/2 and 1/1 at
successive s. It also checked the two residue sets
at 143 and the revised rounding exponent of at most
−92,768. Both one-thread M4 runs of the main checker,
the second including these local controls, took 1.78
CPU seconds in total, 2.13 elapsed, peak 38,371,328
resident bytes. The independent pilot and auxiliary
sieve control used .11 CPU and .13 elapsed seconds,
peak 20,725,760 bytes. Additional scalar review used
JavaScript. No target instances were evaluated.

A next test can allow the equality observations to
reuse a full-test prefix. Its worthwhile output must
be a correct early decision, including the cost of
any additional evidence or dispatch, on the same
rows as the full power. An equality with an already
computed short exponent will still have the support
limit above. The new information would need to come
from the actual varying exponent or numerical residue.

# Dependence of the annual list after the 32-bit screen

## Protocol · December 21, 2026

Use the [shift-48 strip](gfn_clipped.md) of 6,151,504
distinct screened rows. Compare a uniform sample without replacement
at each of the [period-195 quotas](gfn_theta_period.md) with
independent rows of the same average marginal. Fix arbitrary known
signs and row cutoffs, independent future progression-prime columns
and independent terminal thinning. Use the prescribed-sign local
model and its matched independent control, with no fresh labels.

Test whether the nonexceptional contribution to the error in
probability of any prime is below \(10^{-6}\) for \(np\le .71\).
Replace each joint column by its independent version and condition
on which rows survive the others. Charge a surviving exceptional pair
using the two-row minor index from the strip. When all pair indices
are one, prove that any triple has rank three, then charge a triple
using the gcd of its minors and bound its survival at other columns
by inclusion-exclusion. Use integer upper sums at progression primes
through 40 bits plus an integral tail. Cross-check the divisor
identity by direct gcd sums and enumerate small joint laws with
dependent triples and four-cycles. Reject a step on any failed check.

For a secondary refinement at the original quotas, separate triples
with a nonunit index using a bound on exceptional neighbors, then
require at least four survivors for the remaining error.
The marginal calibration and physical cost of the fast evaluator
remain separate hypotheses.

## A triple suffices when every pair is ordinary

At \(q=1+2^{23}k\) after the screen, \(k\ge512\).
The [sign model](gfn_sign_prefix.md#conditional-law-and-variance)
gives either a disabled row or a strike equation modulo k on
independent uniform lifts. Write \(\pi_i\) for the marginal
probability of winning through all columns and independent terminal
thinning, \(M=6{,}151{,}504\), \(p=\sum_i\pi_i/M\). A uniformly
sampled n-row list is independent of these future gates.
Use \(f_j=(n)_j/(M)_j\) with falling factorials. The calculations
below cover \(np\le .71\), including both period-195 quotas.

In a [one-column replacement](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
let R be the sampled survivors of all gates except the current q.
The change in the probability of zero winners concerns a strike
on every member of R. It vanishes if any of these rows is disabled
at q or if R has size at most one. Charge the case of an exceptional
pair in R to the separate pair bound. Otherwise every pair of
exponent rows has gcd of its two-row minors equal to one, so every
pair of strikes is independent at every column. Two survivors alone
then give no change.

Any three of these rows \(v,w,u\) have rank three over the rationals.
Otherwise write \(u=a v+b w\). The minors of \(v,u\) are b times
those of \(v,w\), and likewise for a up to sign. Bézout first forces
both coefficients to be integers, then the unit pair indices force
\(|a|=|b|=1\). The corresponding products, ratios or reciprocals
of two D all lie outside \([A,B]=[2468413344,2911999968]\) since
\(A^2>B\). This excludes every rank-two case.

The three Smith factors are \(1,1,d\), where the gcd d of the
three-row minors is at most \(13^3=2197\) by Hadamard and the
row sum bound. Put \(g=\gcd(d,k)\). A triple's joint strike
probability is zero or \(g/k^3\), always \(1/k^3\) if \(g=1\)
and all three are enabled. Thus \(g/k^3\) bounds the absolute
change on any R containing this triple. For exactly three rows
\((g-1)/k^3\) suffices, since an incompatible target requires
\(g\ge2\). For four or more charge the excess \((g-1)/k^3\)
to the triple and the remaining \(1/k^3\) to a quadruple.

## Summing the changes

For each other gate at position h, dividing the triple survival
probability by the product of the marginals gives a ratio at most
\(1+1/(h-1)^3\). Pair intersections are exact, so only the
third-order term can increase survival, by at most \(1/h^3\)
before division. With a disabled row the ratio is one. This
bound also holds in the independent replacement columns. For
four rows the upper Bonferroni sum through pairs similarly gives
a ratio at most \(1+4h/(h-1)^4\le1+5/(h-1)^3\), including when
fewer than four rows are enabled.

For an integer r put
\[
 Z_r=\varphi(r)\sum_{q\ {\rm prime},\ r\mid k}\frac{1}{(k-1)^3},
 \qquad z=Z_1 .
\]
The [driver](gfn_theta_pair_gate.py) uses 9,704 progression
primes at \(512\le k<2^{17}\), with ceilings in units of
\(10^{-24}\). For all larger k divisible by r, take
\(u=r\lceil2^{17}/r\rceil-1\) and bound their unweighted tail
by \(u^{-3}+1/(2ru^2)\). It finds
\[
 z<1.365882721624\cdot10^{-7},\qquad
 \max_{d\le2197}\sum_{r\mid d}Z_r
 <6.567681241304\cdot10^{-6}.
\]
The largest computed upper bound occurs at d equal to 1572.
These sums use \(\gcd(d,k)=\sum_{r\mid d,\ r\mid k}\varphi(r)\).

For a fixed triple, its chance of being sampled and reaching
the omitted gate is bounded by
\[
 f_3\pi_i\pi_j\pi_l (1-1/k)^{-3}/(1-z).
\]
Indeed the other gates give a product at most \(e^z\le1/(1-z)\),
and restoring the omitted marginal survival costs at most the
displayed inverse cube. Thus summing \(g/k^3\) over all gates
and then triples costs at most
\[
 \frac{(np)^3}{6(1-z)}\max_d\sum_{r\mid d}Z_r
 <3.917742803045\cdot10^{-7}.
\]
Here Maclaurin's inequality gives
\(f_j e_j(\pi)\le {n\choose j}p^j\) for each order j,
where \(e_j\) is the elementary symmetric sum. This passes
the primary gate without estimating the number of exceptional
third neighbors.

## Charging nonunit terms to the pair budget

For a fixed ordinary pair \(v,w\), bound the number of possible
third rows u with all pairs ordinary and \(r\mid d\), for \(r>1\).
For every prime \(\ell\mid r\), reduction modulo \(\ell\) gives
\(u=a v+b w\), with both coefficients nonzero by the pair indices.
For \(\ell\le13\) each of the \((\ell-1)^2\) choices forces
\(D_u=R t^\ell\) with a fixed power-free \(R\ge5\), and t
coprime to six. Apply the [strip diameter bound](gfn_clipped.md#a-bound-for-arbitrary-subsets-of-the-strip)
to get caps \(639,64,32,36,100,144\) at primes \(2,3,5,7,11,13\).
For larger primes choose two coordinates where the pair has
invertible minor modulo \(\ell\). The two entries of u there
are nonnegative with sum at most 13, and cannot both vanish.
Their \({15\choose2}-1=104\) possibilities determine a and b,
then every coordinate exactly since all are at most 13.
Use \(C_r\) equal to the smallest such cap among prime divisors
of r.

The excess over the unit term has row sum bounded by
\[
 W=\sum_{r=2}^{2197} C_r Z_r < .009250750950914.
\]
Sum over ordered distinct triples and divide by six. Replacing
\(\pi_i\pi_j\pi_l\) by
\(\pi_j(\pi_i^2+\pi_l^2)/2\) and using symmetry gives total
excess at most
\[
 \frac{f_3 Mp W}{6(1-z)}\sum_i\pi_i^2
 \le \frac{f_2}{2}\sum_i\pi_i^2\,
 \frac{.71 W}{3(1-z)} .
\]
The last coefficient is below **.002189344690756** because
\((n-2)Mp/(M-2)\le np\).

Charging the unit term to every triple would add at most
\((np)^3 z/[6(1-z)]<8.147741959200\cdot10^{-9}\).
Only lists with four or more survivors need it. For a fixed
quadruple use the four-row survival ratio, restoring the omitted
marginals with \((1-1/k)^{-4}\). Multiplication by \(1/k^3\)
then costs \(k/(k-1)^4\le (512/511)/(k-1)^3\). The resulting
**additive residual** is at most
\[
 \frac{512}{511}\frac{z}{1-5z}\frac{(np)^4}{24}
 <1.449055173794\cdot10^{-9}.
\]
The excess coefficient and this residual apply together. No
independence among full-list winners is needed within this model.

## Independent check at the original quotas

For the [annual-list pair calculation](gfn_theta_occupancy.md),
repeat the divisor transform with power two and \(d\le169\).
If \(B_g\) bounds \(\sum_k\gcd(g,k)/(k-1)^2\), the full
pair charge is bounded by \(B_g/(1-B_g+B_1)\). Here the
unit term in each divisor expansion uses precisely the same
tail, so \(B_g-B_1\) bounds the log survival excess solely
from nonunit divisors. The [strip counts](gfn_clipped.md#a-bound-for-arbitrary-subsets-of-the-strip)
give .176323088072087 from small g and .103272509200032
from the remaining coincident supports, rounded up. Adding
the triple excess leaves a coefficient below .282.

If the given mean is a lower bound, first thin independently
to exactly p. Averaging two marginals raises the independent
mean failure probability by \(f_2(\pi_i-\pi_j)^2/4\) times
the mean product of \(n-2\) remaining failure probabilities.
This last factor is at least \(1-(n-2)Mp/(M-2)>.282\)
by the union bound at the tested quotas. The sum of squares
falls by \((\pi_i-\pi_j)^2/2\). Repeatedly averaging a maximum
and a minimum converges to the constant slate, since a
nonvanishing range would force unbounded loss of sum of squares.
Thus the increase pays the part of the joint debit proportional
to \(\sum_i\pi_i^2-Mp^2\). At these quotas the remaining debit
is bounded by
\[
 .282\,\frac{n(n-1)p^2}{2(M-1)}+1.45\cdot10^{-9}.
\]

Using the rounded rate \(32(1.781072417990197)\rho/333192839\),
subtract this debit and .000018350449 for the period-195
list from \(1-(1-p)^n\). The margins above .504091771761
at \(n-1,n\) were respectively

* \(-2.78958\cdot10^{-8},+5.69287\cdot10^{-8}\)
  for \(\rho=1,\ n=4{,}100{,}443\).
* \(-7.90879\cdot10^{-8},+4.88830\cdot10^{-9}\)
  for \(\rho=.99,\ n=4{,}141{,}861\).

The original annual price thresholds therefore survive this
conditional test. With the slower proof, retries and replay
reservation of 5,481,887.417 seconds, the latter still requires
about 6.296 seconds per evaluated row. The larger unit debit
from charging every triple would miss the latter threshold.

## Controls and reproduction

For orders 2 through 8, enumerate the targets of
\((x,y,x+y+d z)\) with \(d=1,2,3,6\), and the four-cycle
\((x+z,x+w,y+z,y+w)\). Every proper projection was uniform.
Of 13,951 targets, 10,641 had a full intersection differing
from independence. All satisfied the stated strike and survival
bounds. Direct gcd sums agreed with the divisor transform at
both powers, including the respective worst indices.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_pair_gate.py
~~~

The four local runs together used .35 CPU / .40 elapsed seconds
on an Apple M4 with peak RSS 23,789,568 bytes. No cloud or GPU
work, model training, feature generation or physical prime labels.
This estimate changes a dependence assumption. It earns zero
measured speedup or proof credit.

## First-error cross-check

Separately checked the [one-nomination adjustment](gfn_theta_occupancy.md)
using the rounded pair and residual prices .282 and \(1.47\cdot10^{-9}\).
For h marked entries including one false row, the probability of
that row coming first among the marks with at least one true mark
in the sample equals
\[
 \frac{\sum_{r=2}^h {n\choose r}{M-n\choose h-r}}{h{M\choose h}}.
\]
At all checked thresholds the largest value among \(h=2,3,4\)
occurred at three, above the \(1/5\) ceiling for higher h.
For the independent field rate c use the separate multiplier
\(1-(n-1)c/2\) on the discovery floor. Both comparisons include
the \(M/2^{64}\) draw debit. A separate 42-place decimal replay
used progression sieving, scalar summation of the 5,011 terms
and tails, and a decreasing power-of-two search for the crossing.

| Density | Rule | Full quota | First-error quota |
| ---: | --- | ---: | ---: |
| 1 | Ordinary | 4,101,618 | 4,100,570 |
| 1 | Period 195 | 4,100,443 | 4,100,280 |
| 1 | Field | 4,100,445 | 4,100,263 |
| .99 | Ordinary | 4,143,049 | 4,141,994 |
| .99 | Period 195 | 4,141,861 | 4,141,698 |
| .99 | Field | 4,141,863 | 4,141,680 |

All twelve preceding rows missed the threshold. The closest
margin in absolute value was \(-1.63146\cdot10^{-9}\) immediately
before the .99 ordered period quota. This additional inline
check took .06 CPU / .07 elapsed seconds and peak RSS 21,250,048
bytes. The linked annual driver gives the interval calculation.

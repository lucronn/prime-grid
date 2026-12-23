# A finite-start prime upper bound for overload losses

## Protocol · 2026-12-19

Keep [Plan B](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
and the five-witness arithmetic progression but enlarge
the start width \(W\), leaving 75 leading guard bits.
Test a 26-answer schedule under the same 5% prime moment,
fixed and scaled false-mark and .002 answer error assumptions
applied to the new populations. Aim for a bound independent
of where actual primes sit among survivors.

On the reached bin only, apply a practical sieve through
TF36–TF45. Retain a uniform subset of the Fibonacci
capacity when overloaded. Bound the chance of losing a
true prime by a factorial moment with a distinguished
slot. That one slot must in addition avoid every active
prime up to a much greater, theoretical cutoff. Use
the Selberg upper square and the odd ideal harmonic sum
to pay for this extra event on the finite start interval.
No second sieve is run. Compare with the bound from
ignoring prime placement and measure whether the needed
start width is compatible with the proof geometry and
cost. Test gaps four and five, orders 12–22, then refine
only if the one-year envelope allows. Include a direct
finite arithmetic check and an independent-slot control.
Use explicit full costs, including reductions of the
longer start, and label unmeasured prices. No production
powers, accelerator, cloud or training.

## Enlarging the progression

Take \(K=166096422,\ H=2K+3,\ W=3200000,\ d=K-W\),
and \(D=2^d\). Draw fresh \(v\) uniformly from
\(0\le v<2^{W-75}\), put \(b=27+90v\), and let
\(w=1+b2^{d-1}\). Here \(w=0\bmod 5\) and
\(0<w/2^K<2^{-60}\). At lag \(a=20,21,22\) use
\[
 x_j=w+j2^{K-a-1},\qquad N_j=2^H-x_j^2,\qquad
 |j|\le J=\lfloor2^{a+1}\sqrt8\rfloor .
\]
The [same five-witness coefficient](quadratic_line_radius_strip_singular_grid_cmfour.md)
keeps \(x_j=0,\pm1\bmod5\) in the root and every
dyadic child. Exact endpoint checks give
\(J/2^{a+1}+2^{-60}<\sqrt8<(J+1)/2^{a+1}-2^{-60}\)
and \(N_j>2^{H-25}>10^{99999999}\).
The width of the possible starts is below the stride,
and the physical sign is fixed by \(x_j=1\bmod4\).
Thus each lag still has distinct candidates throughout
the enlarged population. The start length is important
for the sieve proof below. The new model applies the
prime moment and false-mark assumptions to these starts,
which require their own validation.

### Proof geometry

Let \(b_j=b+j2^{W-a}\) and \(A_j=2^{2W+5}-b_j^2\).
Then \(b_j\) is odd, \(|b_j|<2^{W+3}\), and
\(0<A_j<2^{2W+5},\ A_j=3\bmod4\). Write
\(N_j=cD-1\) with \(c=A_jD/4-b_j\). We have
\[
 \operatorname{dist}(c,D\mathbb Z)\ge D/4-|b_j|>D/8,
 \qquad c\le 2^{2W+3}D-D/8\le 2^{2W+3}(D-1),
\]
since \(d>2W+7\). Thus the
[distance criterion](quadratic_line_radius_strip_singular_grid_sparseproof.md)
holds for either sign. Each admitted \(N_j\) is a
quadratic nonresidue at five. The [trace-three certificate](quadratic_line_radius_strip_singular_grid_allproof.md)
and independent negative-trace replay both apply. The
two short indices have at most \(W+3\) and \(2W+5\)
bits, giving \(m\le3W+6\) in the earlier operation count.
Each path uses at most \(H+7W+13\) square equivalents
and \(H+19W+38\) linear operations.

## Charging a genuine prime in an overloaded bin

The lags remain 22, 22, 22, 21, 20, 20. Use the first
root, 23 ordinary splits and the two-question decoder
for at most four positions. Later groups all have
\(a-4\) ordinary splits. In the one reached bin sieve
at active primes \(p=\pm1\bmod8\) through \(B=2^{36}\).
Keep up to \(k=33\) survivors for the second group and
\(k=20\) thereafter. Use a uniformly random \(k\)-subset
when there are more. The [centroid decoder](quadratic_line_radius_strip_singular_grid_cmbulk.md)
needs at most six and five additional questions respectively.
The root costs are 1, 2, 3, 4, 5, 5 and the last group
is attempted by default. Every path fits 26 answers.

For the bound sample the retention priorities for all
bins in advance. In a bin with \(R\) survivors and \(Z\)
genuine primes, the expected number of discarded primes
is \(Z(R-k)_+/R\), interpreted as zero for \(R=0\).
Put \(s=14\) and \(\alpha=\max_{k<r\le |B'|}
 (r-k)/\binom rs\), where \(|B'|\) is the largest
admitted bin size at that lag. Then
\[
 Z(R-k)_+/R\le\frac{\alpha}{s}\,Z\binom{R-1}{s-1}.
\]
The right side is a sum over surviving \(s\)-subsets
and a distinguished prime in each such subset. For a
fixed subset \(S\), let \(F(S)\) be its complete TF36
wheel survival probability. We prove that the finite-start
probability of its simultaneous survival **and primality
of one specified member** is at most
\[
            0.000045925\,F(S)+2^{-796}.
\]
Thus there is no remaining hypothesis about how primes
are distributed among overloads. This bound uses the
larger start interval and the necessity of avoiding more
prime divisors. Only TF36 is ever run.

### Finite-start proof

The slope \(90\cdot 2^{d-1}\) is invertible modulo every
active prime. For \(p\le B\) exclude the \(\nu_p\) joint
forbidden residues of the subset. For active primes
\(B<p\le Y=2^{1599488}\) exclude just the two roots of
the distinguished position. All labels exceed \(Y\).
Put \(g_p=\nu_p/p\), now taking \(\nu_p=2\) above
\(B\). If any \(g_p=1\) the event is empty. Otherwise
use the [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
with squarefree weights \(h(p)=g_p/(1-g_p)\) and
denominator \(G=\sum_{d\le Y}h(d)\) over active products.
It majorizes the event, has complete mean \(1/G\), and
all its initial coefficients have absolute value at most one.

For a lower bound on \(G\), restrict the factors using
\(p\le B\) to product at most \(2^{32768}\) and the rest
to product at most \(z=Y/2^{32768}\). The sum then factors.
For the small-prime sum, independent inclusions with
probabilities \(g_p\) give the complete normalization
\(1/F(S)\). Their expected log base two of the product
is below \(33s\). Indeed the [quarter-bit estimate](quadratic_line_radius_strip_singular_grid_cmbulk.md)
and split-class theta bound give
\(\sum_{p\le B}2\log_2 p/p<12.7+20+12(2.072)/(256\log2)<33\).
Markov therefore retains at least
\(\beta=1-462/32768\) of that normalization.

For the large-prime factor use the
[odd ideal harmonic sum](quadratic_line_triple_sum.md)
\(I(z)=\sum_{rm\le z,\ r\ {\rm odd}}\chi_8(m)/(rm)\),
with \(\chi_8(m)=(2/m)\) on odd arguments and zero on
even arguments. The partial sums of \(\chi_8\) have
absolute value at most one. All inner harmonic sums are
positive, and those cut off at \(2^{20}\) or later
are at least
\(\log(1+\sqrt2)/\sqrt2-2/2^{20}>.6232\).
Taking odd \(r\le z/2^{20}\) and grouping each \(r\)
with the following even term yields
\[
 I(z)\ge .6232\cdot.6931\cdot
         (1599488-32768-20)/2=338360.136332 .
\]
Its Dirichlet coefficients are nonnegative. Remove
the inert Euler factors \((1-p^{-2})^{-1}\) and all
active factors \((1-p^{-1})^{-2}\) through \(B\).
Their product \(C\) is at most
\[
 C\le \frac{4}{\pi P_{36}}<15.32 ,
\]
using the Wallis product over all odd integers at
least three and \((1-1/p)^2\ge1-2/p\).
The [prefix estimate](quadratic_line_radius_strip_singular_grid_shortscan.md)
and [partial summation](quadratic_line_triple_sum.md)
give \(.0832<P_{36}<.083268\) by multiplying the
TF26 bounds by \(26/36\) and allowing absolute log
error \(12(2.072)/(8192\cdot26\log2)+2/(2^{26}-2)\).
At each remaining prime collapse positive powers to one
copy. The sum of their weights is
\((1-1/p)^{-2}-1\le2/(p-2)=h(p)\), and the product
only decreases. Hence \(G\ge\beta I(z)/(C F(S))\).
The multiplier used in the calculation is
\(15.32/(\beta\cdot338360.136332)=.00004592469918\ldots\).

For the CRT rounding error write a squarefree \(d\)
as \(d_0d_1\) split at \(B\). Above \(B\) the root count
is bounded by the divisor count. Thus
\[
 \sum_{d\le Y}\nu(d)
 \le Y(1+\log Y)\prod_{p\le B}(1+g_p)
 \le Y(1+\log Y)\exp(2.77s).
\]
Here \(\nu\) denotes the multiplicative root count.
Squaring and dividing by \(2^{W-75}\) gives an error
below \(2^{-796}\), using the previously proved active
mass bound. This counts every pair of divisors in the
Selberg square. The aggregated rounding cost per group
after summing distinguished positions, dividing by \(s\)
and applying \(\alpha\) is below \(2^{-700}\).

## A stronger complete-wheel moment

For each of the eight bin shapes sum the joint \(F(S)\)
using the method of [the 27-call bound](quadratic_line_radius_strip_singular_grid_cmbulk.md).
A change to the middle-prime transition substantially
lowers the required width. First fix the translation
modulo seven, keeping its surviving offsets \(E\).
Enumerate all translations at 17, 23 and 31 to tabulate
the counts after these four primes. For the remaining
active primes through 1009, work backwards from
\(f(n)=\binom n{14}\). With
\(\rho_p^2=2^{15}\bmod p\), put
\[
 c_u=\#\{i\in E:i=u\ \text{or}\ u+\rho_p\bmod p\}.
\]
For any remaining \(n\) positions the numbers \(X_u\)
removed at the different translations satisfy
\(0\le X_u\le c_u\) and \(\sum X_u=2n\). Sort the
capacities largest first. Fill them in order to total
\(2n\), stopping with at most one partially filled.
This vector majorizes every feasible \(X\): its first
\(j\) entries sum to the lesser of \(2n\) and the sum
of the \(j\) largest capacities. Hence by convexity it
maximizes \(\sum_u f(n-X_u)\) over this relaxation.
Divide by \(p\) for the new upper bound. All capacities
are at most 14 in the calculation, and each needed
second difference is checked before the next step.
Set the result below 14 to zero directly. Average the
bounds against the four-prime histogram separately for
each initial translation.

For \(p>1009\) each offset pair can collide at most
once over all those primes, since its squared separation
is below \(2^{15}<1009^2\). Multiply the expectation
by \((.083268/P_0)^{14}(1+1/(1009-28))^{91}\)
where \(P_0\) is the survival density through 1009.
This is the same pair-overlap bound as before. All
moments and the transfer factor use exact rational
arithmetic with outward constants.

## Results and cost

Let \(J=\alpha\sum_{B'}\sum_{S\subset B',|S|=14} F(S)\)
for all bins \(B'\) of one group. Summing the upper
bound on the distinguished prime over all \(s\) choices
cancels the \(1/s\). The independent column replaces all
joint wheel probabilities by \(.083268^{14}\) as a control.

| Group | Lag | Capacity | \(J\) upper | Independent | Prime loss upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 22 | 4 | 0 | 0 | 0 |
| 2 | 22 | 33 | .021218 | .026522 | .000000975 |
| 3 | 22 | 20 | 211.663900 | 264.577085 | .009720601 |
| 4 | 21 | 20 | 105.831909 | 132.288484 | .004860299 |
| 5 and 6, each | 20 | 20 | 52.915887 | 66.144164 | .002430147 |

The complete-wheel bound alone gives no useful probability
for group three. Applying the new multiplier and the
[original continuation weights](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
gives a total debit below .010224137. Under the previous
5% prime moment hypotheses and .04 fixed or scaled
false-mark charges on the enlarged starts, and after
the same .002 total reliability debit, the 26-answer
floors are **.50925797 fixed and .50239899 scaled**.
The mathematical upper sieve removes the need for a
further assumption on prime placement. Neither the prime
moments nor the false-mark caps are proved.

The two proof paths cost 54.9121–64.0091 T4-days
combined at 6.6899224 ms per square equivalent and
0–1 ms per linear operation. For TF36, splitting the
active primes at \(2^{28}\) gives count at most
\[
  2^{26}+\frac{2^{35}+4.144\cdot2^{18}}{28\log2}
  <1.85\cdot10^9 .
\]
The independent [GMP reduction pilot](quadratic_line_radius_strip_singular_grid_cmbatch.c)
took .067878 CPU seconds for a balanced remainder tree on
65,536 near-TF36 primes at width 3,200,000, or 1.0357
microseconds per prime. Budget two microseconds for
the long-start remainder and two for each prime's two
roots, 10 ns per generated odd integer, 50 ns per strike
on at most \(2\cdot1.85\cdot10^9+182\cdot2.77\) strikes,
and one second of list work. The one reached-bin sieve
then costs under .09178 serialized M4-days. The 365-day
price after 75 reserve days is **8.6884–9.0383 T4-days
per parity answer** including acquisition and decoding.
An initial allowance of 1 ms per long-start reduction
had given 21.461 sieve days. These prices are projections.
The much longer shifted origins need their own parity
evaluator. There is no measured production parity rate.

### Replay and rejected options

The first pilot using only the maximum translation
capacity estimated a required TF36 width near 5.74
million bits for gap four and 8.00 million for gap five.
The next pilot conditioned on seven and used the sorted
capacities. With the medium-prime cutoff 503 and order
13, the gap-four third-group moment fell to 236.93.
Extending through 1009 and using order 14 gave 211.66.
At gap five and order 17 the moment upper bound was 272.90,
requiring more start bits. Order 19 at that gap gave
287.54 in the pilot. These comparisons concern bounds
on the same loss, with no label fitting or holdout choice.
The [replay](quadratic_line_radius_strip_singular_grid_cmfinite.py)
also checks 254,541 complete-period translations over
7, 17, 23 and 31 in three small examples. The first
two primes define practical survival and the latter
two test the distinguished position. The exact counts
agreed with the distinguished-slot identity and the
convex majorant throughout. An independent integer
implementation propagated occupancies forward using
the original squared coordinates. It reproduced the
TF36 and [TF39](quadratic_line_radius_strip_singular_grid_cmdeep.md)
moments, finite-start multipliers, losses, floors
and prices, checking 415,023 second differences.
The audit added .63 M4 CPU seconds and .65 wall,
peak RSS 21,757,952 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmfinite.py
~~~

The three pilots used .47, .51 and 1.06 M4 CPU seconds.
Two replays used .24 and .25, and a final replay with
the callable gap-five comparison used .62. Total **3.15
CPU seconds**, 3.28 summed wall, peak RSS 23,379,968
bytes. Independent batch timing is accounted for by its
own study. No full-size sieve, large powers, accelerator
or cloud.

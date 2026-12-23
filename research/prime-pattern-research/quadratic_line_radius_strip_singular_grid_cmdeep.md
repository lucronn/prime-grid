# Bounding a lost prime by sieving one position further on paper

## Protocol · 2026-12-19

Test a 26-answer plan with the same signed groups, selection at
five and lags \(22,22,22,21,20,20\) as the
[27-answer certificate](quadratic_line_radius_strip_singular_grid_cmbulk.md).
Allow a larger start range for the last four groups, preserving
75 guard bits in the sparse multiplier. Require a bound on the
probability of losing the sole prime of a clean group that uses
only divisibility and independent random priorities. In particular
avoid any assumption on prime placement among sieve survivors.
Keep the original adverse prime moments and both .04 false-mark
rules as hypotheses on the actual populations. Charge .002 for
total acquisition error. Require both floors above .50.

Group one can use the existing four-position decoder. For group
two try the six-question decoder at gap four with screening
through \(2^{36}\). For the last four groups, sieve only the
reached bin, use six questions at gap five and choose up to 33
uniform survivors there. The first complete-wheel pilot scanned
the universal count bound at gaps 3–6 and physical cutoffs
38, 40, 42–45 bits. The minimum over those gaps at 40 and
42 bits occurred at gap five, about 121 and 51 expected
omissions before conditioning on primality, at factorial
orders 17 and 19. For 38 bits the minimum was at gap four.
These are screening bounds, without a transfer to the finite
starts or a bound on which positions are prime.

For a specified survivor and its companions, require the
specified position alone to avoid all primes up to a much
larger theoretical cutoff. Bound the Selberg denominator
by a coupled sum of Poisson variables with harmonic means.
Compare against a first-moment tail bound. Try physical cutoffs
38–43 and widths from 0.5 to 4 million bits. Require a
projected price of at least 8.55 T4-days per answer at the
slow proof rate, including serial sieve, proof, replay and
75 reserve days. Check exact small Selberg means, subset
weights and omitted primes on complete miniature populations,
and compare the estimate with a separate harmonic-sieve
derivation. Do not run the target sieve or test target labels.

For start reduction, measure a balanced product tree on a
single batch of real active primes near each of \(2^{36}\),
\(2^{40}\) and \(2^{43}\), including building all products,
reducing one wide integer and distributing its remainders.
Compare selected residues to direct division of the original
integer, including partial batches. Time this separately from
prime generation, progression roots, striking and decoding.
Include 3.2 million bits for the independent TF36 plan.
No fitted model, production powers, accelerators or cloud.

## Population and the cost of losing a prime

Use the wider start law in **all six groups**, including
group two. Write \(K=166096422,\ H=2K+3,\ d=K-W\).
Let \(m=2048,\ 128\le\delta\le1024,\ Y=m\delta,\ W=2Y+1024\).
The selected run has \(\delta=288,\ W=1180672,\ d=164915750\).
For each attempted group independently choose \(v\) uniformly
on \([0,2^{W-75})\), and set
\[
 w=1+(27+90v)2^{d-1},\qquad
 x_j=w+j2^{K-a-1},\qquad N_j=2^H-x_j^2 .
\]
The [wider-start proof](quadratic_line_radius_strip_singular_grid_cmfinite.md)
applies throughout this grid. In fact \(W=0\bmod4\),
\(w=0\bmod5,\ w/2^K<2^{-60}\), and \(d>2W+7\).
The same endpoints, \(x_j=0,\pm1\bmod5\) filter and
trace-three deterministic proof apply. Each lag has
\(2^{W-75}\) disjoint starts with 28,471,879, 14,235,939
or 7,117,969 admitted positions at lag 22, 21 or 20.
Different groups use fresh draws with replacement.
The discovery model needs the [prime moments and false
marks](quadratic_line_radius_strip_singular_grid_cmfour.md) on these
wider populations in their own right.

Group one uses one root, 23 ordinary splits and the
two-question decoder. Group two uses two roots, 18 splits
and six terminal questions after TF36. The remaining groups
pay 3, 4, 5 and 5 root questions, with the last taken by
default. Use \(a-5\) splits then six terminal questions after
TF39. Only the single reached bin needs sieving. It contains
at most 363 consecutive raw positions and 219 admitted ones.
The bound on the size of \(27+90v\) follows from
\(90<2^7\). Every query still uses
the entire indicated dyadic residue at its shifted origin.

Let \(R\) denote survivor count in any bin screened through
\(2^B\). Use uniform retention of at most 33 for every
six-question bin. For order \(k\le20\), put
\(c=\max_{34\le r\le r_{\max}}(r-33)/\binom r k\).
Every true prime survives. For each such position the
conditional miss probability over priorities is at most
\[
        (R-33)_+/R\ \le\ (c/k)\binom{R-1}{k-1}.
\]
Thus each surviving \(k\)-set contributes once per prime
in it. To bound the term for one distinguished member,
impose joint survival through \(2^B\) and, on that member
alone, the necessary condition of avoiding **every** prime
through \(2^Y\). Every label is much larger than \(2^Y\).
The latter test is used only in this proof.

## A probabilistic bound on the Selberg denominator

For each active \(p=\pm1\bmod8\) let \(g_p\) be the fraction
of forbidden translations. Through \(2^B\) this is at most
\(2k/p\), and above it \(g_p=2/p\). The slope in \(v\)
is invertible at all these primes. Ignore sets with
\(g_p=1\), whose survival is impossible. Denote the complete
joint wheel through \(2^B\) by \(F\), and the one-position
tail product through \(2^Y\) by \(P\).
Use the [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
with support \(d'\le2^Y\) and
\(G=\sum_{d'\le2^Y}\prod_{p\mid d'}g_p/(1-g_p)\)
over squarefree products of the active primes. Its complete
mean is \(1/G=FP/\Pr(D\le2^Y)\), where \(D\) includes each
prime independently with probability \(g_p\). This auxiliary
probability law serves solely to estimate a deterministic
sum of weights.

For \(36\le a<b\) put \(s=a\log2,\ t=b\log2\).
The [two-class theta estimate](quadratic_line_triple_sum.md)
and [partial summation](quadratic_line_external.md) give
\[
 \left|\sum_{2^a<p\le2^b}\frac2p-\log(b/a)\right|
 \le\frac1{40}\left(\frac1s-\frac1t+\frac3{2s^2}+\frac1{2t^2}\right)
\]
on the active classes. Hence \(P\le 1.002 B/Y\).
With the weight \(1/x\) the error on the corresponding
sum of \(2\log_2(p)/p\) is at most
\((1/s+1/t+\log(t/s))/(40\log2)\).
For \(b\le1024\) this is below one. For \(36\le B\le43\)
the smaller-range theta estimate and the rounded census
through \(2^{16}\) give
\(\sum_{p\le2^B}2\log_2(p)/p < 12.7+27+12(2.072)/(256\log2)<44\).
The [TF26 census](quadratic_line_radius_strip_singular_grid_shortscan.md)
similarly bounds the one-position wheel density through
\(2^B\) by \(2.998/B\).

### Controlling the random product

* For \(p\le2^\delta\), the contribution \(L\) to
  \(\log_2 D/\delta\) is a sum of independent variables
  in \([0,1]\) with mean below
  \(20\cdot44/\delta+1+1/\delta<8\).
  By the chord bound for the exponential and independence,
  \(\mathbb E e^{uL}\le\exp(8(e^u-1))\) for \(u>0\).
  Thus \(\Pr(L>40)\le e^{32}/5^{40}<10^{-14}\).
* For \(p>2^\delta\) represent selection as at least one
  arrival of an independent Poisson variable of mean
  \(-\log(1-2/p)\). Charge every arrival the integer
  \(\lceil\log_2(p)/\delta\rceil\). For \(1\le t<m\)
  the total intensity of jumps above size \(t\) is at most
  \[
    \log(m/t)+.04/(\delta t)
           \le\log((m+1)/t)\le\sum_{i=t}^m1/i .
  \]
  Indeed the extra log terms beyond \(2/p\) contribute at
  most \(2/(2^{\delta t}-2)\), already covered by .04.
  The middle inequality follows from
  \(.04/128<1/(m+1)\). Pad this intensity measure with
  jumps of size zero to total \(H_m=\sum_{i=1}^m1/i\).
  The tail inequalities permit a monotone quantile coupling
  at each arrival with a jump of size \(i+1\) of intensity
  \(1/i\). By Poisson thinning the latter counts are
  independent \(N_i\) of means \(1/i\).
* Put \(N=\sum_iN_i,\ S=\sum_i iN_i\).
  With \(H_m<8.203\), Chernoff gives
  \(\Pr(N>30)\le e^{30-8.203}(8.203/30)^{30}<4\cdot10^{-8}\).
  Also
  \[
       \mathbb E z^S=e^{-H_m}\exp\left(\sum_{i=1}^m z^i/i\right)
       \equiv e^{-H_m}/(1-z)\pmod {z^{m+1}}.
  \]
  Therefore \(\Pr(S\le m-70)=(m-69)e^{-H_m}\).
  On \(L\le40,\ N\le30,\ S\le m-70\) the log product fits.
  Subtracting both tails, without assuming independence
  of \(S\) and \(N\), gives **\(\Pr(D\le2^Y)>.54\)**.

The earlier absolute CRT discrepancy per class is now
\(2^{75-W}\). Each divisor pair in the Selberg square
needs at most the product of its root counts. Thus the
finite mean differs from the complete one by at most
\[
     2^{75-W+2Y}\exp(2(20\cdot2.77+\log(Y/36)+.002))
              <2^{-740}.
\]
Here we used \(\sum_{d'\le2^Y}\nu(d')\le
2^Y\prod_p(1+g_p)\), with \(\nu\) the multiplicative
root count. The finite-start upper bound for one
distinguished member is consequently
\[
       F\,\frac{1.002 B}{.54Y} +2^{-740}.                  \tag{1}
\]
Summing the \(k\) choices cancels \(1/k\).
Since there are at most \(2^{18}\) bins of at most
219 admitted slots when this bound is used, the additive
group error is below \(2^{-500}\). Applying Markov
directly to \(\log_2D\) at cutoff \(Y\) gives no comparable
denominator bound from the same mean upper estimates.
The separate [harmonic-sum proof](quadratic_line_radius_strip_singular_grid_cmfinite.md)
uses a smaller physical sieve and a larger start width.

## Measured checks and conditional prices

Use the [original wheel transition](quadratic_line_radius_strip_singular_grid_cmbulk.py)
through 503 at gap four and order 20, and through 1531
at gap five and orders 17 or 19. Then replace the
gap-five transition with the [sorted capacities](quadratic_line_radius_strip_singular_grid_cmfinite.py)
conditional on seven through 1009. At this gap
\(\rho^2=2^{17}\bmod p\), and \(362^2<2^{17}<1009^2\)
ensures the same tail collision bound. The selected
group charges at TF39, order 17 for groups three to six,
are as follows. The middle column is \(c\sum F\)
before applying (1).

| Group | Wheel upper | Prime loss upper |
| ---: | ---: | ---: |
| 2 | .000636575 | .00000007210 |
| 3 | 70.132764 | .008604727 |
| 4 | 35.066365 | .004302362 |
| 5 and 6, each | 17.533159 | .002151178 |

Applying the [continuation weights](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
gives loss .009049837416103 rounded up. After the .002
query error and the false-mark charges the floors are
**.51043226 fixed and .50357329 scaled**, rounded down.
A second researcher recomputed the group-two moment
from the older TF32 wheel, reused the sorted capacities
on groups three to six, and reproduced both floors
by backward recursion. An independent proof review
also checked the Poisson coupling and the two tail charges.

For each physical cutoff use the smallest multiple of
32 for \(\delta\) targeting loss at most .010, clipped
to 128 through 1024. All rows use the same finite proof.
The endpoints of the price interval correspond to
1 and 0 ms per linear operation, with a 6.6899224 ms
square equivalent. The first comparison used the coarser
transition alone, giving a maximum slow allowance of
8.70473 days at TF40 and width 1,967,104. The refined
comparison gives the following projections.

| Physical cutoff | Width | Weighted loss | Sieve days | T4-days per answer |
| ---: | ---: | ---: | ---: | ---: |
| 38 | 1,704,960 | .009494 | .403 | 8.764–9.089 |
| 39 | 1,180,672 | .009050 | .790 | 8.780–9.096 |
| 40 | 787,456 | .009054 | 1.547 | 8.774–9.083 |
| 41 | 525,312 | .007433 | 3.034 | 8.732–9.037 |
| 42 | 525,312 | .004818 | 5.954 | 8.620–8.924 |
| 43 | 525,312 | .003154 | 11.694 | 8.399–8.704 |

TF43 fails the proposed slow-price threshold.
The selected TF39 case has fewer than 15,958,773,945
active primes by splitting at \(2^{34}\) and bounding
the upper part by \((2^{38}+4.144\cdot2^{39/2})/(34\log2)\).
Allow two microseconds per prime for start reduction,
two more for the pair of roots, 10 ns per generated odd
integer, 50 ns per strike on at most twice the prime count
plus \(363\cdot2.77\) strikes, and a second of list work.
The resulting .789130 serialized M4-days, 52.7231–60.9320
T4-days of deterministic proof and independent replay
and 75 reserve days leave **8.77995–9.09568 T4-days**
per answer in a 365-day year. Computing the answer at
this price, the assumed prime moments, and the false-mark
caps are open. The model includes no time for journal review.

### Start reduction and miniature controls

The [GMP 6.3.0 pilot](quadratic_line_radius_strip_singular_grid_cmbatch.c)
uses actual primes in the two active residue classes near
three cutoffs. It includes balanced product construction,
the root reduction, descent and final remainders on one
wide integer. It excludes prime generation, start generation
and direct comparison from the per-prime times. Full and
partial batches of 65,399–65,536 primes gave .7669–1.2126
microseconds per prime over widths 525,312–7,000,000.
All 198 spot checks by direct division passed. At TF36
and 3.2 million bits the reduction took 1.0357 microseconds,
and at TF40 and 2,098,176 bits it took 1.0687.
These sample times inform the allowance for the adjacent
TF39 case. Full-scale throughput remains unmeasured.

The [replay](quadratic_line_radius_strip_singular_grid_cmdeep.py)
also checks the exact generating-function coefficients by
direct convolution through \(m+1\) for three small cutoffs.
At heights \(K=9,10,12,13\), take \(w=25\bmod40\)
below the stride \(2^{K-4}\) and the complete signed rows,
split into two bins and retain up to ten survivors after
7 and 17. Enumerate all four-subsets, requiring the chosen
member to survive 23, 31 and 41 as a control. Trial division
proved 238 primes on 1,145 slots in 42 bins. Actual expected
prime omissions were 98.702 versus 244.815 after the extra
screen and 384.267 by the factorial bound. This tests the
inequality, without estimating prime moments at scale.
A first replay stopped at an incorrect shape cap of 218.
Three consecutive admissible residues after 72 complete
periods of five give the correct maximum of 219.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmdeep.py
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O2 -Wall -Wextra -I/opt/homebrew/opt/gmp/include quadratic_line_radius_strip_singular_grid_cmbatch.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_cmbatch_20261219
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_cmbatch_20261219
~~~

The initial sweep used 5.23 M4 CPU seconds. Factoring the
wheel moment out of the prior replay and checking all prior
results used .16. The build and timing used .09 and .43,
then .19, 1.22 and 1.29 for the three schedule runs.
The independent price and probability audit used .40.
Total **9.01 M4 CPU seconds**, 9.21 summed wall, peak
RSS 51,789,824 bytes including compilation. No GPU, cloud,
production powers, full sieve or training.

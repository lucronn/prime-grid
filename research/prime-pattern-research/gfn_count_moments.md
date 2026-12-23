# How many count moments can a successful ranking preserve?

## Protocol · December 21, 2026

The [mask theorem](gfn_mask_extremum.md) allows intensity
changes, but requires a multiplicative law on the
favorable outcomes. Drop that law. Allow arbitrary
interactions. A preliminary independent calculation at
4,096 bits gives a posterior ceiling near .060 under
matching four factorial moments. It would rule out
11 and 12 tests under the independent finite-supply
model. Test its sharpness and calibration.

For \(N=(16D)^{2^{23}}+1\) in the [44-bit census](gfn_late_window.md#paying-for-scarce-tags),
write X for the modeled number of remaining prime-factor
increments of bit size between 44 and d, with multiplicity.
Prime implies X=0. Require the first 2, 4 or 6 factorial
moments of X conditional on favorable pretest evidence
to match the baseline within a stated relative tolerance.
The rest of the conditional law can change freely.

* Use d=4,096 and 65,536 bits. Compute an upper bound
  by a nonnegative polynomial on the integers. Require
  a matching probability law on integer nodes to claim
  sharpness under the moment constraints. Cross-check
  against the existing binomial integration for the
  measured inventory of 3,271,642, the two endpoint
  heights and both density assumptions. Report the
  .504091771761 decision at 11–13 jobs.
* For the four-moment 4,096-bit case, bracket the
  maximum tolerable per-moment relative error for the
  exclusion, test feasibility in the remaining
  population, and locate the first integer d where
  even 13 jobs fail at nominal low height. Use
  directional polynomial bounds and a fresh calculation
  of the planted discrete laws. The pilot found nodes
  0,3,4,8,9 at 4,096. Make no claim of a physical
  count oracle or evidence that actual scores preserve
  these moments. No target-size work.

## The moment certificate

Write \((x)_r=x(x-1)\cdots(x-r+1)\), \(b=44\) and
\(\lambda=\log(d/b)\). Use the [conditioned unit-intensity
law](gfn_size_conditioning.md#conditioning-on-total-size)
as a *reference*, not as a fitted prediction for an
actual ranking. Mark r distinct increments, leaving
an unconstrained residual sum. For \(1\le r\le6\)
and \(d\le65536\),
\[
 E(X)_r=\int_{[b,d]^r}
 \frac{\omega((H-\sum x_i)/b)}{\omega(H/b)}
 \prod_i\frac{dx_i}{x_i}
 =\lambda^r(1+\theta_r),\quad |\theta_r|<10^{-140}.
\]
Here \(\omega\) is Buchstab's function. The residual
cannot be empty and both arguments exceed 100.
Use the [factorial contraction](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals)
at 100. In the .99-density sensitivity move the lost
prime probability to composites with X=0 so that the
count law is preserved. All moment bounds below apply
directly whenever their moment hypotheses hold.

For a set B of disjoint consecutive positive integer
pairs \((m,m+1)\), put
\[
 P(x)=\prod_{(m,m+1)\in B}\frac{(x-m)(x-m-1)}{m(m+1)}
     =\sum_{j=0}^{2|B|}c_j(x)_j .
\]
Each factor is nonnegative on the integers and P(0)=1.
Thus \(P(x)\ge{\bf1}_{x=0}\) on the count support.
Every prime has X=0. Under moment matching this gives
a posterior upper bound \(U=\sum c_j E(X)_j\).

The [replay](gfn_count_moments.py) searches for small
values using floating point only to propose nodes.
For each proposal let V contain zero and the roots.
Evaluate the Lagrange cardinal polynomials on V by
the prescribed moment functional, obtaining weights
\(w_v\). Multiplication by \(x-m\) in the factorial
basis uses \(x(x)_j=(x)_{j+1}+j(x)_j\).
Every weight is strictly positive throughout the
directed moment enclosure. By interpolation they sum
to one and reproduce every moment through the target
order. This gives the matching integer law with
\(w_0=U\). Existence of the primal law and polynomial
proves global optimality among integer count laws,
regardless of the range used in proposing the roots.

## Finite supply

For independent scores and independent conditional
outcomes, U and the marginal prime probability \(\pi\)
give the [sharp two-point relaxation](gfn_mask_extremum.md#how-much-can-a-multilevel-score-buy).
The 3,271,642 measured survivors give a binomial count
of favorable scores with probability \(\pi/U\) in
the extremal law. All cutoffs use the gross target
.504091771761. At the lower height and nominal density,
the necessary U values for 11, 12 and 13 tests are
.0715631731795, .0650270624950 and .0595686703354.

| d | Order | Positive nodes | U | 11 tests | 12 tests | 13 tests |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4,096 | 2 | 5,6 | .17391836 | .537761 | .537807 | .537820 |
| 4,096 | 4 | 3,4,8,9 | .05998548 | .471029 | .490261 | .505171 |
| 4,096 | 6 | 2,3,6,7,10,11 | .02950167 | .280636 | .301843 | .322406 |
| 65,536 | 2 | 8,9 | .11779731 | .536049 | .537106 | .537551 |
| 65,536 | 4 | 6,7,11,12 | .02807895 | .268957 | .289477 | .309412 |
| 65,536 | 6 | 4,5,9,10,14,15 | .00942197 | .098895 | .107385 | .115795 |

The table gives the low-height nominal model. At both
heights and both densities, order two leaves all three
quotas possible. Order six rules them all out. Order
four rules them out through 65,536 bits. The exception
at 4,096 bits with 13 jobs is sensitive to prime mass.

| H | Multiplier | 11 tests | 12 tests | 13 tests |
| ---: | ---: | ---: | ---: | ---: |
| 332,192,807 | 1 | .47102866 | .49026134 | .50517079 |
| 332,192,807 | .99 | .46979804 | .48862238 | .50312233 |
| 333,192,839 | 1 | .47066503 | .48977593 | .50456283 |
| 333,192,839 | .99 | .46942176 | .48812336 | .50250102 |

For nominal low height the fourth-order ceiling for 13
jobs falls from .504093220404 at d=4,207 to .504083823694
at **4,208**. Both use the same positive nodes and the
directed bounds cover the baseline errors. The relaxed
class with \(|E(X)_r/\lambda^r-1|\le10^{-140}\) has a
nonincreasing optimal zero mass with increasing d.
Binomially thin a count from the larger mean by the
ratio of the means. This scales each factorial moment
by the corresponding power and can only increase the
zero mass. Thus 4,208 is the first excluded integer d
in this relaxation. Actual wider windows need not have
calibrated moments after ranking.

### How much departure is necessary?

For \(d=4096\), the fourth-order coefficients are
\((1,-11/18,23/144,-1/48,1/864)\).
If the moments can differ from \(\lambda^j\) by a
relative \(\epsilon\), the ceiling can increase by
at most
\[
 \epsilon\sum_{j=1}^4 |c_j|\lambda^j
  =8.4835247941203\,\epsilon .
\]
Decreasing the odd moments and increasing the even
moments attains this at the count level up to
\(\epsilon=.001365\). All Lagrange weights are
positive at both ends and affine in the perturbation.
To reach the necessary posterior cap under independent
supply, at least one relative difference must reach
**.00136472669 for 11 jobs** or **.00059427916 for
12 jobs** at nominal low height. This is a necessary
change, with no evidence an actual ranker supplies it.

### Arbitrary dependence and aggregate evidence

Fix the selection coins and use the list the search
would test after only failure feedback. Pad any short
list to k distinct rows. Any success requires a prime
on this list. Average X over a uniformly chosen row of
that list and over all evidence. The union bound gives
\(P(\text{hit})\le k E[P(X)]\) for this **single
aggregate distribution**. The result needs neither
independent scores nor a moment bound in each score
bin. It requires that a failed test supply only the
binary outcome for purposes of choosing later tests.

| d | Order | Gross ceiling for 13 at matching moments | Necessary relative shift for 11 | For 12 | For 13 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 6 | .383522 | .00072379 | .00055447 | .00041120 |
| 65,536 | 4 | .365027 | .00193678 | .00152003 | .00116739 |
| 65,536 | 6 | .122486 | .00120560 | .00107913 | .00097212 |

Each shift rounds down
\((.504091771761/k-U)/\sum_{j>0}|c_j|\lambda^j\).
These are necessary even for dependence that favors
a discovery. Matching all one-point intensities of
*proper* factors after conditioning on total size
would already fix prime probability by their first
size-weighted integral. The limited windows here
avoid that trivial identification.

## Can the favorable count law coexist with the prior?

Yes in this model, using an oracle. For a proposed
positive node m, integrate exactly m increments from
the window and keep all the residual increments
above d. Then
\[
 p_m=\Pr(X=m)=\frac1{m!}\int_{[b,d]^m}
 \frac{\omega((H-\sum_i x_i)/d)/d}{\omega(H/b)/b}
 \prod_i\frac{dx_i}{x_i}
 =\frac bd\frac{\lambda^m}{m!}(1+\theta'_m).
\]
All nodes satisfy \(H-md>100d\), so again
\(|\theta'_m|<10^{-140}\). Tag every prime. For
\(X=m>0\) at a chosen node, tag independently with
probability \((\pi/U)w_m/p_m\). Reject all other
composites. The replay verifies that these rates
are feasible for all six node sets. At d=4,096
and order four their maximum is below .00001456.
The tag probability is \(\pi/U\), and the count
law given a tag is exactly w. The untagged group
also matches the original moments by subtraction.
The construction uses actual primality in creating
the tag, which precludes any computational credit.

### Preserving location-dependent moments

An independent calculation strengthened the 4,096-bit
fourth-order example. Put \(F(dx)=dx/(\lambda x)\)
on the window. The r-point factorial density relative
to \(F^r\) is \(\lambda^r\) times the first Buchstab
ratio above. Decompose it into a constant and centered
kernels \(T_{r,s}\) on every s-subset of coordinates
by inclusion-exclusion of conditional expectations
under \(F^r\). Each nonconstant kernel is bounded
by \(2^s\lambda^r10^{-140}\) and integrates to zero
in every argument.

At each positive node m give the **randomly ordered**
locations joint mass density relative to \(F^m\)
\[
 h_m(x_1,\ldots,x_m)=w_m+
 \sum_{s=1}^{\min(m,4)}\sum_{|S|=s} f_{m,s}(x_S).
\]
For each s solve the linear system
\(\sum_m(m)_r f_{m,s}=T_{r,s}\), \(s\le r\le4\)
using the largest \(5-s\) positive nodes and setting
the other kernels to zero. Factoring \((m)_s\)
leaves a falling-factorial Vandermonde on \(m-s\).
The four absolute determinants are 518400, 967680,
169344 and 3024. Cofactors are at most \(6\cdot3024^3\).
Even summing the at most 255 subsets changes a density
by less than \(2\cdot10^{-122}\). All stay positive
and the tag probability conditional on the locations
stays below 16 per million at the positive nodes
by the same pointwise prior ratio. Integrating out
unused coordinates kills every kernel meeting them.
The systems therefore reproduce all four factorial
moment measures exactly. These moments alone cannot
rule out the nominal 13-job oracle.

For an exact finite control take \(F=(1/3,2/3)\),
centered \(g=(2,-1)\), weights at 3,4,8,9 equal to
\(1/8,3/5,7/40,1/25\), and remaining weight at zero.
For \(s>0\) set \(T_{r,s}=10^{-12}(2r-3s)(-1)^s\prod g(x_i)\).
Rational elimination and direct marginalization passed
all 792 ordered positive-node configurations and
30 ordered factorial densities. The independent
65-digit calculation reproduced the four-moment
weights, binomial scores and error sensitivities.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_count_moments.py
~~~

Two parent M4 runs took 1.28 CPU / 1.41 wall seconds,
peak RSS 72,237,056 bytes. Independent pilot, margins
and rational tensor checks used .34 CPU / .36 wall
seconds, peak RSS 16,908,288 bytes. No new device or
cloud work. These bounds concern unobserved counts
and make no exclusions of actual candidates. The
[one-winner price](gfn_late_window.md#one-independently-verified-winner)
and [full campaign](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
receive **0% saving, 1.00×**.

The next practical test is a fixed candidate-side
feature with a predicted effect on a subsequent count
distribution. Use disjoint bands for scoring and
testing, keep the full multiplicity of hits before
deduplicating survivors, and compare its direction
with a conventional held-out sieve. Require evidence
of transfer across bands before buying larger labels.

# Deterministic top six from all common-length reflections

## Protocol · 2026-12-19

At every slot of the [rounded draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) take the
sign of the full-length unscaled reflected overlap.
Use the same Walsh–Hadamard coefficients as the
[weighted sampler](prime_reflection_weights.md). Select the six
tags with greatest squared coefficients. Break ties
by lower tag and test whether the bound survives
arbitrary tie resolution. No observation on the
fresh anchor outside these signs enters ranking.
Allow a fixed relabeling and signed permutations
specified before the anchor. The main metric is
the probability that a prime occurs among the six.
Retire the method if a rigorous upper bound on the
specified draw, including exceptional grids, is
below half. Grant free extraction, sorting and proof
when deriving an upper bound. Separately charge
the production operations and the independent replay.

For \(t=2^{24}\) use squared scores divided by \(t\).
Split the event at a threshold \(A\) between 16
and 30. Bound the number of high scores by one-sided
polynomials for a squared sum of fair signs, using
low degrees to permit a deep sieve. For the lower
count try a polynomial of the form
\((y-A)(B-y)q(y)^2\) or another certified minorant.
Use exact second moments or an upper bound from
the joint moments at two different Walsh rows.
Control the risk of fewer than six entries above
the threshold, including ties. Compare raw powers
with optimized polynomial bounds. Use degrees up
to the verified transfer limit. Search analytically
over thresholds, auxiliary roots, quadrature and
sieve exponents, then certify the chosen constants
by exact or outward-rounded calculations.

On small grids compare the direct and fast
transforms, select the deterministic top six and
evaluate the earlier squared-weight sampler on
the same prime labels. Include uniform ranking,
an independent sieve or direct proof of the toy
labels, and ties. Use exhaustive fair signs to
check moments, shortfalls and the covariance
argument. These are arithmetic checks with no
training, tuning on a prime holdout or inference
from small-data enrichment. Retain any failed
bound and its reason.

## Additional controls fixed before reading toy prime flags

For the production inequality, include an extended
top-215 test using the same scores. Price the implied
minimum number of complete attempts using the full
trace cost and one independent replay. For the
small checks use \(k=12,14\), \(d=k-5\), \(W=15\),
\(C=256\), four denominators 269, 311, 383, 491
with numerator one, and \(2^{k-5}\) successive
anchors from zero. Test the actual rounded formula
and the distinctness of each list. Use the same
wheel and all 16 slots for all selectors. Test all
labels by trial division and an independent library
test. Measure on all anchors the fraction hitting
a prime among the six greatest absolute Walsh
coordinates, six uniform distinct slots, and six
independent draws with probabilities proportional
to squared coordinates. For the first two also
report prime count and the share of available
prime occurrences. Include equal scores across
the cutoff. Repeated labels on different anchors
are allowed in this finite input average and must
be counted. These panels check the selection
algorithms only. Both production witnesses are
fixed before seeing the flags.

Check the centered Fejér moment constants, the
triangular gap deficit and the two-anchor covariance
calculation independently, including all even
sizes through 512 on the indicated menus. Use exact
small moments and direct evaluation of a Hermite
majorant on the fair cube, including equality at
the threshold. Challenge ignoring the degree-\(t\)
alias and interpreting fair-cube moments as
independent transformed scores.

## What the deterministic ranking can achieve

Put \(t=2^{24}\). Use all \(t\) actual unscaled signs
\(v_e\) with common length \(l=83048426\) and put
\[
     S_s=\sum_e H_{se}v_e,\qquad X_s=S_s/4096 .
\]
The usual Walsh entries are \(H_{se}=(-1)^{s\cdot e}\).
In fact the proof allows **any** \(t\)-by-\(t\) sign
matrix with orthogonal rows, and any bijection between
rows and tags, chosen from the grid and independent
training before drawing the anchor. Order by decreasing
\(S_s^2\). All ties may be resolved arbitrarily.

For one [random rounded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and one independent uniform anchor, the probability
of any prime in the first \(k\) places satisfies

| \(k\) | Threshold \(|S_s|\ge 2j\) | Too few high scores, excluding overflow | Any high prime | Total below |
| ---: | ---: | ---: | ---: | ---: |
| 6 | \(j=9318\) | .034872 | .054320 | **.094605** |
| 215 | \(j=8397\) | .104156 | .383463 | **.493032** |

Totals use the unrounded terms and include .0054
for exceptional grids and less than .000014461
for overflow. The only prime distribution assumption
is the size of the denominator-prime pool from the
[Dirichlet GRH estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md).
The bound counts **actual primes** among labels,
allowing perfect verification. It needs no statistical
independence of prime outcomes or Walsh coordinates.
Binary proof feedback may stop the list. The first
success still belongs to the all-failure list.

In particular the procedure needs **at least 216 list
positions** to have half odds on the specified draw.
Using the [modeled proof paths](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
a budget covering 216 complete attempts and one
independent replay, 75 reserve days and two hours
of setup costs at least 23.12 or 28.83 single-T4
years at the two throughput endpoints. The calculation
is \((217d+75+2/24)/365.25\) for \(d\) days per path,
using 498,291,255 squares at .0066899224 seconds
and 830,488,157 linear operations at zero or .001
seconds. This is a necessary full-list budget in this
model. Expected stop-on-hit time, partial tests,
redraws and changing ranking rules are separate questions.
No evidence here shows 216 attempts would suffice.

## Transferring one-sided bounds

In the [centered Fejér calculation](prime_reflection_slabs.md)
the prime-researcher replaces isolated thresholds by
the sum of the missing lengths in short carry gaps.
Subtracting the kernel mean before taking moments
keeps the independent uniform contribution small.
Use its full 83,000,000-position interval and the
rows for degrees 64 and 512. Their risks add to
at most \(.0016+.0038\). The [independent checks](prime_walsh_checks.py)
sum all 24 signed-difference sizes at every scale
and evaluate the gap lower bound at every even
multiplicity. They give respective risks below
.001296 and .003655, with correlation exponents
above 188,347 and 83,818. Retain the coarser
published constants in the proof.

Write \(\mathbb E_0\) for independent fair signs
and \(\mathbb E_a\) for the true anchor on a good
grid. For \(\epsilon=2^{-100}\) use

1. For any nonnegative function \(B\) of degree
   at most 500 on the sign cube,
   \(\mathbb E_a B\le(1+\epsilon)\mathbb E_0 B\).
2. For such \(B\) of degree at most 64 and any
   fixed row label \(N_s\),
   \[
    \mathbb E_a B{\bf1}_{N_s\ {\rm prime}}
      \le(1+\epsilon)\frac{12.59690}{88000\log2}
                               \mathbb E_0 B.                 \tag{1}
   \]

Each coefficient has magnitude bounded by the fair
mean of \(B\). The [checker](prime_walsh_top.py) sums
the binomial coefficients through the actual degree,
charges the affine reindexing and all carry intervals,
then for (1) also charges the Ramanujan square's
absolute coefficient mass times \(G\) through
\(2^{176000+48}\). The other estimate only needs
frequency zero. No normalization by an exceedingly
small probability of a particular score vector occurs.

For \(A=(2j)^2\), if at least \(k\) coordinates
satisfy \(S_s^2\ge A\), every selected row meets this
inequality. Even an arbitrary prime-favoring tie
choice is covered by charging every qualifying
coordinate in (1). If there are fewer than \(k\)
large coordinates, charge the whole event.

### Bounding all high primes

Write \(y=S_s^2\). Choose 17 strictly increasing
nodes \(b_i\) with \(A\) an interior node. Interpolate
\(U(b_i)={\bf1}_{b_i\ge A}\) and \(U'(b_i)=0\)
except at \(A\). The unique polynomial has degree
at most 32 in \(y\). It is a majorant on the real line.

Indeed its derivative has 16 roots at the stationary
nodes and 15 more by Rolle between successive nodes
of equal value. The 31 roots exhaust its degree,
so all are simple. It is increasing on the interval
crossing from the last zero to \(A\). The last zero
is a minimum. Each previous zero is likewise a
minimum, with a maximum between. The first stationary
node above \(A\) is a minimum of value one, since
the derivative must change sign between it and \(A\).
The remaining stationary nodes above \(A\) are
also minima of value one. This proves the assertion
including both unbounded tails.

The nodes were chosen by diagonalizing the multiplication
matrix for \(S^2/t\) in the even orthonormal polynomial
basis, modifying its last diagonal to include \(A/t\).
For the tridiagonal matrix write \(b_j^2=j(1-(j-1)/t)\)
locally. Its diagonal entries before the modification
are \(b_{2i}^2+b_{2i+1}^2\), with off-diagonal
\(b_{2i+1}b_{2i+2}\). The prescribed eigenvalue fixes
the last diagonal by tridiagonal elimination. The
other nodes were rounded to thousandths and then
to integer values of \(y\). The certificate needs
only the explicit ordered integer nodes and the
derivative argument, so eigenvalue accuracy is
immaterial.

For \(M_r=\mathbb E_0 S^{2r}\) use \(M_0=1\) and
\[
 M_j=\sum_{r=0}^{j-1}
 \left(t\binom{2j-1}{2r}-\binom{2j-1}{2r-1}\right)M_r ,
\]
with a negative lower index giving zero. This is
coefficient comparison in \(F'\cosh x=tF\sinh x\)
for \(F(x)=(\cosh x)^t\). All Hermite contributions
are evaluated exactly with these moments. The fair
expected total majorant mass over all rows is
263.023440 or 1,856.788567 rounded up. The best
raw power \(t M_i/A^i\) through \(i=32\) instead
costs 760.196159 or 5,331.768735 rounded up.
For the larger list this crude bound already gives
a prime contribution above one. Apply (1) to the
degree-64 majorant in each row and sum.

### Bounding a shortage of high scores

Every possible \(S_s\) is even. First pay for any
\(|S_s|>30720\) by the degree-56 moment, at most
\[
  (1+\epsilon)t M_{28}/30720^{56}<.000014461.
\]
This allows a lower polynomial tested on just 15,361
nonnegative even points, independently of its values
outside the window.

Let \(J_i(S)\) be the coefficient of \(z^i\) in
\((1+z)^{(t+S)/2}(1-z)^{(t-S)/2}\).
The [exact witness](prime_walsh_top.py) contains two
lists of 126 signed integers \(w_j\). Set
\[
 u_j=\operatorname{sgn}(w_j)
 \left\lfloor\frac{2^{2400}|w_j|}
 {10^{16}\sqrt{\binom{t}{2j}}}\right\rfloor,\qquad
 P(S)=2^{-2400}\sum_{j=0}^{125}u_j J_{2j}(S).
\]
Use \(\mathcal L=(P-\delta)/c\) with \((\delta,c)\)
equal to \((4\cdot10^{-9},1.000001)\) and
\((8\cdot10^{-8},1.008)\), respectively. The exact
maxima below the cutoff and at or above it, restricted
to the checked lattice, satisfy \(P\le\delta\)
and \(P\le c\), respectively. Thus
\(\mathcal L\le{\bf1}_{S^2\ge A}\) throughout this
window. The checker multiplies by \(250!\) to clear
the denominators in
\[
  (i+1)!J_{i+1}=S(i!J_i)-i(t-i+1)(i-1)!J_{i-1}.
\]
The resulting integer polynomial is even and all
lattice comparisons use integer arithmetic.

To find the witnesses I approximately projected
the constant one in the fair \(L^2\) norm onto the
halfspaces bounding the polynomial by zero below
the cutoff and one above it. The basis
\(J_i/\sqrt{\binom ti}\) is orthonormal. I used a
dual active-set iteration, adding the most violated
normalized row, solving the active Gram system in
least squares and dropping coefficients that reached
zero. The search began on every sixteenth lattice
index plus both cutoff neighbors, adding points
within eight of active constraints. Several runs
hit the 200-iteration limit. I rounded the coefficients
to units of \(10^{-16}\) and paid for the measured
violations with \(\delta,c\). The witnesses require
neither numerical convergence nor optimality.

Let \(L=\sum_s\mathcal L(S_s)\). The [row covariance
identity](prime_walsh_covariance.md) gives
\[
 \begin{aligned}
 \nu&=\mathbb E_0 L=t(2^{-2400}u_0-\delta)/c,\\
 V&=\operatorname{Var}_0 L=
 \frac{t}{2^{4800}c^2}\sum_{j=2}^{125}u_j^2
     \left(\binom{t}{2j}+(t-1)(-1)^j\binom{t/2}{j}\right).
 \end{aligned}
\]
The \(j=1\) term cancels exactly. Distinct rows
agree on half their signs, giving the coefficient
of \(z^{2j}\) in \((1-z^2)^{t/2}\) for the cross
moment. The two \((\nu,V)\) pairs are approximately
\((30.52320,23.53702)\) and \((255.04379,195.85902)\).
Put \(h=\nu-k+1>0\). Outside overflow a shortage
implies \(L\le k-1\), so
\((L-\nu-V/h)^2\ge(h+V/h)^2\).
Transfer this **whole nonnegative square** of degree
500. Its fair mean is \(V+(V/h)^2\). Thus the
shortage contribution is at most
\((1+\epsilon)V/(V+h^2)\), without assuming that
a nonlinear function of the row scores is independent
of the prime labels.

## Controls, prices and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_walsh_top.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_walsh_checks.py
~~~

The [controls](prime_walsh_checks.py) checked 1,024
circular configurations, including 168 with short
gaps but positive mass on both signs. Exhausting
all 16 and 256 fair inputs at sizes four and eight
verified the moments, degree-two cancellation,
shared final degree, a separate Hermite expression
and the row covariance. The observed count variances
at \(|S|\ge2\) were 2.25 and 5.27734375. Treating
rows as independent gives .9375 and 1.58935546875.

The reduced rounded grids used all the preregistered
anchors. Each distinct label was checked both by trial
division through the square root of the size ceiling
and FLINT integer primality. The rate columns average
the probability of at least one prime over all starts,
integrating the randomized controls exactly.

| Height | Anchors | Distinct labels | Prime occurrences | Top-six primes | Recall | Top-six hit | Uniform hit | Weighted hit |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 128 | 528 | 465 | 156 | .33548 | .78906 | .78886 | .64279 |
| 14 | 512 | 2,128 | 1,656 | 596 | .35990 | .72852 | .74571 | .60124 |

Direct character sums matched all fast transforms.
The ranking cutoff tied on 108 and 388 anchors.
The inputs included 1,520 and 6,064 duplicate label
occurrences across starts. Uniform sampling without
replacement has recall \(6/16\), giving deterministic
yield ratios .89462 and .95974. These are exact
results on two finite panels, without a statistical
transfer or an independent-trials confidence interval.
The physical result comes from the analytic bounds.

The production pass compares 1,393,321,381,462,016
pairs directly after generation and shift additions.
The in-place transform needs 402,653,184 signed
additions or subtractions in 67,108,864 bytes.
Add absolute values and a pass maintaining the
largest \(k\) magnitudes with their tags. Arbitrary
dense orthogonal sign matrices could cost more.
All feature work is free in the probability proof.

The combined exact witness replay took .28 M4 CPU
seconds, .29 wall seconds and 30,900,224 bytes
peak RSS. Independent controls took .33 M4 CPU
seconds, .35 wall seconds and 50,495,488 bytes.
Including the polynomial searches and the first
six-only certificate run, all eight timed jobs
used 2.19 M4 CPU seconds and 2.39 wall seconds,
peaking at 112,279,552 bytes. A prime-researcher
independently reviewed the Hermite signs, carry
costs, moments, integer scaling and overflow bound.

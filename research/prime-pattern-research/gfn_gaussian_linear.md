# Free additions in symbolic Gaussian screening formulas

## Protocol before replay · December 21, 2026

The [pivot count](gfn_gaussian_pivots.md) used multilinearity
of exponent determinants, which does not cover additions.
Test a degree argument allowing arbitrary scalar linear
operations, products and quotients. Treat Gaussian prime
factors as independent formal inputs over the complex
numbers. Ask for identities computing the prescribed
powers of both projected axes, allowing reciprocal keys.
Grant **all** Laurent monomials of absolute total degree
at most 32 for free on the pivot coordinates. Count one
gate for a product or quotient of two available values.
Allow cancellations, reuse and arbitrary scalar constants.

Try to retain a bound of 16 gates per independent dimension
at m by counting the generic fiber of a power map, adding
reciprocal variables, then replacing each gate variable by
a shifted 32nd power in the gate equations. Check the
isolated-point hypothesis, especially after clearing
denominators. Require independent review. Stress the
argument with a smaller radius two over a finite field
as an arithmetic control. Use two variables, a reciprocal
input, four gates, both a product and a quotient, and a
special fiber containing an extraneous branch. Require
the exact generic count including all lifted points and
verify nonsingularity. Check that singular shifts and
equal target values can lose the generic count or isolation.

At the four earlier scalar-product budgets compute the
new rank ceilings and inventory bounds. Reprice the
.50 and .45 survival caps at 16 products per dimension
with the same optimistic overheads. Compare with the two
old T4 prices. This is a bound on formulas in independent
symbols. It does not address finite-field implementations
that use relations among the actual inputs.

## Counting lifts over the complex numbers

Let d be the [projected support dimension](gfn_gaussian_pivots.md#why-pivot-coordinates-suffice).
Choose d independent powered axis outputs on these d
columns. Freeze every other input variable at generic
nonzero values. This avoids making any circuit divisor
identically zero. Write x for the d pivot inputs.
The outputs on the torus are monomials with nonzero
scalar coefficients and exponent matrix \(D A\), where
A is an integer matrix of full rank and \(D=m\) for
the sign-folded keys. By Smith normal form, monomial
changes of variables and outputs reduce the equations
to d separate nonzero power equations. Every torus
fiber has size \(D^d|\det A|\) and the map is finite.

Choose a generic target so that the fiber avoids all
poles and all zeros of denominators used at any step.
Such a target exists because the excluded subsets of
the input torus have dimension below d, and so do
their images. Fixed formulas and characteristic zero
are used here. Each valid point determines exactly
one vector of t nonlinear gate values g. Linear
expressions are substituted into the gate and output
equations.

Take \(K=32\). Add d variables \(y_i\) with
\(x_i y_i=1\). All free Laurent monomials now have
polynomial degree at most K. For each gate replace
\(g_j\) by \(z_j^K+c_j\) with \(c_j\) avoiding its
finitely many values on the selected fiber. There
are \(K^t\) distinct lifts per point. Linear
combinations of inputs and gate values have degree
at most K. Thus an equation for a product or cleared
quotient has degree at most \(2K\), and each of
the d outputs has degree at most K.

The lifted system has \(2d+t\) equations in as many
variables. Its selected solutions are isolated. Locally
all quotients are valid, all gates uniquely determined,
the torus fiber finite and the lift maps unramified.
Additional components at poles after clearing denominators
do not pass through these points. The affine Bézout
bound for isolated solutions gives
\[
 K^t D^d|\det A| \le 2^d(2K)^t K^d,\qquad
 t\ge d\log_2(D/(2K))+\log_2|\det A|.
\]
This proves **16d** for m and **17d** for 2m with
free linear operations, including cancellations. The
prime-researcher independently reviewed the specialization,
pole, lifting and isolated-solution steps.

## Small controls and prices

The [arithmetic control](gfn_gaussian_linear.py) uses
\(u=x^2,\ v=y^{-2}\) over the field of 97 elements. Set
\[
 g_1=(u-v)(u+v),\quad g_2=g_1/(u-v),\quad
 g_3=(g_2-v)^2,\quad g_4=(g_2-u)^2 .
\]
The outputs are \(x^4,y^{-4}\) away from the pole.
The target (1,16) gave the expected 16 pairs. At K=2
the shifts (1,1,0,0) gave 256 distinct lifts, all
with invertible eight-by-eight Jacobians. Changing the
third shift to one left 128 singular points. For target
(1,1), after clearing the quotient, \(u=v\), \(g_1=0\)
and \(g_2=u+1\) describe an entire extra curve. There
were 192 such input pairs over the test field. These
check precisely the two exceptional choices in the proof.

| Product or quotient budget | Dimension cap | Raw ceiling | Minimum survival |
| ---: | ---: | ---: | ---: |
| 10,144 | 634 | 2,014,738 | 77.9447% |
| 13,246 | 827 | 2,306,894 | 68.0734% |
| 15,826 | 989 | 2,505,745 | 62.6713% |
| 17,686 | 1,105 | 2,628,567 | 59.7429% |

Under the [same proportional pricing](gfn_gaussian_pivots.md#inverse-price-test)
and optimistic job costs, .50 survival requires at
least 28,416 nonlinear gates per passing position.
The resulting 113,935.899 / 127,764.790 T4-years lose
1.408300% / 1.474739% (.986113× / .985467×). Seconds
per product would have to fall by 37.75% / 44.30%
to break even. At .45 survival, 39,904 gates give
115,630.282 / 129,459.173 T4-years, losses of 2.916381%
/ 2.820471% (.971663× / .972569×), requiring reductions
of 55.67% / 60.34%. The survival caps, fixed inventory
and price conversion are assumptions. These are no
claims about codes exploiting the values at an actual q.

## Sharper input polytope protocol

An independent review identified a sharper estimate
for the original input set. Use the Newton polytope
of those starts and the mixed-volume bound on isolated
torus solutions. Treat a conjugate pair as a hexagon,
a single split pivot as an interval and an inert pivot
as a longer interval. Check small block volumes and
input containment for all projected raw inputs with
up to two large factors, including rational norms and
missing conjugate columns. Count all possible inert
pivots by a rational prime sieve and an independent
primality routine. Round the implied lower bound on
products outwards with interval arithmetic at the
two inventory thresholds and invert at the four
budgets. Require the result to lie between the
relaxed free-linear price and the multiplicative one
when using only the universal bound on inert counts.

## Bound for the original axes and norms

Let P contain zero and the exponent vectors of the
original free Laurent starts in the d coordinates.
Shift the t gate variables by generic constants to
keep all chosen solutions in the torus, with no power
substitution this time. Define
\[
 Q=\operatorname{conv}\big((P,0),(0,e_1),\ldots,(0,e_t)\big).
\]
Here the \(e_j\) are the gate coordinate vectors. Each
linear expression has Newton polytope contained in Q.
Each product or cleared quotient equation is supported
in \(2Q\), and each output equation in Q.

By the Bernstein mixed-volume upper bound for isolated
torus roots and monotonicity under containment, the
generic fiber size is at most
\[
 2^t(d+t)!\operatorname{vol}_{d+t}(Q)
   =2^t d!\operatorname{vol}_d(P).
\]
Each added gate coordinate forms a height-one pyramid,
which proves the equality. As before it suffices to
bound the isolated roots away from cleared poles.
Taking P to be the one-norm ball of radius 32 gives
normalized volume \(64^d\), recovering the first
bound independently.

For the original starts take P to be the convex hull
of the following blocks in disjoint coordinate spaces.

* Each inert coordinate has the interval \([-32,32]\).
* Each split coordinate without its conjugate has the
  interval \([-16,16]\).
* Each fully projected split pair has the hexagon
  \(16\operatorname{conv}(\pm e_1,\pm e_2,\pm(e_1+e_2))\).

One large factor of an axis contributes a single unit
coordinate, possibly omitted. In its rational norm
the contribution is instead a split pair, one surviving
coordinate of such a pair, or twice an inert coordinate.
Even if a column was omitted, its conjugate can still
contribute to the norm. Each factor through eighth
powers takes at most half of one indicated block.
There are at most two, so every starting exponent lies
in P. This also gives the gauge test in the code,
using \(\max(|x|,|y|,|x-y|)/16\) for a hexagon.

Normalized volumes multiply for these convex hulls of
blocks. Triangulate the boundary of each block, cone
to the origin, and combine the simplices from the
different blocks. Their determinants multiply because
the coordinate spaces are disjoint. For i inert
coordinates and b projected split pairs the volume
is \(64^i32^{d-i}(3/2)^b\), since the hexagon's twice
area is \(6\cdot16^2=1536\). Consequently at m
\[
 t\ \ge\ 17d-i-b\log_2(3/2)+\log_2|\det A|.
\]
For a uniform lower bound use \(i=\min(d,589)\),
\(b=\lfloor(d-i)/2\rfloor\) and drop the determinant
term. The expression decreases as i increases even
when b loses one. The possible inert count 589 came
from the rational primes \(p=3\bmod4\) with
\(449<p^2\le U\), independently by Eratosthenes
and FLINT. The first and last norms were 529 and
90,992,521. There were 714 raw and rational norm
block checks. Exact integer bit lengths of \(3^b\)
and 128-bit interval logarithms gave the same ceilings.

| Gate budget | Dimension cap | Signed ceiling | Minimum survival |
| ---: | ---: | ---: | ---: |
| 10,144 | 632 | 2,011,397 | 78.0742% |
| 13,246 | 817 | 2,293,370 | 68.4749% |
| 15,826 | 972 | 2,486,656 | 63.1524% |
| 17,686 | 1,083 | 2,606,389 | 60.2513% |

At .50 survival the lower count rises to **29,257**
gates per passing position, costing 114,059.939 /
127,888.830 T4-years under the price transfer. The
losses are 1.518701% / 1.573256% (.985040× / .984511×).
At .45 it rises to **41,253**, costing 115,829.248 /
129,658.139, losses of 3.093470% / 2.978496% (.969994× /
.971077×). The corresponding break-even cuts in seconds
per product are **39.54% / 45.90%** and **57.12% /
61.63%**. These limits apply to a fixed supported set of
literal powered keys, even with free linear operations
on the original starts. They leave open q-dependent
selection, early retirements and other representations.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_linear.py
~~~

The two replays used 1.84 M4 CPU / 1.99 wall seconds,
peak RSS 71,614,464 bytes. Two additional regressions
of the shared pivot driver reproduced its entire
numerical output at 1.95 CPU / 2.19 wall seconds,
peak RSS 71,155,712 bytes. No GPU or cloud work.

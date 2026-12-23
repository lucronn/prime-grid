# Complete-period tests of bivariate maps on the two actual axes

## Question before the spacing calculation

On the [five-factor grid](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
use the actual triple products X and pair products Y as
arguments. The natural parametrization of S is \(XY\).
Consider replacing it by an integral polynomial \(G(X,Y)\)
of degree at most 256 in each argument. Require at least
1,600,003 distinct qualifying grid products among its
values at distinct axis pairs. Permit any selection of
the pairs, even before canonicalization or screening.
Compare the complete-period residual factors after
\(B=234858361249\cdot2^{44}\), conditional on the same
prior screen, against the original bivariate parametrization.
This tests one explanation for enrichment. It supplies
no primality labels or guarantee for a finite selected set.

**Prediction.** The X spacing forces the map to be affine
in X on every sufficiently populated row. Enough such
rows force this polynomial identity globally. The coefficient
of X is small at those Y, so a second spacing argument forces
it to be affine in Y as well. Then modulo every prime
beyond B, at most one Y can make the X slope vanish, while
the original product has exactly one such Y. Hence no
selection of these maps beats the native residual product
at any individual prime or cumulatively.

Test the required integer inequalities on the two frozen
axes and the actual S interval. Only if they pass, find
the largest common degree certified by the same sufficient
test. Check the adjacent degree limitation of that test.
Verify root counts by exhaustive small-prime enumeration
and include a counterexample if allowing a slope with
two exceptional fibers can improve a local score. Count
distinct outputs when using supply. Reject the argument
if a nonzero slope can vanish identically at a post-screen
prime or a spacing assumption fails.

## Scope after the spacing pilot

The least gaps on X and Y have logs to base two of
51.39 and 23.17. The minimum spans across 16 X gaps
and two Y gaps have logs of 75.43 and 41.58. Try the
stronger assumption that G is rational and takes integer
values everywhere on the integer lattice. The leading
coefficient estimate then loses a factorial. Use just
the power-of-two lower bounds 51, 23, 75 and 41 in
the appropriate steps, with an additional span over
256 X gaps of at least \(2^{80}\). Test the prespecified
degree 256 and then the counting limit. For smaller
degree bounds one can apply any larger successful limit.
Compute the count again for actual canonical and
32-bit-screened row masks, allowing any subset. Check
that admitting an arbitrary number of exceptional Y
fibers would have to overcome the denominator \(q^2\)
at each prime. Quantify this last observation even when
the Y degree is too large for rigidity.

## Stronger degree test after the row counts

The bidegree counting limits for nominal supply were
321 on the unrestricted rectangle, 337 on canonical
inputs and 391 on inputs after the 32-bit screen.
For a total-degree limit D and true X degree k at
least two, only \(D-k\) rows may kill the leading
coefficient. Elsewhere at most k samples can be in
range when \(k\ge3\). At degree two use a cap of
32 samples from the 16-gap spacing. If X degree is
one, force at least \(D\) rows with 257 observations
to constrain its slope. Test the largest common D
certified by these separate counts and record the
case limiting D. For the series over progression
primes \(q=2nk+1>B\), the first admissible integer k
is \(B/(2n)\) itself. Include it even when \(B+1\)
is composite. This corrects a one-position omission
in the exploratory estimate.

Also check a five-observation variant of the linear
slope case since the pilot gave at least \(2^{70}\)
for the span over four X gaps. It permits an absolute
slope below \(2^{78}\), still below B. Retain the
257-observation control.

## The two degree certificates

Write M for the required number of distinct outputs. Choose
one generating pair per output. Use the [canonical interval](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
for S, of width
\(W=193263484521465499454584851349182261698756608<2^{148}\).
The proof works for any distinct integer values in the interval.
The [replay](polynomial_axes.py) sorts the axes independently
and minimizes the last minus the first value across every
window of g successive gaps. Any selected subsequence has
at least these spacings.

| Coordinate | g | Exact minimum span | Lower bound |
| --- | ---: | ---: | ---: |
| X | 1 | 2942293119074304 | \(2^{51}\) |
| X | 4 | 1789901222708198768640 | \(2^{70}\) |
| X | 16 | 50916620638887162675200 | \(2^{75}\) |
| X | 256 | 1660611628967001940033536 | \(2^{80}\) |
| Y | 1 | 9437184 | \(2^{23}\) |
| Y | 2 | 3298538029056 | \(2^{41}\) |

For a univariate polynomial of degree k taking integer values
on every integer, k! times its leading coefficient is a
nonzero integer. At \(k+1\) arguments separated by at least
h, with outputs in an interval of width V, the
[divided difference inequality](polynomial_panel.md#small-values-bound-the-height-after-translation)
therefore requires \(h^k\le2^{k-1}V\). Apply this to
\(G(X,y)\) for each observed y.

* If the row has degree two, 33 observations would give
  three separated by at least \(2^{75}\) by taking every
  sixteenth. Since \(2^{150}>2W\), this row has at most 32.
* A row of degree \(k\ge3\) has at most k observations.
  Already \(2^{153}>4W\), and each further degree multiplies
  the left side by at least \(2^{51}\) and the right by two.

For row capacities \(c_1\ge\cdots\ge c_{1950}\) let
\[
 U(a,b)=\sum_{j\le a}c_j+\sum_{j>a}\min(c_j,b).
\]
This is the maximum count allowing \(a\) unrestricted rows
and capping the others at b. The advantage of an
unrestricted row is nondecreasing in its capacity.

Suppose each individual degree is at most D, with \(D\ge256\)
for this test. If \(M>U(D,D)\), at least \(D+1\) rows
have more than D observations. Every such row is affine
in X. Each polynomial coefficient of a higher X power
has Y degree at most D and vanishes on these rows. Hence
\(G=A(Y)X+C(Y)\) identically.

For total degree at most D the leading coefficient of
\(X^k\) has Y degree at most \(D-k\) when k is the true
X degree. At most \(D-k\) rows can kill this coefficient.
Rule out every \(k\ge2\) by requiring
\[
 M>\max_{2\le k\le D}U(D-k,b_k),\qquad b_2=32,\quad b_k=k\ (k>2).
\]
Degree zero in X cannot supply more than 1,950 distinct
outputs. At degree one, A has degree at most \(D-1\).
For the slope test require \(M>U(D-1,b)\) with b either
256 or 4. This supplies at least D rows of length at least
\(b+1\). The bidegree test already provides \(D+1\) such
rows.

On each of these rows the slope is nonzero and satisfies
\[
 |A(y)|\le W/(\max X-\min X)<2^{68}\text{ or }2^{78}
\]
respectively, using the corresponding minimum span.
Moreover \(A(Y)=G(1,Y)-G(0,Y)\) is globally integer-valued.
Its values on those rows lie in an interval of width at most
\(2^{79}\). At slope degree two or three take every second
Y, giving spacing at least \(2^{41}\). The divided difference
inequality fails in both cases. At degree four or above even
the minimum single gap \(2^{23}\) suffices, since
\(2^{92}>2^3 2^{79}\). There are enough rows for every
possible degree of A. Thus \(A(Y)=aY+b_0\) with integral
coefficients. This proves both certificates.

### Exact population thresholds

All counts use the actual 3,350 and 1,950 axis values.
The full rectangle permits every input even if its product
is outside the interval. The canonical and screened rows
restrict the **inputs** to the corresponding masks. Any
candidate use also needs distinct eligible outputs with
their own screening history. The caps do not assume that
the transformed outputs retain their inputs' histories.

| Inputs | M | Bidegree limit | Total, b = 256 | Total, b = 4 | Last upper count at b = 4 | At next degree |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 1,600,003 | 321 | 356 | 465 | 1,598,634 | 1,601,952 |
| Canonical | 1,600,003 | 337 | 385 | 505 | 1,598,923 | 1,601,850 |
| Screened | 1,600,003 | 391 | 490 | **630** | 1,598,251 | 1,600,587 |
| All | 1,616,166 | 324 | 362 | 470 | 1,615,224 | 1,618,542 |
| Canonical | 1,616,166 | 341 | 391 | 510 | 1,613,558 | 1,616,485 |
| Screened | 1,616,166 | 396 | 498 | **637** | 1,614,599 | 1,616,934 |

The improved total-degree test is limited by k = 2 in all
six rows. At the nominal screened bidegree boundary,
\(U(391,391)=1{,}596{,}506\) and
\(U(392,392)=1{,}600{,}111\). Counts are monotone in
the proposed degree limits. Failure of a sufficient test
at the next degree leaves existence open.

## A stronger total-degree test from the first two differences

Independent review reproduced the 391 and 630 thresholds.
It also suggested using the integrality of the finite
differences in X. For true X degree k equal to one or two,
\(P_k(Y)=\Delta_X^k G(0,Y)\) is globally integer-valued
and has degree at most \(D-k\). On any row offering
\(k+1\) observations its absolute value is at most
\(2^{k-1}W/2^{51k}\), by the same divided difference bound.
This includes rows where the leading coefficient vanishes.
The resulting widths are below \(2^{98}\) and \(2^{48}\).

Require \(M>U(D-k,k)\) for every \(1\le k\le D\).
At k equal to one or two this supplies at least
\(D-k+1\) rows for the preceding bounds. For degrees
2 through 4 of \(P_k\), use every 32nd Y on these rows.
The minimum such gap is 1,749,872,813,801,472, above
\(2^{50}\). At most 129 rows are needed and all the
following D exceed 256. Thus \(2^{50d}>2^{d-1}2^{98}\)
excludes these degrees d. For d at least five, use
every row and \(2^{23d}>2^{d-1}2^{98}\). Both \(P_k\)
must therefore be affine in their respective cases.

At k = 2 at most one row can kill the nonzero affine
\(P_2\). That allows at most \(3350+1949\cdot32\)
observations, below either quota. At k = 1 some row has
at least five observed points. Its slope is nonzero by
distinctness and has magnitude below \(2^{78}<B\).
Higher k use the previous direct row cap. This proves
the same conclusion with these total-degree limits.

| Inputs | Nominal | .99 density |
| --- | ---: | ---: |
| All | 478 | 482 |
| Canonical | 519 | 525 |
| Screened | **647** | **653** |

The limiting count is now k = 1 in all cases. The
screened bounds at the final and following D are
1,599,840 and 1,602,202 for nominal supply, 1,614,009
and 1,616,369 for the .99-density quota. An independent
calculation matched all four numbers.

## Residual factors

For prime \(q>B\) let r be the number of roots of
\(f_0(z)=1+(512z)^n,\ n=2^{21}\), modulo q.
The original \(f_0(XY)\) has \((q-1)r\) roots on the
complete two-dimensional residue grid. Every nonzero Y
permutes X, and Y zero gives one as the function value.

For the transformed map, A has a nonzero integer value
of magnitude less than q at a dense row. It has at most
one zero modulo q. The denominators of C are units modulo q,
since its degree is less than q and it is integer-valued.
Each Y with nonzero A gives r roots. A zero of A gives
either none or q according to \(f_0(C(Y))\). Thus
the transformed root count is at least \((q-1)r\).
Dividing the two local no-root fractions cancels the
common prime normalization. The ratio is at most one
for every finite product of post-screen primes. This
requires no analytic conjecture. A change to complete
periods cannot establish finite-panel enrichment.

For a separate bound suppose only that the X slope is a
polynomial of degree \(d\ge1\) reducing to a nonzero
polynomial at each q, with both coefficients of the
X-affine expression defined modulo q. At most d fibers
are exceptional. Even giving each of them zero roots,
the log improvement at q is at most
\[
 \frac{(d-1)r}{q^2-(q-1)r}\le\frac{(d-1)n}{q(q-n)} .
\]
Only \(q=2nk+1\) can contribute because a root gives
an element of order \(2n\). Sum over **all** integers
\(k\ge K=B/(2n)\) using \(q(q-n)>4n^2 k(k-1)\).
The log gain is at most \((d-1)/(4n(K-1))\), below
\(6.184\cdot10^{-23}\) at degree 512 and .14630 even at
degree \(2^{80}\). This extension requires the nonzero
reduction condition separately.

The exhaustive controls with \(1+(2z)^n\), n from
2, 4 and 8 and odd primes through 43 gave 624 comparisons,
51 strict losses and zero gains for nonvanishing affine
slopes. With \(G=XY(Y-1)\), q = 5 and n = 2, there
were six roots instead of eight. Two exceptional fibers
can indeed improve a single factor. Neither this example
nor the bound measures which sampled candidates are prime.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u polynomial_axes.py
~~~

Final single-thread M4 run 1.24 CPU / 1.33 wall seconds,
peak RSS 84,869,120 bytes. Including the three earlier runs
3.32 CPU / 3.66 wall. Independent checks 3.42 CPU /
3.74 wall, peak 81,248,256 bytes. No target tests, training or GPU.
At the [matched quotas](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
no multiplier above 1 earns credit from this mechanism.
A predictor of actual residues on incomplete panels
would need independent matched labels.

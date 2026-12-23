# One order test across the entire balanced grid

Two exact divisibility exclusions hold on all 52,397,582 original labels,
including those removed by the earlier screens. With
\[
 D_2=2^{166096510},\qquad D_3=3^{104795194},
\]
**no proper divisor greater than one of any label is 1 modulo either
threshold.** The two scans establishing this took 28.88 CPU seconds in
total on one low-priority thread. A separate set of 21 small divisors
closes the gap between the thresholds. Together they give a single
test for the presence of a prime anywhere in the grid.

The full-sized scans measure fractional parts. Computing the order or
the two gcds below remains open at this size. The exact decision agreed
with individual primality on all 1,050 covered reduced examples and
took longer than separate tests.

[Python tests](grid_parallel_sqcross.py) · [Digit scan](grid_parallel_sqcross.cpp) · [Current 6,834,896 survivors](grid_parallel_sqholdout.md)

## Where to look for the prime

Write \(H=83048203,\ R=52397582,\ \beta=(\log_2 3-1)/2\) and
\[
 v=H-r-2\lfloor\beta r\rfloor,\quad a_r=4v+2,\quad b_r=4r+2,\quad
 N_r=1+2^{a_r}3^{b_r},\qquad 1\le r\le R .
\]
Take P to be the product or LCM of any selected labels. Let
\(s=166096510,\ t=104795194\) and \(o=\operatorname{ord}_P(5)\).
The following rule finds a prime if present.

* If \(v_2(o)\ge s\), the unique r with \(a_r=v_2(o)\) is the
  first prime position. The left side runs through \(r=26198776\).
* If \(v_3(o)\ge t\), then \((v_3(o)-2)/4\) is the last prime
  position. The right side starts at \(r=26198798\).
* If both valuations are below their cutoffs, the selection contains
  no prime.

Indeed the order modulo P is the least common multiple of the orders
at its prime powers. At every prime divisor \(p\mid P\), \(p>3\)
and \(p\ne5\), so lifting from p to a power of p preserves both
valuations. An order divisible by \(D_\ell\) forces \(p=1\bmod D_\ell\).
The exclusion forces p to be a prime label in the selection. At every
prime label the [fixed witness](grid_parallel_sqgenerate.md) has order
\(N_r-1\). Finally \(a_r\) decreases strictly and \(b_r\) increases
strictly. The same rule holds with the Carmichael exponent in place
of the order.

Exactly 21 original positions satisfy neither cutoff. In increasing r
from 26,198,777 through 26,198,797 their verified divisors are
~~~text
349 2389 454501 66889 13 13 13 11497 109 73 5869
16802449 37 145501 13 13 13 6065053 7717 37 1069
~~~
The three largest missing from a first pass through 200,000 came from
the installed Prime Grid's step-12 progression. Direct substitution
verified every entry. Thus the rule applies even to the unscreened
product. None of these positions was open in the latest mask.

## One power chain with two checkpoints

Take \(A=\max(s,\max_r a_r),\ B=\max(t,\max_r b_r)\) over the selection
and form \(E=2^A3^B,\ E_0=2^{s-1}3^{t-1}\). Compute
\[
 z=5^{E_0}\bmod P,\quad
 g_0=\gcd(z-1,P),\qquad
 g_1=\gcd(z^{E/E_0}-1,P).
\]
Then \(g_1/g_0=\prod_{r:N_r\ {\rm prime}}N_r\). At any prime in
\(g_0\) the geometric quotient is \(E/E_0\bmod p\), a unit. This
cancels every shared or repeated factor, including its full multiplicity
in the gcds. A prime in \(g_1\) outside \(g_0\) has order dividing E
and exceeding at least one valuation cutoff of \(E_0\). Thus it must
be a prime label. Each prime label occurs once, since the exclusions
forbid it from dividing another label. Conversely its full order
divides E and fails to divide \(E_0\). The valuations of \(g_1-g_0\)
recover the first and last positions by the [earlier argument](grid_parallel_sqjoint.md).

On odd heights 7 to 83 the replay used the smallest cutoffs among
the row exponents passing the fractional-part certificate below. This
left 38 uncovered positions across the smaller grids. The other 1,050
labels contained 35 primes in 39 rows. Ten rows had multiple primes,
37 had shared factors, and every row had a nontrivial cancellation.
Product and LCM versions agreed with FLINT and separate signed powers.
At heights through 31, local order valuations at 435 prime supports
over 13 rows reproduced all six positive sides and all empty sides.

Median of six rotated trials in CPU milliseconds, including construction
of each modulus.

| Height | Covered | One chain | Earlier two chains | Individual |
|---:|---:|---:|---:|---:|
| 33 | 19 | 0.295 | 0.134 | 0.078 |
| 51 | 31 | 2.105 | 1.096 | 0.204 |
| 83 | 50 | 15.962 | 7.599 | 0.722 |

For the current survivors \(A=332192762,\ B=209590286\).
The binary logarithms of \(E_0,E\) are 332,192,960.16 and
664,385,505.83. The full product needs over 283.81 decimal TB.
Applying the [whole-grid LCM bound](grid_parallel_sqlcm.md) to the
smaller count gives at least
\[
 \left\lfloor\frac{6834896\cdot332192817-626677640508607
 -19090869420366}{3}\right\rfloor=541578282071019\ \text{bits}.
\]
Even for that LCM, writing a full residue for each of 664,385,505
multiplications at 320 GB/s takes over 4,456 years. This bound applies
to that explicit single-chain implementation. The two valuations
and the [cycle multiplicities](grid_parallel_sqmodes.md) give narrower
outputs whose efficient computation is unresolved.

## Excluding the wrong factors on both sides

Set \(D=D_2\) or \(D_3,\ X_r=(N_r-1)/D\). At every position
\[
 H\le\log_2(2^v3^r)<H+2,\qquad
 \frac{N_r-1}{D^2} <
 \begin{cases}
 2^{-194}&D=D_2,\\
 2^{-80}&D=D_3 .
 \end{cases}
\]
If \(1+kD\) is a proper factor, write \(N_r=(1+kD)c,\ c>1\).
Then \(c<D\) and \(\{X_r\}=(c-1)/D\) lies strictly between zero
and \((N_r-1)/D^2\). This immediately excludes the side where
\(D\mid N_r-1\). On the opposite side we certified
\(\{X_r\}>2^{-34}\) at every position. This contradicts the required
fraction. The near-one check below also excludes divisors \(kD-1>1\),
which would give \(1-\{X_r\}=(c+1)/D<2^{-78}\) by the same size bound.

## Computing every fractional part in a shared tree

For \([l,h]\) store just \(64+a_l-a_h\) low bits of a downward
approximation to \(2^{64}X_l\). At the root the floor is exact.
To start a child at j, multiply the stored word by \(3^{4(j-l)}\)
and shift right by \(a_l-a_j\), rounding down. Truncate to the
child width. The discarded high bits would contribute multiples of
\(2^{64+a_j-a_h}\), so they cannot change the requested digits.
For the left child only truncation is needed. Once the width fits
in 128 bits the loop advances one position at a time. Modulo
\(2^{128}\) multiplication preserves every required bit. At each
tree level the sum of widths is linear in the number of positions
plus the 64-bit guards. Powers of three are cached by step length.

To bound the error, first imagine retaining all integer high bits.
Each floor loses less than one unit. Its effect at any later position j
is multiplied by \(X_j/X_i=2^{8(\{\beta j\}-\{\beta i\})}<256\).
There is one initial floor, at most 26 splits and at most 16 final
steps since a drops by at least four per step. Thus the error is below
11,008 units of \(2^{-64}\). The fixed slope is bracketed by
\(5395326771760153551/2^{64}\) and the next dyadic fraction. Both
give the same floor at every scanned index by direct integer checks.

For the approximate low word w the following are the minima of w
and \(2^{64}-1-w\). All exceed \(2^{30}+11008\), preventing wraparound
when the certified error is added. Therefore the true fraction is
more than \(2^{-34}\) from both endpoints.

| Base | Positions scanned | Minimum w at r | Minimum complement at r | CPU seconds |
|---|---:|---:|---:|---:|
| 2 | 26,198,806 | 43,219,177,782 at 43,502,491 | 6,265,039,623 at 49,288,564 | 12.707 |
| 3 | 26,198,797 | 2,178,511,553,671 at 20,316,803 | 467,579,656,530 at 12,734,807 | 16.173 |

Independent FLINT evaluation of the four positions using the original
logarithmic rounding rule gave exact floor corrections of 280, 103,
277 and 7. Across 7,732 smaller comparisons the largest correction
was 408. On 10,337 positions at height 32,767 the shared calculation
took 0.305 ms and 0.451 ms for the two bases. Computing every word
separately took 507 ms and 977 ms respectively. Both paths found
the same extrema. These timings concern the exclusion test only.

## Computing a short product directly

The [floor-sum replay](grid_parallel_sqraw.py) computes the unscreened
product modulo \(5^k\) without visiting all positions. Write
\(T_r=N_r-1=36\cdot16^H(81/16)^r256^{-\lfloor\beta r\rfloor}\)
and \(z_r=(T_r-1)/2\). Every \(z_r\) is divisible by five. In
\(P=2^R\prod(1+z_r)\), all elementary symmetric terms of degree at
least k vanish modulo \(5^k\). Newton identities recover the rest
from the first \(k-1\) power sums, with \(v_5((k-1)!)\) extra digits
for the divisions. Expanding each power reduces it to geometric
sums of the form \(\sum x^r y^{\lfloor Lr/2^{64}\rfloor}\).

For such a sum, attach a weight multiplier and an emitted sum to a
path. A horizontal step emits its starting weight and multiplies by x.
A vertical step multiplies by y. Concatenation sends
\((w,s),(z,t)\) to \((wz,s+wt)\). The j-th vertical step in the
floor path is at horizontal position \(\lceil j2^{64}/L\rceil\).
Grouping by this position switches to a ceiling path with swapped axes.
Grouping back gives a floor path. Removing whole slopes at every stage
is Euclidean division. Repeated identical steps use binary powering.
Replacing the initial emission by the final weight yields the requested sum.

The replay passed 4,050 path checks and 39 grids at four precisions.
At full height the residue modulo \(5^{13}\) was **221,922,479** in
0.443 ms median over five runs. At 61 digits, the residue was
2165612811322806316808605743258667214109979 in 4.07 ms.
A separate 6.11 CPU-second GMP loop over every position reproduced
all 13, 25 and 61 digit results by multiplying successive T values
by \(81/16\) or \(81/4096\) according to the slope carry.

The [singleton decoder](grid_parallel_sqlow.md) needs the corresponding
digits of the **prime product**. At height 83 the selections
\((1,5,13,18,20,33,36,52)\) and \((1,4,6,21,31,33,34,52)\) share
cutoffs, E, \(E_0\), size and raw product 108,317,516 modulo \(5^{13}\).
The first has no prime. The second has one at r=6. Their gcd quotients
modulo \(5^{13}\) are 1 and 924,165,067. Thus those inputs alone
cannot recover the prime product for arbitrary selections.

## Replay

The default cross replay uses the saved scan extrema and runs the
small tests. Add --words for direct full-width checks of the extrema,
or --full to repeat both complete scans and the word checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqcross.py --full
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqraw.py
~~~

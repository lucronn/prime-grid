# Ranking candidates by the positions of their roots

A 17-bit predictor trained on one small grid selected **66.07%** prime
labels. On two unseen grids it selected **40.24%**, against **40.35%**
for all root pairs. The feature was the sequence of halves containing
17 odd powers of one root. Each root is counted separately.

At prize size, even choosing the most favorable 17-bit pattern with
perfect knowledge and drawing uniformly inside it gives **less than
48.78%** success in 14 final guesses under the model below. Reading
17 leading bits of a single root gives a tighter ceiling of **34.45%**.
A direct bound on the unfiltered distribution now requires at least
**1,503,537** uniform root pairs to have a 50% chance of seeing a prime.
These calculations give all the root pairs and all ranking work for free.

[Replay](grid_affine_root_windows.py) · [Small grid construction](grid_affine_root_filter.md) ·
[Input distribution](grid_affine_root_mass.md)

## Experiment

Use the three 39-bit-scale progressions and exhaustive lists of
roots of \(x^{128}=-1\bmod n\) from the earlier controls. These
small grids omit the prize-scale trial screen. Keep the first
occurrence of each n. The 14,297 prime labels each contribute
128 pairs. The 166 composites each contribute \(128^2\). There are
4,549,760 pairs in total. Train on \(q=12289\) and evaluate on the
other two grids, \(q=16381,24593\), with no retraining.

For each code, estimate the training prime share by adding one
prime and one composite observation. Keep the best 8,192 codes
out of 131,072, breaking ties by smaller code. The first feature is
\(\lfloor 2^{17}x/n\rfloor\). The second records one leading bit each
of \((x^j\bmod n)/n\) for \(j=1,3,\ldots,33\). The replay uses a
permutation of the columns of each 128-element orbit and checks the
first code for every n by direct powering.

| Feature | Training primes / selected | Training rate | Holdout primes / selected | Holdout rate |
|---|---:|---:|---:|---:|
| One root | 76,164 / 116,026 | 65.64% | 63,318 / 157,581 | 40.18% |
| Odd powers | 77,028 / 116,592 | 66.07% | 63,935 / 158,897 | 40.24% |
| Baseline | | 40.06% | | 40.35% |

The concentration of pairs on a few composite labels creates
dependence among observations. The table reports counts. The following
prize-size bound uses a separate finite calculation.

## Allowed features at prize size

Take the [full affine population](grid_affine_root_mass.md#which-distribution-is-being-sampled)
with \(N=332192810,\ X=2^N,\ S=1241560320q\), a fresh certified
product q, one allowed shift, \(K=\lceil X/S\rceil\) and a screen
through \(Y=2^{22}\). Each surviving n contributes one pair per
root x. Select any dyadic box in the coordinates
\[
             \frac{uF_i(x)\bmod n}{n}.
\]
Here u is a common signed power of two, with negative exponents
interpreted by modular inversion. Each \(F_i\) is an integer combination
of the odd powers \(1,3,\ldots,127\) with coefficient absolute sum at
most \(2^{60}\). Write its coefficient row in two halves, indexed by
\(1,3,\ldots,63\) and \(127,125,\ldots,65\) respectively.
Call the resulting matrices U and V. Require independent rows of
\((U,V)\) over the rationals. The main case also requires independent
rows of each of \(U+V\) and \(U-V\). Distinct odd powers through 63
meet all three conditions. The wider class drops the latter two.

A box reads \(b_i\ge1\) leading binary digits in coordinate i, for a
total of \(1\le b\le17\) bits. Each coordinate interval is aligned to
its own width \(2^{-b_i}\). The bounds hold for any disjoint union of bins, any
randomized reweighting constant inside each bin and mixtures of such
draws. Smaller budgets can refine a bin into bins with exactly b bits.
Allow changing the rule between guesses if each next pair conditional
on the past is uniform inside the chosen bin, with q held fixed
after its initial draw. This gives the predictor
the best bin at no cost. Ranking by additional information about n,
or generating a sparse polynomial image directly, uses another law.

| Selection | Composite pairs per prime pair above | 14-guess success below | Guesses needed for 50%, at least |
|---|---:|---:|---:|
| Unfiltered | 2,169,143 | 0.000646% | 1,503,537 |
| 8 bits, main case | 16,680 | 0.08390% | 11,563 |
| 11 bits, main case | 1,977 | 0.7052% | 1,372 |
| 16 bits, main case | 45.647 | 26.17% | 32 |
| 17 bits, main case | 20.429 | 48.78% | 15 |
| 16 bits, wider class | 32.137 | 34.89% | 23 |
| 17 bits, one coordinate in main case | 32.659 | 34.45% | 23 |

Even 731 guesses at 11 bits stay below 30.90%. The differences
between lower bounds on required guesses do not measure speedups.

## Composite pairs that must occur

Write \(J=76000000\). Take squarefree \(d\le2^J\) made of primes
\(p>Y,\ p=1\bmod256,\ p\nmid q\). Let \(k=\omega(d)\).
Let \(P_d\) count labels \(dP\) with P prime. Every such P exceeds
d and is one modulo 256. Thus every such label passes screening
and has \(128^{k+1}\) roots. These subpopulations are disjoint by
the unique largest prime. The [simultaneous prime counts](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
hold outside probability \(2^{-74}\), with \(\epsilon=2^{-115}\).
For \(t=\log_2 d,\ w(t)=N/(N+2-t)\), they imply
\[
    (1-2^{-110})\frac{w(t)}d
     \le\frac{P_d}{P_1}\le
    \frac{(1+\epsilon)(N+2)}{(1-\epsilon)(N-J)d}<\frac{1.3}d .
\]
In particular the higher prime density at smaller P increases the
composite contribution.

For \(1\le k\le41\) let \(M_k\) be a lower bound on
\(\sum_{\omega(d)=k}128^k P_d/P_1\). The replay computes it as follows.
Give each eligible prime mass \(128/p\) at \(\log_2p\). At all
\(33\le t\le J\), the cumulative mass lies between
\[
 0.40568+\log(t/33)-D-2^{-470},\qquad
 0.406+\log(t/33)+D,\qquad
 D=\frac{128}{840}\left(\frac1{33\log2}+
                 \frac2{(33\log2)^2}\right).
\]
This uses the [direct count and theta bounds](grid_affine_distinct.md#a-selberg-bound-at-the-finite-prize-size)
and removes at most \(128\cdot216697/2^{511}\) for q. Write H for the
upper expression at J.

Divide \([0,J]\) into 2,048 equal bins. At positive bin edges round
the lower cumulative masses down and upper masses up to multiples
of \(2^{-43}\). The first edge exceeds 33. Place successive differences
of the lower values at right endpoints, upper differences at left
endpoints. Their cumulative masses bound the true distribution from
below and above everywhere through J. For any nonnegative decreasing
function of a sum of k draws, supported through J, these comparisons
persist under convolution, one variable at a time.

Use the lower convolution for the constant term \(w(J)[t\le J]\).
Subtract the upper convolution applied to
\((w(J)-w(t))[t\le J]\), rounding this nonnegative decreasing function
up on the same fixed grid. This handles the increasing w without
assuming a distribution inside any bin. Divide by \(k!\). For
\(k\ge2\) subtract
\[
     w(J)\frac{128^2}{2}(2^{-44}+2^{-30})
                  \frac{H^{k-2}}{(k-2)!}
\]
for tuples with a repeated prime, by choosing its two slots and
using spacing 256 to bound the sum of \(1/p^2\). Finally multiply by
\(1-2^{-110}\). All 41 lower bounds are positive and their sum
exceeds 2,169,143. This already proves the unfiltered row.

## Why the roots spread out

Take a nonzero Fourier frequency h with maximum coordinate at most
\(2^{120}\), and put \(F=\sum_i h_i F_i\). Then
\(2\|F\|_1<2^{186}\). For each eligible p let
\[
 r_p=\frac1{128}\#\{(x,y):x^{128}=y^{128}=-1\bmod p,\
                                        F(x)=F(y)\bmod p\}.
\]
Let s equal 1 in the main case, 2 in the wider class. Then
\[
         \sum_p (r_p-s)_+\log_2p\le127\cdot186 .
\]
To see this, take a complex primitive 256th root \(\zeta\).
The substitutions by exponents 129, 127, 255 act on the odd
coefficient row as negation, interchange of halves and negated
interchange. These are all involutions. The nonzero row cannot be
fixed by 129. In the main case neither of the other two fixes it.
In the wider class at most one of the two can fix it. Each element
of order four squares to 129, so the stabilizer has size at most s.
The odd powers used are independent in the power basis of
\(\mathbf Q(\zeta)\).

For each other substitution a take the nonzero norm of
\(F(\zeta)-F(\zeta^a)\), whose absolute value is at most
\((2\|F\|_1)^{128}\). Every root x with \(F(x)=F(x^a)\bmod p\)
contributes a factor p to that norm, counting multiplicities.
Indeed multiplication by the difference is diagonal in the 128
evaluation components modulo p. Each zero component contributes
one to the nullity and therefore at least one p in the determinant.
Sum over a and divide by 128. As a ranges over the odd classes,
\(x^a\) visits all 128 roots. Consequently
\[
 \sum_{p\le 2^J}\frac{128}p\sqrt{r_p}
 \le\sqrt{s}\left(H+\frac{64\cdot127\cdot186}{22\cdot2^{22}}\right)
 <15.08\sqrt{s}.
\]

For a label \(dP\), the normalized character sum over all its
roots factors by the Chinese remainder theorem. Bound the factor
at P by one. For \(p\mid d\) the factor is
\(128^{-1}\sum_x e^{2\pi i v F(x)/p}\) with
\(v=u(Pd/p)^{-1}\bmod p\). Uniform P in the unit classes modulo d
would give independent uniform v. The mean square over nonzero v is
\[
          \frac{p r_p-128}{128(p-1)}\le\frac{r_p}{128}.
\]
The replay checks this identity for 15 combinations including
complete collisions.

To use the actual primes P, prescribe their class modulo d as well
as S. [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
at step dS over length \(SK/d\) bounds the count in any unit class
divided by \(P_1\) by
\[
  \frac{2(N+2)}{(1-\epsilon)(221243915-2J)}
                  \frac1{d\varphi(d)}.
\]
This uses \(K/d^2>2^{69243915}\). By Cauchy–Schwarz with the bound
on \(P_d/P_1\), the sum of absolute normalized character sums
over these P divided by \(P_1\) is at most
\[
       \frac{3.6}d\prod_{p\mid d}\sqrt{r_p/128}.
\]
Multiply by \(128^k\) and sum over d. Each nonzero mode in the
kth population contributes at most
\(E_k=3.6(15.08\sqrt{s/128})^k/k!\) in units of all prime pairs.
This bound is uniform in the chosen rows and the box.

## Converting modes to boxes

For each coordinate of width \(\delta=2^{-b_i}\) choose
\(r=8,16,\ldots,4096\) in powers of two. Put \(\eta=\delta/r\).
Convolve the indicator of the concentric interval of length
\(\delta-\eta\) with the uniform density on an interval of length
\(\eta\) centered at zero. This continuous trapezoid is bounded
above by the bin indicator. Its integral is \(\delta-\eta\), and
its nonconstant Fourier coefficients have absolute values
\[
  \frac{|\sin(\pi h(\delta-\eta))\sin(\pi h\eta)|}{\pi^2\eta h^2}.
\]
For \(\delta=1/2\) sum through \(16r\) with the integral tail
\(2/(\pi^2\eta\,16r)\), adding \(2^{-80}\) to get \(L_r<4\).
For \(b_i\ge2\), Cauchy–Schwarz and Parseval bound the coefficient
sum by \(\sqrt{r-1}\). An alternative is
\(2.25+2\log(r)/\pi+2/\pi^2\) by splitting at \(1/\delta\)
and \(1/\eta\). The smaller bound is at most \(L_r^2\) for each r.
Thus the product has coefficient sum at most \(L_r^b\). For a
single coordinate the replay can use \(\sqrt{r-1}\) directly.
The sum beyond the mode cutoff is at most
\(\tau=17\cdot2^{29-120}4^{16}<2^{-54}\) by a union over coordinates.

The normalized composite count in the box therefore exceeds
\[
 C=\sum_{k=1}^{41}\max\left(0,\max_r
   \{M_k 2^{-b}(1-1/r)^b-E_kL_r^b\}\right)
                -1.3e^H\tau .
\]
The tail uses the total unfiltered mass of the subpopulations.
Choosing different smoothing widths by factor count is valid since
the populations are disjoint and the same box is used throughout.

At a prime n each nonzero row has nonzero value on every root,
since its nonzero cyclotomic norm is bounded by \(2^{60\cdot128}<n\).
The pair x and \(-x\) occupy opposite halves in every coordinate.
Each bin therefore contains at most half of all prime pairs.
The composite-to-prime ratio is at least \(R=2C\). For g guesses the
bound is \(1-(R/(1+R))^g+2^{-74}\), including the bad-q allowance.
The unfiltered row uses \(R=\sum M_k\) directly.

An independent numerical check used direct floating-point convolutions
of the two mass sequences, dividing by k at every step, and direct sine
sums. It gave \(R=20.42962902187\) for the main 17-bit case and
\(R=2169143.49850\) without filtering. The replay uses exact integer
polynomial convolutions and 192-bit Arb intervals for the reported bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_root_windows.py
~~~

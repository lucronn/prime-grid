# Can a folded stride give the first binary decision?

Two four-position lines have the same last coefficient address and share
all **3,473 low bits** of the stride. The first line contains a certified
5,706-bit prime. The second contains zero primes. Their exact binary
answers are **one and zero**, with every composite contributing zero.

For the [full prefix search](grid_order_new_theta36_axisprefix.md) at
width 19,350,000, any predictor given the whole last address and only
these low stride bits has **more than 24.1364% error** on the first
decision. The bound allows extra interval observations and arbitrary
postprocessing as described below. [Replay](grid_order_new_theta36_axisbridge.py)

## The attempted shortcut

Let \(P_k=[t^k]E(t)^{13}\bmod 2\), with \(E(t)=\prod_{j\ge1}(1-t^j)\).
For \(0\le b<d\), set \(T=b+(L-1)d\). The desired parity is
\[
 [t^T]\left(\sum_{k=0}^T P_k t^k\right)
          \left(\sum_{i=0}^{L-1}t^{id}\right).
\]
Euler and Jacobi give \(P_k\) by counting positive solutions of
\(x^2+12y^2=24k+13\) modulo two.
[Mark identity](grid_order_new_theta36_line.md#which-coefficient-to-read)

Try a cyclic convolution modulo \(1+t^R\), reading residue \(T\bmod R\).
Grant all exact numerator coefficients through T, including the joint
cutoff on the two coordinates. For \(R=2^s\), the modulus equals
\((1+t)^R\), so this gives all Hasse derivatives of orders below R
at one. The geometric factor in this quotient depends only on \(d\bmod R\).
The same data suffice if the two numerator factors are first truncated
separately at T. Computing a fresh cutoff at each \(T-id\) would use
additional information about d.

I tested all 75,076 lines with \(W=6,\ q=5,\ X=2^{15},\ L=4\) and
the sampling ranges below. Dense Euler products and independent
prime-times-square counts agreed on every coefficient through degree
15,052. The last column charges the smaller of the two answer counts
in each class \((T,d\bmod R)\), granting an optimal lookup table
learned on the test data themselves. Always answering zero gave 36,501
errors.

| R | Cyclic errors | Fewest errors given T and stride residue |
|---:|---:|---:|
| 4 | 37,184 | 30,498 |
| 8 | 37,415 | 27,722 |
| 16 | 37,564 | 23,734 |
| 32 | 37,487 | 17,211 |

## Two exact collisions

Write \(S=4Wq,\ r=1+S/2,\ K=\lceil X/S\rceil\). A line has
\[
 K\le A<2K,\quad 2K\le B<3K,\qquad
 n_i=r+S(A+iB),\quad b=(n_0-13)/24,\quad d=SB/24.
\]
At \(X=2^{29}, W=6, q=5\), the pairs \((A,B)=(7619654,8947850)\)
and \((4473926,9996426)\) give \(T=172316022\) at \(L=4\) and
identical \(d\bmod2^{20}\). Positive coordinate counts were
\((4,0,1,0)\) and \((0,0,0,0)\). The prime on the first line was
3,061,842,541. The exact native prefix reader took 60 and 63 µs.
Direct FLINT primality checks on all four labels took about 1 µs
per line. Prime parity equaled mark parity on these inputs, checked
independently by enumerating the representations. Times are medians
of eleven single-thread CPU measurements.

For a much larger collision keep \(L=4\) and take
\[
 W=9699690,\quad X=2^{5705},\quad q=2^{2203}-1,\quad R=2^{3473},
 \quad e=4926463288041923827422.
\]
Use \((A,B)=(K+3R+e,2K)\) and \((K+e,2K+R)\).
The first label of the first line passes the
[base-two order and discriminant proof](grid_radial_order_tree.md#certificate)
with q certified by Lucas–Lehmer. The next three labels satisfy
\(n\equiv p\bmod p^2\) at \(p=23,29,41\) respectively. The first
three labels of the second line satisfy that congruence at \(47,53,59\).
Every one of these primes is two modulo three and occurs to exponent
one, excluding the norm. The last label is shared. This uses a single
Mersenne prime for q on the reduced family. The probability argument
below uses the original random product.

## First-bit error on fresh full-size draws

Take \(X=2^{332192810}, W=9699690, L=19350000\), the
[fresh product of 512-bit primes](grid_radial_seed.md#distribution-of-the-product)
q and independent uniform A and B in their indicated ranges. Give
the predictor q, an exact address \(C=A+vB\) at any preselected
position \(0\le v<L\), and \(B\bmod R\). Here R can be any integer
up to \(2^{3473}\) supported on primes through 19, chosen before
drawing A and B. In particular \(v=L-1\) gives the exact T and
\(R=2^{3473}\) gives the stride residue since \(S/24\) is odd.
After fixing these data and independent coins, allow any partition
of the possible B values into at most \(2^{32}\) consecutive intervals
and disclose the interval containing B.

For each C the valid B values form an interval because \(A=C-vB\).
Within a residue and a disclosed interval, B is uniform on a progression
of step R. There are at most \(LK\) choices of C. Cells with fewer
than \(K/(R2^{100})\) points therefore have total probability at most
\(L2^{32-100}<2^{-43}\).

### Why the other positions have conditional mean below one half

In a longer cell with M points, each label at distance \(h=|i-v|>0\)
varies on a progression of step \(S R h\). This step is below \(X/2\).
The progression fits exactly in an interval of length \(MSRh\ge
X/2^{100}\) with endpoints between \(X/2\) and \(2^{27}X\), using
the interval open at one step before the least value. A nonreduced
class contains no primes. For reduced classes write
\[
 a=\frac{W/\varphi(W)}{\log X},\qquad
 C_*(h)=\prod_{p\mid h,\ p>19}p/(p-1)
\]
with the product over primes. The small modulus \(m=4WRh<2^{3524}\)
meets the [prime-log estimate](grid_radial_smooth_pnt.md) except
possibly on multiples of one primitive quadratic conductor
\(f>25878772920\).

The [common discrepancy argument](grid_affine_depth.md#prime-count-on-one-attempt)
extends to all these m at \(H=2^{44}X\). In the positive sum over
primitive conductors \(de,\ 1<d\mid q,\ e\mid m\), allow all
\(e\le2^{3524}\) supported on primes below \(2^{60}\). The splitting
is unique since the factors of q have 512 bits. Each primitive character
lifts at most once for each chosen modulus. The
[dyadic conductor bound](grid_radial_smooth.md#adding-q-without-paying-for-every-character-of-w-separately)
already sums over the enclosing ranges through \(2^{3524}\).
Thus its mean bound below \(2^{-214}\) applies simultaneously. Markov
at \(2^{-160}\) charges less than \(2^{-54}\), within the existing
global allowance after replacing the smaller common sum.

Subtracting endpoints in an ordinary cell interval gives relative error
at most \(2\cdot2^{27+100-143}+2\cdot2^{44+100-160}=2^{-14}\).
Hence the prime fraction is at most
\(a C_*(h)(1+2^{-14})(1+2^{-492})\). On exceptional gaps the
[Brun–Titchmarsh estimate](https://doi.org/10.1112/S0025579300004708)
instead gives \(3.004a C_*(h)\) since
\(\log_2 M>221243920-3473-100\).

The part of any quadratic conductor supported on primes through 19
divides \(4W\). Exceptional distances must therefore be multiples of
\(f/\gcd(f,4W)\ge668\). On either side of v the average of
\(C_*(h)\) for \(1\le h\le u\) is at most \(1.01064\), by expanding
over squarefree divisors and using \(\lfloor u/j\rfloor\le u/j\).
The [same gap bounds](grid_affine_depth.md#prime-count-on-one-attempt)
give \(C_*(h)<1.234\). Thus, on every longer cell, the expected number
of primes away from the anchor is at most
\[
 La\left(1.01064(1+2^{-14})(1+2^{-492})
        +2.004\cdot1.234/668\right)<0.498447.
\]

### Converting the mean to binary error

The probability of odd prime count away from the anchor is at most
this conditional mean. Zero minimizes the conditional parity error
there. The entire anchor label is known, so the best prime-parity
predictor on these cells reports just its primality. Its overall
advantage over always zero is at most the anchor prime probability
plus the short-cell mass and bad-q allowance.

Apply the [prefix moments](grid_order_new_theta36_axisprefix.md#one-shared-stride-and-ten-independent-starts)
with full-line prime count J. Since
\([J\ {\rm odd}]\ge J-J(J-1)\), subtract the anchor cost, short
cells and global loss to get prime-parity error above \(0.24646217\).
Finally charge \(Lf'<0.005097482\) for any composite mark. The resulting
binary error exceeds **0.24136469**. This bound concerns a single
decision. A reader using the full stride to select the actual
coefficient indices falls outside its hypotheses.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisbridge.py
~~~

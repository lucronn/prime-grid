# Two small root-count residues for a prime-address grid

For the fresh random affine grid below, the two counts at levels
**34 and 35**, each reduced modulo \(3^{16}=43046721\), recover the
number of prime positions with probability above **99.012%**.
The guarantee holds simultaneously for every subset of the grid.
It measures accuracy of the count. The grid can contain zero primes.
Every proposed prime still needs a final Proth proof.
[Arithmetic and viewer replay](grid_sphere_shortratio.py)

| Lower level k | Upper bound on any extra hit | Tools used |
|---:|---:|---|
| 36 | 0.660% | Brun–Titchmarsh and elementary sieving |
| 35 | 0.715% | Also an inverse-pair estimate and Selberg weights |
| 34 | 0.988% | Also a smoothed prime sum in one progression |

These use increasingly tight bounds. At \(k=33\) the allowable scaled
sum drops to 30.061, below the 49.768 used for small factors alone at
the last level. The optimal level remains open.

## Fresh sampling law

Let \(T=2^m,\ m=166096406,\ Y=110000000,\ U=218000000\).
Use the 5,715,127 [grid primes](<../../../../../../Explore Prime Grid.html>)
\(Y<a\le U\). Let \(W=\prod_{5\le p\le Y}p\) and
\(C=3W/\varphi(W)<33\) by the
[Mertens product bound, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11).
Choose a uniform unit u modulo W. Take the least nonnegative solutions
modulo \(6W\) of
\[
 h_0=1\bmod6,\quad 1+Th_0=0\bmod W,\qquad
 h_1=0\bmod6,\quad Th_1=u\bmod W.
\]
Independently choose a uniform integer j in
\[
 \left\lceil\frac{T}{12W}\right\rceil\le j<
 \left\lfloor\frac{T}{6W}\right\rfloor-U-1 .
\]
Set \(h=h_0+h_1a+6Wj,\ N(a)=1+Th\). Then \(T/2\le h<T\),
\(N(a)=-1\bmod3\), \(N(a)=ua\bmod W\), and
\(10^{100000000}<T^2/2<N(a)<T^2\). Each h is odd and below T,
so \(3^{(N-1)/2}=-1\bmod N\) is a deterministic prime test by
quadratic reciprocity and Proth's theorem.

At fixed a, h determines u and j. Since \(6W\) has 158,689,626
bits by the [transfer calculation](grid_sphere_bandrotate.md),
the probability of each h is at most
\((1+2^{-100})4C/T\). Indeed the number of choices of j is at
least \(T/(12W)-U-3\), and there are \(\varphi(W)\) choices of u.
This pointwise upper bound suffices. The labels share both random inputs.

## What the two residues say

For P the product over any chosen addresses, let
\(R_i(P)=\#\{x\bmod P:x^{2^i}=1\bmod P\}\). Each odd prime power
\(p^e\parallel P\) contributes \(\gcd(2^i,p-1)\), by cyclicity
modulo p and simple lifting. Thus with \(Q=2^{k+1}\),
\[
  R_{k+1}/R_k=2^H,\qquad H=\#\{p\mid P:p=1\bmod Q\}.
\]
Every prime candidate contributes once. The candidates are distinct
since \(h_1>0\), and a prime of this size cannot divide another label.
It suffices to exclude every composite containing such a prime factor.

Both counts are units modulo \(3^{16}\). Square their quotient to
obtain \(4^H\). Since \(v_3(4^{3^i}-1)=i+1\), at each step exactly one
of the three next ternary digits matches the next modulus. The
[digit reader](grid_sphere_shortcount.py) recovers H modulo \(3^{15}\),
larger than the whole address list. Even on a false hit, using modulus
\(3^{30}\) would recover the exact uncorrected count since
\(H\le 2m\cdot5715127/35<3^{29}\).

Computing these residues remains the costly step. The full product
occupies over 237 decimal TB. In a smaller example use \(m=36,W=35\),
addresses \(11,13,17,19\), unit one and shifts \(j=163617802\) and
\(j+3^{15}\). The grids agree entrywise modulo \(2^{36}35\cdot3^{16}\).
Their products both give 11,028,943 modulo \(3^{16}\). The two count
pairs are \((2^{28},2^{28})\) and \((2^{56},2^{57})\) respectively.
Only the second grid contains a prime, **2568253651735596236801**.
Thus reducing the input product to the output modulus loses the answer.

At \(m=14\) with the same addresses the replay tried all 432 grids
of the sampling law. Both reflected pixels and FLINT agreed on 693
distinct values. There were 337 prime cells including repetitions.
At \(k=2,4,6,8,10,12,13\), respectively 341, 94, 27, 3, 0, 0, 0
grids had false hits. Direct root enumeration checked all six levels
through 6 at every odd modulus from 3 through 299.

## Error accounting

The bounds below are **per label multiplied by Q**. An extra hit
requires \(N=pd\), p prime, \(p=1\bmod Q,\ d>1\), hence also
\(d=1\bmod Q\). Split at \(p=T\). Put \(L=\log T\), and take
\(35\le\log_2Q\le37\). All unmarked logs are natural.

We use a short inclusion-exclusion estimate several times. On an
interval of length at least \(2^{8192-37}\), avoiding one residue
at each prime in any subset of the odd primes through Y leaves at
most \(1+2^{-120}\) times the full-period proportion. Bracket by
degrees 63 and 64. The reciprocal sum is at most \(\log(C/2)<3\),
so the gap for complete periods is at most \(3^{64}/64!<2^{-190}\).
At most \(2^{27\cdot64+1}\) endpoint errors of one occur. The
full-period proportion is at least \(2/C\).

### Small prime factors

For \(p\le T/2^{8192}\), divisibility and \(h=1\bmod6\) give one
class modulo \(6p\), with interval length \(T/(12p)\) in that class.
All \(p=1\bmod Q\) exceed Y. Sieving by W gives proportion
\(3/C\) up to the preceding error. Thus the probability is at most
\((1+2^{-90})/p\). For larger \(p\le T\) allow \(T/(12p)+1\)
choices without sieving.

Write \(S(x,y)=\sum_{x<p\le y,\ p=1\bmod Q}Q/p\). Partial summation
of the Brun–Titchmarsh bound for the count through w,
\(4w/(Q\log(w/Q))\), gives
\[
 S(x,y)\le 4/\log(y/Q)+4\log\big(\log(y/Q)/\log(x/Q)\big)
 \quad(x>Q).
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

With \(D=L-37\log2\), even adding the larger-p contribution on top
of the whole reciprocal sum costs less than
\[
 (1+2^{-90})\left[11(4/D+4\log(D/(D-8192\log2)))+528/D\right]
 <0.00218.
\]
For the first two rows, use at most \(1+1/2\) through \(\exp(1)Q\)
and the displayed bound thereafter. Including rounding, the scaled
total is below \(2+4\log L+4/D+0.00218\).

For \(Q=2^{35}\) the replay tests every \(1+Qj,\ 1\le j\le2^{20}\),
rounding the upper summand \(1/j\) upwards at scale \(2^{64}\).
The result is below 0.787388. The interval from \(2^{20}Q\)
through \(\exp(43000)\) costs below 32.157 by the same bound.
The smoothed estimate below adds less than 16.822, giving
**less than 49.8** including the larger-p charge.

### Large prime factors with a small cofactor

For \(p>T\), \(1<d<T\) and \((d,6W)=1\). At fixed d the prime
lies in \((T^2/(2d),T^2/d]\) in one reduced class modulo \(6T\)
since \(pd=1+T\bmod6T\). For \(d\le V\le T\exp(-12)\),
Brun–Titchmarsh bounds the count by
\(T/(2d\log(T/(12d)))\). Use 13 in place of 12 to weaken this
bound. For \(d\le2^{8192}\), sum over \(d=1+Qj,\ j\ge1\) directly.
Above \(2^{8192}\), the number of allowed d through x is at most
\((1+2^{-120})2x/(CQ)\) by the short sieve. Partial summation
with the decreasing weight \(1/(d\log(T/(13d)))\) gives the scaled
upper bound, with \(w=\log(T/(13V))\),
\[
 (1+2^{-90})\left[
 \frac{66(1+8192\log2)}{L-8192\log2-\log13}
 +4\left(\frac1w+\log\frac{L-\log13}{w}\right)\right].
\]
For \(k=36\) take \(V=T\exp(-12)\) and charge the remaining cofactors
using \(T/(12d)+1\) choices each. The same cumulative bound on d
gives at most \((1+2^{-90})(2\cdot13/3+8)\) extra.
For the other rows use \(V=T^{3/4}\), giving **less than 5.56**
before the following calculation.

### Inverse pairs near the square root

Partition \(T^{3/4}<d\le T\) in ratio \(r=1.01\).
For a block \(A<d\le rA\) allow \(T^2/(2rA)<p\le T^2/A\).
Call the two interval lengths X and Y' respectively. Their product
is \(T^2(r-1)(1-1/(2r))\). The number of pairs satisfying
\[
 d=1\bmod Q,\qquad dp=1\bmod T,
\]
and one additional class for d modulo odd u and p modulo odd v
differs from \(XY'/(uvTQ)\) by at most \(2^{100}\sqrt T\).

To verify this, expand the two progression counts modulo T in
normalized finite Fourier series. For nonzero frequencies divisible
by \(2^j\), the sum of absolute coefficients of either progression is
at most \(2^{-j}(1+L)\). Indeed its odd step permutes these frequencies,
and the geometric sum at a positive frequency \(h\le T/2\) after
permutation has normalized magnitude at most \(1/(2h)\). For the
inverse-pair sum at frequencies a,b write \(x=y+\sqrt T\,w\), using
even m. Then \(x^{-1}=y^{-1}-\sqrt T\,wy^{-2}\bmod T\).
Summing over w forces \(a y^2=b\bmod\sqrt T\). For a,b nonzero
there are at most \(4\cdot2^{\min(v_2(a),v_2(b),m/2)}\) possibilities
for y modulo \(\sqrt T\), by the four-root bound for odd squares.
Thus the two nonzero frequencies together cost at most
\(8\sqrt T(1+L)^2\) by summing over j. On either axis only multiples
of \(T/Q\) contribute, since inversion permutes \(1\bmod Q\).
The inverse-pair sum there has magnitude \(T/Q\), and the coefficient
sum is at most \((Q/T)(1+L)\). The two zero coefficients individually
are below \(2T^{1/4}\). Rounding their product in the main term costs
at most \(4T^{1/4}\). These bounds imply the stated error.

Impose \(dp=2\bmod3\) by the two opposite residue pairs. Sieve d
through W by the degree-64 upper sum and p by the
[Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
on squarefree indices up to \(z=2^{\lfloor m/4\rfloor-4096}\)
coprime to six. Both upper weights are nonnegative pointwise.
The resulting main-term multiplier is at most
\[
      (2/9)(1+2^{-120})(3/C)(3/\log z).
\]
Indeed the Selberg mean is the reciprocal of
\(\sum_{v\le z,\ (v,6)=1}\mu^2(v)/\varphi(v)\), which is at least
\(\log z/3\) by grouping the harmonic sum by the radical after
removing powers of two and three. The Selberg coefficients before
squaring have magnitude at most one. There are fewer than \(2^{32}\)
blocks and at most \(2\cdot2^{27\cdot64+1}z^2\) terms per block.
Their combined scaled error is below \(2^{-6000}\). Thus the
remaining contribution is **less than 4.10**, using
\[
 (1+2^{-90})\,\frac{8(r-1)(1-1/(2r))}{\log z}
       \left(1+\frac{L}{4\log r}\right)+2^{-6000}.
\]

## Smoothed reciprocal estimate for the last row

Here only, \(Q=2^{35}\). We give the details to make explicit
that the estimate is unconditional. For nonprincipal characters
modulo Q the primitive representative has the same Euler product,
since its conductor q is a power of two greater than one. Use the
standard functional equation and Hadamard product for the primitive
completed Dirichlet L-function with parity a. For \(\Re s>1\),
\[
 -\Re(L'/L)(s,\chi)=
 \tfrac12\log(q/\pi)+\tfrac12\Re\psi((s+a)/2)-
             \sum_\rho\Re\frac1{s-\rho}.
\]
The zeros here are those of the completed function. This follows
by subtracting the completed logarithmic derivatives at s and
\(1-\bar s\) and pairing reflected zeros. For \(s_0=1+t,\ t=0.008\),
and imaginary shifts of magnitude at most 0.2, the digamma real
part is below \(\log\pi\). Indeed at the real argument it is below
\(\psi(2)<1\), and the increase is at most
\(0.1^2\sum_{j\ge0}(j+1/2)^{-3}\le0.1\).

Every completed zero has distance at least \(D_0=0.00917\)
from \(s_0\). For a nonreal character and a putative closer zero
\(\beta+i\gamma\), use \(3+4\cos x+\cos(2x)\ge0\) in the logarithmic
derivatives of \(\zeta,\ L(\chi),\ L(\chi^2)\) at shifts
\(0,\gamma,2\gamma\) respectively. The last character is nonprincipal.
Keeping the term of this zero gives
\[
  4/(s_0-\beta)\le3(1/t+t)+(5/2)\log Q <4/D_0 .
\]
Here \(-\zeta'/\zeta(s_0)\le1/t+t\) follows by bounding the
unimodal sum of \(\log n/n^{1+t}\) by its integral plus one, and
\(\zeta(1+t)\ge1/t\). For the three nonprincipal real characters
the initial eight terms and prefix sums of magnitude at most two
give \(L(1,\chi)>0.38\). On \(|s-1|\le0.02\) summation by parts
bounds \(|L'|\) by \(2(1/0.98+1.02/0.98^2)<5\), excluding zeros there.

At \(s_0\) the same logarithmic derivative identity gives
\(\sum_\rho|s_0-\rho|^{-2}\le(1/t+t+\log(Q)/2)/t<18000\).
For \(0<u\le t\) distances shrink by a factor no smaller than
\((D_0-t+u)/D_0\). Thus for \(b=275\),
\[
 \frac{|(\log L)^{(b)}(1+u,\chi)|}{(b-1)!}
 \le \frac{4}{(D_0-t+u)^b}.
\]
Indeed differentiate the Hadamard product, bounding the nontrivial
sum by \(18000 D_0^2/(D_0-t+u)^b\), and the sum over trivial
zeros at the nonpositive integers of one parity by two.

Put \(v=206/L,\ F(x)=e^{-x}\sum_{i=0}^{b-1}x^i/i!\).
Integrate the b-th log derivatives with weight
\((-1)^b u^{b-1}/(b-1)!\) from v to t. The Euler series gives
weights \((F(v\log n)-F(t\log n))\Lambda(n)/(n\log n)\).
For \(\exp(43000)<n\le T\) the difference of F values is at least
\[
 1-\exp(b-344+b\log(344/b))-\exp(b-206+b\log(206/b)),
\]
by the exponential-moment bounds for Poisson tails.
For the principal character allow the positive terms at powers of
two as well. The pole of \(\zeta\) contributes \(\log(t/v)\).
The analytic remainder \(\log(w\zeta(1+w))\) has magnitude below
one on \(|w|\le0.1\), since integrating the fractional-part error
in the zeta sum gives \(|w\zeta(1+w)-1|\le0.1+0.11/0.9\).
Cauchy's estimate at radius 0.09 bounds its weighted derivative
relative to \(1/u\) by \(b(t/0.09)^b<2^{-900}\).

Character orthogonality, multiplied by Q, now bounds the weighted
sum in class one by
\[
 \left(2+4Q(t/D_0)^b+2^{-800}\right)\log(t/v).
\]
All prime-power terms in that class are nonnegative. Dividing by
the lower bound on the difference of F values gives **16.821222**
as an upper bound for the remaining scaled prime reciprocal sum.

Finally multiply each scaled total by \(5715127/Q\) to obtain
the stated familywise error by a union bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_shortratio.py
~~~

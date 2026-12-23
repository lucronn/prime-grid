# Prime counts when all the lines share a low residue

The [shared block](proth_diffusion_pascalshared.md) admits a 22-line design
with **5,390,336 positions** and a **50.00834%** prime selection floor,
conditional on Dirichlet GRH and exact readout. The lines share a random
residue. Controlling their dependence requires an average over those
residues before combining the probability estimates.

The same calculation and a signed lattice count also give a lower bound on
the number of actual marks in the underlying progression. This addresses
whether explicit listing could become cheap after cancellations.
[Replay](proth_diffusion_pascalshared.py)

## Parameters

Use the following integers throughout.
\[
\begin{gathered}
 m=332192809,\quad s=110730951,\quad h=173060000,\quad w=159132864,\\
 P=2^h,\quad B=2^w,\quad Q=8P,\quad X=2^{m+27},\quad Z=2^{24},\\
 W=\prod_{5\le p\le Z}p,\quad F=2^s W,\quad A=2^{h+3-s}=2^{62329052},\\
 J=2^{134935667},\quad U=AJ=2^{197264719},\quad V=J/1024,\quad C=4U+2 .
\end{gathered}
\]
Products indexed by p run over primes. Choose one uniform \(e\in[0,A)\).
For each line independently draw uniform integers \(y\in[0,J), v\in[0,V)\).
Take \(u=e+Ay\) and for \(0\le i<T\le2^{23}\) set
\[
 N_i=1+F(C+3u+3iA(J+v)).
\]
The 1,077,869-prime wheel has 24,197,141 bits, leading 30 bits 694922730
and residue 2 modulo three. Thus \(FC=1\bmod3\), all candidates are
17 modulo 24, and every prime through Z is excluded. Write
\(b_T=5+3T(1+1/1024)\). The leading bits give
\[
 2.58\,2^m<FU<2.60\,2^m,\qquad
 10^{100000000}<2^{m+3}< N_i < b_T FU < X < 2^{3s-1}.
\]
The endpoint bounds have enough slack for one extra step of size
\(3FA2^{23}\). Compute the two products by the
[directed-rounding sieve](proth_diffusion_pascalwheel.md#wheel-arithmetic).
\[
 .033746<\mathcal V=\frac{\varphi(3F)}{3F}<.033751,\qquad
 .954<\rho=\prod_{p\mid W}(1-\chi_4(p)/p)<.955 .
\]
The upper bound on \(\mathcal V\) uses that \(1/p\) was rounded down.

A mark is odd parity of positive representations \(N_i=x^2+y_0^2\)
with \(2\le\nu_2(y_0)<H+2\). Reject a draw failing the block condition
below. Otherwise take the first mark, in line order then position order,
or return empty. One proposed number receives the unconditional
[base-three proof and independent repeat](proth_diffusion_pascalwheel.md#certificate-for-this-family).
On different lines a duplicate can be read twice without changing this
rule.

## A common interval for distinct residue classes

Under Dirichlet GRH, for a modulus \(q<2^{400000000}\) and any one
interval I inside \([2,X]\), write
\[
 R(b)=\#\{p\in I:p=b\bmod q\}
       -\frac{1}{\varphi(q)}\int_I\frac{dt}{\log t},\qquad (b,q)=1 .
\]
We use the deliberately loose bound
\[
  \left(\sum_{b\bmod q}^{*}|R(b)|^2\right)^{1/2}\le2^{81}\sqrt X.       \tag{1}
\]
Use integer endpoints with the convention \([l,r)\) counted by differences
at \(l-1,r-1\). One can take the integral between these shifted endpoints
as well.

Here are details on constants in (1). By character orthogonality the
square on the left is the mean square of the prime character sums, with
the integral subtracted on the principal character. For that character
use the ordinary RH prime bound, for instance the ordinary prime term in
[Lee, Appendix A](https://arxiv.org/pdf/2301.13457v2#page=24), and remove
primes dividing q. For a primitive nonprincipal character of conductor f
and parity a, the real logarithmic derivative of the completed function
at \(2+it\) gives
\[
 \sum_\gamma\frac{3/2}{9/4+(t-\gamma)^2}=
 \tfrac12\log(f/\pi)+\tfrac12\Re\frac{\Gamma'}{\Gamma}
 ((2+a+it)/2)+\Re\frac{L'}L(2+it).
\]
Here the zeros are \(1/2+i\gamma\). The last two unscaled derivatives
are bounded in real part by \(\log(|t|+4)+2\) and 2 in absolute value,
respectively, using the digamma series and the absolutely convergent
Euler product. There are at most \(16\log(q(j+6))\) zeros with
\(j\le|\gamma|<j+1\).

For integer endpoints \(2\le x<y\le X\), average the indicator of
\((x+u,y+u]\) over \(0\le u\le1\). Its values at integers are unchanged.
Its entire Mellin transform is
\[
 \frac{(y+1)^{z+1}-y^{z+1}-(x+1)^{z+1}+x^{z+1}}{z(z+1)} .
\]
The explicit formula for the von Mangoldt weighted character sum follows
by shifting the integral of this transform times \(-L'/L\) to the left.
The quadratic decay allows the horizontal sides to tend to zero on
heights avoiding the zeros. Trivial zeros contribute at most
\(2\log(X+1)\), by integration over the support. At a nontrivial zero
the transform is bounded by the lesser of
\(2\sqrt{X+1}/|z|\) and \(4(X+1)^{3/2}/|z(z+1)|\).
Summing the first bound through \(j=X\) and the second beyond it gives
less than \(2^{70}\sqrt X\). Both \(\log(X+1)\) and
\(\log(q(X+6))\) are below \(2^{30}\). Prime powers cost at most
\(\sqrt X\log^2(X+1)\), and removing the Euler factors for the
imprimitive case and partial summation fit within \(2^{80}\sqrt X\).
An endpoint below 2 is absorbed by a constant. This gives (1).

For an interval common to A distinct reduced classes, Cauchy gives
mean absolute error at most \(2^{81}\sqrt{X/A}\). The relevant saving is
\[
 \log_2(J\sqrt A/\sqrt X)=3775,\qquad
 \xi=2^{81}\sqrt{X/A}/J=2^{-3694}.
\]
For fixed v and i, varying y gives step \(3FA\) and exactly J terms.
The displacement \(3Fe\) is less than the step, so the same half-open
interval works for every e. All classes are distinct. With
\(p_-=1/(.033751(m+27)\log2)\) and \(p_+=1/(.033746(m+3)\log2)\),
the mean over e of either positive deviation outside \([p_-,p_+]\)
of the conditional prime probability is at most \(\xi\).

For \(i<j\), fix \(z=y+iv\). This fixes \(N_i\) given e. The allowed v
form an integer interval \([a,b]\). With \(\delta=j-i\),
\[
 N_j=L_z+3Fe+qv,\quad
 L_z=1+F(C+3Az+3jAJ),\qquad q=3FA\delta .
\]
All A residue classes are reduced and distinct because every prime
dividing \(\delta\) divides \(3F\). The exact common interval is
\([L_z+qa,L_z+q(b+1))\). Its length divided by q is \(b-a+1\).
Apply (1) and drop the indicator on \(N_i\) only on the absolute error.
There are at most \(J+iV\) possible z. After division by \(JV\)
the conditional pair probability is at most \(p_+\) times the
conditional probability for i, plus a nonnegative error of mean
at most \((1024+i)\xi\). This explains why even very short conditional
progressions can be used here.

## Combining independent draws at the same residue

For a single long line let D count its primes. Then
\(\mathbb E D\ge Tp_- -2^{-1000}\) and
\(\mathbb E D(D-1)\le T(T-1)p_+^2+2^{-1000}\).
Use \(1_{D>0}\ge(4D-D(D-1))/6\), which follows for positive
integers from \((D-2)(D-3)\ge0\).

For shorter lines use \(1_{D>0}\ge D-\binom D2\).
At e the chance on a line of T positions is at least
\(b'_T-d_T(e)\), where
\[
 b'_T=Tp_- - \binom T2p_+^2,\quad d_T(e)\ge0,\quad
 \mathbb E_e d_T(e)\le\left(T+\binom T2(1024+T+p_+)\right)\xi .
\]
Condition on e before multiplying failure probabilities. Clip each
lower estimate to zero if necessary. The product changes by at most
the sum of the deviations since each factor lies in \([0,1]\).
Thus the chance of at least one prime is at least
\(1-\prod_T(1-b'_T)-2^{-1000}\), with multiplicity for repeated lengths.

### Losses

* The [block test](proth_diffusion_pascalshared.md#one-block-test) passes
  if the two distances \(D_1=\min(d+1,P-d)\) and
  \(D_0=\min((d\bmod B)+1,B-(d\bmod B))\) have product at least
  \(PB/2^{30}=2^{m+25}\). Use this sufficient rule for the draw.
  The unfolded k modulo \(2P\) is uniform over multiples of
  \(2^{s-2}\) since \(3W\) is odd. Fold at \(2P-1\). The high
  block \(a=\lfloor d/B\rfloor\) is uniform on \(0,\ldots,L-1\),
  \(L=P/B\). Given a, the low parts are a mixture of multiples of
  \(2^{s-2}\) and their reflections in \(B-1\). Thus for each
  \(j=2,\ldots,29\) the event
  \(L/2^j\le\min(a,L-1-a)<L/2^{j-1}\) has probability \(2^{1-j}\).
  There \(D_1\ge P/2^j\), and the conditional probability of
  \(D_0<B\,2^{j-30}\) is at most \(2^{1+j-30}\).
  The remaining endpoint blocks cost at most \(2^{-28}\).
  The total loss is at most \(29\cdot2^{-28}\) across the whole draw.
* By the [two-square count](proth_eta.md), every prime has one
  positive representation with even second coordinate. An odd full
  count for a composite requires \(p l^2\) with p prime and \(l>Z\).
  Squares are excluded modulo three. Unconditionally u is uniform on
  \([0,U)\). For \(l\le2^{50}\) the prime after division lies in a
  reduced progression modulo \(3F\), on an interval of length
  \(3FU/l^2\). Apply (1) or the [wheel estimate](proth_diffusion_pascalwheel.md#full-composite-marks)
  and sum \(1/l^2\). Larger l allow at most \(U/l^2+1\) starts each.
  With n total positions the loss is at most
  \(n(1/(.033746(m+3-100)\log 2\,Z)+2^{-50})+2^{-1000}\).
  The error \(n(2^{50+81}+1)\sqrt X/U\) fits the slack.
* A change in a mark requires an omitted point with \(2^{H+2}\mid y_0\).
  At fixed v the norm intervals of a line are disjoint in u.
  The [signed half-disk count](proth_diffusion_pascalwheel.md#bounding-the-effect-of-every-omitted-level-at-once)
  gives a loss at most
  \(\sum_T\pi b_T\, .955/(9\cdot2^H)+2^{-1000}\).
  Indeed use the signed root \(x=1\bmod4\), four pairs modulo three,
  \(W\rho\) modulo W and one signed root modulo \(2^{s-1}\) for
  each allowed second coordinate. The lattice period \(3W2^{s-1}\)
  has over 31 million fewer bits than the disk radius.
  The bound pays for every omitted point, including those whose
  effects cancel.

Subtracting all three losses gives these lower bounds, rounded down.
The probability concerns prime selection given exact marks. A prize
claim also needs priority, verification and publication.
[EFF rules](https://www.eff.org/awards/coop/rules)

| Line widths as powers of two | Positions | H | Prime present | First mark prime |
|---|---:|---:|---:|---:|
| 23 | 8,388,608 | 29 | 52.53622% | 50.97206% |
| 21, 21, 20, 18 | 5,505,024 | 31 | 50.33447% | 50.07784% |
| twenty 18s, 17, 15 | 5,406,720 | 33 | 50.12147% | 50.05845% |
| twenty 18s, 17, 14 | 5,390,336 | 36 | 50.01621% | 50.00834% |

## Counting real marks before the random steps

The formal support argument for raw rows allows cancellations on the actual
input. An independent estimate addresses explicit lists after those
cancellations. Use \(Y=2^{m+17}=R^2\), \(C_0=3W\).
Look at the entire progression in \([Y/4,3Y/4)\) with the residue of
\(1+F(C+3e)\) modulo \(QC_0=3FA\). This interval lies inside the
norm range spanned even by the shortest line. Indeed its first norm
is below \(8FU<Y/4\) and its last exceeds
\(3(2^{14}-1)FU>3Y/4\). The interval contains
\(L_e=Y/(2QC_0)+O(1)>2^{134935679}\) positions with rounding at most one.
The line queries select sparse subsets of the larger progression.

By (1) the mean error in the prime fraction over e is below
\(2^{-3500}\), using Y in place of X. The common integral divided by
\(\varphi(QC_0)L_e\) is at least \(p_- -2^{-2000}\). Except on a fraction
less than \(2^{-2000}\) of the e choices the prime fraction exceeds
\(p_- -2^{-1000}\) by Markov's inequality. This is a statement about
fresh random e. The seed used for timing supplies no prime count.

### Omitted points on every fixed progression

For each low residue \(r=1\bmod8\) and for any specified compatible
unit norm modulo \(C_0\), bound the number of omitted points by the
larger rectangle \(-R\le x<R,\ 0\le y_0<R\). Require \(x=1\bmod4\)
and \(m_0=2^{H+2}\mid y_0\). Put
\[
 L=2^{\lceil(h+3)/2\rceil},\qquad D=Q/(2L)=2^{86530000},\qquad
 M_0=R/L,\qquad T_0=M_0/C_0 .
\]
For each \(0\le b<L\) divisible by \(m_0\), let \(x_b\) be the
unique root modulo \(Q/2\) of \(x_b^2=r-b^2\bmod Q\) with
\(x_b=1\bmod4\). For \(y_0=b+Lt\), the signed roots are exactly
\[
        x=x_b+Lj,\qquad j=\alpha_b t\bmod D,\qquad
        \alpha_b=-b/x_b\bmod D .
\]
Indeed \(Q\mid L^2\), and the signed root is unique modulo \(Q/2\).
The slopes are uniform on the multiples of \(m_0\) modulo D.
Given such a slope \(\alpha\), solve \(x^2=r/(1+\alpha^2)\bmod2D\)
for the unique signed root modulo D, then take \(b=-\alpha x\bmod D\).
The square of a lift of b is fixed modulo \(2D\). Since \(D\mid L\)
the multiplicities are equal.

Fix a permitted pair of coordinate classes modulo \(C_0\).
The two integer variables t and j are now on specified classes modulo
\(C_0\). Removing this common odd step leaves intervals of lengths
within one of \(T_0,2T_0\) and a congruence with the same slope and a
translated intercept. The constant Fourier term of the count is
the product of these lengths divided by D. For \(0<l<D\) the
absolute contribution is bounded by
\[
 \frac{1}{2\min(l,D-l)}
 \min\left(T_0+1,\frac1{2\|l\alpha_b/D\|}\right).
\]
Use the first argument at integral phase. This bound is uniform in
the two interval starts. The average of the minimum over b is at most
\(1+\log D+(T_0+1)\gcd(m_0 l,D)/D\) by summing over the equally
spaced phases, including zero. With \(d=\log_2 D\), the total
averaged error per pair is at most
\[
 (1+\log D)^2+\frac{(T_0+1)m_0}{D}\,d(1+\log D)<2^{60}.
\]
For the second term group \(1\le l\le D/2\) by two-adic valuation
to obtain \(\sum\gcd(l,D)/l\le d(1+\log D)\).
The main term \(2T_0^2/D\) exceeds \(2^{24000000}\), so both this
error and integer rounding have negligible relative cost.

Multiply by \(L/m_0\) and the \(4W\rho\) allowed pairs modulo
\(C_0\). Divide by \(L_e\). For \(29\le H\le36\) the omitted
fraction is at most
\[
 \frac{8\cdot .955}{3\cdot2^H}+2^{-1000}
 \le 4.744\cdot10^{-9}.
\]
Consequently under Dirichlet GRH the fraction of positions having a
prime with a retained mark is greater than \(2^{-23}\), outside the
exceptional set of e above. On additionally passing the block test
there are **more than \(2^{134935656}\) actual nonzero coefficients**
of the shared series at progression positions in the specified interval.
This rules out producing the whole list as an intermediate step.
A method evaluating selected positions or a compressed expression can
avoid the list.

The [replay](proth_diffusion_pascalshared.py) checked 1,708 pair
intervals and 18,816 classes covering 62,272 ordered choices with
the earlier label fixed first. On reduced rectangles it verified
7,936 uniform slope histograms. Counts from 1,118,208 lifted lines
agreed with direct enumeration of 638,976 lattice points, by norm
and both odd coordinate classes.

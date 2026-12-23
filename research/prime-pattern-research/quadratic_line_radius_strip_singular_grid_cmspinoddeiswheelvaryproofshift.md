# One proof-ready center and ordinary polynomial rows

## Proposal · 2026-12-19

In the [prime plus square estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycircle.md) change
the shift so every prime remains in the class for the
[trace-four proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md). Keep one
center for every query. Force **all** shifts to clear
the same small-prime wheel. Try independent groups with
one unwrapped arithmetic progression of square roots
per group, or one cubic instead. Require bounds on the
prime counts for the actual correlated positions,
including the short-distance proof exception and the
cost of ordinary false marks. The coefficient reader
has to price the whole signed sum on each requested
subinterval.

This is an alternative to the [centered real-norm
sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md). The center need
not be a real quadratic norm, prime or itself eligible.
There is no auxiliary primality search. The probability
calculation assumes Dirichlet GRH and independent uniform
sampling bits. No prime-pair conjecture, independence
of primality at neighboring positions, fitting or
asymptotic cutoff is used.

## Parameters and claims

Write
\[
 \begin{gathered}
 K=166490646,\quad d=111490646,\quad D=2^d,\quad
 X=2^{2K},\quad Z=X/D,\quad R_0=\sqrt Z=2^{110745323},\\
 Q_0=6D,\qquad c=5D-1,\qquad
 B=2^{23},\quad M=\prod_{5\le p\le B}p,\qquad
 U=R_0/2^{250},\quad V=U/2^{300}.
 \end{gathered}
\]
Products indexed by \(p\) are over primes. Draw a single
center \(A=Q_0 m+c\) with \(X/8\le A<X/4\). The exact
uniform distribution on selected whole blocks is given
below. It requires
\[
                   \left(\frac{Q_0 A}{p}\right)=-1
                         \quad(5\le p\le B).                 \tag{1}
\]
For \(0\le y<2^{68}U\) put
\[
               g(y)=(2y+1)^2,\qquad N(y)=A-Q_0g(y).
\]
This is the single square shift \(24J^2=6D\) with
\(J=2^{(d-2)/2}\). It does not invoke the inverse
Euler formula or its other dilations. The actual
candidates are the shifted numbers. All lie between
\(X/16\) and \(X/4\), have \(N(y)=7\bmod24\),
\(N(y)=D-1\bmod2D\), and are coprime to \(6M\).
Indeed \(d\) is even, \(g(y)<Z/2^{362}\), and
\(Q_0 N(y)=Q_0 A-(Q_0(2y+1))^2\). Each prime among
them exceeds the 100 million digit threshold.

For each group draw either two or four uniform independent
integers \(b_0,\ldots,b_{k_0-1}\) in \([0,U)\), with fresh
coefficients between groups. Use
\[
              y_i=\sum_{h=0}^{k_0-1}b_h i^h,\qquad
                   0\le i<2^{22},\qquad k_0=2\text{ or }4. \tag{2}
\]
In particular \(0\le y_i<2^{68}U\) and no reduction or
wrapping is used. The constant term is \(b_0\) also at
index zero. Use only the necessary prefix of this row.

* With probability exceeding \(1-.0049\) the center is
  good simultaneously for all groups of either type.
  Conditional on **each** such center and for any
  \(1\le k\le k_0\) distinct indices in one row,
  \[
  (1.22\cdot10^{-7})^k
    \ \le\ \Pr(\text{all }k\text{ inputs are prime}\mid A)
    \ \le\ (1.24\cdot10^{-7})^k.                            \tag{3}
  \]
  The proof counts tuples with equal outputs as well.
  Marginal supply at a good center includes more than
  \(2^{110744900}\) distinct primes already for
  \(0\le y<U\), before the proof-distance cut.
* Across fewer than \(2^{23}\) preassigned positions,
  the probability of any ordinary false mark is below
  \(2\cdot10^{-7}\). The probability of any failed
  trace-four distance condition is below \(2^{-900000}\).
  Both charges are unconditional over the accepted draws.
  They may be subtracted after the good-center calculation.
  The one-center choice makes no assumption of independent
  failures across groups.

## Sampling the center

For each prime in (1) exactly \((p-1)/2\) residues of
\(m\bmod p\) work, by the invertible affine dependence.
Use CRT to choose a uniform admissible \(r\bmod M\).
Take \(m=r+Mj\) with \(0\le r<M\) and choose \(j\) uniformly
from the consecutive integers for which the **entire**
block satisfies the specified center interval. Their number
\(G\) lies between \(Z/(50M)\) and \(Z/(48M)\) since the
full \(m\)-interval has length \(Z/48\). All admissible
\(r\)'s have the same \(G\).

The [finite wheel count](quadratic_line_radius_strip_short_center.md)
gives fewer than 565,000 primes from 5 through \(B\)
(in fact fewer than 564,400), and \(M<2^{12349271}\).
For the count, add the primes 5 through 251 to the 564,109
in the remaining range. By the [Rosser–Schoenfeld
bounds](quadratic_line_radius_strip_square_budget.md) at \(B\),
\[
 Q=\prod_{p\le B}(1-1/p)^{-1},\qquad
 1.781\cdot23\log(2)\cdot.998
              <Q<1.782\cdot23\log(2)\cdot1.002<29 .
\]
Here \(1/(2\log^2 B)<.002\). Thus \(G>2^{209000000}\)
and there are more than \(Z2^{-565000}\) equally likely
centers, using the admissible fraction
\(2^{-\omega(M)}3/Q\). The count of centers matters
in applying the exceptional-set estimate below.

A direct sampler takes \(\lceil\log_2 p\rceil\) random
bits per attempt at each wheel prime, rejecting out-of-range
values and failures of (1). Its success probability per
attempt is at least \(1/5\). Testing (1) needs just a
small modular power for \(D\bmod p\) and the quadratic
character. Capping at 512 attempts per prime loses less
than \(2^{-140}\) over the whole wheel. A rank for \(j\)
can use 160 attempts at the requisite bit length with
loss at most \(2^{-160}\). These caps preserve uniformity
on success. Charge the sieve, the CRT product and lift,
the full-size multiplication to form \(m\), the random
bits and all row construction to setup and acquisition.

## Simultaneous prime densities in short bins

Partition \(0\le y<2^{68}U\) into \(2^{368}\) successive
half-open bins of length \(V\). In every bin take every
progression \(y=r\bmod\Delta\), where \(1\le\Delta\le2^{132}\)
and all prime factors of \(\Delta\) are at most \(2^{22}\).
These restrictions include all the determinants used
below. Uniformly over these bins and classes, outside
a fraction below .0049 of centers the actual prime rate
per integer point lies between
\[
                 1.2201\cdot10^{-7},\qquad
                 1.23999\cdot10^{-7}.                       \tag{4}
\]
In particular all rates in the same good-center statement
hold simultaneously, irrespective of subsequent row choices.

### Circle estimate with an affine prime progression

Here are details adapting the [circle proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycircle.md).
Use auxiliary cutoffs
\[
              P=2^{52000000},\quad R=2^{50000000},\quad
              z=2^{620000}.
\]
For a fixed bin \(I\) and residue \(r\bmod\Delta\), put
\[
 \begin{aligned}
 S(\alpha)&=\sum_{\substack{0\le k<Z\\Q_0k+c\ {\rm prime}}}
             \log(Q_0k+c)\,e(k\alpha),\\
 W(\alpha)&=\sum_{\substack{y\in I\cap\mathbb Z\\
                    y=r\bmod\Delta}} e(g(y)\alpha),
 \qquad e(x)=\exp(2\pi i x).
 \end{aligned}
\]
The coefficient at \(m\) of \(SW\) counts the desired
primes with log weights because \(0<m-g(y)<Z\).

Use the reduced arcs \(a/q+\beta\) with \(q\le P\) and
\(|\beta|\le P/(qZ)\). Off these arcs the same differencing
bound as before gives \(|W|^2\le2^{44} Z/P\), replacing
the differencing multiplier by \(8\Delta^2\). Indeed
\(8\Delta^2(V/\Delta+1)<\sqrt Z\), and Dirichlet
approximation gives \(P<q\le Z/P\). With
\(\int |S|^2\le 2^{60}Z\), fewer than \(2^{1730}Z/P\)
coefficients can have minor error \(\ge 2^{-800}\sqrt Z\).

On the arcs let \(v=Z|\beta|\) and
\[
 \begin{aligned}
 V_0&=\int_0^Z e(\beta k)\,dk,\quad
 I_0=\Delta^{-1}\int_I e(\beta g(y))\,dy,\quad
 G_0(a,q)=q^{-1}\sum_{h\bmod q}e(a g(r+\Delta h)/q).
 \end{aligned}
\]
Then \(|V_0|\le2Z/(1+v)\),
\(|I_0|\le4\sqrt Z/\sqrt{1+v}\) by integration past
the possible small-derivative range, and
\(|G_0|\le\sqrt{8\Delta^2/q}\) by differencing.
The periodic count and partial summation give
\[
 |W-G_0 I_0|\le2^8q(1+v),\qquad
 |W|\le 2^{140}\sqrt Z/\sqrt{q(1+v)},
\]
using \((2P)^{3/2}<2^{-32000000}\sqrt Z\).

In a fixed residue \(k=h\bmod q\) use the prime
progression of modulus \(Q_0q\). Under Dirichlet GRH
the log-weighted count on any initial \(k\)-interval
of length \(x\le Z\) equals
\[
       [ (Q_0h+c,Q_0q)=1]\frac{Q_0 x}{\varphi(Q_0 q)}
                  +O_{\rm abs}(2^{90}\sqrt X).
\]
Here \(O_{\rm abs}(u)\) has absolute value at most \(u\).
Use the same explicit cyclotomic estimate and partial
summation as in the circle proof, now with endpoints
between \(c\) and \(8X\), and \(\log(Q_0q)<2^{28}\).
All nonunit prime contributions together are bounded
by \(\log(Q_0q)\). The endpoint convention costs at
most two prime log weights.

The additive transform of the displayed density at
reduced \(a/q\) is zero if \((q,6)>1\), since the unit
indicator then already has period \(q/p\) for some
\(p\mid(q,6)\). For \((q,6)=1\) the transform is
\[
            B_0(a,q)=3\,\frac{\mu(q)}{\varphi(q)}
                         e(-a\overline{Q_0}c/q),
\]
with \(\overline{Q_0}\) the inverse modulo \(q\),
and phase one at \(q=1\). Use zero for the other
denominators. Partial summation and orthogonality give
\[
 \sum_{(a,q)=1}|S(a/q+\beta)-[q\le R] B_0(a,q)V_0|^2
                   \le2^{264}X q^2(1+v)^2 .
\]
Indeed for \(q>R\) the removed main term is below
\(2^{34}Z/q\le2^{34}\sqrt{Xq}\), since
\(Z/\sqrt X=2^{55000000}<R^{3/2}\).

For \(E=SW-[q\le R]B_0 G_0 V_0 I_0\), the bounds just
proved give \(\sum_{(a,q)=1}|E|^2\le
2^{560}XZ q(1+v)\). Integrating over the allowed
\(\beta\) and summing in \(q\) costs at most
\(2^{600} X P^2\) in squared norm. Ordinary Parseval on
the full set of \(m\)'s suffices here because the
dyadic condition has been absorbed into the progression.
Fewer than \(2^{2300}D P^2\) indices have major error
\(\ge2^{-800}\sqrt Z\).

### Local factors and large moduli

The full integral of \(V_0 I_0 e(-m\beta)\) is
\(V/\Delta\) since every \(m-g(y)\) lies inside
\((0,Z)\). The extension beyond each arc \(q\le R\)
costs at most \(2^{10}\sqrt Z\sqrt{R/P}\) before the
local coefficient. After removing the common factor
three, the local coefficients \(C_q(m)\) are multiplicative,
zero for nonsquarefree moduli and for moduli sharing 6.
For primes \(p\ge5\), the local calculation gives
\[
 C_p(m)=\begin{cases}
    -\left(\dfrac{Q_0 A}{p}\right)/(p-1), & p\nmid\Delta,\\
    1/(p-1), & p\mid\Delta .
 \end{cases}
\]
Indeed average the Ramanujan sum at
\(g(r+\Delta h)-m-\overline{Q_0}c\) over \(h\bmod p\).
For \(p\mid\Delta\) there is no root by (1).
Consequently the first formula holds in both cases
on the selected centers. The absolute extension error,
summed after combining numerators, is below
\(2^{-800}\sqrt Z\) by \(\sum_{q\le R}1/\varphi(q)<2^{60}\).

As before, \(\sum_{p\le z}1/(p-1)<17\).
A squarefree product of primes through \(z\) beyond \(R\)
needs at least 81 factors. Its total omitted absolute
weight is at most \(\sum_{k\ge81}17^k/k!<2^{-64}\).
For the terms containing primes above \(z\), write
\(q=bh\), with \(b\) supported on the primes of
\(\Delta\) and \((h,6\Delta)=1\). Ignore zero terms.
On our selected centers the coefficients multiplying
\(C_h(m)\) have combined absolute value at most
\(\prod_{p\mid\Delta}(1+1/(p-1))<2^8\), and are independent
of \(m\). Extend that expression with these same multipliers
to **all** \(m\) before bounding its second moment.

The reduced frequencies at denominator \(h\) have squared
coefficient sum \(1/(h\varphi(h))\) before the multipliers,
by the unit-coefficient Gauss calculation in the circle
proof. For \(L\le h<2L\), \(z\le L\le R\), the squared
coefficient sum is at most \(2^{50}/L\), and the frequencies
are separated by \(1/(4L^2)\). The same geometric sums
give a squared norm on \(0\le m<Z\) of at most
\((Z+2^{36}L^2)2^{50}/L\). Combining fewer than \(2^{28}\)
ranges, the number with absolute large-modulus error
\(\ge2^{-50}\) is less than \(2^{300}(Z/z+R)\).

For this fixed bin and residue, outside at most
\[
        2^{1730}Z/P+2^{2300}DP^2+2^{300}(Z/z+R)
                                 < Z\,2^{-619000}
\]
indices, the prime log weight is thus
\[
 \frac{3V}{\Delta}\left(
       \prod_{5\le p\le z}(1+C_p(m))+O_{\rm abs}(2^{-49})
                          \right).                          \tag{5}
\]
Here \(V/\Delta\ge\sqrt Z/2^{682}\), absorbing the three
absolute Fourier errors. The union over all bins and
residues costs at most \(2^{632}\) by the count of bins
and the sum of the possible \(\Delta\)'s. Dividing by
the actual center population leaves probability below
\(2^{-53000}\).

### Tail fluctuation and the uniform rates

For primes \(B<p\le z\) put
\(T_p=(Q_0 A\mid p)/(p-1)\) using the Legendre symbol.
Conditional on **any** chosen \(r\bmod M\), \(m=r+Mj\)
ranges over \(G\) consecutive \(j\)'s. A single Legendre
symbol has mean zero on a complete period, and the product
at distinct primes has mean zero on a complete joint
period by CRT. Hence
\[
 \mathbb E\left(\sum_{B<p\le z} T_p\right)^2
      \le \frac1{B-1}+\frac{17^2 z^2}{G}.
\]
Use \(\sum_{n\ge B}1/n^2\le1/(B-1)\) on the diagonal,
and bound each incomplete joint average by \(z^2/G\).
The probability of absolute sum exceeding .005 is
less than .0048. The logarithm of the product of
\(1-T_p\) differs from \(-\sum T_p\) by at most
\(2/(B-1)\). The remaining product in (5) through \(B\)
is \(Q/3\), by (1). Thus, allowing the Fourier errors,
the total prime log weight per \(y\) in the bin and
class is between \(Q\exp(\pm.005001)\) in the sense
of the corresponding lower and upper endpoints. Replacing
\(V/\Delta\) by the actual number of integers costs
a relative error below \(2^{-1000}\), included here.
Divide by \(\log X\) and \(\log(X/16)\), respectively.
The displayed Mertens bounds give (4), with total bad
center probability below .0049.

## Joint probabilities for the unwrapped rows

Fix \(k\le k_0\) distinct positions and condition on
the coefficients \(b_h\) for \(h\ge k\). The map
from the first \(k\) coefficients to the selected
\(y\)-coordinates is affine with Vandermonde matrix
\(V_*=(i_j^h)_{j,h}\), \(0\le h<k\). Its determinant
has absolute value
\(\Delta=\prod_{j<l}|i_l-i_j|\le2^{132}\).
All prime factors are below \(2^{22}\); the empty
product is one. The image of the integer lattice
contains \(\Delta\mathbb Z^k\) after removing its
translation, by the adjugate identity. Thus the
translated lattice is a union of full residue vectors
modulo \(\Delta\).

The continuous image of \([0,U)^k\) is a parallelepiped.
Cover with the product bins of side \(V\) used above.
Each bin inside the image has exactly the lattice points
given by its allowed residue vectors, and for each such
vector the coordinates range independently over their
one-dimensional progression within the bin. Hence (4)
bounds the all-prime proportion by the \(k\)th powers
of its endpoints. The same holds on any full bin meeting
the image when counting **all** its points from the
translated lattice. This counts tuples even if some
outputs coincide. No distinctness of the values \(y_i\)
or of the resulting prime candidates is required.

To control partial bins, every entry of \(V_*\) is at
most \(2^{66}\). Its inverse has maximum absolute row sum
at most \(4!\,2^{198}<2^{203}\) by cofactors. Two points
in one bin therefore differ in their coefficient coordinates
by less than \(2^{203}V=2^{-97}U\) in maximum norm.
All lattice points from all touching bins pull back into
the integer box enlarged on each face by \(2^{-96}U\).
All original integer points outside an inner boundary strip
of the same thickness have their full bin inside the image.
Thus the upper and lower full-bin counts are bounded by
\((1+2^{-90})U^k\) and \((1-2^{-90})U^k\) in the respective
directions. The enclosing grid \(0\le y<2^{68}U\) contains
the entire continuous image. Dividing by \(U^k\), (4)
now gives (3), even conditionally on all the higher
coefficients. This treats all near-collinear skinny images
using the same resolution.

## False marks, proof distance and query pricing

For a fixed \(y\) in range any [ordinary false
mark](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) must have
\(N(y)=p u^2\) for a prime \(p\) and \(u>1\). By (1),
\(u>B\) and \((u,6M)=1\). Fix any admissible center residue
\(r\bmod M\). As the block number varies, \(N(y)\) runs
over exactly \(G\) consecutive terms of one unit progression
of step \(Q_0M\). For \(B<u\le 2^{1000000}\), the possible
prime \(p\) belongs to a single unit class modulo \(Q_0 M\)
on an interval of length \(GQ_0M/u^2\) with lower endpoint
at least \(X/(16u^2)\). The explicit cyclotomic bound at the
two endpoints, including rounding, gives probability at most
\[
 \frac{Q}{u^2\log(X/(16u^2))}
                   +\frac{2^{90}\sqrt X}{uG}
       \ <\ \frac{1.3\cdot10^{-7}}{u^2}
                   +\frac{2^{90}\sqrt X}{uG}.
\]
Here \(\log(Q_0 M)<2^{28}\). The sum of the error terms
is below \(2^{-40000000}\) since \(G>2^{209000000}\).
For larger \(u\le\sqrt X\), count every multiple of \(u^2\)
using the invertibility of the stride. Their total probability
is at most \(2^{-1000000}+\sqrt X/G\). As
\(\sum_{u>B}u^{-2}\le1/B\), a union over at most \(2^{23}\)
positions costs less than \(2\cdot10^{-7}\). This is
unconditional over centers. The requested positions are
preassigned independently of the center, so one may fix
them before counting even when later omitted by the decoder.

For the trace-four test put \(c'=(N(y)+1)/D\). The
[distance criterion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
requires \(\|c'\|_D>(c'-1)/(D-1)\). For fixed \(y\)
every input meeting the forbidden distance determines at
most one center. There are at most
\[
               (X/D^2+1)(4X/D^2+1)<2^{220000004}
\]
such inputs. Divide by \(Z2^{-565000}\) and take the
union over the positions to get a debit below
\(2^{-900000}\). For supply alone, taking the mean
distance failure fraction over \(0\le y<U\) gives this
same bound even without the union. Except on a set of
centers of probability below \(2^{-899900}\), that fraction
is below \(2^{-100}\) by Markov. Thus at a good center
outside this set more than \(2^{110744900}\) distinct
primes clear the distance cut already on this first interval.
The candidate size and common trace-four conditions permit
the existing 86.06894–109.21294 modeled T4-days for a
deterministic proof and independent replay.

Let \(u_-=1.22\cdot10^{-7},\ u_+=1.24\cdot10^{-7}\)
and let \(b\) be a group length. At each good center,
for the count \(W\) of prime visits in a row, (3) bounds
\(\mathbb E\binom Wk\) between \(\binom bk u_-^k\) and
\(\binom bk u_+^k\) for \(k\le k_0\). Thus two coefficients
in (2) give the conditional odd probability lower
\[
                  f_b=b u_- -2\binom b2 u_+^2 .
\]
Four coefficients give
\[
                  f_b=b u_- -2\binom b2 u_+^2
                     +4\binom b3 u_-^3-8\binom b4 u_+^4 .
\]
These are pointwise lower polynomials for oddness before
taking expectations. Each is exact at counts through its
degree. Above that degree it is nonpositive, since the
last pair of terms in the fourth-order version sums to
\((10-2W)\binom W3\) at the actual integer count.

Use independent groups of sizes \(2^{22},2^{21},\ldots\)
until the chosen cutoff. Query the complete first group.
For an odd response bisect by left-subinterval parities
until one marked index remains. At an even response use
the next group. The worst number of answers is 23.
Conditionally on the center the different groups use
independent random coefficients. The unconditional lower
for at least one odd prime count is therefore
\[
                (1-.0049)\left(1-\prod_b(1-f_b)\right).
\]
Deduct the false marks, distance debit, sampling failure,
any previous-discovery charge and reader error separately.
No independence of the bad events is needed. If there are
\(w\) known discoveries to exclude, a fixed position
hits at most \(w\) of the eligible centers, so a sufficient
additional debit is \(2^{23}w/(Z2^{-565000})\).

The exact request at a subinterval \(I\) is
\[
 [q^A]\,X(q)^7\sum_{i\in I}q^{6D(2y_i+1)^2}.
\]
The first version uses one ordinary quadratic progression,
the second a degree-six progression. All intervals use the
same anchor and the same low class, with no geometric clip
or wrap correction. The row description costs \(k_0\log_2 U\)
uniform bits per group and the center setup described above.
Any strategy must charge actually producing or consuming
the row, evaluation and reliable replay of each requested
bit, decoding, deterministic proof and independent verification.
This is a conditional reduction in the number and structure
of required row inputs. The cost of the high coefficient
itself remains unmeasured.

Suggested independent controls include direct CRT sampling,
a two-position determinant with a nontrivial common divisor,
a singular local factor at a prime dividing the determinant,
whole-bin counts for skinny images, repeated equal outputs
and the pointwise odd-count inequalities. This paper derivation
ran no arithmetic jobs or production tests.

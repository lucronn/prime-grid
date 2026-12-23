# A nonsquare multiplier that puts a point in one prescribed sector

## Result · 2026-12-19

For the [affine row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
take \(N=7\bmod24\) and \(\xi=\sqrt{-6}\) with positive
imaginary part. Use \(x^2+6y^2=N\) with \(x,y>0\). The
number of such points modulo two is the ordinary bit
\(O(N)\). Every prime in this class has a point. All the
arguments below concern complete integer solutions.

For any \(r,\ell\ge1\) there is an explicit **nonsquare**
integer \(a=7\bmod24\), independent of the label, such
that every eligible prime has a positive solution
\[
   X_1^2+6Y_1^2=aN,\qquad
   |\arg(X_1+\xi Y_1)-\pi/4|<2^{-r},\qquad
                         Y_1=0\bmod 2^{\ell+1}.             \tag{1}
\]
Here take \(r+\ell\le83245323\) for the label-independent
coprimality guarantee. There is a deterministic weight on
the returned points giving the **exact integer number**
of source points whenever \((a,N)=1\). A label-dependent
version below handles every \(N\) without that restriction.
The construction uses no initial direction to specify the
window. It moves every solution into the window, including
ones from composite labels.

The price is high. Our fixed multiplier has
\(\log_2 a\ge(r+\ell)^2+6(r+\ell)\). A separate necessary
bound for a single dyadic window with arbitrary local
multiplicative weights is quadratic in \(\ell\), even if
the inputs to its local test are supplied free. For
\(\ell\) independent binary choices with sign replay,
the exact minimum dyadic multiplier has
\(\ell^2<\log_2 a<\ell^2+4\). The gain
in located bits does not pay for the larger radius in the
[mixed block test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch.md).

## Two sets of independent sign choices

Use the factors
\[
 \begin{aligned}
  \alpha_j&=7+6\cdot2^j\xi &&(0\le j<r),\\
  B&=3\cdot2^{r+\ell+5}+1,\qquad
  \beta_j=B+2^j\xi &&(0\le j<\ell),\\
  a&=\prod_j {\rm N}\alpha_j\prod_j {\rm N}\beta_j ,
                  && {\rm N}(x+\xi y)=x^2+6y^2 .
 \end{aligned}
\]
The only factor of norm seven modulo 24 is \(\beta_0\).
The rest have norm one modulo 24. The factors need
neither prime norms nor pairwise coprimality.
For the indicated range their individual norms are below
\(2^{2(r+\ell)+18}\), much smaller than the smallest
affine label \(2^{332981292-31}\). Thus no prime label
shares a factor with \(a\). A common factor can occur
on a composite and must be handled separately if its
ordinary bit is required.

### Real angle

Start at \(z=x+\xi y\) of norm \(N\) in the positive
quadrant. Put \(\theta=\arg z\) and
\(\delta_j=\arctan(7/(6\sqrt6\,2^j))\).
The two angles of \(\alpha_j,\bar\alpha_j\) are
\(\pm(\pi/2-\delta_j)\). Modulo \(\pi\) their common
shift is \(\pi/2\) with a selectable correction
\(\mp\delta_j\). From \(e_0=\theta-\pi/4\) choose
\[
            e_{j+1}=e_j-\operatorname{sign}(e_j)\delta_j.
\]
Choose \(\alpha_j\) for positive sign and its conjugate
for negative sign. Since \(2\delta_0>\pi/4\) and
\(\delta_j\le2\delta_{j+1}\) by concavity of arctangent,
induction gives \(|e_{j+1}|\le\delta_j\). The new angle
after \(j\) factors is \(\pi/4+j\pi/2+e_j\bmod\pi\).
There is an integer-only way to replay the choices.
For the current signed coordinates \(u,v\) take the
sign of \((-1)^j(6v^2-u^2)\). This works because
\(|e_j|<\pi/4\), and a nonzero integer point cannot
satisfy \(6v^2=u^2\).

### Dyadic correction

Initially append all the \(\beta_j\) with positive sign.
The real coordinate remains odd and the imaginary
coordinate in the \(\xi\) basis is now even. In order
\(j=0,\ldots,\ell-1\), retain or conjugate \(\beta_j\)
to clear bit \(j+1\) in that coordinate. The difference
on a flip is \(2^{j+1}\) times the real coordinate of
the product of the remaining factors including \(z\),
up to sign. This real coordinate is odd. Thus exactly one
choice works at each step, and no later flip changes it.
In particular no branching over the \(2^\ell\) possible
dyadic words is needed for replay.

The total angular disturbance from these factors, with
arbitrary signs, is at most
\(\sqrt6(2^\ell-1)/B<(\sqrt6/96)2^{-r}\).
Adding \(\delta_{r-1}\) gives an error below
\[
        (7/(3\sqrt6)+\sqrt6/96)2^{-r}<2^{-r}.
\]
The direction is near \(\pi/4+r\pi/2\bmod\pi\).
Taking absolute values of both coordinates gives exactly
(1). Neither coordinate vanishes, since \(2^{-r}<\pi/4\).
This last folding accounts for the other quadrant when
\(r\) is odd. The dyadic condition is invariant under
both sign changes.

In the solver's coordinate \(t=Y_1/(\sqrt{aN}+X_1)\)
the map from the positive angle is
\(t=\tan(\theta/2)/\sqrt6\). Its derivative is at most
\(1/\sqrt6\) in the quadrant. The target interval therefore
has length below \(2^{-r}\) and is covered by at most
two consecutive grid bins of that width. One may use
the algebraic enclosure with center
\((\sqrt2-1)/\sqrt6\) and radius \(2^{-r}/\sqrt6\),
testing that enclosure by algebraic comparisons.
Both real-coordinate classes modulo four must be kept.
The low branch here has even \(Y_1\) and odd \(X_1\).
The root at \(Y_1=0\) exists since \(aN=1\bmod8\).
The integral expansion in the mixed test uses an odd
real-coordinate root and still applies with \(s=0\).

## Filtering every extra representation

For a returned positive point \(w=X_1+\xi Y_1\) form
the ideal \(I=(a,w)\) in the maximal order
\(\mathbb Z[\xi]\). Suppose \((a,N)=1\). The ideal
\(I\) is exactly the part of \((w)\) above the rational
primes dividing \(a\), with norm \(a\). Indeed at any
prime ideal dividing \(a\), the exponent of \((w)\)
is at most that of \((w)(\bar w)=(aN)\), which here
equals the exponent of \((a)\). At all other primes
the ideal gcd has exponent zero.

Find a shortest nonzero vector of \(I\) for the norm
\(u^2+6v^2\) by two-dimensional lattice reduction.
An integer basis can be obtained from
\(a,a\xi,w,w\xi\). Every vector in \(I\) has norm a
multiple of \(a\) by ideal containment. A vector
\(\gamma\) of norm \(a\) generates \(I\) and is then
unique up to \(\pm1\), the only units. If the shortest
norm exceeds \(a\), give the point weight zero. Otherwise
divide \(w\) by \(\gamma\), fold to positive coordinates
and replay both sign algorithms at this source. Give
weight one exactly when the folded result is the
original returned point.

The constructed image of every source passes. Conversely
the ideal gcd recovers the product of the chosen factors
up to a unit, or its conjugate if folding used conjugation.
Thus its inverse source is unique after folding. No two
different positive sources can give the same accepted
point. This proves exact integer equality after filtering.
The weights do actual work. Merely counting every point
in the window need not implement the chosen signs.
No factorization of \(a\) is needed by this filter.

For an all-label alternative take \(T=6N\) and replace
the factors by
\[
      (7T+1)+6T\,2^j\xi,\qquad
      (3\cdot2^{r+\ell+5}N+1)+N\,2^j\xi .
\]
Their norms are one modulo \(N\). The first angles now
use \(7+1/T\) in place of 7, increasing the first error
bound to \((7+1/42)/(3\sqrt6)\) since \(N\ge7\).
The total coefficient of \(2^{-r}\) remains below one.
The dyadic flips still have precisely the required
valuations since \(N\) is odd. This version preserves
every original ordinary weight with the same prescribed
sector and a larger multiplier.

## A dyadic identity requiring no replay

There is a simpler exact integer identity if the large
multiplier is accepted. Let \(L=2^\ell,\ \ell\ge1\),
\(a=7^{L-1}\) and \(7\nmid N\). Then
\[
 \#\{X_1,Y_1>0:X_1^2+6Y_1^2=aN,\ 2^{\ell+1}\mid Y_1\}
        =\#\{x,y>0:x^2+6y^2=N\}.                            \tag{2}
\]
The proof also describes the local obstruction for
general multipliers.

Use the local norm-one group with odd real part one
modulo four and even imaginary coordinate, reduced
modulo \(2^{\ell+1}\) from the 2-adics. Its size is
\(L\): for any even coordinate \(b\), the 2-adic
square root of \(1-6b^2\) equal to one modulo four
exists uniquely, and its reduction is fixed by the
indicated residue of \(b\). More precisely if
\(u+v\xi\) belongs to this group with \(v\ne0\), then
\[
                   \nu_2(u-1)=2\nu_2(v)
\]
by the norm equation and \(\nu_2(u+1)=1\).
Its multiplication on a point with odd real coordinate
changes the imaginary coordinate at valuation exactly
\(\nu_2(v)\). This also proves the action is free
modulo the indicated precision. Squaring raises that
valuation by one, since the new coordinate is \(2uv\).
Consequently
\[
         g=\frac{1+\xi}{1-\xi}=\frac{-5+2\xi}{7}
\]
generates the cyclic group, with valuation one in the
imaginary coordinate.

For each positive source \(z\) the full set of norm-\(a\)
multipliers up to sign is
\((1+\xi)^j(1-\xi)^{L-1-j}\), \(0\le j<L\), by the
two distinct prime ideals over seven. Their ratios
to the first are exactly the powers of \(g\).
The products with \(z\) therefore attain every even
imaginary residue once. Exactly one hits residue zero.
Conversely ideal separation as above recovers a source
up to both signs and conjugation. A positive source
and a chosen multiplier ideal give only one positive
folded target. Two different choices at the same
positive source cannot fold together, since conjugation
would have to fix the source ideal and hence send \(z\)
to \(\pm z\), impossible off the axes. There are no
axes at the target either, since \(aN\) is odd and
has odd valuation at seven. This proves (2) with no
factor of two left over. For instance \(N=7\) itself
violates the coprimality premise and \(a=7\) gives
the real axis at 49. The identity is meant for the
coprime inputs.

## A necessary size for multiplicative character weights

Allow any odd multiplier \(a=7\bmod24\) prime to \(N\)
and to three. Suppose every source direction is required
to give the **same nonzero characteristic-two weight**
in the one signed dyadic class \(Y_1=0\bmod 2^{\ell+1}\).
Here the uniformity is a local identity on all dyadic
directions at fixed norm, with no error or exceptional
directions. We allow separate arbitrary weights at
each split prime, multiplied over the prime powers.
This includes local characters. The conjugate orientations
are included when the two prime-ideal allocations are
different. Use a fixed orientation of the source before
folding. A weight on folded output points must respect
that convention or be replayed from their recovered
source. The result is
\[
             \boxed{\displaystyle
   \log_2 a\ \ge\ \sum_{t=1}^{\ell}\log_2(2^{2t-1}+3)
                   \ >\ \ell^2 .}                            \tag{3}
\]

Indeed an inert prime can only have even exponent and
supplies one choice. At a split prime \(p^e\Vert a\)
there are \(e+1\) allocations to the two ideals. Their
successive ratios are generated by
\(\eta_p=\gamma_p/p\), where
\((\gamma_p)=\mathfrak p^2\) and
\(\mathrm N\gamma_p=p^2\). To justify principality,
the imaginary quadratic Minkowski bound
\(2\sqrt{24}/\pi<4\) gives class representatives of
norm one, two or three. The latter two prime ideals
are ramified, so every class squares to the identity.
All the norm-\(a\) ideals therefore have the same class,
since exchanging a split prime for its conjugate
multiplies by a principal ideal. A nonzero formula
requires a principal allocation to start with.
Choose the sign of \(\eta_p\) for real part one modulo
four. Write \(\gamma_p=x_p+\xi y_p\). The imaginary
coordinate is even from \(p^2=1\bmod8\), and is nonzero
since the square of a split prime ideal differs from
\((p)\). Put \(t_p=\nu_2(y_p)\ge1\).

In the above cyclic group write \(\eta_p=g^{d_p}\).
If \(t_p\le\ell\) then \(\nu_2(d_p)=t_p-1\), by the
squaring rule and the fact that an odd power preserves
the valuation. Otherwise \(d_p=0\bmod L\). The reference
product with a source has even imaginary coordinate.
As the source varies through its full dyadic orbit the
required group element runs through all \(L\) values.
This follows from the free action and the \(L\) possible
even residues. Thus the distribution of weighted ratios
must be constant and nonzero on the whole cyclic group.

For the field of weights \(\mathbb F\) use
\(\mathbb F[x]/((x+1)^L)\), the group algebra with
\(g\) represented by \(x\). Let
\(B_p(X)=\sum_{j=0}^e w_{p,j}X^j\) be the local weight
polynomial and \(k_p\le e\) its order of vanishing at
one. A factor identically zero precludes success.
Constant nonzero weight means the product of the
\(B_p(x^{d_p})\), up to a unit scalar and a shift, is
a nonzero multiple of
\[
              1+x+\cdots+x^{L-1}=(x+1)^{L-1}.
\]
For \(d_p=0\bmod L\) a contributing factor must take
a nonzero value at one, hence has \(k_p=0\). All other
factors have order \(k_p 2^{t_p-1}\) before truncation,
by factoring out the odd part of \(d_p\). Therefore
\[
                    \sum_p k_p 2^{t_p-1}=2^\ell-1 .         \tag{4}
\]
This equality is also sufficient for a nonzero constant
distribution if the fixed inert weights are nonzero.
For the unweighted choice \(k_p=2^{\nu_2(e+1)}-1\).

Both \(p-x_p\) and \(p+x_p\) are positive and even,
and their sum is \(2p\). Exactly one has valuation one.
Their product is \(6y_p^2\), so the other has valuation
\(2t_p\). If the former is at least six, then
\(2p\ge6+2^{2t_p}\). If it is two, the other is
\(3y_p^2\ge3\cdot2^{2t_p}\), giving the same bound.
Thus \(p\ge 2^{2t_p-1}+3\).

Charge \(c(t)=\log_2(2^{2t-1}+3)\) for each of the
\(k_p\) copies at \(t=t_p\) in (4), which is allowed
since \(e\ge k_p\). Carrying two equal binary digits
at \(t\) to one at \(t+1\) decreases the charge since
\((u+3)^2>4u+3\) for \(u=2^{2t-1}\).
The final binary digits are one at \(t=1,\ldots,\ell\).
Their cost exceeds \(\sum_{t=1}^\ell(2t-1)=\ell^2\),
proving (3). No statement about a general
weight jointly dependent on the unknown direction is
needed for this local obstruction.

## Exact optimum for a dyadic window with independent binary choices

Here the only target restriction is \(2^{\ell+1}\mid Y_1\).
Allow a reference multiplier and \(\ell\) fixed norm-one
ratios in \(\mathbb Q(\xi)\). Require the products for
**all** subsets of ratios to be integral, of common norm
\(a=7\bmod24\). For every local source direction require
at least one subset to reach the target. As before, the source has odd real and
imaginary coordinates. Permit replay of the choices.
The minimum possible multiplier is
\[
  a_{\min}=(7/5)^{\ell\bmod2}\prod_{t=1}^\ell h_t,
        \qquad h_t=2^{2t-1}+3.                              \tag{5}
\]
The minimum is for the local coverage problem. The
inverse filter on global solutions also needs
\((a_{\min},N)=1\). The choices in (5) can couple
different split primes when \(h_t\) is composite, so
the model differs from that of (3).

To attain (5) use the signed factors
\(3\pm2^{t-1}\xi\), of norm \(3h_t\). If \(\ell\)
is odd, replace the first by \(1\pm\xi\) of norm seven.
Pair up the remaining factors of norm \(3h_t\) and
divide the product of each pair by three. This is
integral since both the real and imaginary coefficients
of each pair are divisible by three. The common norm
is (5), equal to seven modulo 24 because \(h_1=5\)
and \(h_t=11\bmod24\) for \(t\ge2\). Every initial
sign assignment gives an even output imaginary coordinate.
Flipping sign \(t\) changes that coordinate at valuation
exactly \(t\), since all other factors and the source
have odd real coordinate and the denominators are odd.
Thus exactly one assignment hits zero, obtained by
clearing bits in increasing order. When coprime, the
same ideal filter and deterministic replay recover the
exact integer count. Finally,
\(\sum_{t\ge1}3/2^{2t-1}=2\), so
\(\log_2 a_{\min}-\ell^2\le\log_2(7/5)+2/\log_e2<4\).

Conversely let a ratio be
\(\eta_i=(x_i+\xi y_i)/d_i\) with least positive
denominator. Dividing two integral multipliers of
norm \(a\) gives \(d_i\mid a\). In fact \(\prod_i d_i\mid a\).
At a split prime \(p\) the two valuations of \(\eta_i\)
are \(b_i,-b_i\). The full collection of subset sums
has range \(\sum_i|b_i|\) in the first embedding and
must fit between zero and \(\nu_p(a)\) after adding
the reference valuation. The least denominator has
\(\nu_p(d_i)=|b_i|\), by integrality in both embeddings.
At a nonsplit prime a norm-one ratio has valuation
zero. This proves the product divisibility.

Choose each sign for real coordinate one modulo four.
The cyclic action used in (2) shows that the \(2^\ell\)
subset products must represent every group element
exactly once. In particular none of the ratios is
locally trivial. Put \(t_i=\nu_2(y_i)\). Applying
the group-algebra calculation of (4) to the binary
factors \(1+x^{d'_i}\), where \(\eta_i=g^{d'_i}\)
in the local group, gives
\(\sum_i2^{t_i-1}=2^\ell-1\). There are only \(\ell\)
summands and the sum has \(\ell\) set bits, so no
carry occurs. The \(t_i\) are exactly \(1,\ldots,\ell\).
The factorization used in (3) applies to
\(d_i^2-x_i^2=6y_i^2\), giving \(d_i\ge h_{t_i}\).

For odd \(\ell\) it remains to justify the factor \(7/5\).
If the product of denominators is a proper divisor of
\(a\), the extra factor is at least two. Otherwise,
since \(a=1\bmod3\), some \(d_i=1\bmod3\). Write
the two factors \(d_i\pm x_i\) as \(2v,2^{2t_i}u\)
in some order, with \(u,v\) odd and positive. Then
\(uv=3(y_i/2^{t_i})^2\). If \(u=1\) then \(3\mid v\)
and \(d_i=2\bmod3\), a contradiction. Hence \(u\ge3\)
and \(d_i\ge3\cdot2^{2t_i-1}+1\ge(7/5)h_{t_i}\).
This proves optimality in the stated model.

## Precision and remaining cost

For the explicit mixed selector,
\[
   \log_2 a\ \ge\ \sum_{j<r}(7+2j)
                +2\ell(r+\ell+5)
       \ \ge\ (r+\ell)^2+6(r+\ell).
\]
The angular and binary constraints save \(r+\ell\)
bits of enumeration at most in the known block bound.
The required threshold in that bound already increases
by at least \((\log_2 a)/4\) before integer rounding,
since the radius increases by \(\sqrt a\) and
\((d+1)/(2d+1)>1/2\). The dyadic identity (2)
has \(\log_2 a=(2^\ell-1)\log_2 7\).
Even an optimal use of (3) in that class of formulas
has a quadratic bit cost for a linear saving. In
particular the locator gives no reduction to one
certified block under the existing precision guarantee.
A global method would need to exploit the special
factors inside the block solver, or extract information
about the original direction before the large scaling.

This derivation used no arithmetic jobs. A small
independent control can enumerate the complete norm
at \(aN\), verify exactly one accepted target per source,
then omit the sign replay, restrict to one sign of the
imaginary coordinate before folding, and drop the
coprimality condition in (2). The size obstruction is
to the stated precision and local-weight models. There
is no new acquisition timing or change to the proof cost.

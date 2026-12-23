# Sampling the center average on the norm-one group

## Scope · 2026-12-19

Use the [unsigned linear bin](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md)
at fixed height in one compatible chart. Can we
keep the full high window and replace all the
centers by a much smaller list? Allow the fifteen
nonzero terminal offsets to have been removed by
the [prime-square guards](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.md).
Require the rule to work pointwise on the local
residues. Thus the weight of a physical input can
be arbitrary once its two local outputs are fixed.

There is an exact factor **128** reduction in the
number of centers. It is optimal for signed weights
reproducing the integer average on the retained
residues. For the weaker task of reproducing only
its parity, the same number is optimal among
dyadic rectangles in the additive coordinates
below. Even a separable choice of one arbitrary
representative per low coordinate fails for parity.
These bounds concern explicit sampling. The local
pointwise condition need not hold for a method
using extra information about which residues occur
in a given real shell.

Put
\[
 j=2m+4,\quad P=2^j,\quad Q=P/4,\quad N=Q/4=2^{2m},
 \quad L=2^m,\quad A=N/2,\quad B=N/4
\]
and take \(m\ge4\). Here \(A,B\) are periods, not
the matrices of the two quadratic forms. A center
has the prescribed outputs \(x_*,y\bmod4Q\).
The input has the same height and address offset
\(v=(x-x_*)/4\bmod Q\). Offsets with \(4\nmid v\)
have empty bins. For \(v=4w\) we need the true
class \(w=0\bmod N\) and every nonterminal class
\(w\ne0\bmod N/4\). The three other residues
divisible by \(N/4\) in this reduced description
are immaterial. The odd dilation of the high
window permutes the offsets and preserves this
distinction.

## One function of the difference of two group parameters

Let \(\pi=\sqrt2,\ \eta=1+\pi,\ \xi=x_*+\pi y\),
\(\Delta=x_*^2-2y^2\) and \(\delta=\sqrt{-3}\).
Write \(R=\mathbb Z_2[\pi]\), and use
\(\operatorname{re}(a+b\pi)=a\). In the two
coordinates of the [relative square identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
take a fixed reference center
\[
 \gamma_0=U_0+\delta V_0,\qquad
 U_0^2+3V_0^2=2\eta\xi .
\]
Here there is no division by \(\pi\). The two
coordinate changes from the signed integer chart
to \(U_0,V_0\) are unimodular.

Use the norm-one multiplier
\[
 \sigma(z)=\exp(4\delta z)=b(z)+4\delta t(z),\qquad z\in R .
\]
The exponential is the convergent binary series.
It is multiplicative under addition, by the
binomial identity, and has relative norm one.
The two series satisfy
\[
 b(z)=\sum_{i\ge0}\frac{(-48)^i z^{2i}}{(2i)!}
     =1-24z^2+32R_1(z),\qquad
 t(z)=\sum_{i\ge0}\frac{(-48)^i z^{2i+1}}{(2i+1)!}
     =z+8R_2(z)
\]
with integral restricted power series \(R_i\).
For the first series the degree-four coefficient
is 96. For subsequent terms the bound
\(v_2(k!)\le k-1\) suffices. In the second series
the cubic coefficient is \(-8\).

All centers in the chart are parametrized once by
\(\sigma(z)\gamma_0\) for \(z\bmod Q R\).
Indeed the chart is preserved modulo four.
For distinct parameters let \(h\) be the minimum
valuation of their coordinate differences.
The difference of \(t\)'s has valuation \(h\),
while that of \(b\)'s is divisible by \(2^{h+3}\).
The second coordinate of the product is
\(b(z)V_0+4t(z)U_0\), with \(U_0\) a unit, so
the images differ at valuation \(h+2\).
This proves injectivity modulo \(4Q\), and the
two-output fiber has exactly \(Q^2\) members by
the two-row odd minor. For inputs at \(v=4w\)
take the reference \(s(w)\gamma_0\), with
\[
 s(w)=\sqrt{1+16w/\xi}=1+8w/\xi+32R_3(w).
\]
The square root here is the one congruent to one
modulo four in \(R\). Substitution in the square
equation, or the convergent binomial series, gives
the expansion with integral restricted \(R_3\).
This multiplier preserves the chart and changes
the address by \(16w\), so the same enumeration
works. All this concerns residue classes. A
reference center can first be lifted to exact
dyadic outputs by the odd minor.

For center parameter \(z_*\) and input parameter
\(z_{\rm in}\) put \(z=z_{\rm in}-z_*=a+b\pi\).
The simultaneous norm-one action preserves both
quadratic forms and the bin by polarization.
After removing \(z_*\), write the input as
\(U=U_0+4r,\ V=V_0+4s_1\).
The two linearized outputs together are
\[
   \frac{U_0r+3V_0s_1}{\eta}
                  =\xi\frac{s(w)b(z)-1}{2}.
\]
The linear bin pairs these outputs with
\((x_*,-2y)\). This pairing is \(\Delta\) times
the real coefficient of \((s(w)b(z)-1)/2\).
Since \(\Delta\) is odd, the bin is precisely
\[
        \frac{\operatorname{re}(s(w)b(z))-1}{8}
                       =0\bmod N .                         \tag{1}
\]
There is a unique solution \(w=F(a,b)\bmod N\).
In fact the left side is
\[
        (x_*/\Delta)w-3(a^2+2b^2)+4R_4(w,a,b).
\]
Every monomial involving \(b\) in \(R_4\)
has even coefficient. A real coefficient extracted
from a product containing \(b\pi\) requires another
factor of \(\pi\). The same holds in the displayed
remainder after using the expansions above.
Moving the remainder to the right gives a
contraction with factor at most \(1/4\) in the
coefficient norm of integral restricted series.
Starting at the quadratic part preserves the
even coefficients on every term containing \(b\).
In particular
\[
 \boxed{ F(a,b)=c(a^2+2b^2)+4R_5(a,b),\qquad
                  c=3\Delta/x_*\text{ odd}, }              \tag{2}
\]
where every \(b\)-dependent coefficient of
\(R_5\) is even. Its terms have degree at least
four, since the other terms before solving
are divisible by \(w^2\), by \(w z^2\), or
have degree at least four in the coordinates
of \(z\). With \(s=\min(v_2(a),v_2(b))\)
the remainder \(4R_5\) has valuation at least
\(2+4s\), whereas \(a^2+2b^2\) has valuation
\(2s\) or \(2s+1\) for nonzero \(z\).
These are additive coordinates
on the two fibers, including the nonlinear part
of the bin. Replacing \(F\) by just its quadratic
part is unnecessary.

## An exact list and an optimality test

Equation (2) makes \(F\bmod N\) periodic under
\(a\mapsto a+A,\ b\mapsto b+B\) separately.
Thus work on
\[
                   G=\mathbb Z/A\times\mathbb Z/B.
\]
Every point of \(G\) stands for 128 original
centers. It suffices to take one representative
each and divide the bin sum by
\[
             D_0=4Q/128=N/8=|G|/L^2 .
\]
With \(f_w=1_{F=w\bmod N}\), the response to any
input is a translate of \(f_w\). In particular
\(f_0=1_{L\mid a,\ L\mid b}\) by the true-bin
identity and the valuation of the parameter
difference in the chart. The full sum divided
by \(D_0\) has exactly the integer multiplicities
in the [linear-bin count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md).

To prove optimality, put \(p=2m\) and
\(\psi(a,b)=\exp(2\pi i F(a,b)/N)\), with the
ordinary complex exponential. Its translates are
pairwise orthogonal. For a nonzero shift \(h\in G\)
let \(d=\min(v_2(h_1),1+v_2(h_2))\le p-2\),
using infinite valuation at zero. Choose a coordinate
attaining the minimum and let \(k\) be the shift
\(2^{p-d-2}\) in that coordinate. For the forward
difference operator \(\nabla\), (2) gives
\[
           \nabla_k\nabla_h F = N/2\bmod N
                  \quad\text{at every point}.              \tag{3}
\]
The quadratic part gives this exactly. In the
remaining mixed difference each term has a
factor from each increment. A term using \(h_2\)
has the extra factor two from its coefficient,
so the remainder vanishes modulo \(N\).
Translation by \(k\) now negates the sum of
\(\psi(z+h)\overline{\psi(z)}\) over \(G\).
Thus every Fourier coefficient of \(\psi\) is
nonzero, by transforming the autocorrelation.

Suppose signed weights, including rational ones,
give the exact normalized average on all retained
offsets and all local inputs. Combine weights at
the same point of \(G\). For any nontrivial
character \(\chi\), their Fourier coefficient
must vanish if even one retained \(f_w\) has
nonzero coefficient there, since the response
at that \(w\) must be independent of the translate.
The following covers every character.

* If \(\chi\) is trivial on the subgroup
  \(H=\{L\mid a,\ L\mid b\}\), then \(f_0=1_H\)
  has nonzero coefficient.
* Otherwise all the discarded terminal fibers
  have zero coefficient at \(\chi\). Indeed they
  are unions of \(H\)-cosets. To see this directly,
  if \(F(z)=0\bmod N/4\), the valuation
  in (2) forces \(z\) divisible by \(2^{m-1}\)
  in both coordinates. On such points the
  quadratic part in (2) is unchanged modulo \(N\)
  by shifts in \(H\). The higher terms have
  degree at least four, by the even series for
  \(b(z)\) and the implicit equation. Their
  change also vanishes. Since \(\psi\) is the
  linear combination of all fibers with coefficients
  \(\exp(2\pi i w/N)\), some retained fiber must
  have nonzero coefficient at \(\chi\).

Hence the combined weights must be constant
on \(G\). The exact list size \(Q^2/128\) per
chart is necessary even after removing the
nonzero terminal offsets. A separate simple
restriction holds for subgroup sampling in the
original center group. Every low label must be
represented to return one on each true point.
A subgroup projecting onto all labels modulo
\(L\) already projects onto both coordinates
modulo two. Its two lifts of a binary basis have
odd determinant, so the subgroup is the whole
group. Translating the subgroup gives the same
restriction.

## Parity after integer normalization

Here the weights may return different even
answers on distinct nonterminal translates.
Require integer weights and a common positive
integer divisor \(D_1\). The response at every
translate must be \(D_1\bmod 2D_1\) for \(w=0\)
and zero modulo \(2D_1\) for each nonterminal
\(w\). No condition is imposed on the discarded
terminal class. We give two obstructions which
do not require equality of the integer responses.

### Arbitrary separate choices of low representatives

First suppose the weights are a product of a
weight in the first coordinate and a weight in
the second, with \(D_1\) odd. This includes any
Cartesian selection of one representative of
each low coordinate. Reduction modulo two and
the true-fiber test force the sum of each set
of coordinate weights in every class modulo
\(L\) to be odd.

Write the first generating polynomial as \(I(X)\)
modulo \(X^A-1\), and the second as \(J(Y)\)
modulo \(Y^B-1\). Over the binary field reduction
of \(I\) modulo \(X^L-1\) gives
\(1+X+\cdots+X^{L-1}=(1+X)^{L-1}\).
Thus \(I\) is \((1+X)^{L-1}\) times a unit
in the ring modulo \((1+X)^A\), and similarly
for \(J\). If the convolution with \(f_w\)
vanishes, it must still vanish after replacing
these weights by \(1+X^L,1+Y^L\), and hence
by the two differences for **any** positive
multiples of \(L\) in the two axes.

Take \(a,b\) odd, \(w=F(a,b)\), an odd
nonterminal value. Shift the first coordinate
by \(A/2\) and the second by \(B/4\). Both are
multiples of \(L\) for \(m\ge4\). By (2) the
first change of \(F\) is \(N/2\bmod N\)
and the second is an odd multiple of \(N/4\).
The first assertion holds on both horizontal
edges. Thus exactly one of these four points
has value \(w\). The mixed difference of
\(f_w\) is odd, a contradiction.

### Every dyadic rectangle short of the full quotient

Take consecutive cyclic intervals of lengths
\(A'\le A,\ B'\le B\), each a power of two,
and weight their product uniformly by one.
The true test requires both lengths at least
\(L\). Every low label then gets \(D=A'B'/L^2\)
centers. Any valid normalization is forced to
be \(D\), since \(D\) is a power of two and
\(D/D_1\) must be odd.

If both lengths are short and \(D=1\), the
preceding product argument applies. If both are
short and \(D>1\), difference the response by
one step on both axes. Telescoping the intervals
then gives the mixed difference of \(f_w\) with
steps \(A',B'\). This must vanish modulo \(2D\)
also for all multiples of those steps. At odd
\(a,b\) use steps \(A/2,B/2\), each toggling
the high bit of \(F\). For \(w=F(a,b)\) the
four entries are \(1,0,0,1\), giving a mixed
difference of two, impossible modulo \(2D\).

For the two remaining cases we use a property
of (2) along a full axis. At fixed \(b\) there
is a unique stationary \(a_0\in\mathbb Z_2\)
of \(F\) as a function of \(a\), and
\[
     F(a,b)-F(a_0,b)=(a-a_0)^2(c+4R_6(a)).
\]
At fixed \(a\) the corresponding identity is
\[
     F(a,b)-F(a,b_0)=2(b-b_0)^2(c+4R_7(b)).
\]
Here \(a_0,b_0\) are even. Indeed the partial
derivatives divided respectively by two and
four have the form \(ct+2R(t)\) for integral
restricted series \(R\). Solving for \(t\)
is a contraction. Taylor expansion at that
point gives the stated factorizations with
integral restricted remainders.

* If \(A'=A,\ B'<B\), hold \(b\) odd and put
  \(w=F(a_0,b)\), of valuation one. Summing over
  \(a\) gives \(A/L\) hits. At \(b+B/2\) every
  output is shifted by \(N/2\). Reaching that
  difference along the full \(a\) axis is
  impossible by its even valuation. The two
  counts differ by \(A/L\), whereas \(2D\)
  is a multiple of \(2A/L\).
* If \(B'=B,\ A'\le A/4\), hold \(a\) odd
  and use \(w=F(a,b_0)\), which is odd. At
  \(a+A/4\) the output changes by an odd
  multiple of \(N/4\), of even valuation. The
  stationary difference on the \(b\) axis has
  odd valuation, so the count changes from
  \(B/L\) to zero, impossible modulo \(2D\).
* If \(B'=B,\ A'=A/2\), hold \(a\) odd and
  use \(w=F(a,b_0+2^{m-2})\). Exactly the
  \(b\)'s with \(v_2(b-b_0)=m-2\) attain it.
  Indeed the stationary difference has valuation
  \(2m-3\), and its odd part is fixed modulo
  eight on this set. The odd square is one
  modulo eight and \(R_7(b)\) has the same
  parity throughout. At \(a+A/2\) the top
  bit flips and none remains. The count changes
  by \(2^{m-1}\), less than \(2D=2^{2m-3}\).

In each one-axis argument, differencing the
moving interval by one requires the indicated
full-axis count to have period equal to the
shorter length modulo \(2D\). Each comparison
uses a multiple of that period, giving the
contradiction. This proves optimality of the full
quotient among these rectangles for parity.

## Cost and remaining scope

At \(m=55745320\) the quotient still has
\(2^{4m-3}=2^{222981277}\) centers per chart.
Two compatible charts and a rate of \(10^{15}\)
visits per second would require more than
\(2^{222981228}\) seconds for a single request.
The reduced normalization uses \(D_0=2^{2m-3}\),
so direct parity after integer division needs
the carry through bit \(2m-3\), or \(2m-2\)
bits of the sum. The [386-start schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows about 38,646–43,595 seconds per scalar
including generation and recovery costs.
The reduction removes identical bin functions
and gives no measured end-to-end speedup.

The always necessary cost of one center per
low label already exceeds \(2^{111490640}\)
centers over the two charts for any explicit
pointwise scheme without cross-chart mixing.
The argument for exact quadrature allows
arbitrary weights. For parity alone, nonseparable
sets and nonrectangular higher-multiplicity
rules remain open, as do evaluations that use
the physical weights without visiting centers.
This is a paper calculation. No timing or
arithmetic run was used.

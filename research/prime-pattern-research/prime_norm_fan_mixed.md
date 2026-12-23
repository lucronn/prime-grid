# A mixed projection batch on the original wheel

The [dyadic projection batch](prime_norm_fan_batch.md) shares
one label residue modulo \(4S^2\). Write \(F=2S\), so the
batch modulus is \(F^2\). Replacing the odd part of \(F\) by
the whole odd wheel gives a dense batch in **one slot**.
An affine lift of the coarse conic lets us count whole rows
in this batch, with no separate list of signs of projected
roots at the odd primes.

## Which labels can be grouped?

Use the [original population](prime_norm_budget.md) at a fixed
legal slope \(\sigma=m\Delta_0-t\). Write
\[
 \begin{gathered}
 X=2^{332192840},\quad K=2^{166096820},\quad l=2^{21}-1,\\
 Z(i,a)=A_0+i\sigma+ma,\quad 0\le i<l,\quad 0\le a<K,\\
 m=2^wW,\quad w=111070072,\quad
 2^{55025891}\le W<2^{55025892}.
 \end{gathered}
\]
The odd \(W\) is squarefree. For consecutive labels of a
fixed residue progression to belong to the same slot it is
necessary that \(m\mid F^2\). Equivalently,
\(2^{w/2}W\mid F\). Take
\[
 F=2^hW,\qquad w/2\le h\le55705057,\qquad
 R=F^2/m=2^{2h-w}W .
\]
Fix any passing anchor and use its least residue \(a_*\)
modulo \(R\). The whole batch in that slot is
\[
 Z_j=Z_0+F^2j,\quad Z_0=Z(i,a_*),\quad
 0\le j<n,\qquad n=1+\left\lfloor\frac{K-1-a_*}{R}\right\rfloor .
                                                               \tag{1}
\]
Every one of these labels is an original passing label.
In the [two-band law](prime_scalar_bands.md) the two tests
at a guard prime \(p\) depend only on \(a\bmod p\), and
\(p\mid R\). Thus one guard check suffices for the batch.
The smallest \(F\) gives the largest such full progression,
with anchor step \(W\).

There is a restriction on sharing work between slots. At
each guard \(p>l\) the slope is a unit, as its residue is
the assigned nonzero \(b_i\) in the two-band construction.
If \(p\mid F\), equality of two labels modulo \(F^2\)
forces equality of their slots modulo \(p\), hence equality
of the slot indices. Even one included guard has this
effect. Conversely, suppose a batch is to meet two distinct
slots. Then its step must omit every guard. For any step
\(P\) prime to their product \(P_g\), a fixed slot fixes one
index class modulo \(P_g\) in a progression of step \(P\).
In any \(T\) consecutive positions there can be at most
\(l(1+T/P_g)\) original labels, before anchor and guard
restrictions. The [guard product](prime_shared_inverse.md)
has 52,002,530 bits. This proves a density obstruction for
any single residue progression shared across slots at that
slope.

## Lift before choosing a direction

Use \(Q(x,y)=4x^2+3y^2\) and the positive shell
\[
                     Z_0\le Q<Z_0+nF^2 .
\]
Its upper end is below \(X\), since the last original label
is below \(511X/512\) and \(F^2<X/512\). Enumerate
\((x_0,y_0)\bmod F\) with \(Q(x_0,y_0)=Z_0\bmod 2F\).
There are exactly
\[
   2F\mathcal G,\qquad
   \mathcal G=\prod_{\substack{p\mid W\\p\ge5}}
                       (1-\chi_{-3}(p)/p),\quad
   1<\mathcal G<1.25                                      \tag{2}
\]
by the [coarse conic count](prime_norm_wheel_sampler.md)
and the [wheel mean](prime_norm_wheel.md).
Even enumerating the \(W^2\) raw odd pairs costs fewer than
\(F\) trials. For each surviving odd pair the independent
dyadic ratio \(x_0/y_0\bmod 2^h\) runs through all odd
values, each with two projected roots. A root lift and CRT
recover each pair. This order charges the entire composite
odd part before any lattice reduction.

Substitute \(x=x_0+Fu,\ y=y_0+Fv'\) in \(Q=Z_0\bmod F^2\).
After division by \(2F\), reduction modulo four fixes one
\(v_0\in[0,4)\), since \(3y_0\) is odd. Put
\(y_1=y_0+Fv_0,\ v'=v_0+4v\). The exact lift is
\[
 x_0u+3y_1v=\frac{Z_0-Q(x_0,y_1)}{8F}\pmod D,\qquad
                       D=F/8 .                            \tag{3}
\]
All quadratic terms disappear at this modulus. The two
coefficients are jointly primitive modulo \(D\) because
\(Z_0\) is a unit at the odd wheel primes and \(x_0\) is
a unit at three. A single coefficient may vanish at some
odd primes. For \(c=\gcd(3y_1,D)\) solve first for
\(u\bmod c\), then for \(v\bmod D/c\). The homogeneous
lattice has determinant \(D\), with basis
\((0,D/c),(c,-x_0(3y_1/c)^{-1}\bmod D/c)\).

Choose a shortest nonzero vector \(H=(a,b)\) in sup norm
in this lattice, breaking ties deterministically. Its norm
\(\lambda\) is at most \(\sqrt D\) by the square pigeonhole
argument. It is primitive in the lattice, including any
common coordinate content. One planar Gauss reduction
suffices. For a reduced basis \(b_1,b_2\) in order of
Euclidean length, any sup minimizer has Euclidean length
at most \(\sqrt2\|b_1\|_2\). Its two basis coordinates
are bounded by \(2\sqrt{2/3}<2\) in magnitude by taking
determinants and using the sine bound \(\sqrt3/2\).
It suffices to test \(b_1,b_2,b_1+b_2,b_1-b_2\) up to sign.

The physical line step is \(F(a,4b)\). The projection
\(p=4bx-ay\) changes by \(4FD=F^2/2\) between successive
parallel rows, using a complement of determinant \(D\).
The positive ellipse lies within
\(0<x<\sqrt X/2,\ 0<y<\sqrt{X/3}\). Thus the number of
row indices examined per coarse pair is at most
\[
 1+\frac{(2+1/\sqrt3)\lambda\sqrt X}{F^2/2}
                  <1+2\sqrt X/F^{3/2}.                     \tag{4}
\]
Each row gives at most two integer clips by the
[sublevel discriminants](prime_norm_section_shell.md).
Use upper levels \(Z_0+nF^2-1\) and \(Z_0-1\) and the
positive coordinate bounds. Every integer step on a clip
already satisfies (3). Sum clip lengths for an anonymous
total, or emit \(j=(Q-Z_0)/F^2\) and toggle its bit for
each point. The coarse residue, affine row and step are
unique, so these are exact global counts and parities.
An interval of \(j\)'s uses the corresponding two levels.

## Uniform cost of emitting the points

The total row budget from (2) and (4) is below
\[
                      2.5F+5\sqrt{X/F}.                   \tag{5}
\]
For the packed bitmap one can also bound the number \(C\)
of point emissions for **each** cohort (1), including its
particular starting residue. With
\(\mu=\pi\mathcal G/(2\sqrt3)\), we have
\[
                 |C-\mu n|<5F+520\sqrt{X/F}.               \tag{6}
\]

To prove this, put \(T=2^{h-3}\), so \(D=TW\). Condition
on any odd conic pair and average over the full dyadic
draw in (2). For \(1\le t\le\sqrt D<T\),
\[
       \Pr(\lambda\le t)\le 16t^2/D+4ht/T .                \tag{7}
\]
Indeed a nonzero vector in this square must have both
coordinates nonzero with the same dyadic valuation \(j\),
since the two linear coefficients are odd. Divide out
\(2^j\). At the odd part the first reduced coordinate is
a nonzero multiple of \(c=\gcd(3y_1,W)\). For each such
coordinate the second is fixed modulo \(W/c\). This gives
at most \(4t^2/(4^jW)+2t/2^j\) reduced vectors.
Each pair of odd reduced coordinates fixes a single odd
ratio modulo \(T/2^j\), of probability \(2^{j+1}/T\).
The forced translation of \(y_0\) is invisible modulo \(T\)
and \(W\). Summing gives (7) without a distributional
assumption on the odd derivatives. Integration yields
\[
 \mathbb E(1/\lambda)
 \le D^{-1/2}+\int_1^{\sqrt D}\Pr(\lambda\le t)t^{-2}\,dt
 \le17/\sqrt D+4h\log(\sqrt D)/T<18/\sqrt D .
\]
The last inequality uses \(T/W>2^{509141}\) throughout
the given range of \(h\).

For each lattice let \(f(p)\) be the total real length
of the shell clips in units of the row step. The chord
length in either filled positive ellipse is concave on
its support by convexity, and at most
\(\sqrt X/(F\lambda)\) by the coordinate bounds.
Extended by zero its total variation is at most twice
this height. The shell difference therefore has variation
at most \(4\sqrt X/(F\lambda)\). A grid sum of \(f\)
differs from its integral divided by the grid spacing by
at most this variation, by comparing each cell with its
sampled value. The Jacobian from projection and row
parameter to physical coordinates has magnitude \(F\).
The main count per class is consequently
\[
   \frac{2}{F^3}\cdot\frac{\pi nF^2}{8\sqrt3}
                  =\frac{\pi n}{4\sqrt3 F}.
\]
Rounding the two clips per row costs at most twice (4).
Averaging the variation bound and adding this rounding
gives less than \(2+208\sqrt X/F^{3/2}\) error per class
on average. Summing over **all** classes gives (6).

## Scale and the original read law

At the smallest choice \(h=55535036\) the anchor step is
\(W\), and \(2^{111070928}\le n\le2^{111070929}\).
The anonymous count takes fewer than \(2^{110815959}\)
row visits. Equation (6) gives
\[
                         |C/n-\mu|<2^{-254962}.
\]
At \(h=55705017\), \(2^{110730966}\le n\le2^{110730967}\);
(5) is below \(6n\) and (6) gives \(C<523n\).
In both cases the explicit packed algorithm takes
\(O(n\,\mathrm{polylog}\,X)\) bit work in a model with
indexed bitmap updates. It needs \(n\) output bits, while
the anonymous count can stream in polynomial space in
\(\log X\). At \(h=55705057\) each class has at most one
row by (4), but there are more than \(2^{62}\) coarse
classes per original label. Choosing the cube-root radius
without charging the short physical slot loses this factor.

Even at minimum \(h\), (2) visits more than
\(2^{110560928}\) coarse classes for one requested batch.
At a fixed slope two independent accepted anchors share
the batch of a given slot with probability at most
\(\lceil K/W\rceil/(.803K)<2^{-55025890}\), since the
[accepted fraction](prime_scalar_bands.md) exceeds .803.
Different slots cannot share it. The construction achieves
high density when the entire aligned progression is wanted.
It gives no corresponding amortization for the independent
reads of the original discovery schedule.

# A single Cartier coordinate for the closed signed trace

## Protocol · 2026-12-19

Compare the [projective trace](quadratic_line_radius_strip_singular_grid_cmcycle.md)
at odd length \(2k+1\) with the [Cartier transfer](quadratic_line_radius_strip_singular_grid_cmdyadic.md).
Try the other central sign without excluding it modulo eight.
Predict the two square-root words are
\([t^{4^k}]D F(X,z)\) and \([t^{4^k}]D F(Y,z)\), where
\(X=\Delta(t),\ Y=\Delta(t^5),\ D=X+Y\).
Test whether the involution interchanging \(X,Y\)
gives a single polynomial transfer in \(D\) for the
whole trace. Look for a formula for its needed coefficients
and price access to a *single* signed slot.

Use \(H=(F(X,z^2)+(1+z)F(Y,z^2))/z\) and
\(R=H(D,z)/H(D^2,z)\). Examine the initial coefficients
through \(z^{15}\), then check the degree bound on new
coefficients. Compare the proposed transfer with direct
products on the projective graph at every address for
small widths, keeping the short-length correction. Check
the second sign independently using ordinary positive
norms or integer divisor counts. Require errors on
confusing the two signs or dropping the adjustment.
Reject any proposed identity on the first disagreement.
Use only tiny local replays without production powers,
accelerators, training or ranking.

### Follow-up on the unadjusted unit trace

The first coefficients of \(R\) have degrees
\(0,1,3,4,12,13,15,16,48,\ldots\). At \(z\) precision
16 test whether the sum of the traces of the odd-section
operators with multipliers \(R(D,z)\) and \(C(X,z^2)\)
is exactly the unadjusted projective power trace through
length nine, including the small lengths where replacing
the unit by the squared trace changes the result.
A split rational 5-isogeny graph would contribute one
edge per ordinary vertex at odd lengths, suggesting the
subtraction of the base trace. Test the even powers as a
consistency check by squaring.

### Follow-up on one signed output

For fixed \(z\) cost \(i\), predict that every exponent
of \(D\) in \(R_i\) has at most \(i\) binary ones. Equality
at positive cost should require \(i=1,2\) and give exactly
the exponents one and three. In \([D^m]H\) this predicts
valuation at least the number of ones of \(m\), with
equality precisely when no run of ones has length two
modulo three. Check all \(0\le m<1024\) from directly
composed series, independently of the recurrence, and
compare to exhaustive mask counts up to length 12.
Price the number of input coordinates of a backward
functional on arbitrary intermediate group coefficients.
For the final replay use depths 1 through 3 then 4,
with all addresses through height eight. Test both
unadjusted Cartier traces through lengths nine for
depths 1–3 and three at depth 4.

## Both central signs are ordinary theta coefficients

Use \(n=2k+1,\ q=2^n,\ Q=4^k,\ Z=1+z\), and
\([a]=Z^{\log_5(\pm a)}\) on odd units, choosing the
sign one modulo four. Thus \([5]=Z\) and \([a^2]=[a]^2\).
Work in the inverse limit of the binary group rings,
using \(z^{2^{h+1}}=0\) at signed address depth \(h\).
Let \(F(X,z)\) be the [ordinary theta word](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
and \(C(X,z)=F(X,z)/F(X^2,z)\). Put
\[
        F_X=F(X,z^2),\quad F_Y=F(Y,z^2),\quad
        X=\Delta(t),\quad Y=\Delta(t^5),\quad D=X+Y .
\]
The two letters of the [closed trace](quadratic_line_radius_strip_singular_grid_cmcycle.md)
give the exact adjusted word
\[
 \mathcal W_n=\sum_{|P|=n}[\operatorname{tr}P+q]
             =[t^Q]\,D(F_X+Z F_Y).                            \tag{1}
\]
Here adjustment means applying \(f_n(y)=y+2q+q^2/y\)
to each unit eigenvalue before summing the group elements.
It is invisible modulo \(2^{h+3}\) when \(n\ge h+2\).
The answer at \(w=1\bmod4\) is the coordinate \([w^2]\).

The minus contribution is the [five-selected formula](quadratic_line_radius_strip_singular_grid_cmappell.md).
For the plus contribution start the same tree at
\((u,v,x)=(1,3,5)\). In this paragraph \(u,v\) are tree
coordinates. Then \(5\mid x,\ 5\mid 2u+v\), conditions
preserved by both the forward matrices and the inverse
in the [tree proof](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Writing \(x=5y,\ 2u+v=5c,\ b=2u-v\) gives
\[
                 b^2+5c^2+10y^2=4^{k+2}.
\]
Choose signs \(b=-1,\ c=y=1\bmod4\).
The inverse normalization proof uses only divisibility
of the norm by eight and by sixteen at a positive height,
so still applies with the overall factor five. At height
zero the absolute coordinates \(b,c,y\) are all one.
Thus these are all the representations. The reversal
calculation reads the output as \(5y^2\), including the
final sign flip when the half word is nonempty.

For \(N=4q-5y^2=3\bmod8\) the positive representation
count \(b^2+5c^2=2N\) has parity \(\tau(N)/2\): the
same ideal pairing applies since \(N=3\bmod4\) and
\((N/5)=-1\). In the series \((\Delta(v)+\Delta(v^5))^3\)
the terms at three modulo eight are
\(\Delta(v)(\Delta(v)+\Delta(v^5))^2\).
Writing \(t=v^8\) gives
\(v^3 L(t)(L(t)^2+tL(t^5)^2)\).
Since \(N=8(Q-1-5(y^2-1)/8)+3\), inserting the
shifted square mask gives the factor
\[
        t L(t)L(t^5)(L(t)^2+tL(t^5)^2)=D.
\]
Indeed its fourth power is \(D^4\) by \(XY=D^6\) and
\(X=tL(t)^8,\ Y=t^5L(t^5)^8\). This proves (1).

## Descent to a single polynomial transfer

Take the modular parameter \(u\) with
\[
 X=u^5(1+u),\qquad Y=u(1+u)^5,\qquad D=u(1+u),\qquad u(0)=1 .
\]
Here \(D=t+O(t^5)\) is a local coordinate. Use the notation
\(A^{(2)}\) for squaring the coefficients in the function
field while holding \(z\) fixed. Set
\[
 H(D,z)=\frac{F_X+Z F_Y}{z},\qquad R=\frac{H}{H^{(2)}},
 \qquad \mathcal B(P)=\Lambda_1(RP),
 \quad \Lambda_1\Big(\sum a_iD^i\Big)=\sum a_{2i+1}D^i.
\]
Both \(H(D,0)\) and \(H(0,z)\) are one. In particular
\(H^{(2)}=H(D^2,z)\). The whole adjusted trace is
\[
 \boxed{\mathcal W_{2k+1}=z\,[D^{4^k-1}]H
                    =z\,(\mathcal B^{2k}1)(0).}               \tag{2}
\]
For the first equality use the logarithmic differential
\(dD/D=dt/t\). In the residue for \([D^{4^k}]D H\),
the factor \(D^{-4^k}\) differs from \(t^{-4^k}\)
by a regular series, which cannot contribute since
\(DH\) vanishes at the origin. The second equality
uses the telescoping product of \(R(D^{2^j},z)\)
for \(0\le j<2k\).

The important finiteness property is
\[
               R_i=[z^i]R\ \in\mathbb F_2[D],\qquad
                           \deg_D R_i\le(i+1)^2 .              \tag{3}
\]
Here are details of the descent. The [5-isogeny relation](quadratic_line_radius_strip_singular_grid_cmfixed.md)
is \((X+Y)^6=XY\). Its six branches are the six cyclic
subgroups, seen at the Tate cusp as \(t^5\) and the five
fifth roots of \(t\). The parameter \(u\) above has
degree six over \(X\), with dual isogeny \(u\mapsto1+u\)
since \(Y/X=((1+u)/u)^4\). Away from \(u=0,1,\infty\)
the six branches over nonzero finite \(X\) are distinct:
the derivative of the equation in \(Y\) is \(X\).

Choose the generator of the étale two-power group of
the source and its image under this 5-isogeny for the
target, up to sign. This is exactly the simultaneous
choice in \(F_X,F_Y\), since at the cusp the map
on Tate parameters sends \(t^{1/2^j}\) to
\((t^5)^{1/2^j}\). Multiplying a generator by \(a\)
multiplies the corresponding word by \([a]^{-2}\)
by the [branch labels](quadratic_line_radius_strip_singular_grid_cmdyadic.md).
The ratio \(L_*=F_X/F_Y\) therefore has coefficients
in \(\mathbb F_2(u)\). The only ambiguity in identifying
an ordinary target curve is sign, already removed.
For the dual isogeny use the old target generator and
five times the old source generator. This gives
\[
                  L_*(1+u)=Z^2/L_*(u).
\]
Both words are integral at every finite \(u\) and have
augmentation one. Hence the ratio and its inverse have
polynomial coefficients. For the coefficient of \(z^{2j}\)
each word has \(u\)-pole order at most \(4j^2\) by
the pole estimate for \(F_j\) over \(X\), multiplied
by six. Inversion and multiplication preserve this bound.

Write \(P=(1+Z/L_*)/z\), so \(H=F_X P\) and \(P(u,0)=1\).
Then \(P(1+u)=(L_*/Z)P(u)\) and
\[
                 R=C(X,z^2)P/P^{(2)}.
\]
The change \(u\mapsto1+u\) multiplies the first
factor by \(L_*^{(2)}/L_*\), cancelling the change
in the ratio. Each coefficient is a polynomial invariant
under this involution, hence a polynomial in \(D\).
At \(z^i\) the \(u\)-degree bounds are
\(2i^2\) for \(C(X,z^2)\), \((i+1)^2\) for \(P\)
and \(2(i+1)^2\) for \(P^{(2)}\). The last bound is
preserved under inversion and multiplication because
\((a+1)^2+(b+1)^2\le(a+b+1)^2\) for positive \(a,b\).
Dividing by the degree of \(D\) proves (3).

## The two traces before adjustment

A separate identity compares the projective operator
\(\mathcal A\) directly with \(\mathcal B\) and the base
operator \(\mathcal E(P)=\Lambda_1(C(X,z^2)P)\) in \(X\).
For all \(n\ge1\) it is
\[
 \boxed{\operatorname{tr}(\mathcal A^n)
          =\operatorname{tr}(\mathcal B^n)+\operatorname{tr}(\mathcal E^n).}       \tag{4}
\]
This equality keeps the unit eigenvalues themselves.
The trace at any finite \(z\)-precision can be formed
on the polynomial indices below the largest multiplier
degree, since higher indices decrease strictly until
entering that range. In characteristic two even powers
follow by squaring, so take \(n\) odd.

For a polynomial multiplier \(J\) over the group ring,
the odd-section trace of its \(n\)-th iterate is
\[
       \sum_{d\in\mathbb F_q}\prod_{i=0}^{n-1} J(d^{2^i}).
\]
Indeed the diagonal uses precisely positive multiples
of \(q-1\) in the product polynomial. Summation over
the field retains exactly these coefficients. In (4)
both zero parameters contribute one and cancel.
At nonzero \(X\), Frobenius acts on the étale generator
by a unit \(\lambda\) up to sign. The product of the
base multipliers is \(F_X/F_X^{(q)}=[\lambda^2]\).
Its adjusted value under \(f_n\) is the square of the
ordinary trace.

A nonzero \(D\in\mathbb F_q\) gives an unordered
5-isogeny edge. If its two parameters \(u,1+u\)
are rational, the weight \(H/H^{(q)}\) is also
\([\lambda^2]\), the same at both endpoints.
At a rational ordinary vertex of trace \(x\), the
discriminant \(x^2-4q\) is nonzero modulo five because
\(q\) is nonsquare there. Thus there are either zero
or two rational lines on the five-torsion. Every
two-line component has the same number of edges and
vertices, all of equal weight. Only zero-line vertices
remain in the sum. These are exactly the [ordinary
trace counts](quadratic_line_radius_strip_singular_grid_blocktheta.md)
with \(4q-x^2\) nonsquare modulo five, giving the minus
part of (1) before adjustment.

For the other edges \(u^q=1+u\). Let
\(\phi:E\to E^{(q)}\) be the corresponding 5-isogeny,
unique up to sign, and set
\(\alpha=\widehat\phi\circ{\rm Fr}_q\), of norm \(5q\).
Frobenius exchanges \(\phi\) with its dual, so
\(\alpha^2\) is divisible by five in the endomorphism
ring. Conversely this divisibility forces the exchange:
\(\alpha^2=\widehat\phi\,\widehat\phi^{(q)}{\rm Fr}_{q^2}\)
kills all five-torsion, and the relative Frobenius
is invertible there. The separable degree-25 map
therefore factors through multiplication by five and
an isomorphism. This recovers the dual edge. Equivalently
the trace of \(\alpha\) is \(5y\), by the characteristic
equation and the fact that \(\alpha\) itself is not
divisible by five. The [ordinary fixed-point count](quadratic_line_radius_strip_singular_grid_cmfixed.md)
therefore counts exactly the oriented edges at each
positive odd trace \(5y\).

Write \(\beta\) for the unit action of
\(\phi^{-1}{\rm Fr}_q\) on the étale tower, so
\(\alpha\) acts by \(5\beta\). Frobenius sends the
source generator to \(\beta\) times the target generator,
and the target generator to \(5\beta\) times the source.
Consequently \(H^{(q)}=[\beta]^{-2} Z^{-1} H\).
The weight is \([5\beta^2]\), which \(f_n\) sends to
\(5y^2\) by the characteristic equation.

For completeness, put \(N=4q-5y^2\) and
\(h^*(m)=\sum_{g^2\mid m}h(-m/g^2)\), using ordinary
order class numbers. The oriented count is \(h^*(5N)\).
Every unordered edge gives two orientations with equal
weight, since \(u\ne1+u\). We need
\[
                        h^*(5N)/2=\tau(N)/2\pmod2.
\]
Write \(N=d f^2\) with \(d\) squarefree, \(d=3\bmod8\)
and \((d/5)=-1\). For at least two primes in \(d\),
genus theory makes \(4\mid h(-5d)\), and every
order class number in the sum is a multiple of it.
The divisor count is then divisible by four as well.
For \(d=p\) prime the 2-primary class group at
discriminant \(-5p\) is cyclic of even order by genus
theory. The ramified ideal over five has order dividing
two and nonsquare genus character \((5/p)=-1\).
Thus it is nonprincipal and not a square, forcing the
2-primary order to be two. By the order class number
formula the conductor multiplier for \(e\mid f\) is
\(\prod_{\ell^a\parallel e}\ell^{a-1}(\ell-(-5p/\ell))\).
It is odd exactly for powers of \(p\), since \(5\nmid f\).
The desired parity on either side is \(1+v_p(f)\).
This proves the equality and completes (4), using
the bijectivity of \(f_n\) on units one modulo four.

## A targeted backward calculation

For arbitrary intermediate group coefficients \(V_i(z)\)
put \(V=\sum_i V_i D^i\). After \(j\) backward steps
the requested signed coordinate is the corresponding
group coefficient of
\[
       z(\mathcal B^j V)(0)
             =\sum_{m=0}^{2^j-1} z[D^m]H\, V_{2^j-1-m}.         \tag{5}
\]
This uses the same finite telescoping product as (2).
The exact initial multipliers from triangular division
and (3) are
\[
 R_0=1,\quad R_1=D,\quad R_2=D^3,\quad
 R_3=D+D^3+D^4,\quad R_4=D^6+D^8+D^{12},\quad
 R_5=D+D^3+D^4+D^6+D^7+D^9+D^{13}.
\]
For \(i\ge6\), \((i+1)^2<2^i-1\), so every exponent
in \(R_i\) has fewer than \(i\) ones in binary.
At positive cost \(i\) only \(D\) at cost one and
\(D^3\) at cost two attain equality.

Since \(H=\prod_{\ell\ge0}R(D^{2^\ell},z)\), every
contribution to \(D^m\) costs at least
\(\operatorname{popcount}(m)\) in \(z\). At equality
there can be no binary carries. Thus one must tile
each run of ones independently by singletons and
adjacent pairs. A run of length \(l\) has \(F_{l+1}\)
tilings, so the bound is exact precisely when
**no run has length two modulo three**. For \(j\)-bit
strings, including leading zeros, the generating function
of that count is
\[
           \frac{1+x}{1-x-x^2-x^3},
\]
since the allowed runs including length zero have
series \((1+x)/(1-x^3)\) and consecutive runs have
one separating zero.

Every such \(m\) forces a nonzero multiplier in (5)
provided \(j+1<2^{h+1}\). For any one prescribed
output coordinate, some group basis vector in the
corresponding \(V_{2^j-1-m}\) translates a nonzero
entry to that coordinate. Thus even a single scalar
requires that many distinct input degrees in a model
that reads individually variable intermediate group bits.
The count goes from **1,740,423,286,143,437,108**
at 69 steps to **3,201,137,498,669,929,925** at 70,
passing the \(2^{61}\)-bit traffic allowance. This
argument prices explicit application of the backward
functional. The actual vector \(\mathcal B^{2k-j}1\)
has algebraic constraints, and (5) gives no general
lower bound for computing (2) from scratch.

## Checks and price

The [replay](quadratic_line_radius_strip_singular_grid_cmbridge.py)
checked all 30 power traces in (4) and 540 signed
coordinates in (1)–(2), including 158 odd slots.
The fresh depth four supplied 288 coordinates and 94
odd slots. Omitting the adjustment changed 34 slots
and exchanging the square classes changed 72 pairs.
The first 1,024 coefficients of \(H\) had 423 cases
of equality in the binary weight bound. Every case
agreed with the run criterion. The first 32 multiplier
coefficients obeyed the degree and binary weight bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmbridge.py
~~~

The initial coefficient pilot used .03 M4 CPU seconds,
the two-trace pilot .08 and the final replay 2.48.
Total **2.59 CPU seconds**, 2.67 summed wall, peak
RSS 24,084,480 bytes. The projective graph, triangular
series and integer counts are different implementations
on small overlapping populations. No prime enrichment
or production parity timing was measured. A next
test is to combine the actual forward vector with (5)
before expanding individual degrees, checking whether
the run cancellations extend beyond the first possible
cost at the fixed signed address.

Independent review checked the two orientations,
the genus character and the backward bound. Positive
representations agreed at 180 minus and 80 plus labels
through height six. Reduced forms reproduced the
twisted congruence modulo four at all 80 labels,
while the corresponding integer equality failed at
78. A trailing-run automaton reproduced all three
reported mask counts. Cost .04 M4 CPU seconds, .05
wall, peak RSS 15,499,264 bytes.

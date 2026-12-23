# Counting physical upper-anchor lifts in a shorter coordinate class

## Result · 2026-12-19

For the [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), consider predicting
the upper anchor from a shorter key than the
[shared lookup](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md). The counts below are
over actual upper anchor values, including the odd wheel and
the physical interval. They exclude the extra cyclic lifts.
Only the grid is frozen. No prime distribution is assumed.

Set
\[
 \begin{gathered}
 k=166096404,\quad X=2^{2k},\quad m=2^{k-2046}W,\quad
 K=2^{k+449},\qquad N_e=A_e+ma,\\
 k/2\le b,\quad R=2^b,\quad B=R/2,\quad
 T=2^{k-b-1},\quad f=2b-k+2048,\quad m2^f=4R^2W,\\
 a=a_L+2^f H,\quad 0\le a_L<2^f,\quad 0\le H<K/2^f .
 \end{gathered}
\]
Here \(A_e=A_0+m\sum e_j\Delta_j\) and \(W\) is the odd
primorial through 1129. Use the supplied positive coordinate
key \(x=x_0\bmod R\), \(x_0\) odd. Optionally fix the top
\(s\) and bottom \(t\) bits of \(H\) and its residue modulo
an odd integer \(Z\). Put \(V=WZ,\ v=\lceil\log_2 Z\rceil\).
Require
\[
                 2k-3b\ \ge\ 3600+3s+2t+2v.                \tag{1}
\]
For a slot retain the case \((N_e,V)=1\), automatic for
\(Z=1\). This is fixed by the cell. All positively represented
points \(4x^2+3y^2=N_e\) in the cell are counted with their
multiplicities. Denote the count by \(C\) and its primitive
subcount by \(C_*\). Define
\[
 G_V=2\prod_{5\le p\mid V}(1-\chi_{-3}(p)/p),\qquad
 \kappa_V=\prod_{p\nmid2V}(1-1/p^2),\qquad
 M_V=\frac{K}{2^{f+s+t}Z}\frac{\pi G_V}{2\sqrt3}\,2^{-b}.
\]
Both products are over primes. In particular \(\kappa_V\)
is \(6/\pi^2\) divided by the finite factors for \(2V\).

**Outside a fraction below \(2^{-127}\) of keys at fixed
\(b\)**, simultaneously for every grid, slot, low anchor
and allowed choice of the extra restrictions,
\[
          |C/M_V-1|<2^{-30},\qquad
          |C_*/M_V-\kappa_V|<2^{-21}.                       \tag{2}
\]
The exceptional keys depend only on \(b\). At \(Z=1\),
the [shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md) and a union over all
keys and slots show that the chance of *any actual record*
having an exceptional key at this precision is below
\(2^{24}2^{b-1}2^{-127}\,8\,2^{-b}=2^{-101}\).
This last assertion uses a uniform anchor.

At \(b=2k/3-1200=110729736\), we have \(f=55365116\).
With no extra restrictions \(M_W=2^{2001}\pi G_W/(2\sqrt3)\)
and \(6/12.59690\le G_W\le 2(12.59690)/3\). Each regular
key has over \(2^{1999}\) real upper-anchor records **per
slot**, even when only primitive points are retained.
The dependence on the desired upper value is still essential.

## One common discrepancy for all translations

Use the [signed root convention](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleplane.md).
There is one \(y'=1\bmod4\) in \(0<y'<4R\) with
\(3y'^2=-1-4x_0^2\bmod8R\), since \(8R\mid2^{k-2047}\).
Put \(y_0=y'-2^k\). Represent the positive solution by
\[
        x=x_0+Ri,\qquad y=y_0+4Rj,\qquad 0\le i,j<T ,
\]
taking the absolute value of the signed \(y\) at the end.
Each positive pair occurs once. Write \(F(x,y)=4x^2+3y^2\).
Fixing \(a_L\) requires \(F=A_e+ma_L\bmod4R^2\), or
\[
          j=\sigma i+c\bmod B,\qquad
          \sigma=-x_0/(3y_0)\bmod B .                        \tag{3}
\]
The offset \(c\) retains the full constant term divided by
\(8R\). The higher terms after this division are
\(B(i^2+12j^2)\).

As \(x_0\) runs through the odd keys, the slope runs twice
through the odd residues modulo \(B\). In fact if two odd
inputs differ at valuation \(u\), the squared-root identity
and \(y'_1+y'_2=2\bmod4\) give \(y'_1=y'_2\bmod2^{u+2}\)
for \(u\le b-1\). The two ratios thus differ at valuation
exactly \(u\) whenever \(u<b-1\). This proves the permutation
on reducing keys modulo \(B\), including the two lifts.

For intervals of consecutive integers \(I,J\), the number
of pairs satisfying \(j=\sigma i+c\bmod B\) differs from
\(|I||J|/B\) by at most
\[
 D(\sigma)=\frac1B\sum_{a=1}^{B-1} U(a)U(\sigma a),\qquad
        U(a)=\frac1{2\|a/B\|},
\]
where the norm denotes distance to the nearest integer.
This is finite Fourier inversion and the geometric-sum
bound, valid for intervals longer than a period as well.
For fixed \(a\ne0\bmod B\), multiplying by an odd random
unit is uniform on the residues of the same valuation.
Dividing out that power of two and summing the harmonic
majorant gives \(\mathbb E U(\sigma a)\le2(1+\log B)\).
Also \(\sum_{a\ne0}U(a)\le B(1+\log B)\). Consequently
\[
       \mathbb ED\le2(1+\log B)^2<2^{55},\qquad
       \Pr(D>2^{182})<2^{-127}.
\]
Call the other keys regular. The same bound applies to
both axes in progressions of a common odd step after
subtracting their starts and dividing the congruence
by that step. No union over translations or rectangles
is needed.

## The high digits, wheel and shell

Fixing the extra \(t\) low bits prescribes the norm modulo
\(4R^2 2^t\). Split \(i=i_0+2^t I,\ j=j_0+2^t J\).
By (1), \(t<b-1\), so (3) fixes \(j_0\bmod2^t\) for each
of \(2^t\) choices of \(i_0\). On subtracting the fixed
constant and dividing by \(2^t\), the quadratic term
changes by a multiple of \(B\) after the division. Thus
each branch still has the same slope modulo \(B\).
The new offset must include the term
\(B(i_0^2+12j_0^2)\) **before** dividing by \(2^t\).
This argument applies equally at \(t=0\).

Fixing \(H\bmod Z\) and \(a_L\) prescribes a norm value
modulo \(V\), since \(m2^f=4R^2 W\). Together with the
dyadic congruence this is the exact progression in the
slab, even when \(Z\) shares primes with \(W\).
At an odd prime \(p\ge5\) a nonzero norm value has
\(p-\chi_{-3}(p)\) solutions modulo \(p\), by the
[conic count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md). At three it has six
since the value is one modulo three. One partial derivative
is a unit, so each successive power lifts each solution
in exactly \(p\) ways. There are \(VG_V\) pairs modulo
\(V\). Requiring an additional squarefree
\(d_0\mid\gcd(x,y)\), with \((d_0,2V)=1\), keeps this
many pairs and makes each progression step \(Vd_0\)
in \(I,J\).

The top \(s\) bits prescribe a real norm shell of width
\(mK/2^s\). Use the slab start \(H_0\) and lower endpoint
\(A_e+m(a_L+2^f H_0)\). Its upper endpoint is this value
plus the stated width, excluded. The whole shell lies
inside the physical coordinate box, by the label bounds
with slack for the single open endpoint. More precisely
the part with \(x>0\) and both signs of \(y\) is inside
\([0,2^{k-1})\times[-2^k,2^k)\); axes produce no solutions.
The area as a fraction of that box is
\[
                    \beta=\frac{\pi mK}{4\sqrt3 X\,2^s}
                                      >2^{-10-s}.
\]
Subdivide each normalized axis into \(2^h\) intervals,
\(h=s+48\). Each boundary has two monotone arcs. Fewer
than \(32\cdot 2^h\) tiles meet the boundaries including
axes and exact edge ties, so inner and outer areas differ
by a fraction below \(2^{-33}\) of the shell area.

For a given tile, low branch and wheel pair, each of the
two interval counts is \(T/(2^{t+h}Vd_0)\pm1\).
Replacing their product divided by \(B\) by its area term
costs at most three since \(T/B\le1\). Including discrepancy,
the absolute error is below \(2^{183}\). Sum over the
\(2^t VG_V\) branches and pairs, and at most \(2^{2h}\)
tiles. The shell main term is
\[
             \frac{\beta T^2 G_V}{B2^t Vd_0^2}
                           =M_V/d_0^2 .
\]
The absolute rounding and discrepancy error divided by
\(M_V\) is at most
\[
   2^{183+2h}\frac{2^{2t}V^2}{\beta(T^2/B)}
       <2^{3470+3s+2t+2v-(2k-3b)}\le 2^{-130}
\]
using \(T^2/B=2^{2k-3b-1}\). In particular the count
\(C(d_0)\) with this gcd condition satisfies
\[
 \left|C(d_0)/M_V-d_0^{-2}\right|
             \le 2^{-33}d_0^{-2}+2^{-130}.                  \tag{4}
\]
The case \(d_0=1\) proves the first part of (2).

## Large common divisors without a long divisor sum

Use the affine lattice on \(I,J\) for each branch and
wheel pair before any gcd restriction. Its determinant
is \(B\). A shortest nonzero vector \(w\) has length
at most \(2\sqrt B\), is primitive in the lattice,
and its coordinates have the same two-adic valuation
by (3), since the slope is odd and the coordinates have
magnitude below \(B\). No odd prime divides both
coordinates, since the lattice index is dyadic.
Partition into parallel lines along this vector.
Their spacing is \(B/\|w\|\), so the number meeting
the coordinate box per branch and wheel pair is below
\(5Q\), where
\[
        Q=\frac{T}{2^t V\sqrt B}>2^{209+3s/2}
\]
by (1). The corresponding main term per branch and
wheel pair is \(\beta Q^2\).

The physical step is
\(w'=R2^t V(w_1,4w_2)\). Its length is below \(2^k\)
by the preceding inequality. If the line has a physical
point \(z=(x,y)\), the integer \(\det(z,w')\) is nonzero:
\(x,y\) are odd and the two terms have different dyadic
valuations. Its absolute value is below \(2^{2k+1}\).
Any prime \(p>2^{50}\) dividing both coordinates of any
point on the line divides this one determinant. There
are fewer than \(2^{23}\) such primes. For \(p\nmid V\)
each excludes at most one residue of the line index,
since it cannot divide both step coordinates. The shell
cuts at most two intervals per line. Thus a line with
\(n\) actual records loses at most
\(2^{-27}n+2^{24}\) to these primes. The total additive
term relative to \(M_V\) is bounded by
\(5\cdot2^{24}/(\beta Q)<2^{-170}\).
Primes dividing \(V\) cannot be common divisors.

For the remaining primes \(1129<p\le2^{50},\ p\nmid V\),
use the first two Bonferroni bounds and (4) at singles
and pairs. The sum of inverse squares is below \(1/1129\),
so the distance between the two ideal bounds is below
\(1/(2\cdot1129^2)\). The accumulated additive error in
(4) is below \(2^{-29}\) for fewer than \(2^{101}\)
terms. The area errors together are below \(2^{-32}\).
The ideal product beyond \(2^{50}\) costs at most
\(2^{-50}\) by the inverse-square tail. Adding the
large-divisor bound gives the second part of (2).

## How much parity survives in a single key?

Take \(Z=1\), and choose uniformly an odd key \(x_0\),
\(a_L\) and the two endpoint strings of the upper anchor.
Let \(K'=K/2^{f+s+t}\). For each selected cell, count
the \(H\)'s at which a particular slot has nonzero
ordinary parity **within the key**. Also consider the
number with a nonzero tagged sum over the entire cube
within that key. Repeat for primitive parity.

In each count the loss from the corresponding record
total is at most the number of ordered pairs of distinct
records with the same key and same anchor, summed over
the cell. Indeed one record gives a nonzero tag, and
\(j\) records with \(j\ge2\) cost at most \(j(j-1)\)
even if all cancel. The [signed collision bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecollision.md)
for all slots is \(<2^{-396}\) in expectation at
\(b\ge k/2\). Averaging the collision count in a
cell over keys and endpoint strings therefore gives
less than \(K'2^{-396}/2^{b-1}<5M_W2^{-396}\).
Except on a fraction \(<2^{-362}\) of joint cells,
the same total loss bound \(2^{-30}M_W\) applies at
once to every slot, both versions and the combined
tagged word. This exception is additional to the
\(2^{-127}\) fraction of irregular keys. The parity
conclusion is averaged over the low anchor and endpoint
strings. The record counts in (2) are uniform in them.

In particular a short class cannot usually be discarded
because all its possible high values cancel. Contributions
from **different keys at the same high value** may still
cancel, as required for the final prime marker.

## Work and remaining test

For \(V=W\) the two main terms use products through
1129 and a binary exponent shift, with no search of
the physical labels. These estimates give the same
prediction for every regular key in a cell. They give
no membership answer for the actual \(H\). In contrast,
literal evaluation of the inner and outer covers by
Euclidean floor sums costs up to
\(O(2^{2h+t} VG_V\,\operatorname{poly}(k))\) bit work
for each \(d_0\), plus computing the wheel pairs.
Even one pass through \(WG_W\) pairs is infeasible.
The boundary error is relative to the huge total count
and does not recover its exact parity.

The next test would need a relation across **different**
keys at a single prescribed high value, or an exact
membership calculation that bypasses the individual
residue lifts. The analysis prices no gain in the
16,720,764–18,381,740-second acquisition budget.
No hypothesis on independence of representations,
hardware test or arithmetic job was used.

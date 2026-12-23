# Odd normal planes for the repeated base-four section

## Protocol · 2026-12-19

Investigate the [one-word coefficient](quadratic_line_radius_strip_singular_one_word.md)
after its fixed run of digits 1. Apply the
[two rotations](quadratic_line_radius_strip_singular_rotation_trace.md)
with the original **first** coordinate fixed to one.
Predict that at depth \(h\ge2\) the projective normals
are the four sign patterns of each of \(2^{h-2}\)
positive odd triples. For each terminal point try solving
at most 16 line sections instead of scanning the normals.
Bound both collisions on the same point and the chance of
any contribution from a short list of planes chosen before
seeing the random start.

* For \(h=2,\ldots,6\), then fresh \(h=7\), compare
  all words with direct positive odd triples on the
  normal shell. For all terminal norms \(m=8\bmod24\)
  through 1,024 satisfying \(R^2/2^{19}<m<32R^2\),
  compare every oriented match from the reduced lattice
  with a full scan. Compare integer multiplicities and
  parity with direct positive odd binary norms. Drop the
  final minus branch as a negative control.
* Check the covolumes and finite bounds, the primitive
  intersection direction for every observed collision,
  and the plane-section counts modulo 5, 7 and 11 for
  every positive triple. Reject on any mismatch. Check
  the production bounds with small integers only. Use
  one low-priority thread.

## Exact plane set

Write \(H=2^h,\ R=H^2,\ h=55365471\). In the one-word
schedule \(R^3=2^{19}X,\ D=8R\). Put
\[
 Q(z)=x^2+4y^2+3u^2,\quad z=(x,y,u),\qquad
 m_i=(N_i+1)/R .
\]
The requested repeated section has coefficients at
\(m_i=8(3k+1)\), since
\(24(kR+(R-1)/3)+7=8R(3k+1)-1\). Write \(m=m_i\)
when the position is fixed. The schedule gives
\[
 (1+2i)R^2/2^{19}<m<32R^2,\qquad |z|<6R
 \quad\text{if }Q(z)=m .
\]
The norm marker counts positive odd \(4Y^2+3U^2=N_i\)
by fixing the first coordinate in \(Q(1,Y,U)=R m\).
At each division the two [rotation branches](quadratic_line_radius_strip_singular_rotation_trace.md)
preserve the integer multiplicity when both are included.
The last division is allowed because \(8\mid m\).
Starting with \((a,b,d)=(1,0,0)\), the condition
\(|ax+2by+3du|=1\) transforms by
\[
        (a,b,d)\longmapsto (2b,\ a+3d,\ \sigma(a-d)),
                           \qquad \sigma=\pm1 .
\]
The sum of the two branches preserves invariance under
independent signs of the coordinates.

After \(h\ge2\) steps the projective rows are **all four
relative signs** of each positive odd triple
\[
                 a=2s,\qquad 4s^2+b^2+3d^2=R .
\]
Indeed the row norm quadruples at each step. The new
\(b',d'\) are odd, and \(b'=\sigma d'\bmod4\) recovers
the branch even up to overall sign. Then
\(b=a'/2,\ d=(b'-\sigma d')/4,\ a=b'-3d\) recover the
parent. Thus all \(H\) projective rows are distinct.
Their \(s\)'s are odd from the second step on. Applying
the same rotation lemma to \(Q(b,s,d)=4^h\) for \(h-2\)
steps leaves the unique positive odd triple
\((b,s,d)=(3,1,1)\) at 16. Hence there are exactly
\(H/4\) positive odd triples and the rows exhaust their
signs. Oddness matters. At depth three the unrestricted
positive triple \((s,b,d)=(3,4,2)\) also has norm 64.

Orient the rows by replacing the absolute value with
\(\ell\cdot z=1,\ \ell=(2s,2b,3d)\) and including both
signs of every projective row. There are \(2H\) oriented
normals, each primitive. Any odd prime dividing \(s,b,d\)
would divide \(R\), and if three divides both \(s,b\)
then \(R=0\bmod3\), impossible. The last entry is odd.
Let \(c_i\) sum these oriented hits over positive odd
terminal points of norm \(m_i\). The requested value is
\(\sum_i\alpha^{n-1-i}(c_i\bmod2)\). This calculation
preserves every geometric weight.

## At most 16 lines at a given terminal point

For a given \(z\) the unknown \(v=(s,b,d)\) satisfies
\[
 t\cdot v=1,\qquad t=(2x,2y,3u),\qquad
 v^\top B v=R,\qquad B=\operatorname{diag}(4,1,3).
\]
Reject \(\gcd(t)>1\). Otherwise the odd solutions to the
linear equation are one translate of
\(2(\mathbb Z^3\cap t^\perp)\), since subtracting
\((1,1,1)\) leaves an even right side. Measuring area
after applying \(B^{1/2}\), the lattice has covolume
\[
        \Delta=4\sqrt{\det B}\,|B^{-1/2}t|
                =8\sqrt3\,\sqrt m .
\]
This follows by transforming the cross product of a
kernel basis, which is \(\pm t\) before doubling.
The section is a circle of radius at most \(H\).
Gauss-reduce the doubled kernel basis to \(v_1,v_2\)
in this metric. The pitch \(p\) between lines parallel
to \(v_1\) satisfies
\[
 p\ge (\sqrt3/2)|v_1|_B,\qquad
 p^2\ge(\sqrt3/2)\Delta=12\sqrt m>H^2/64 .
\]
Thus at most 16 lines meet the circle, each in at most
two points. The [checker](quadratic_line_radius_strip_singular_quarter_planes.py)
projects off \(v_1\) to bound the line indices by a
quadratic inequality. For each it solves a quadratic
equality by an integer square root and tests divisibility.
The cost per presented terminal point is polynomial in
the bit length, even including construction and reduction
of the two-dimensional lattice.

Any three distinct points on this circle form a triangle
of doubled area at least \(\Delta\). The maximum for a
circle of radius \(H\) is \(3\sqrt3 H^2/2\), attained at
the equilateral triangle. Thus at most **two** matches
are possible for \(\sqrt m>3R/16\). This holds for
every \(i\ge9216\), since \(1+2i>9\cdot2^{11}\).

## Almost no cancellation at the same terminal point

This bound uses only the actual random start and the
finite radius. Put \(G=\operatorname{diag}(1,1/4,1/3)\).
All oriented normals have \(G\)-length \(H\), so their
Euclidean lengths lie in \([H,2H]\). Consider two
different normals \(\ell,\ell'\) hitting the same \(z\).
Let \(\delta\) be their difference divided by its
positive gcd. Then \(w=\ell\times\delta\) is primitive,
because
\[
        w\times z=\delta(\ell\cdot z)-\ell(\delta\cdot z)
                 =\delta .
\]
The vector \(\ell+\ell'\) is even, nonzero and
\(G\)-orthogonal to \(\delta\). Since \(G^{1/2}\) is
a contraction, ordinary area dominates transformed area,
giving
\[
             |w|\ge |\delta|_G\,|\ell+\ell'|_G/2
                       \ge |\delta|/4 .
\]
For a fixed \(\ell\) each signed \(\delta\) determines at
most one \(\ell'\) by intersecting its line with the
ellipsoid. Directions with \(|w|\ge H\) contribute at
most 2 to \(\sum_{\ell'}1/|w|\).

For the other directions, \(\delta\) is within distance
one of the line spanned by \(\ell\). Pick \(k\) with
largest \(|\ell_k|\). Each of its two remaining coordinates
differs from \((\ell_j/\ell_k)\delta_k\) by less than
\(\sqrt2\), by projecting the corresponding linear form
onto the distance vector. There are at most nine choices
per \(\delta_k\), eight at zero since \(\delta\ne0\).
As \(|\delta_k|\le4H\), the total satisfies
\[
 \sum_{\ell'}\frac1{|w|}\le
       2+4\left(8+18\sum_{j=1}^{4H}\frac1j\right)<2^{32} .
\]
Here the sum is over pairs admitting a shared point,
and the harmonic sum is at most \(1+(h+2)\log 2\).

The integral points on the intersection line have
spacing \(|w|\). At most \(1+12R/|w|\) fit in the
radius bound. Over all oriented pairs there are fewer
than \(2H(2H+12R\,2^{32})<2^{3h+37}\) such triples
\((\ell,\ell',z)\). Fix the random stride and a slot.
Each terminal point determines the label and hence
at most one of the \(J=2^{171000000}\) uniform starts.
Taking a union over \(n<2^{23}\) slots gives
\[
 \Pr(\text{any two hits at the same terminal point})
       < 2^{3h+37+23-171000000}
       =\boxed{2^{-4903527}} .
\]
This does not bound parity cancellation between
different terminal points of the same norm.

## Fixed menus of planes

The short interval and wheel give a stronger estimate
for the probability that a particular plane contributes.
Use the one-word wheel \(P=\prod_{5\le p\le 2^{25}}p\)
over primes, and \(V=\varphi(24RP)/(24RP)\). The
[wheel bounds](quadratic_line_radius_strip_singular_one_word.md)
give \(P<H,\ 1/V<31\). Fix the stride and position.
As the start varies, the terminal norm lies in an
interval of width at most \(24PJ\), and \(Rm=2\bmod P\).
Allow all signed \(z\) at the fixed **positive** normal
\(\ell\), absorbing every relative sign of this triple.

At \(p\mid P\) set \(A=\operatorname{diag}(1,4,3)\).
The plane has center \(A^{-1}\ell/R\bmod p\), of norm
\(1/R\), since \(\ell^\top A^{-1}\ell=R\). Translating
to the kernel of \(\ell\) leaves a nondegenerate binary
form representing \(1/R\bmod p\). Its determinant is
\(12/R\) up to squares, by splitting off the vector
\(A^{-1}\ell\). The count is \(p-\chi_p(-3)\), where
\(\chi_p\) is the quadratic character. For a diagonal
form this follows by summing the character in one
coordinate and using \(\sum_x\chi_p(x^2-c)=-1\) for
\(c\ne0\), by counting \((x-y)(x+y)=c\).
Thus the number of CRT residue classes is bounded by
\[
      P\prod_{p\mid P}(1+1/p)
          \le P/(3V)<11P .
\]

In each class the translated plane lattice has cell area
\(\sqrt{12}HP^2\) in the \(A\) metric. A centered cell
can be taken inside radius \(6HP\). Indeed let
\(\ell=(p,q,r)\) here denote the three integral
components, and \(g=\gcd(p,q)\). Before scaling by \(P\)
take \(v=(q/g,-p/g,0)\), then a second vector with last
coordinate \(g\) and inner product zero with \(\ell\).
These span the full kernel by primitivity. Reduce the
second along \(v\) to have projection at most \(|v|/2\).
Its horizontal part perpendicular to \(v\) has length
\(|r|g/\sqrt{p^2+q^2}\le2H\). Since \(g\le2H\) and
\(|v|\le2H\), the second length is below \(4H\).
The metric stretch is at most two, proving the radius.

The annulus in the plane has outer radius at most
\(6R\) and squared radial difference at most \(24PJ\),
after subtracting the common squared distance of the
plane from the origin. Enlarge both boundaries by
\(\rho=6HP\), clipping the inner radius at zero.
Disjoint centered cells around the qualifying points
fit in area at most
\[
 \pi(24PJ+24R\rho+\rho^2)
             \le \pi(24PJ+180HPR).
\]
Dividing by the cell area gives fewer than
\(25J/(HP)\) points per residue class, since
\(\pi<\sqrt{12}\) and \(180H^3<J\). The total is below
\(275J/H\) points per absolute triple, each forcing
at most one start at this slot.

Consequently, for \(t\) absolute triples per position
selected using the stride and position before seeing
the start, the probability of **any** hit is bounded by
\[
       \frac{275nt}{H}<\boxed{t\,2^{-55365440}} .
\]
The same bound applies to a search choosing the next
plane solely from those data and earlier zero responses,
by considering its all-zero path. With \(b\) bits of
additional start-dependent information selecting a menu,
a union bound costs a factor \(2^b\). This leaves open
selection using the full draw or direct evaluation of
a sum over many planes.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_quarter_planes.py
~~~

| Depths | Projective planes | Labels | Terminal points | Hits | Odd marks | Collision pairs | Maximum lines | Dropped-branch errors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2–6 | 124 | 213 | 1,377 | 187 | 77 | 7 | 13 | 52 |
| 7 | 128 | 21 | 177 | 25 | 3 | 4 | 14 | 5 |

Every oriented match, direct binary norm count, covolume
and intersection check passed. All 189 finite-field
sections agreed. Nine terminal points had multiple hits.
The largest observed multiplicity was three. The stronger
two-hit cap applied at 538 points and held throughout.
The M4 replay used .11 CPU seconds, .13 wall seconds and
18,235,392 bytes peak RSS. The miniature frequencies
are checks of identities. The two probability bounds
use the production draw distribution directly, without
a prime-rate assumption or learned ranking.

At a given point the inverse evaluator replaces \(2^h\)
plane tests with at most 16 line sections. Obtaining the
terminal points remains expensive. Even the first slot
has \(m>R^2/2^{19}\), so the direct sweep testing
\(m-4y^2-3u^2\) for a square contains all positive odd
\(y,u\le R/2^{11}\). This is at least \(2^{221461860}\)
pairs, over \(2^{221461800}\) seconds at a hypothetical
\(2^{60}\) pairs per second. The [one-word schedule](quadratic_line_radius_strip_singular_one_word.md)
allows at most 17,640,725 seconds for the entire weighted
coefficient after 85.74 modeled T4-days for proof and
independent replay, 1 ms per slot and 75 reserve days.
The reduced inverse cost gives no feasible discovery
estimate. A next test would use the actual start to
produce only compatible points, charging that generation
before applying the line bound.

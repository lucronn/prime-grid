# Exact affine covers of the high square correction

## Protocol · 2026-12-19

Start with the [common unary multiplication](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear.md).
For \(k\) extra quotient bits put \(D=2^{\lfloor k/2\rfloor}\).
Predict exactly \(\min(D,\lceil n/2\rceil)\) affine
graphs on \(n\) consecutive addresses. For odd \(k\)
predict the same formula with the active count in
place of \(n\), including when the modulus gains a
factor of three. Allow arbitrary affine graphs and
overlaps. Count per signed piece, preserving the
real cuts and the ranks of omitted positions.

Check by enumerating every slope and intercept for
\(k=1,\ldots,6\) before omitting positions, and for
\(k=1,3,5\) with all three omitted residue choices
at both moduli. Use all nonempty subintervals of
\([0,12)\) and exact minimum set cover. Include an
even-bit case to test the scope of the active result.

Delete forbidden terms in the first unary factor and
divide both inputs' exponents by three. For
\(D=2^h,\ k=2h+1,\ R=(q/D)^2\) predict that period
\(\lceil5R/16\rceil\) suffices in the high variable,
with one final triangular correction across all classes.
Use \((M,k_0,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\)
at \(T'=M2^{k_0},\ q=2^s\). Take all grids in
consecutive pairs, all \(0\le h<s\), both unary
forms and both signs. Compare against direct
half-divisor parity and exact pair interpolation.
Try one unit less in the wrap where invertible,
dropping the residual correction and closing the
rank gaps at three. Require at least one failure per
control and reject a proposed identity on one
discrepancy. Print production capacities without
generating the production integers. Use one brief
low-priority local run, with no model or accelerator.

## Addresses and affine graphs

Use \(q=2^{14},\ R'=4J=T'/q,\ L=2J^2,\ X={T'}^2\)
and \(A=X/8=Lq^2\). Here \(D\) counts the new
classes, independently of the two-part of \(N+1\).
Use the [681 independent starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md).
At either height \(y\) the signed pieces have
\(b=x_0-T'\) and \(b=x_0\), both with increasing
\(0\le j<q\). Keep the interval \(I\) cut out by
\[
      x=b+4Jj,\qquad \max(X/8,y^2+1)\le N=2y^2-x^2<X .
\]
Its first index \(j_0\) and original first rank \(l\)
give \(\omega=a^{l-j_0}\) for the circle generator of
order \(2^{24}+1\). Each position has weight
\(\omega a^j\). Skip \(3\mid x\) in the evaluation,
counting it in the ranks. On the remaining active
positions read
\[
     m(j)=m_b-Jbj-Lj^2,\qquad m_b=(2y^2-b^2-7)/8 .
\]
An affine graph gives one fixed integer intercept
and slope for this address modulo \(L2^k\), or
\(3L2^k\) in the joined version. Count graphs
per piece, allowing overlaps and arbitrary subsets
of hits. Use each active address once in the sum.

For \(h=\lfloor k/2\rfloor,\ D=2^h\) a graph
on \(j=t+Dn\) follows from
\[
     g_t(j)=(2t+D)j-t(t+D),\qquad
     j^2-g_t(j)=D^2n(n-1)=0\bmod 2^k .                 \tag{1}
\]
Any two indices \(u,v\) also have exact interpolation
\(j^2=(u+v)j-uv\) at those indices, including \(u=v\).
On active indices the extra modulus three costs
no additional graph. Since \(3\nmid J\) and
\((b+4Jj)^2=1\bmod3\), CRT combines the square
graph modulo \(2^k\) with
\[
               j^2=(1-b^2-8Jbj)/(16J^2)\bmod3 .
\]

### Sharp lower bounds

Suppose a graph hits at least two indices and let
\(r\) be the minimum valuation of a nonzero hit
difference. For \(r\ge h\) they all share one
class modulo \(D\). Otherwise split the hits at
bit \(r\). Every pair \(u,v\) from opposite sides
has \(v_2(u-v)=r\). If the graph slope is \(s\),
\[
     (u-v)(s+Jb+L(u+v))=0\bmod L2^k .
\]
Fix \(u\) and compare two choices \(v,v'\).
Taking just the two-part and subtracting shows
\(v=v'\bmod 2^{k-r}\). This reasoning permits
slopes unrelated to \(L\). Each side is therefore
spaced by at least \(2^{k-r}\).

* On all \(n_I\) consecutive positions the exact
  minimum is \(\min(D,\lceil n_I/2\rceil)\).
  Any block of \(2D\) positions has at most two
  hits on any graph by the spacing bound. Apply
  (1) or pair the indices, whichever costs less.
* On \(a_I\) active positions for \(k=2h+1\) the
  exact minimum is \(\min(D,\lceil a_I/2\rceil)\),
  also with the extra three. Every \(3D\) consecutive
  positions have two active hits per class modulo
  \(D\), since \(D\) is a unit modulo three.
  A graph crossing classes has spacing at least
  \(4D\) within each side. Thus at most two active
  hits per graph occur in this block or any shorter
  interval. Again (1) or exact pairs suffice.

### Even-bit refinement after testing

The active formula failed at \(k=4,\ I=[0,10)\)
with \(j=1\bmod3\) omitted. Three graphs cover
\(\{0,2,8\},\{3,5\},\{6,9\}\) whereas the odd-bit
formula would require four. The first graph uses
\(j^2=2j\bmod16\). The following refinement is a
paper derivation made after the finite controls.

For \(k=2h>0\), any interval of length at least \(4D\)
needs exactly \(D\) graphs. In the first \(4D\)
positions choose two active points in each class
modulo \(D\) with different next bits. They exist
since the four consecutive class indices omit one
residue modulo three. A crossing graph meeting those
points has each side in one class modulo \(2D\),
hence at most two chosen points.

For length below \(4D\), group siblings \(t,t+D/2\)
modulo \(D\), \(0\le t<D/2\). In a sibling pair
let \(c_0,c_1\le3\) count active hits per class
and \(m_0,m_1\) the respective larger counts of
the two subcategories modulo \(2D\). Write
\[
   E_t=\max(0,c_0-2,c_1-2,m_0+m_1-2).
\]
The exact minimum, with or without the extra
three, is \(\lceil(a_I-\sum_t E_t)/2\rceil\).
Indeed a graph with three or more hits must
have \(r\ge h-1\). It is contained in one class
or meets one subcategory in each sibling.
Both choices are attainable. For the latter
take one representative from each and interpolate.
At every other point of those subcategories the
error \((j-u)(j-v)\) has valuation at least
\((h+1)+(h-1)=k\). With at most five active
points per pair only one disjoint graph can save
anything over two points per graph. With six
points both \(m_i=2\), so one four-hit graph
achieves the largest possible excess of two.
Assigning overlaps to one graph bounds total
excess by \(\sum_t E_t\). Realize every positive
excess and interpolate the leftover points in
pairs across the whole piece.

## A common multiplication with shorter wrap

Take \(k=2h+1,\ 0\le h<14,\ B=L2^k=2LD^2\),
\(Q=q/D,\ R=Q^2\). Hence \(BR=2A\).
For either form \((c,d')=(1,6),(4,3)\) let
\(T_i=i(i+1)/2\). Form the two inputs
\[
   U_e(z)=\sum_{\substack{eT_i<A\\3\mid eT_i}} z^{eT_i/3},
              \qquad e=c,d' .
\]
Every exponent of the second factor passes.
In the first this removes exactly \(3\mid 2i+1\).
An active norm has \(N=7\bmod24\), hence
\(3\mid m(j)\). The original product coefficient
there equals \([z^{m(j)/3}]U_cU_{d'}\) with both
individual truncations retained.

Use \(P=\lceil5R/16\rceil\). This is \(5R/16\)
for \(Q\ge4\) and two at \(Q=2\). Both \(B\)
and \(P\) are prime to three. Multiply once with
\[
       z^B=V,\qquad V^P=1,\qquad
       U_c U_{d'}=\sum_{r<B}z^r B_r(V).
\]
The division into quotient and residue includes
the carry of the low sum. Every unwrapped pair
exponent is in \([0,2A/3)\), and every target
\(m(j)/3\) lies in \([A/24,A/3)\) since
\(8\mid A\). The absolute difference is below
\(5A/8\le BP\). Thus no other exponent can
wrap into a requested answer. Aliases elsewhere
in the product are allowed. Before folding,
an addressed low residue has at most
\(\lceil R/3\rceil\) possible high exponents.
This counts possible norm values, with all
representing pairs at each value still to charge.

Let \(w=3^{-1}\bmod BP\). For each \(t<D\),
\(j=t+Dn\) in the real interval and active,
take the affine lookup
\[
  w(m_b-Jbj-Lg_t(j))=B k_j+r_j\bmod BP,\qquad
              0\le r_j<B,\quad 0\le k_j<P .
\]
Each class has an interval of permitted \(n\)
with one residue removed modulo three.
Accumulate the following \(Q\) cyclic rows across
all draws, heights, signs and classes
\[
       C_n(V)=\sum_{\rm permitted}\omega a^t
                       V^{k_j} B_{r_j}(V^{-1}) .
\]
By (1) the single answer is
\[
        \boxed{\sum_{n=0}^{Q-1} a^{Dn}
           [V^{\,w\binom n2\bmod P}]C_n(V).}                    \tag{2}
\]
The extraction uses exponent \(w\binom n2\bmod P\).
In fact \(m(j)=m_b-Jbj-Lg_t(j)-B\binom n2\),
and multiplication by \(w\) implements exact
division by three at the target modulo \(BP\).
The final field multiplier restores \(\omega a^j\).
Negative pieces, rank gaps and clipped classes
use their own origins and intercepts throughout.

## Capacities and replay

These are capacities of (2) with six bytes per
field entry. The second column counts the fixed
classes per piece before empty ones are removed.
The last column includes the target.

| \(h\) | \(D\) | \(Q\) | \(P\) | Dense bytes | Possible lifts |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 16,384 | 83,886,080 | 8,246,337,208,320 | 89,478,486 |
| 6 | 64 | 256 | 20,480 | 31,457,280 | 21,846 |
| 8 | 256 | 64 | 1,280 | 491,520 | 1,366 |
| 10 | 1,024 | 16 | 80 | 7,680 | 86 |
| 11 | 2,048 | 8 | 20 | 960 | 22 |
| 12 | 4,096 | 4 | 5 | 120 | 6 |
| 13 | 8,192 | 2 | 2 | 24 | 2 |

The signed width is at most \(T'/\sqrt2\).
Below this height use \(|x|<y\). Above it
the width is at most \(y-\sqrt{2y^2-X}\),
decreasing from that same bound. Thus each
piece has at most 11,586 real and 7,724 active
indices. Exact interpolation costs at most
3,862 graphs per piece even at full precision.
For \(h\ge12\) the active minimum already equals
the pair count. A direct interpolated pair can
request its two full coefficients without a
remaining quotient correction.

There are at most 2,724 pieces. Given the
rank cap \(2^{24}+1\), the sum of their active
counts is at most
\(\lfloor(2(2^{24}+1)+2\cdot2724)/3\rfloor=11186627\).
The sum of pair ceilings is at most 5,594,675.
Every active index still enters one graph.
Charge constructing the classes and masks,
computing the long affine starts, advances and
residues, preparing the shared product, finding
all required pairs and handling the carries.
Building full rows adds \(P\) cells per active
index by a literal scan. Selected evaluation
can request one per active index and \(Q\) final
field multiplications. The small row array does
not bound the cost of locating even one occupied
pair in the unary product. No saving in the
15,612,801–17,612,443 T4-second acquisition
budget is credited without that cost.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.py)
enumerated 15,288 affine graphs. All 468 full
and 1,404 odd-bit active minimum covers matched.
There were 11 failures of the even-bit extension.
The 10,051 positions included 5,022 negatives
and 3,347 omitted ranks. All 3,072 filtered
words and 1,344 paired words matched direct
half-divisor parity. Reducing the period by one
changed 672 words. Omitting the triangular
correction changed 1,608 and closing rank holes
changed 3,010. The tested reference shares the
grid generator and field tags. One low-priority
M4 run used **.26 CPU seconds**, .31 wall,
peak RSS 24,543,232 bytes.

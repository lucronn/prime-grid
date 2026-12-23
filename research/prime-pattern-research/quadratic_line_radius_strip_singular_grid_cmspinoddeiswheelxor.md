# Exact binary sums of affine height masks

## Result · 2026-12-19

Fix \(b\ge2\), any height label \(s\bmod 2^b\), and put
\[
 n(a,r)=4a^2+2a+r^2,\quad N=2^{b-1},\quad
 m=\lfloor b/2\rfloor,\quad Z=2^{m-1}.
\]
On \((a,r)\bmod N\) the indicator of \(n=s\bmod 2^b\)
requires exactly **\(Z\) affine coset indicators** under
addition modulo two. The pieces may overlap, extend beyond
the target and cancel. The [contained partition](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeltangent.md)
attains this count. The lower bound also holds inside a
physical annulus, allowing arbitrarily fine dyadic periods
and a fixed common odd modulus as specified below.

At the first 512-bit block this gives \(2^{255}\) terms
for a single height label. At \(10^{15}\) terms per second
explicitly visiting them takes more than \(2^{205}\) seconds.
The proof concerns a pointwise mask on the oriented inputs.
It leaves open sharing intermediate series or using identities
after combining actual theta coefficients.

## The graph and its intersections

Let \(R\) be the \(N/2\) residues of \(r\bmod N\) of parity
\(s\). For each \(r\in R\) there is one target \(a=f(r)\)
modulo \(N\), since \(2a^2+a=(s-r^2)/2\bmod N\) is a
permutation in \(a\). Differences of \(2a^2+a\) are the
input differences times odd units. The same argument gives
the Lipschitz property
\[
 r=r'\bmod 2^h\quad\Longrightarrow\quad
 f(r)=f(r')\bmod 2^h,\qquad 1\le h\le b-1 ,
\]
using the even factor \(r+r'\) in the square difference.
Both coordinates have period \(N\). Below, fractions of
hits are always relative to \(R\). Intersect each coset
with the required parity first, dropping empty intersections.

For a coset \(C\), the allowed \(a\) over a given \(r\)
are either empty or one class modulo \(2^{c-1}\), where
\(1\le c\le b\) is fixed by its vertical subgroup. On its
domain in \(r\), this class is an affine map into
\(\mathbb Z/2^{c-1}\). Define
\[
 S_C=\{r\in R:(f(r),r)\in C\}.
\]
Equivalently the affine map agrees with the graph at
precision \(c\), meaning \(n=s\bmod 2^c\).

**Intersection rule.** A nonempty \(S_C\) is one residue
class in \(r\), or two classes of the same modulus. Its
fraction for \(c\ge2\) is at most
\(2^{1-\lfloor c/2\rfloor}\).

For \(c=1\) the domain itself is the answer. A singleton
is one class modulo \(N\). Otherwise choose \(r_0,r_1\)
among the hits minimizing \(h=v_2(r_1-r_0)\). Write
\(d=r_1-r_0,\ e=f(r_1)-f(r_0)\) using integer lifts.
All hits belong to \(r_0+d\mathbb Z\bmod N\). On this
entire class the coset contains
\((f(r_0)+et,r_0+dt)\) for every integer \(t\).
In the polynomial in \(t\) for \(n-s\), the constant
and the value at one vanish modulo \(2^c\). The quadratic
coefficient \(4e^2+d^2\) has valuation \(2h\) by the
Lipschitz property. Thus the exact remaining test is
\[
                 2^{2h}t(t-1)=0\bmod 2^c .
\]
If \(h\ge\lfloor c/2\rfloor\), every \(t\) works, giving
one class modulo \(2^h\). Otherwise the two possibilities
are \(t=0,1\bmod 2^{c-2h}\), giving two classes modulo
\(2^{c-h}\). Their combined fraction \(2^{2-c+h}\) is
at most \(2^{1-\lfloor c/2\rfloor}\). This also shows
directly why the graph is affine on each permitted
\(r\bmod 2^m\) at full precision.

## Two binary tests

The cases \(b=2,3\) require one nonempty piece. Assume
\(b\ge4\) and write \(v=N/2\). For any mask \(F\) put
\[
 H_F(r)=F(f(r),r)+F(f(r)+v,r)\pmod 2 .
\]
The target gives one everywhere. For \(c<b\) a coset
contains the vertical shift \(v\), so \(H_C=0\). For
\(c=b\), call the coset thin. Its vertical sections are
singletons and the support of \(H_C\) is the agreement
set \(S\) after projecting the output \(a\) down one
bit. The intersection rule applies at \(c=b-1\), by
enlarging \(C\) with the vertical shift \(v\).

For odd \(b\), the resulting fraction is at most \(1/Z\).
The support of an XOR is contained in the union of the
supports, giving the required \(Z\) terms.

### Even precision

For \(b=2m\) put \(d=2^{m-1}\). The chord through two
successive target points with step \(d\) misses the third
point by exactly the top bit.
\[
          2f(r+d)-f(r)=f(r+2d)+v\bmod N.                 \tag{1}
\]
Indeed the quadratic coefficient along the chord has
valuation \(2m-2\), so the second difference has valuation
\(2m-1=b-1\). At fixed \(r+2d\), the difference of two
heights is twice the difference of their \(a\)'s times an
odd unit. This proves (1). Use the additional binary test
\[
 D_F(r)=F(f(r),r)+F(f(r+2d)+v,r+2d)\pmod 2 .
\]
Again the target gives one everywhere. For every coset the
sum of the two support fractions is at most \(2/Z\).

* For a thin coset let \(S=\operatorname{supp}H_C\).
  The fraction for \(D_C\) is at most the fraction for
  \(S\). Indeed its first endpoint counts exact hits and
  its translated second endpoint counts the partner hits.
  The two kinds of hits are disjoint before translating.
  This suffices when the fraction for \(S\) is at most
  \(1/Z\). Above that threshold the intersection rule at
  \(c=2m-1\) forces one entire class modulo \(d\). Two
  classes would have combined fraction at most \(1/Z\),
  and any finer single class has the same bound. On the
  full class the affine output agrees with \(f\) modulo
  \(v\). Doubling its step from \(r\) to \(r+d\) therefore
  gives \(2(f(r+d)-f(r))\bmod N\). By (1) the two queried
  points differ by a direction of \(C\). Both are outside
  on the other classes, so \(D_C=0\) everywhere. The
  fraction for \(H_C\) alone is then \(2/Z\).
* For \(c<b\), the support of \(D_C\) is the symmetric
  difference of \(S_C\) and its translate by \(-2d\).
  If their class modulus is at most \(2^m\), this is
  empty. Otherwise each of the at most two classes has
  fraction at most \(2^{-m}\). Including both translates
  gives at most \(4\cdot2^{-m}=2/Z\), and \(H_C=0\).

The target has total test weight two. Since each test is
binary linear, summing the support bounds proves the sharp
lower bound \(Z\), including the even case.

## An extension inside the physical cut

Fix an odd \(W\) and a residue for each coordinate modulo
\(W\). Suppose all \((a,r)\bmod 2N\) occur in the physical
region on this odd class. Allow each piece to be the
intersection of the region with a translate of a full-rank
lattice whose two Smith invariants each have odd part
dividing \(W\). This includes fixing both coordinates
modulo \(W\). Lower rank lattices, including exact linear
equations, are also allowed. The claim applies even if
equality is required only on this physical odd class.

In coordinates on the odd class, full-rank lattices reduce
to dyadic index by Smith normal form. A piece containing
\(N\mathbb Z^2\) in its direction lattice descends to the
finite proof, because the coordinate change is affine and
invertible modulo \(N\). For any other nonempty piece one
Smith invariant is divisible by \(2N\), or the lattice has
smaller rank. Hence every point in the piece satisfies a
primitive row
\[
                  ua+wr=c_0\bmod 2N
\]
with at least one odd coefficient. The row transfers back
from the odd class since \(W\) is invertible modulo \(2N\).

For each test endpoint modulo \(N\), take a uniform one of
its four lifts modulo \(2N\), with any fixed physical
representative for that lift. This is a counting device.
Use the same representatives for all pieces in each test.
The target is constant over the lifts. A primitive row
accepts at most half the lifts, and then only if it already
matches modulo \(N\). Over \(r\in R\) that match has fraction
at most \(1/Z\) on either the target or its partner. For
odd \(u\) this is the full-precision intersection rule for an
affine graph. For even \(u\) the coefficient \(w\) is odd
and the Lipschitz property makes \(uf(r)+wr\) injective
modulo \(N\) on \(R\). The constant partner shift and
translation of \(r\) preserve these bounds.

Each endpoint thus costs at most \(1/(2Z)\) in expectation
for a finer piece. This gives \(1/Z\) for the two endpoints
at odd precision or \(2/Z\) for the four counted with
multiplicity at even precision. The same lower bounds follow
by averaging the binary tests. The contained partition is
still available on restricting the physical region.

For the [whole-wheel heights](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
let \(A=2^{K/2-6}\), \(K=166490646\), and \(Y=y/2-1\).
Both actual input cuts contain the annulus
\[
                5A^2\le n<21A^2<2^{K-7}<Y/3 ,
\]
since \(y>2^{K-4}\). The box \(A\le a,r<2A\) lies in
this annulus and realizes all the required classes by CRT
whenever \(2^bW\le A\). Even \(W=3M<2^{47695}\) allows
every \(b\le83{,}197{,}622\), including the first block.
The reflected height \(Y-3n\) simply permutes the labels
modulo \(2^b\). This physical statement concerns one input
cut before imposing an exact height partner or address.

## Joint height and address masks

In addition to \(n=s\bmod 2^b\), prescribe
\[
 E(a,r)=r(r+4a+1)/2-2a^2-a=t\bmod 2^l .
\]
A zero precision omits that condition. Use the coordinate
periods of both tests together. The exact number of affine
cosets in a binary sum is
\[
 \begin{cases}
  2^{\max(0,\lfloor b/2\rfloor-l-1)}, & b>l,\\
  2^{\max(0,\max(1,\lfloor l/2\rfloor)-b)}, & l\ge b,\ l\ge1,\\
  1, & l=b=0 .
 \end{cases}                                                     \tag{2}
\]
The following differences explain the asymmetric cost of
the two slices. At fixed \(r\), differences in \(E\) are
the \(a\)-difference times the odd unit
\(2r-2(a+a')-1\). At fixed \(a\) a change \(r\mapsto r+d\)
with \(h=v_2(d)\ge1\) changes \(E\) by
\(d(2r+4a+1+d)/2\), of valuation \(h-1\).

### More height bits

Let \(b>l\) and first assume \(b\ge2\). On the height graph
\(a=f(r)\), a same-parity difference of valuation \(h\)
in \(r\) changes \(E\) by a number of valuation \(h-1\),
as the change due to \(a\) is divisible by \(2^h\).
Here \(f\) is extended periodically if \(l+1=b\), when
the joint \(r\)-period doubles. Consequently the \(2^l\)
allowed classes of \(r\bmod 2^{l+1}\) map bijectively
to the \(2^l\) address labels. Fixing one label restricts
the graph to one such class and fixes \(a\bmod 2^l\).

When \(l+1\le m\), restrict the previous tests to this
class. Each support fraction increases by at most \(2^l\).
The partner and the translated endpoint stay in the slice
since \(v\) is divisible by \(2^l\) and the step in the
second test is \(2^m\). Thus the lower bound is \(Z/2^l\).
The same restriction applies to the physical averaging.
The contained partition uses exactly these remaining
classes modulo \(2^m\). For \(l+1>m\) just one graph
piece remains on the prescribed class. At \(b=1,l=0\)
the test itself is a single parity class.

### At least as many address bits

Let \(l\ge b,\ l\ge1\). Now the parent has \(a\bmod 2^l\)
and \(r\bmod 2^{l+1}\). There is a unique solution
\(a=g(r)\) of the address condition for every \(r\).
For distinct \(r,r+d\) with \(h=v_2(d)\ge1\), the two
difference formulas give
\[
 v_2(g(r+d)-g(r))=h-1 .
\]
The change in \(n\) due to \(a\) has valuation \(h\),
and that from \(r^2\) has valuation at least \(h+1\).
Opposite parities have opposite height parity. Thus
\(n(g(r),r)\) permutes the classes modulo \(2^b\).
Let \(R_*\) be the unique selected class of \(r\bmod 2^b\)
in this parent, including every \(r\) when \(b=0\).
Put \(m_*=\max(1,\lfloor l/2\rfloor)\) and
\(Z_*=2^{\max(0,m_*-b)}\).

Intersect a coset with \(R_*\) and let its vertical
sections prescribe \(a\bmod 2^c\) for \(0\le c\le l\).
For \(c=0\) the agreement set with the target is the
whole domain of the coset. For \(c\ge1\) repeat the
minimum-difference argument, using \(u=g(r_1)-g(r_0)\)
and \(d=r_1-r_0\) for two hits. Along the chord the
quadratic coefficient of \(E\) is
\[
                     C=d^2/2+2ud-2u^2 .
\]
The exact agreement test at \(r=r_0+dz\) is
\(Cz(z-1)=0\bmod 2^c\), an integer condition even
when \(C\) is a half-integer.

* For \(h=v_2(d)\ge1\), write \(d=2^hD\),
  \(u=2^{h-1}U\) with \(D,U\) odd. Then
  \(C=2^{2h-1}(D^2+2UD-U^2)\) has valuation \(2h\).
  Hence either one class modulo \(2^h\) occurs when
  \(h\ge\lfloor c/2\rfloor\), or two classes modulo
  \(2^{c-h}\) otherwise.
* For \(h=0\), possible only at \(b=0\), twice \(C\)
  is odd. Exactly \(z=0,1\bmod 2^{c+1}\) work. These
  two classes occupy fraction \(2^{-c}\) of all \(r\).

In particular the agreement fraction in \(R_*\) is at
most \(\min(1,2^{b-\max(1,\lfloor c/2\rfloor)})\).
The same chord with step \(2^{m_*}\) shows that the
target is affine on each permitted class modulo
\(2^{m_*}\). If the height already imposes a finer
class, use that class instead. This gives \(Z_*\) pieces.
For \(1\le l\le3\) the only nontrivial case is \(b=0\).
One coset would have to be the entire graph, which
the mixed-parity bound excludes. Two pieces suffice.

For \(l\ge4,\ b<m_*\) use \(H\) with \(g\) in place
of \(f\) and vertical shift \(v_*=2^{l-1}\). Again
only thin sections survive, with support measured at
\(c=l-1\). For odd \(l\) this gives fraction at most
\(1/Z_*\). For even \(l=2m_*\) use also \(D\) with
\(d_*=2^{m_*-1}\) in place of \(d\). The valuation
of \(2C\) on that chord is \(l-1\), and the odd
factor in the \(a\)-difference of \(E\) gives
\[
         2g(r+d_*)-g(r)=g(r+2d_*)+v_*\bmod 2^l .
\]
At \(c=l-1\) any thin term with \(H\)-fraction above
\(1/Z_*\) must agree on one entire class modulo
\(d_*\). Indeed the two-class fraction for \(h\ge1\)
is \(2^{b+1-c+h}\) with \(h\le m_*-2\), and the
mixed-parity fraction is only \(2^{-c}\). The full
class makes \(D\) vanish by the doubled chord. For
every other thin term the \(D\)-fraction is bounded
by the \(H\)-fraction as before. A wider term has
zero \(H\), and its translated symmetric difference
vanishes for class modulus at most \(2^{m_*}\).
Otherwise at most four classes of fraction at most
\(2^{b-m_*-1}\) occur. This proves the weight bound
\(2/Z_*\) per term and completes (2).

### Physical averaging for the address parent

Use the same odd class and lattice assumptions as above.
Require representatives of every pair of residues modulo
\((2^{l+1},2^{l+2})\) in \((a,r)\), one extra bit on
each coordinate. The annulus above suffices whenever
\(2^{l+2}W\le A\). The nontrivial test is for
\(l\ge4,\ b<m_*\). At \(1\le l\le3,\ b=0\) the same
averaging argument below works with a single test
\(F(g(r),r)\) for a finer piece, and a single piece
descending to the parent is already excluded there.

Write \(B=2^l\mathbb Z\times 2^{l+1}\mathbb Z\).
On the chosen odd class any lattice failing to contain
\(B\) in its directions has a primitive Smith row
\(ua+wr=c_0\) whose modulus fails to annihilate \(B\).
For lower rank use an exact row. Truncate that row
to one bit beyond the largest precision annihilating
\(B\). Half the lifts of any matching parent endpoint
then fail the extra bit. The parent row itself hits
at most \(1/Z_*\) of the graph or its vertical partner.

* For odd \(u\) the parent modulus is \(2^l\), giving
  an affine graph.
* For \(v_2(u)=1\) the parent modulus is \(2^{l+1}\).
  The row fixes the parity of \(r\). On that parity
  divide by two to obtain one affine value of \(a\)
  modulo \(2^l\).
* For \(4\mid u\) the parent modulus is \(2^{l+1}\)
  and \(w\) is odd. The map \(ug(r)+wr\) is injective
  modulo \(2^{l+1}\), since for a same-parity difference
  of valuation \(h\) the change in \(ug\) is divisible
  by \(2^{h+1}\). Opposite parities remain distinct.

Thus each endpoint of a finer piece has expected weight
at most \(1/(2Z_*)\). The same two tests recover the
finite lower bound throughout this physical cut.

For exact sums on arbitrary binary weights the same term
bound applies to adaptive affine sum queries. Follow the
all-zero reply path. The target functional must vanish on
the common kernel of those queries, hence lies in their
binary span. This does not bound a method that only works
on the particular fixed coefficients of the theta product.
The argument is a paper calculation with no new timing run.

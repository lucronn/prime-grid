# Geometric cancellation at one sampled anchor

## Question and controls · 2026-12-19

Can a ratio for the Euler marker compute the [wide
row](prime_moment_row.md) by using only a few initial
or boundary values? Test the unweighted factor, each
of the three field phases, and the combined nine-byte
reply. Count the required coefficients on the finite
prefix. Allow the transpose of the Euler recurrence
to use lags chosen after seeing the whole draw. For
the physical test count **nonzero** off-row inputs
at the same anchor, with no independence assumption
on these inputs. A forward shortcut must also supply
its initial values within the acquisition budget.

### Orientation and finite addresses

Write \(X=2^{2k},\ k=166096404,\ n=2^{24}\),
\(Q=n-1,\ l=13987640,\ D=s/24\) and
\[
       M=(A+(l-1)s-7)/24,\qquad y=w^D,\qquad
       E(w)=\prod_{j\ge1}(1+w^j).
\]
The labels are seven modulo 24. The wide law gives
\(X/(32n)-m<s<X/(16n)\). In particular
\[
           l+11n < M/D < 2^{30}.
\]
Euler and Jacobi give, over the binary field,
\[
 E^7=E^4E^3=\sum_{j\in\mathbb Z,\,v\ge0}w^{4P_j+v(v+1)/2},
 \qquad P_j=j(3j-1)/2 .
\]
Indeed \(24(4P_j+v(v+1)/2)+7=
4(6j-1)^2+3(2v+1)^2\). The positive first
coordinates prime to six occur exactly once as
\(|6j-1|\). This is the [ordinary Euler
marker](quadratic_line_radius_strip_singular_euler_section.md).

Use \(R=\mathbb F_2[T]/g(T)\) with the degree-72
polynomial of the row and put \(\lambda=T^{-1}\).
Define \(G_l(t)=\sum_{i<l}t^i\) and
\[
 F(w)=E(w)^7 G_l(\lambda y),\qquad
 f_j=[w^{M-jD}]E^7,\qquad F_h=[w^h]F .
\]
Negative addresses read zero. The normalized row
reply is \(T^{l-1}F_M\), since the Euler addresses
are in reverse order. The individual phases use
\(\lambda=\beta^{-e},\ e=1,3,5\). Use \(\lambda=1\)
as a separate control. All formulas below are on
ordinary finite prefixes, before any circular wrap.

## Exact boundary costs

### Removing whole Euler factors

For a scalar phase of order \(q\), put
\[
 C^{(q)}=E^7/(1+y^q),\qquad
 c_j^{(q)}=[w^{M-jD}]C^{(q)}
          =\bigoplus_{v\ge0} f_{j+vq}.
\]
This deletes just the factor of index \(qD\) from
one Euler copy. The orders are \(1,Q,Q/3,Q/5\),
respectively. For the combined reply take \(q=Q\).
Every finite subproduct of ordinary Euler factors
divisible by \(1+\lambda w^D\) at a scalar phase
also contains \(1+w^{qD}\) as a divisor. Write
\(D=2^a D_o\) with \(D_o\) odd. A denominator
root of order \(qD_o\) exists by lifting a unit
exponent modulo \(q\) to a unit modulo \(qD_o\).
It has multiplicity \(2^a\). Every ordinary factor
vanishing there has index divisible by \(qD_o\),
so it supplies the same multiplicity at all roots
of order dividing \(qD_o\). This is the [forced
factor argument](quadratic_line_radius_strip_singular_cancel_euler.md).
Here the prefix reaches well past \(qD\).

Since \((1+\lambda y)G_q(\lambda y)=1+y^q\),
\[
       F_M=\sum_{j<q}\lambda^j
                 (c_j^{(q)}+\lambda^l c_{j+l}^{(q)}).       \tag{1}
\]
The two intervals of powers cancel exactly on
their intersection. This leaves \(2\min(q,l)\)
different binary prefix symbols, all in range.
At \(q=1\) these are just two ordinary prefix
parities. At \(q=Q\) there are \(2l\), and
\(c_j^{(Q)}+c_{j+Q}^{(Q)}=f_j\) at each \(j<l\).
For every order expansion of the prefix symbols
and cancellation of equal addresses return exactly
the \(l\) original labels. No pre-row tape values
need to be generated if these cancellations are
performed symbolically.

### A degree-72 denominator and two small blocks

Put \(B(y)=g(y)\), of constant coefficient one.
The reciprocal direction is fixed by the choice
\(\lambda=T^{-1}\), since \(B(\lambda^{-1})=0\).
In \(R[y]\) form
\[
 U(y)=\frac{B(y)}{1+\lambda y}=\sum_{i=0}^{71}u_i y^i,
 \qquad
 C(w)=\frac{E^7}{B(w^D)},\qquad c_j=[w^{M-jD}]C .
\]
The \(u_i=\sum_{h=0}^i B_h\lambda^{i-h}\) are
a binary basis of \(R\) by triangularity in
\(1,\lambda,\ldots,\lambda^{71}\). This also
follows from invertibility of \(T\) and the
degree of \(g\), without treating \(R\) as a field.
The exact expression is
\[
        F_M=\sum_{i=0}^{71}u_i(c_i+\lambda^l c_{l+i}).        \tag{2}
\]
Thus **144 individual binary boundary coefficients**
suffice. All 144 are required if access is to the
individual \(c_j\) on an arbitrary binary tape.
Indeed \(c_j+\sum_{i=1}^{72}B_i c_{j+i}=f_j\) is an
invertible triangular transformation of the finite
tape, and every displayed column is nonzero.
For one scalar phase its minimal polynomial gives
the same argument with two blocks of 24. This
improves the interface in (1). A related binary
denominator was used in the [lifted cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgelift.md).

The extent of possible state reuse is exact.
Put \(L_j=\sum_{i<72}u_i c_{j+i}\). Then
\[
        L_j+\lambda L_{j+1}=f_j,\qquad
        F_M=L_0+\lambda^l L_l .
\]
One can initialize the 72 trailing bits to **any**
values, including all zero, and solve back over just
the \(l\) original slots. The homogeneous contribution
to \(L_0\) cancels the boundary contribution exactly.
The resulting recurrence still injects every \(f_j\)
once. More generally any stored states from labels
strictly beyond the row drop out. Overlapping rows
can share their common interior after one response
is known, as in the [translated answer
identity](prime_moment_row.md). Neither boundary
initialization nor that identity supplies the first
response.

## Transposing the Euler recurrence

For \(t=\lambda w^D,\ l=8a\) the proposed factorization
gives
\[
 F=(E(1+t))^7 G_a(t)^8,\quad
 E(1+t)F=E(w^8)(1+t^l),\quad EF=E(w^8)G_l(t).             \tag{3}
\]
The right sides are explicitly supported on shifts
of eight times pentagonal numbers. At \(M\), which
is odd since the last label is \(-1\bmod16\), both
right sides vanish. Reading the left sides remains
necessary. The following finite obstruction permits
any linear combination of the equations \(EF\) at
addresses \(M-h,\ 0\le h\le M\). It includes
preconditioning by rational functions of \(w^D\)
regular at zero, arbitrary windows on the same
stride, and both forms of (3). A strided series
has at most \(1+\lfloor M/D\rfloor\) relevant lags.

Allow a binary-linear endomorphism \(H_h\) of the
72-bit space for each lag, chosen even after seeing
the draw. Normalize \(H_0=I\), necessary up to an
invertible output map when solving this system for
the whole word \(F_M\) from earlier words. The left
side is
\[
        \sum_{h,j} H_h F_{M-h-P_j},\qquad P_j+h\le M .       \tag{4}
\]
The \(h=0\) column at \(M-P_j\) can change only if
another lag satisfies \(P_j-P_b=h>0\). Such pairs
obey
\[
                  (j-b)(3(j+b)-1)=2h .
\]
There are at most \(2\tau(2h)\) choices by signed
divisors. The bound \(\tau(z)\le16z^{1/3}\) for all
positive \(z\) follows from \(a+1\le p^{a/3}\)
for \(p\ge 8\) and \(a+1\le2p^{a/3}\) for
\(p=2,3,5,7\). The second follows by checking
\(a=0,1,2,3\) at \(p=2\) and then using the
decreasing ratio. As \(2M<X\), every added lag
can change fewer than \(2^{110730942}\) such columns.
Even \(2^{53854500}\) arbitrary nonzero lags
can change fewer than \(2^{164585442}\).

For the stride case alone take
\(1\le j\le 2^{k-4}\). Then \(24P_j<9X/64\).
Even removing every collision with any other
pentagonal exponent through \(M\) modulo \(D\)
costs fewer than \(2\cdot 2^{30}2^{110730942}\)
indices. The factor two allows either order of
the pair. Remove also multiples of \(D\) among
the \(P_j\), already covered by collisions with
zero. More than \(2^{166096399}\) distinct
off-row words survive in (4). Their underlying
shifted label rows are disjoint, since their
offsets are different modulo \(D\). The same
column count applies to the scalar and unweighted
recurrences. The earlier [off-progression
count](quadratic_line_radius_strip_singular_cancel_euler.md)
concerned a single recurrence equation.

### Many surviving words are nonzero on the same draw

For the combined reply restrict to the fixed set
\[
          1\le j\le2^{k-4},\qquad 2W\mid j,
\]
where \(W\) is the odd primorial with 1,510,927
bits. There are at least \(2^{164585472}\) such
indices. For any one of them replace the origin
by \(A_0-24P_j\). This change is fixed independently
of both draws and preserves the wheel units because
\(W\mid P_j\). The shifted labels exceed
\((3/4-9/64)X>X/2\), including the small interval
extensions in the [smoothed pair bound](prime_moment_row.md).
The odd wheel and the step, the anchor length, the
slope law and every gap are unchanged. The GRH
endpoint and logarithm bounds use only \((X/2,X)\).
The ordinary false-mark bound uses the same interval,
unit classes and anchor length. These auxiliary labels
do not need the trace proof or a digit-count guarantee.

Therefore, under the row's Dirichlet GRH assumption,
each \(F_{M-P_j}\) has probability above .56 of
being nonzero because one to three genuine primes
with no extra mark suffice. The same degree-two minorant
and the directed pair upper apply. This statement
uses the complete 72-bit word. It need not hold for
an individual phase or the untwisted parity.

Let \(V\) be the fraction of these words that are
nonzero. Since \(0\le V\le1\) and \(\mathbb EV>.56\),
\[
             \Pr(V\ge .01)>(.56-.01)/.99>.55 .
\]
On this **same event**, remove all stride collisions
and every column changed by any chosen set of at
most \(2^{53854500}\) nonzero lags. What remains
exceeds
\[
 .01\,2^{164585472}-2^{110730973}-2^{164585442}
                       >2^{164585464}.
\]
These are distinct, genuinely nonzero 72-bit
source words with unchanged coefficient \(I\),
on disjoint shifted rows at one sampled anchor.
The bound holds for every allowed transpose there.
It needs no union bound over lag choices. Even
one bit per surviving word at 320 decimal GB/s
exceeds \(2^{164585397}\) years on this event.

The result prices explicitly reading these sources,
even granting their values and a list of nonzeros.
It does not bound an implicit sum over distinct
addresses, a dense polynomial specified by a short
formula, or a recurrence with a different state.
The individual nonzero terms may still cancel in
the final sum. An algorithm expanding (4) explicitly
and aborting whenever this cost exceeds one year
can finish on less than .45 of individual draws. The original
17,026,668–18,361,533 seconds of acquisition time
already include all generation, checking and
retries after reserving the primary and signed replay.
There is no measured forward speedup or new prime.

### Taking a fixed common section first

The same explicit-input obstruction applies if the
algorithm first keeps the residue of \(M\) modulo a
fixed \(1\le c\le2^k\), compresses the indices and
uses an Euler denominator on the compressed series.
This covers the common \(m/24\) section. Grant the
entire new right side for free. A coefficient
equation at the original index \(M\) now has shifts
\(cP_j\) from \(E(w^c)F\). Put \(b=\lceil\log_2 c\rceil\)
and restrict the good indices to multiples of \(2W\)
through \(2^{k-4-\lceil b/2\rceil}\). There are at
least \(2^{a_b}\) such indices, with
\[
        a_b=164585472-\lceil b/2\rceil .
\]
Again \(24cP_j<9X/64\). A lag \(h\) can collide
only if \(c\mid h\), when there are fewer than
\(2^{d_b}\) collisions, with
\(d_b=110730942-\lfloor b/3\rfloor\), by the
same divisor bound on \(2h/c\). Since
\(a_b-d_b>26000020\) through \(b=k\), even
\(2^{26000000}\) nonzero lags and all stride
collisions together leave over \(2^{81537262}\)
nonzero sources with probability above .55.
This holds for each compression fixed before the
draw. The calculation gives no simultaneous event
over an adaptive choice of section scale.

### Small independent checks to run

Use the degree-eight three-orbit field of the
[row controls](prime_moment_row.py), \(Q=255\),
\(l=80,\ D=8,\ M=8(2Q+l)+3\). Form \(E\) by
the pentagonal exponents and independently build
\(E^7\) by positive odd norms. For each phase
including one, compare (1), (2) with the appropriate
degree, and (3) through \(M\) with direct row sums.
Try both zero and arbitrary trailing blocks, and
drop the last boundary term as a negative control.
For lags \(1,2,D,2D,7D\) enumerate the collisions
and compare with the signed divisors. The toy bound
on the number of collisions need not be small.
These are proposed controls. This note is analytic
and used no computation runs.

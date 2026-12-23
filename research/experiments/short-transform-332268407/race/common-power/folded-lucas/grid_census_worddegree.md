# Scattered Boolean monomials in the rotation–tripling test

For every prize-size exponent in the archive, a nonzero null vector
in the [binary determinant test](grid_census_wordtest.md) with
multiplier 3 or 6 requires **multilinear degree at least 10,522**.
This excludes sums over a field of characteristic two of arbitrary
functions of up to 10,521 bits each, at any spacing, with any number
of terms. The restriction is on the resulting function's degree.
Products or nonlinear compositions can have much higher degree.

The proof gives an obstruction to one way of compressing the test.
It eliminates zero new candidates. The [replay](grid_census_worddegree.py)
checks small instances of the induction and a sharper degree-four
result at small exponents.

## The bound

Let \(M=2^p-1\), for an odd prime \(p\ge5\), and let \(a=3\) or \(6\).
If
\[
                         p>3d^2+6d,
\]
every degree-at-most-\(d\) multilinear function over a field of
characteristic two invariant under \(x\mapsto ax\bmod M\) on
\(1,\ldots,M-1\) is constant. The rotation sum in the determinant
kills any constant witness since \(p\) is odd. For \(d=10{,}521\)
the threshold is 332,137,449, below the archive's minimum possible
exponent 332,192,807.

Number bits from zero, least significant first. Define
\[
 B_d=3d(d+1)/2,\qquad A_d=B_d+d.
\]
We will prove the following local statement for ordinary integers.
If \(c\in\{0,1,2\}\) and
\[
 P(x)=Q(3x+c),\quad 0\le x<2^b,
 \qquad \deg P,\deg Q\le d,
\]
where \(P\) takes \(b\) bits and \(Q\) takes \(b+2\) bits, then
\(P\) ignores every bit in \([A_d,b-B_d)\).

To deduce the bound, take any nonempty support \(S\) of a nonzero
coefficient and fix \(i\in S\). Rotate a pair of consecutive zero
guards to the two highest positions. On the other \(b=p-2\) bits,
tripling has no modular wrap. For 6, follow tripling by one rotation.
The two constant words can be fixed by the map, so invariance extends
to the all-zero input. Rotation commutes with multiplication modulo
\(M\) and preserves degree. We therefore have the local identity with
\(c=0\) for every such placement of the guards.

There are \(p-2-A_d-B_d\) placements putting \(i\) in the ignored
interval. Each other member of \(S\) spoils at most two by hitting
a guard. The stated bound gives more than \(2(d-1)\) placements.
One keeps all of \(S\) and forces the coefficient to vanish by
uniqueness of multilinear expansion. This is a contradiction.

## Two elementary facts used by the local proof

**One residue class suffices.** A degree-at-most-\(h\) multilinear
polynomial on \(m\ge3h+2\) bits that vanishes on all integers in
one residue class modulo 3 vanishes everywhere. Complementing the
odd-indexed bits turns the integer condition into one on Hamming
weight because \(2^i\equiv(-1)^i\bmod3\). For \(h=0\) the claim is
immediate. Compare the restrictions to any pair of coordinates set to
\(01\) and \(10\). Their difference has degree at most \(h-1\) and
vanishes on one weight class on \(m-2\) bits. By induction the
restrictions coincide. Thus the polynomial is symmetric and is a
linear combination of elementary symmetric polynomials of degrees
\(0,\ldots,h\). On weights \(s+3j\), \(0\le j\le h\), for the given
\(s\in\{0,1,2\}\), their evaluation matrix has entries
\(\binom{s+3j}{k}\). Its integer determinant is
\(3^{h(h+1)/2}\), by the Vandermonde formula and the leading
coefficients \(1/k!\). This determinant is odd.

**Three consecutive intervals suffice.** For \(d\ge1\) put \(m=3d\)
and \(U=2^m\). A degree-at-most-\((d-1)\) function of \(0\le u<U\)
which depends only on \(r=\lfloor(3u+c)/U\rfloor\) is constant.
The cuts \(a_1=\lceil(U-c)/3\rceil\) and
\(a_2=\lceil(2U-c)/3\rceil\) lie on opposite sides of \(U/2\).
Each is odd or twice an odd number because
\(3a_i-iU\in\{-2,-1,1,2\}\). In each half fix the highest bit,
and for an even cut also fix the lowest bit to zero. The two pieces
in this subcube each have odd size. Indeed the lower piece has size
\(a_i-(i-1)U/2\), halved for an even cut. There are at least
\(m-2\ge d\) free bits, so the sum of the polynomial over the subcube
is zero. This equates the two values across each cut.

## Proof of the local statement

Induct on \(d\), starting with constants. Assume the target interval
is nonempty. Put \(m=3d,\ U=2^m,\ n=b-m\) and split
\[
 x=u+Uz,\qquad 3u+c=w+Ur,\qquad 0\le u,w<U.
\]
The map \(u\mapsto w\) is a permutation. Write \(P_u(z)=P(u+Uz)\)
and \(Q_w(y)=Q(w+Uy)\), so \(P_u(z)=Q_w(3z+r)\). Set
\[
 A=A_{d-1},\quad N=n-B_{d-1},\quad L=N-m,\quad K=2^A.
\]
The target bits of \(x\) correspond to bits \([A+1,L)\) of \(z\),
since \(A_d=A+m+1\) and \(B_d=B_{d-1}+m\).

**Removing dependence on the incoming carry.** For any two low words
\(u,u'\) with the same carry \(r\), the sums \(P_u+P_{u'}\) and
\(Q_w+Q_{w'}\) have degree at most \(d-1\) in the remaining bits.
The induction hypothesis makes \(P_u+P_{u'}\) independent of bits
\([A,N)\) of \(z\). For two words \(z,z'\) differing only there,
\(P_u(z)+P_u(z')\) thus depends on \(u\) only through its carry.
Its degree in \(u\) is at most \(d-1\), so the three-interval fact
makes it a constant \(G(z,z')\) across all \(u\).

For each \(r=0,1,2\), the corresponding values of \(w\) are exactly
one residue class modulo 3 in \([0,U)\), since
\(w+Ur=3u+c\). On that class
\[
 Q_w(3z+r)+Q_w(3z'+r)=G(z,z').
\]
The left side has degree at most \(d-1\) in \(w\). The residue-class
fact extends this equation to all \(w\), for each of the three \(r\).

**Consecutive differences.** Fix any \(w\) and write
\(F(y)=Q_w(y)+Q_w(y+1)\). Comparing the last equation for successive
\(r\) shows that \(F(3z)\) and \(F(3z+1)\) each ignore bits
\([A,N)\) of \(z\). Fix the bits above that interval, so \(z\)
ranges over a block \([q2^N,(q+1)2^N)\). On the corresponding block
\[
                  3q2^N\le y<3(q+1)2^N
\]
the values of \(F(y)\) at \(y\equiv r\bmod3\), \(r=0,1\), depend
only on \(s=y\bmod K\) and \(r\). Indeed \(z\bmod K\) is determined
by \(3z+r\bmod K\). Write these values as \(D_{s,r}\).

Split the \(y\)-block into three aligned blocks of length \(2^N\).
In any one fix the bottom \(L\) bits to a value less than \(2^L-1\).
Then \(y+1\) has identical upper bits to \(y\), making \(F(y)\)
degree at most \(d-1\) in the \(N-L=m\) free bits. Its value on
\(y\equiv0\bmod3\) is \(D_{s,0}\), hence it has that value throughout
by the residue-class fact. Choosing the low value \(s\) itself is
allowed since \(L>A\), and including residue 1 shows
\(D_{s,0}=D_{s,1}\) for every \(s\).

Consequently \(F(y)=D_{s,0}\) except possibly at \(y\equiv2\bmod3\)
with \(2^L\mid y+1\). These exceptions lie only at ends of aligned
blocks of length \(3\cdot2^L\). Inside each such block the difference
sequence has period \(K\). Summing two full periods cancels in
characteristic two, so \(Q_w(y)\) is constant on each residue class
modulo \(2K\) within the block. Toggling any bit of \(z\) in
\([A+1,L)\) keeps \(3z+r\) inside the same block and preserves its
residue modulo \(2K\). Thus \(P_u(z)=Q_w(3z+r)\) ignores all target
bits, completing the induction.

The replay checks the two elementary facts by binary elimination for
\(d=1,2,3,4\) and all incoming carries. It also checks the consecutive
differences step directly on synthetic blocks with \(A=d-1\),
\(L=A+2\), \(N=L+3d\), \(q=0\), for \(d=1,2,3\). The conditions on
\(F(3z)\) and \(F(3z+1)\) have ranks 6, 62 and 552 respectively.
Appending all claimed within-block period equations preserves each
rank.

## Sharper finite proof for degree four

For every prime exponent \(p\ge5\) the chosen multiplier needs a
nonzero binary witness of degree at least five. At \(p=23\) the
full nullity is 44 and the degree-four nullity is zero.

### Two bits that an invariant must ignore

Use a 15-bit input \(0\le z<2^{15}\) and its ordinary 17-bit product
\(3z\). Over \(\mathbb F_2\), suppose
\[
 P(z)=Q(3z),\qquad \deg P,\deg Q\le4
\]
where each argument denotes its bits, numbered from zero, least
significant first. Then **\(P\) ignores bits 8 and 9**.

The finite proof uses truth tables with one row per \(z\). Start with
all multilinear monomials through degree four in the output bits and
all such input monomials avoiding bits 8 and 9. Their combined rank is
4,044. Adding the 848 omitted input monomials raises the rank to 4,892.
Hence every added column is independent modulo all the initial columns
and the other added columns. In the relation \(P(z)+Q(3z)=0\), all 848
coefficients must vanish. The replay uses exact XOR elimination. Only
the last row below is needed for the proof.

| Degree bound | Input bits | Ignored indices | Initial rank | Full rank | Added columns |
|---:|---:|:---|---:|---:|---:|
| 1 | 3 | 2 | 6 | 7 | 1 |
| 2 | 7 | 4, 5 | 51 | 64 | 13 |
| 3 | 11 | 6, 7 | 459 | 561 | 102 |
| 4 | 15 | 8, 9 | 4,044 | 4,892 | 848 |

### From a guarded interval to arbitrary supports

Take \(p\ge17\). Rotate a 15-bit interval to positions 0 through 14.
Set the two positions on either side to zero. The guards can coincide
at \(p=17\). Fix every other bit arbitrarily. The input has the form
\(z+2^{17}u\), with \(u=0\) for \(p=17\) and otherwise
\(0\le u<2^{p-19}\). Tripling gives \(3z+2^{17}(3u)\), with no overlap
or wrap. This product is below \(M\), including at \(p=17\). For the
multiplier 6 follow this by a fixed rotation. Rotation commutes with
modular multiplication and preserves degree.

An invariant \(h\) therefore gives a local identity \(P(z)=Q(3z)\)
as above for every setting of the other bits. By uniqueness of
multilinear coefficients, after the guard bits are set to zero there
is no surviving monomial involving either interior bit. Equivalently,
for any nonempty support \(S\) of a nonzero coefficient of \(h\), each
\(i\in S\) must have another element of \(S\) at some displacement in
**each** of the following sets, modulo \(p\). The sets are the guard
locations relative to interior bits 8 and 9.
\[
 G_8=\{-10,-9,7,8\},\qquad G_9=\{-11,-10,6,7\}.
\]

For \(p>40\), draw one directed edge out of each \(i\) to a member of
\(S\) at a displacement in \(G_8\). A directed cycle of length at most
four is unavoidable. Its sum is at most 40 in absolute value and must
be zero modulo \(p\), hence zero as an integer. Equal numbers of
positive and negative steps give a negative sum. With unequal counts,
even two positive steps outweigh one negative step and two negative
steps outweigh one positive step. No such cycle exists.

### Small exponents

For \(p=17,19,23,29,31,37\) the replay enumerates every support of
size at most four containing position zero and checks both guards.
Translation covers all nonempty supports. Only \(p=23\) has survivors,
all translates \(S_r=r+\{0,3,10,13\}\). Write \(c_r\) for the
corresponding coefficients. Tripling the word with support \(S_r\)
activates exactly \(S_r,S_{r+1}\) among these monomials. Evaluating
invariance there cancels the constant and gives \(c_r=c_r+c_{r+1}\),
so every coefficient vanishes. For multiplier 6 the equation becomes
\(c_r=c_{r+1}+c_{r+2}\), forcing period three. Since 23 is coprime
to three, all coefficients are equal and thus zero.

For \(p=7,11,13\), direct elimination of the truth tables of
\(h(x)+h(ax\bmod M)\) on the full cube gives invariant dimension one
for each of \(a=3,6\). For \(p=5\) the chosen multiplier is 3 and the
dimension is two. The constant function and the degree-four indicator
of the nonconstant words span that space. Both restrict to constants
on the determinant's domain.

The proof concerns a binary witness for this particular test. Its
rank argument also works over extension fields of characteristic two.
Higher-degree features and other tests require separate analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_census_worddegree.py
~~~

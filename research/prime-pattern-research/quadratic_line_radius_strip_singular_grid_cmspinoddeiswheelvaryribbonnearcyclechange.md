# Exact lattice changes across a packet of coordinate keys

## Question and result · 2026-12-19

Compare the [compact congruence lattice](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md)
at two odd centers \(x,x'=x+\epsilon\) for the same label data.
Use the original integer coefficient coordinates at both centers,
before height scaling. The question is how many independent
congruences change and whether an exact basis can be transported.
For a control, translation by a multiple of \(2^b\) must preserve
the full lattice. A proposed update must give an integral basis
of the original index, passing all the translated conditions.

Take \(2b>d+1,\ 3b\le2d-1,\ d\ge b+3\), and write
\[
       \mu=2b-d-1,\qquad a=\nu_2(\epsilon),\qquad
       \lambda=b-a,\qquad 1\le a<b .
\]
Let \(\mathcal L_x\) have width \(w\), rank \(4w\). Then
\[
 \boxed{\displaystyle
 \log_2[\mathcal L_x:\mathcal L_x\cap\mathcal L_{x'}]
 =(w-1)(4\lambda-2)+\max(2\lambda-2,4\lambda-2\mu-4).}       \tag{1}
\]
The reverse index is the same. At width two the nearest distinct
dyadic keys have index **four**, with cyclic quotient. After a
common preprocessing, replacing one column gives an exact basis
at the other key. A single cubic formula below transports bases
over entire packets. Preprocessing can substantially increase
the real height, so a short equation still needs its own bound.

## Independent coordinates for the two tests

Work over \(\mathbb Z_2\). All lattice indices are powers of two,
so this determines the integer quotient. Put \(S=2^{d+1}\),
\(N=A-SD/P\), with \(P\) odd, \(A=-1\bmod2^d\), and use
the signed unit root \(3Y^2=N-4x^2,\ Y=1\bmod4\) at \(D=0\).
The positive-order rows in the compact test ignore the upper
mask argument at this precision. Denote by \(p_j\) the coefficient
of \(z^j\) in the root at \(x+z\). Write
\[
 \begin{split}
 F&=\alpha x+\beta x^2+(\gamma+x\delta)Y,\quad C=\gamma+x\delta,\\
 f_j&=[z^j]F(x+z,Y(x+z),D),\\
 p_2&=-2N/(9Y^3),\qquad g=-p_1/Y=4x/(N-4x^2),\\
 h&=p_2/(2Y)=-N/(N-4x^2)^2 .
 \end{split}
\]
Each of the four original coefficient polynomials has degree
below \(w\). Use the **whole** \(D\) coefficient of each \(f_j\),
including the previous block's contribution. At every degree the
diagonal change to \(f_1,f_2,f_3/2,f_4/2\) has determinant
\[
       (p_3^2-p_2p_4)/4=p_2^3/(8Y)=-A^3/(729Y^{10})
                    \quad\text{at }D=0 .
\]
It is a unit, and the full change is block lower triangular.
For each \(D\) degree below \(w\) the lattice is just divisibility
of \((f_1,f_2,f_3,f_4)\) by the following powers of two, listed
by exponent:
\[
    e=(3b,2b,b,1),\qquad
    e_*=(3b,2b,b+\mu+2,1+\mu) \quad\text{in the last block}. \tag{2}
\]
Indeed \(f_3=p_2(\delta+gC)\) and
\(f_4=gf_3-p_2^2 C/(2Y)\). The two terminal conditions
from the compact calculation require
\(\delta+gC=0\bmod2^{3b-d}\) and \(C=0\bmod2^{2b-d-1}\)
on the last original block at \(D=0\).
Contributions to \(f_3,f_4\) from earlier blocks are divisible
by \(2^d\), since the shift of the root starts at that precision.
This covers \(3b-d+1\le d\). Thus the same divisibilities
hold on the full jets in (2), in both directions.

## Translation and exact separation of the blocks

Set \(A_j=p_j/p_2\) for \(j\ge2\). Squaring the root gives
\[
 A_2=1,\quad A_3=g,\quad
 A_n=gA_{n-1}-h\sum_{j=2}^{n-2} A_j A_{n-j}\quad(n\ge4),
\]
and, for \(n\ge3\),
\[
 f_n=A_{n-1}f_3+
         \left(\sum_{j=2}^{n-2}A_j A_{n-j}\right)(f_4-gf_3).
\]
In particular \(f_5=(-g^2-h)f_3+2gf_4\). All the higher
coefficient functions are integral polynomials in \(g,h\).
Their dependence on \(D\) beyond the constant is a multiple
of \(2^{d+1}D\) since this holds for both \(g,h\).

Let \(T(D)\) send \(f_1,\ldots,f_4\) to the corresponding
coefficients at \(x'\), by
\[
               f'_i=\sum_{n\ge i}\binom ni\epsilon^{n-i}f_n .
\]
Convergence holds for \(a\ge1\). Work modulo \(D^w\), set
\(E=\operatorname{diag}(\epsilon^i)_{i=1}^4\), and put
\(U=E T(D) E^{-1}\). Each entry is integral. For \(i\le j\)
the leading term is \(\binom ji\), with the contribution
from each \(n\ge5\) carrying \(\epsilon^{n-j}\).
In particular
\[
 \nu_2(U_{12},U_{13},U_{14},U_{23},U_{24},U_{34})
                  =(1,0,2,0,1,2)                            \tag{3}
\]
componentwise at \(D=0\). For the fourth column the \(n=5\)
correction contains \(2g\), divisible by eight. At \(n=6\)
the first and third entries gain an extra factor of two from
the binomial. Terms with \(n\ge7\) contain \(\epsilon^3\).
These observations include \(a=1\).

Reverse the columns by \(J\) and put \(V=UJ\).
The four leading principal minors at \(D=0\) have valuations
\(2,1,2,0\). For the second the two products have valuations
one and two. For the third use the upper right entry of \(U^{-1}\),
which has valuation two by translation back through \(-\epsilon\).
The determinant is a unit since \(T=I\bmod2\) at \(D=0\).

Here are details justifying the separation even when an entry of
the normalized change has a very large denominator. Factor
\(V=L\Delta R\) by elimination, with unit lower and upper
triangular \(L,R\) and diagonal \(\Delta\). Use subscript zero
for evaluation at \(D=0\). Since \(V-V_0\) is a multiple of
\(2^{d+1}D\), each leading minor divided by its constant is
one modulo \(2^{d-1}D\). Consequently the same holds for
\(\Delta\Delta_0^{-1}\). The entries of \(L,R\) are ratios
of minors to a leading minor, so have valuation at least
\(-2\) and differ from their constants by multiples of
\(2^{d-3}D\). The constant inverses also have entries of
valuation at least \(-2\). For example the elimination row
of \(L_0^{-1}\) at position \(i\) annihilates columns
one through \(i-1\) with pivot coefficient one, so Cramer's
rule uses the leading minor of size \(i-1\). Transpose for
the upper factor.

It follows that
\[
 V=(L\Delta\Delta_0^{-1}L_0^{-1})\,V_0\,(R_0^{-1}R)
\]
has outside factors congruent to the identity modulo
\(2^{d-5}D\). Undoing \(J\) makes both outside factors
lower triangular. Undoing \(E\) and normalizing the jets
by (2) adds \(e_j-e_i-a(i-j)\ge0\) to the valuation
of each lower entry \(i\ge j\) between ordinary blocks.
On crossing to the last block one can lose at most
\(\mu+2\le d-5\). Thus both outside factors act by integral
automorphisms in the normalized coordinates. Their constant
blocks are identities. The Smith calculation splits exactly
into \(w-1\) copies of the constant change with weights \(e\)
and one copy with weights \(e_*\).

## Smith factors

In each normalized constant block the entry in position
\((4,3)\) is integral and the last two diagonal entries are
units. Eliminate \((4,3)\) by a row operation and divide
the diagonal units out. The resulting upper unipotent matrix
has entries \((12,13,14,23,24,34)\) with valuations
\[
 \begin{array}{c|rrrrrr}
 &12&13&14&23&24&34\\ \hline
 e&1-\lambda&-2\lambda&3-3\lambda&-\lambda&2-2\lambda&3-\lambda\\
 e_*&1-\lambda&\mu+2-2\lambda&\mu+3-3\lambda&
            \mu+2-\lambda&\mu+2-2\lambda&1-\lambda .
 \end{array}
\]
Write \(s_1\) for the negative of the least entry valuation
and \(s_{12}\) for the negative of the least valuation of
a two-row minor. They are
\[
 \begin{array}{c|cc}
      &s_1&s_{12}\\ \hline
 e&\max(2\lambda,3\lambda-3)&4\lambda-2\\
 e_*&\max(\lambda-1,3\lambda-\mu-3)&
                 \max(2\lambda-2,4\lambda-2\mu-4).
 \end{array}                                                \tag{4}
\]
For the ordinary block the upper right two-row minor gives
the extremum. For the last block also consider the product
of entries 12 and 34, which is itself a minor. The two
products in the upper right minor differ by one in valuation.
The table bounds every other minor by inspecting the two
possible products with different rows and columns. In the
last block \(3\lambda-\mu-3\) is the average of the two
entries in the maximum for \(s_{12}\).

The inverse has the same least entry valuation by translation
back and the determinant is a unit. Thus the Smith exponents
are \((-s_1,-s_2,s_2,s_1)\), with \(s_2=s_{12}-s_1\).
Each block contributes cyclic factors of orders \(2^{s_1}\)
and \(2^{s_2}\) to the intersection quotient, proving (1).
For \(a\ge b\) translation through an integral number of
the original \(2^b\) steps preserves the positive-power
conditions in both directions, hence the index is one.

## Updating an integer basis

Let \(B_0\) be an integer column basis at \(x\). Write \(Z\)
for its jets divided by the powers in (2), so \(Z\) is
invertible over \(\mathbb Z_2\). Let \(\mathcal T\) be the
whole translation in normalized coordinates. For \(s\) the
largest \(s_1\) among the blocks, both \(2^s\mathcal T\)
and \(2^s\mathcal T^{-1}\) are integral. Compute an integer
column basis \(K\) of the preimage of zero under
\[
       (2^s\mathcal T)Z\,v=0\bmod 2^{2s}.
\]
Then \(B_0 K/2^s\) is an exact basis at \(x'\). Indeed
the two denominator bounds give
\(2^s\mathcal L_x\subseteq\mathcal L_{x'}\subseteq
2^{-s}\mathcal L_x\). Inside the larger lattice the displayed
test is precisely membership in the middle one. Integrality
at two suffices because the only possible denominators are
powers of two and (2) implies integral original coefficients.
The kernel index is \(2^{4ws}\) by equal covolumes.
This approach needs the old normalized jets to \(2s\) extra
bits, including consistent root lifts. The same integer lift
of the low input may be used throughout since the two
underlying lattices depend only on the low input.

## A single cubic basis formula over a packet

Take \(w\ge2\), \(x'=x+2^{b-L}u\), \(0\le u<2^L\), and
\(t=u/2^L\). Here \(L\) denotes the packet width in bits.
Set
\[
 s=\max(2L,3L-3),\qquad b-\mu-2\ge s+4L,\qquad
                       \mu+3\ge s+3L.                       \tag{5}
\]
Use the block diagonal matrix \(M(t)\) with ordinary blocks
and a terminal block respectively
\[
 \begin{pmatrix}
 1&2t&3t^2&8t^3\\
 0&1&3t&12t^2\\
 0&0&1&8t\\
 0&0&0&1
 \end{pmatrix},
 \qquad
 \begin{pmatrix}
 1&2t&0&0\\
 0&1&0&0\\
 0&0&1&2t\\
 0&0&0&1
 \end{pmatrix}.
\]
Then \(\mathcal T-M(t)\) is divisible by \(2^s\) entrywise.
Indeed every Taylor tail of order \(n\ge5\) has at least
\((5-i)(b-L)+1-e_i-(\mu+2)\) bits in row \(i\), enough by
(5). In the terminal block the dropped terms have valuation
at least \(\mu+3-3L\). The matrices satisfy
\(M(t)^{-1}=M(-t)\), with denominator dividing \(2^s\).

Orient \(B_0\) with positive determinant. The diagonal
determinant calculation and the original index give
\[
       \det Z=\left(-A^3/(729Y^{10})\right)^w=1\bmod8
                      \quad (D=0).
\]
Take a square root \(\rho\) of this unit modulo \(2^{2s}\).
Let \(Q\) be diagonal, one except for \(\rho\) in the first
two positions of the terminal block. It commutes with \(M(t)\).
Choose one integer unimodular \(V_*\) such that
\(ZV_*=Q\bmod2^{2s}\). The required residue \(Z^{-1}Q\)
has determinant one. Over the local ring with modulus
\(2^{2s}\), eliminate with unit pivots and signed row swaps,
then write each paired unit scaling \((v,v^{-1})\) as
elementary transvections. Lifting each elementary operation
to integers gives such a \(V_*\).

The promised basis for every center in the packet is
\[
                \boxed{ B(u)=B_0 V_* M(-t). }                \tag{6}
\]
Its normalized new jets are integral since
\[
 \mathcal T ZV_* M(-t)
       =(M(t)+O(2^s))(Q+O(2^{2s}))M(-t)
       =Q+O(1)
\]
in 2-adic precision. The determinant is unchanged. Again
there are only dyadic denominators, so the columns are
integral and have exactly the required index. This proof
does not compute separate reductions at the new centers.

For \(L=1,u=1\) and width two put \(c_i=(B_0V_*)_i\)
for the columns. Replace only
\[
                 c_3\ \longleftarrow\ c_3+c_2/2-c_1/4 .
\]
This is (6) up to integral unimodular column operations:
the third column of the ordinary inverse is
\(c_3-3c_2/2+3c_1/4\), and its fourth has coefficient
\(-4\) on \(c_3\). The second column and both terminal
shears change only by integer multiples. The update requires
four cached bits of the normalized old jets, independent
of the physical precision.

## A bounded update directly on the old eight columns

In this nearest-key case the general lift \(V_*\) can be
avoided. Take \(w=2,\ L=u=1\) under (5), and let \(e_i\)
here denote the coordinate unit columns. Set
\[
       v=-e_1+2e_2,\qquad r_0=e_3^T Z .
\]
The preceding one-column identity means
\(\mathcal T(I+v e_3^T/4)\) is integral. In addition,
\(\mathcal T z\) is integral for any integral \(z\) with
\(z_3=0\bmod4\), by the entries of \(M(1/2)\).

Choose a unit pivot \(\alpha=(r_0)_j\), and take an integer
row \(r=\alpha^{-1}r_0\bmod16\) with centered entries,
\(r_j=1\). For \(i\ne j\) let \(c_i\) be the centered
residue of \((\alpha Z^{-1}v)_i\bmod4\). Set
\(c_j=-\sum_{i\ne j}r_i c_i\). Thus \(rc=0\) over the
integers, and \(c=\alpha Z^{-1}v\bmod4\) in every position
since \(e_3^Tv=0\). In particular \(r_0c=0\bmod16\).
Then an exact basis at the neighboring key is
\[
                  B'=B_0(I+c r/4).                         \tag{7}
\]
To check integrality of the new jets, subtract
\((I+v e_3^T/4)Z\) from \(Z(I+c r/4)\). The difference is
\[
        \frac{Zc-\alpha v}{4}\,r+
                        v\frac{\alpha r-r_0}{4}.
\]
Both terms are integral with third coordinate divisible by
four in every column. The new jets are therefore integral
after translation. Since \(rc=0\), (7) has the original
determinant and its inverse update just changes the plus to
a minus. The same dyadic argument as in (6) gives an integer
basis. In particular \(B_0c/4\) itself is integral by the
change to column \(j\).

This takes one linear combination of the eight long columns,
an exact division by four, and addition of eight small multiples
of the result. The short setup uses \(Z\bmod16\). Here
\(\|r\|_\infty\le8,\ \|c\|_1\le14+112=126\), so in either
direction the largest weighted column norm grows at most by
\(1+8\cdot126/4=253\), less than eight bits. This bounds the
largest column relative to the old largest column. A single
short column can still mix with long ones.

## Cost and limits

At \(b=103811592,\ d=166094357,\ \mu=41528826\), (5)
allows \(L=6921472\), \(s=20764413\). One matrix formula
therefore covers \(2^{6921472}\) centers. At that endpoint
the preprocessing modulus already has **41,528,826 bits**.
The starting basis and its normalized jets require long
arithmetic. A lift by \(O((4w)^2)\) elementary operations
with \(O(s)\)-bit parameters can add \(O((4w)^2s)\) bits
to the column sizes. After this cost, the column sums of
\(|M(-t)|\) are at most 29, so any fixed weighted column
norm grows by at most 29 times the largest preprocessed
column norm. Applying (6) still takes additions and short
scalar products on the full integer columns, or the same
operations symbolically on their cubic coefficients.

The determinant bound for a reduced short vector at one
center supplies no such bound for the preprocessed columns.
In particular even the nearest-key update requires charging
the initial basis change, any further reduction, the centered
mask phases, and exact survivor checks. Equation (6) supplies
an exact family of bases. The unresolved step is to obtain
a sufficiently short member across the packet while also
aggregating those phase tests. This is a paper calculation
with no arithmetic jobs, timing, training, prime proof or
measured saving against the annual acquisition budget.

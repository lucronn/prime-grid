# A finite rank bound for the two series used by the Pascal queries

Let \(D=2^d\), \(k=\overline{\mathbf F}_2\) and use the [Pascal series](proth_diffusion_pascal.md)
\[
 F(z)=E(z^6)^3/E(z),\quad E(z)=\prod_{n\ge1}(1+z^n),\qquad
 B(z)=(1+z)^{-5/3}F(z/(1+z)).
\]
For a series \(G\), form a binary matrix with entry
\([z^{i+Dh}]G\) in row \(0\le i<D\), column \(h\ge0\).
The first \(1+16D^3\) columns have rank \(D\) for \(F\).
The first \(2+32D^3\) suffice for \(B\).

Both opening coefficient indices include the entire rectangle at
**\(d=83048206\)**. Thus an exact linear computation over the binary
field that reads the low bits, stores a vector and linearly processes
the high bits for this whole prefix needs dimension at least
\(2^{83048206}\). Indeed the matrix factors through that vector space,
even with position-dependent transitions. The conclusion also holds
in reverse bit order by transposition. An algorithm specialized to
the 191 possible addresses need only return a very sparse subset.
Its cost remains open. The [rank in inverse theta coordinates](proth_diffusion_weightsections.md)
concerns a different matrix.

[Rank checks](proth_diffusion_pascalrank.py) · [Shared sweep and reproduction](proth_diffusion_pascalstrips.md)

## A small compositum for tripling the argument

Use the [theta fields](proth_eta_field.md). Write
\[
 W=\sum_{n>0,\ 3\nmid n}q^{n^2},\quad U(w)=w+w^4,\quad
 T(w)=U(w)(1+w)^8,\qquad Y_{i,a}=\sum_{n\equiv a\bmod 2^i}q^{n^2}.
\]
The last sum runs over signed integers. Put \(j=d+2\) and let
\(K=k(W,Y_{i,a}:2\le i\le j,\ a\ {\rm odd})\).
We use the established degree \([K:k(W)]=D\) and the simultaneous
action on the towers at \(q\) and \(q^9\). In particular the part
\(L_{i,a}\) of \(Y_{i,a}\) with \(3\nmid n\) belongs to \(K\).
Write \(\sigma\) for substitution \(q\mapsto q^3\) fixing \(k\).
Put \(V=\sigma W,\ K'=\sigma K,\ L=KK'\). Then
\[
                  [L:K]=[L:K']\le3.                             \tag{1}
\]

First, \(\sigma Y_{i,a}\in K\) for every required level. At level
two it equals \(T(V)=U(W)^3\). For a lift from level \(i\) to
\(i+1\), put \(M=2^i\) and choose \(3c=a+M\bmod 2M\). Then
\[
       L_{i+1,a}/L_{i,a}=\sigma Y_{i+1,c}/\sigma Y_{i,c}.
\]
This extends the [alternating-section involution](proth_diffusion_alternating.md).
On cross-multiplication, put \(z=3y\) for the tripled theta variable.
Surviving pairs have \(x,z=a\bmod M\), \(x=z\bmod 2M\),
\(3\nmid x,\ 3\mid z\). The involution
\((x,z)\mapsto((x+z)/2,(3x-z)/2)\) preserves these restrictions
and \(3x^2+z^2\). A fixed point would have \(x=z\).
The denominators are nonzero and every odd lift occurs.

Consequently \(L=K(V)\). The other theta identity is
\(U(V)^3=U(W)W^8\). Since \(T'(V)=(1+V)^8\ne0\), \(V\) is
separable over \(K\). It is purely inseparable over \(K(U(V))\)
by \((1+V)^8=U(W)^3/U(V)\). Thus \(K(V)=K(U(V))\) has degree
at most three over \(K\). Finally \(T(V)=U(W)^3\) is a polynomial
of degree twelve in either parameter. The towers on both sides
have degree \(D\), so their degrees over \(k(T(V))\) agree,
giving (1).

## Multiplicity at a finite precision

For nonzero \(P(X)\in K[X]\) of degree \(b\ge1\), assume its
coefficients have poles bounded by an effective divisor \(A\)
away from the displayed \(q=0\) branch. We claim
\[
              \operatorname{ord}_q P(q^{24})
                  \le 24b+12b\deg A .                           \tag{2}
\]
For each place \(v\) of \(K\) let \(m_v(P)\) be the minimum
coefficient valuation. Write
\[
 H(P)=-\sum_v m_v(P),\qquad
 \mu(P)=\operatorname{ord}_qP(q^{24})-m_0(P).
\]
The two quantities are additive under multiplication by the
valuation form of Gauss's lemma. The height \(H\) is nonnegative
by comparison with any nonzero coefficient. The branch valuation
is ordinary series order because \(W=q+\cdots\).

For irreducible \(P\) with nonconstant roots, \(P(X)\) and
\((\sigma P)(X^3)\) have no common root. Otherwise a common root
\(\alpha\) gives an isomorphism \(K(\alpha)\to K'(\alpha^3)\)
extending \(\sigma\) and taking \(\alpha\) to \(\alpha^3\).
These fields have the same index in \(L(\alpha)\) by (1) and
irreducibility. Their degrees over \(k(\alpha)\) and \(k(\alpha^3)\)
respectively also agree, contradicting
\([k(\alpha):k(\alpha^3)]=3\).

Take the nonzero resultant of these polynomials over \(L\).
At a place \(w\) of \(L\) its order is at least
\(3b\,m_w(P)+b\,m_w(\sigma P)\) by homogeneity after dividing
out the two local contents. At the displayed branch the normalized
polynomials evaluated at \(X=q^{24}\) have orders
\(\mu(P),3\mu(P)\). The integral Bézout identity for the normalized
resultant therefore adds at least \(\mu(P)\) there, using the
completion at that branch. Summing all places gives
\(\mu(P)\le4b[L:K]H(P)\), since the two heights multiply by the
equal extension degrees. A constant root contributes at most 24
to \(\mu\). Factoring and using additivity gives
\(\mu(P)\le24b+12bH(P)\) in general. Now
\(0\le m_0(P)\le\deg A-H(P)\), proving (2).
A nonzero degree-zero polynomial has order at most \(\deg A\).

## Independence of shifted rows

Let \(F_i(y)=\sum_{h\ge0}[z^{i+Dh}]F(z)y^h\). The
[two-square identity](proth_eta.md) gives
\[
 J=U(W)W^{16}=q^{17}F(q^{24}),\qquad
 J_i=q^{17+24i}F_i(q^{24D}).
\]
Here \(J_i\) is the projection of \(J\) to \(17+24i\bmod 8D\).
These \(D\) classes are exactly the odd square residues. The
simultaneous theta action permutes them transitively and their
sum is \(J\ne0\), so every \(J_i\) is nonzero.

All \(J_i\) lie in \(K\) with a common pole bound of degree
at most \(32D^3\). In detail, \(J_i\) is also the projection
of \(U(W)W^4\) at that residue, because the even coordinate must
be divisible by four. The [pole computation](proth_diffusion_cusps.md)
uses \(M=4D\). The odd factor splits into differences of theta
series at level \(j\), integral at finite places and of pole
order at most \(M^2\) when \(W\) has pole order one. Split
\(W^4=\sum_{1\le a<s}U(W)^{4^a}+W^{4^s}\) at
\(s=\lceil(j+1)/2\rceil\). Each projected power uses level
\(j-2a\) or the full \(U\) when its residue is fixed. Its pole
order is at most \(4^a\max(4,4^{j-2a})\le M^2\), and the tail
has order at most \(4M\). Thus \(2M^2\) times the pole divisor
of \(W\) suffices, with degree \(2M^2D\).

For polynomials \(R_i\in k[y]\) of degree at most \(e\), not all
zero, set
\[
 P(X)=\sum_{i<D}X^{D-1-i}R_i(X^D)J_i .
\]
Distinct residues of the exponents make \(P\) nonzero and
\(b<(e+1)D\). At \(X=q^{24}\) it is
\(q^{24D-7}\sum_i R_i(q^{24D})F_i(q^{24D})\). By (2),
\[
       \operatorname{ord}_y\sum_i R_i(y)F_i(y)
                    < (e+1)(1+16D^3).                         \tag{3}
\]
The degree-zero case follows from the same pole bound.
In particular the rows of \(F\) and their first \(e\) shifts
are independent within this many columns.

## Change of variable for B

Write \(g(z)=z/(1+z)\), \(a=(-5/3)\bmod D\) in \([0,D)\),
\(\lambda=(-5/3-a)/D\), and \(y=z^D\). In the section expansion
of \(B\), the multiplier of \(F_i(g(y))\) is
\((1+y)^{\lambda-1}\) times
\[
 \begin{cases}
 (1+y)z^i(1+z)^{a-i}, & i\le a,\\
 z^i(1+z)^{D+a-i}, & i>a .
 \end{cases}
\]
Reduce the exponents of \(z\) into \([0,D)\) using \(z^D=y\).
The resulting matrix has entries of degree at most one in \(y\)
and is unit triangular at zero. A nonzero polynomial combination
of \(B\) rows of degree at most \(e\) therefore gives a nonzero
vector of multipliers of degree at most \(e+1\). Remove the common
unit, substitute \(y=g(z)\) and clear \((1+z)^{e+1}\). All steps
preserve order, and \(g\) is an involution. Applying (3) gives
the bound \((e+2)(1+16D^3)\) for \(B\).

With \(d=83048206\), the required prefix length for \(B\) is
\(2D+32D^4=2^{83048207}+2^{332192829}\).
The opening indices are \((t+2/3)2^{332192804}-2/3\) at
\(t=36350633,61516457\). Each exceeds the prefix length since
\(t>2^{25}\). Even after fixing any \(l\le d\) low bits, all
\(2^{d-l}\) remaining rows of the restricted rectangle are
independent. The actual probes fix **332,192,804** low bits,
well beyond that range.

## Finite controls

The replay cross-multiplied 508 lift identities through degree
131,071. Of these, 454 had nonempty truncated products. It then
counted squares for 262,144 coefficients of \(F\), formed \(B\)
by subset sums and compared 4,096 entries to direct composition.
For \(D=2,4,\ldots,256\) the polynomial change of variable agreed
through 32 columns on every row. Online binary elimination found
the following first full ranks. Each shifted test stacks the same
rows delayed by one column beneath the original rows.

| \(D\) | \(F\) | \(F\) with shift | \(B\) | \(B\) with shift |
|---:|---:|---:|---:|---:|
| 16 | 16 | 33 | 17 | 36 |
| 32 | 33 | 66 | 35 | 65 |
| 64 | 67 | 138 | 67 | 129 |
| 128 | 130 | 256 | 129 | 257 |
| 256 | 258 | 512 | 259 | 515 |

Entries are counts of columns. The ranks reached are \(D\) or
\(2D\), respectively. The large bound follows from the argument
above and requires no allocation at the target dimension.

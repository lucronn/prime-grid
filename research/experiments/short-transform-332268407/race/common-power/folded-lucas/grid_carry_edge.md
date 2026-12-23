# A wide strip and an exact formula at the first possible deficit

In the [weighted carry sum](grid_carry_window.md), **49,208,255,936,413
pairs of layers** vanish at the alternating index \(K\). This includes
the earlier triangle. Write
\[
 m=166096419,\quad B=2^{27},\quad i=B-1-a,\quad j=B-b,\quad
 \delta=i+j,\quad g=1675740 .
\]
For \(i,j\ge0\) the coefficient \([X^K]L_a R_b\) is zero throughout
\[
 \boxed{\quad \delta\le30202950,\qquad |a-b|\le g\quad}
\]
apart from two possible exceptions at
\((i,j)=(3351480,1675741),(1675740,3351481)\).

On the whole diagonal \(\delta=g\) the only possible survivor is
\((a,b)=(132541987,134217728)\). Its exact value is the smaller
zero-residue query \(P_{22}\) at depth **2,518,563**. This cuts the
field degree from 332,192,839 to 5,037,127 for this one block. The
smaller bit is still unknown. The [unweighted count](grid_carry_symmetry.md)
at the same location is odd. [Replay](grid_carry_edge.py)

## The strip

Use the carry matrices \(A_0,A_1\) of the weighted proof with
popcount variables \(x,y\) and loss variables \(u,v\). Write
\[
 D+hF=\det(I+Z A_0A_1+h A_0)\pmod{h^2},\qquad
 H=D|_{u=v=0}=1+Z(x+y+xy+xy(x+y))+Z^2xy(x+y)^2 .
\]
At individual losses at most \(i,j<Q\) for a power of two \(Q\),
the generating function is
\[
 F/D=F D^{Q-1}/H(Z^Q,x^Q,y^Q)\pmod{(u^Q,v^Q)}.
\]
This works even if the combined loss is at least \(Q\).

In \(F D^{Q-1}\) take a term of \(Z\)-degree \(n\), popcounts
\(a',b'\), combined loss \(t\). Then
\[
 2n+1\le4Q+t,\qquad a',b'\le2n+1,\qquad |a'-b'|\le n+1 .
\]
For the first inequality, expand the principal minors of
\(A_0(ZA_1+hI)\) by Cauchy–Binet. Among all \(Q\) determinants there
are \(n+1\) destinations of \(A_0\) and \(n\) destinations of \(A_1\).
Each set within each factor has distinct elements. Only two
destinations, one for each outer carry, can have zero loss.
The last inequality follows because a pair with both left bits
one must have its second right bit one, and conversely.

Take \(Q=2^{24}\) and \(m=9Q+r\), so \(r=15101475\) and \(g=Q-r-1\).
In the claimed region \(i,j\le(2r+g+1)/2<Q\).
The numerator must have \(n=r+sQ\), and since \(t\le2r\) the first
inequality excludes \(s\ge2\). Write
\(a'=pQ-1-i,\ b'=qQ-j\). Then \(0\le p,q\le2s+2\).
The reciprocal entries
\[
 [Z^{9-s}x^{8-p}y^{8-q}]\,1/H
\]
all vanish for \(s=0\). For \(s=1\) the nonzero positions are
\((0,0),(3,1),(1,3)\), checked by binary sections and direct recurrence.
The first would make \(a'<0\). The others force
\[
 |a'-b'|\ \ge\ 2Q-|a-b|\ \ge\ 2Q-g=n+1.
\]
Hence equality holds throughout.

When \(b-a=g\) the numerator must attain \(a'-b'=n+1\).
The [maximal-difference argument](grid_carry_window.md#the-48-coefficients)
gives \(n-b'\equiv0\bmod Q\). In detail, every pair has difference
one. It can preserve the outer carry or lower it. The terminal step
preserves carry one. No permutation can contain a decrease without
an increase, so the two carry sectors split. Only the one-carry
sector has a terminal, leaving the zero-carry determinant raised to
the \(Q\)-th power. The quantity \(n-b'\) counts its pairs.
Thus \(r+j=Q\) and \((i,j)=(2g,g+1)\). Exchanging sides gives
\(r+i+1=Q\) and \((i,j)=(g,2g+1)\). These are the two exceptions.

For fixed difference \(d=i-j\) the strip contains
\(r+1-\lceil |d|/2\rceil\) points. Sum from \(-g-1\) through \(g-1\)
and subtract the two exceptions to get
\[
 (2g+1)(r+1)-\lfloor(g+2)^2/4\rfloor-\lfloor g^2/4\rfloor-2.
\]

## The block immediately beyond the triangle

On \(\delta=g\) only \(i=g,j=0\) can have \(|a-b|>g\). For this
block use \(Q=2^{22}\), \(m=39Q+r,\ B=32Q,\ r=2518563\), again
\(g=Q-r-1\). The same coarse test works, now with no nonzero entries
at \(s=0\) and only \((3,1),(1,3)\) at \(s=1\).
Only \((3,1)\) satisfies the difference bound. It needs
\[
 n=Q+r,\qquad b'=Q,\qquad a'-b'=n.
\]
There is exactly one unit of slack in the maximal-difference bound.
Right loss zero restricts the right state to zero on every cycle
and gives unit coefficient on either right bit. Keep the two
normalized left transitions \(M,N\) with respective bits zero and one.
For source \(p\), destination \(q\), bit \(x_0\), put \(k=2q+x_0-p\).
The entry is \(\sum_d [W^d]g_k(W)\,u^{d-k+q}\) with the
[Witt source](grid_igusa_witt.md#two-transfer-matrices).
In particular
\[
 \operatorname{tr}((MN)^r M)=u^{-r} T_r(u).
\]
The matrices here use source rows. Transposition and cyclicity give
the same alternating trace as the Witt matrices, with one power of
\(u\) removed per one-bit.

Set \(x=1/e,\ y=ez\) and replace \(Z\) by \(eZ\). Normalize the
terminal with a further \(e\). The desired numerator coefficient is
now \([Z^{Q+r}z^Q e]\). Modulo \(e^2\) the terminal \(C=eA_0\) and
pair \(J=eA_0 A_1\) become
\[
 C=\begin{pmatrix}eM&ezN\\0&N\end{pmatrix},\qquad
 J=\begin{pmatrix}MN+ezNM& ez^2N^2\\ NM&zN^2\end{pmatrix}.
\]
Write \(R=(I+ZMN)^{-1}\), \(S=(I+ZzN^2)^{-1}\). At \(e=0\)
the inverse \(V=(I+ZJ)^{-1}\) has blocks
\[
 V_0=\begin{pmatrix}R&0\\ ZS N M R&S\end{pmatrix}.
\]
Expanding \(V=V_0+eZV_0([e]J)V_0\) gives
\[
 [e]\operatorname{tr}(VC)
 =\operatorname{tr}(RM)+Zz\operatorname{tr}(M R N^2 S^2).
\]
Indeed the two additional terms before combining contain
\(N^2S+ZzN^4S^2=N^2S^2\). Only \(N,S\) commute in this calculation.
The second summand has only odd powers of \(z\), because
\(S^2=(I+Z^2z^2N^4)^{-1}\).

To pass from this quotient to the numerator multiply by \(D^Q\).
At left losses below \(Q\), right loss zero and \(e\)-degree at most
one, this factor reduces to \((1+Z^Q)(1+(Zz)^Q)\).
Since \(Q\) is even and \(r<Q\), only the term \((Zz)^Q\) times
\(\operatorname{tr}(RM)\) contributes. Thus the entire remaining
loss series through degree \(g\) is \(u^{-r}T_r(u)\).

Finally \(P_{27}\) tests \(\ell=0\bmod B\). Its functional on
\(\mathcal E(W)^\ell\) is \([W^B]\tau(W)\mathcal E(W)^\ell\) with
\(\tau(W)=\sum_{j\ge0}W^{2^j}\). This follows by changing variables
in \([X^{B-1}](1+X)^{\ell-1}\) using \(X=\mathcal E(W)-1\).
The right top layer is one. Applying the left functional gives the
claimed exact reduction
\[
 \boxed{\quad [X^K]L_{B-1-g} R_B
   =[W^{g+1+r}]\tau(W)T_r(W)=[W^{2^{22}}]\tau(W)T_{2518563}(W).\quad}
\]

## A single universal series

The normalized \(MN\) equals the projection onto the first coordinate
modulo \(u\). For a finite truncation retaining states \(0,\ldots,g\),
let \(\lambda\) be its unique unit eigenvalue and \(\Pi\) its spectral
projection. The characteristic polynomial modulo \(u\) has a simple
root at one, so Hensel lifting gives these over the power series ring.
Then \(MN-\lambda\Pi\) vanishes modulo \(u\) and annihilates \(\Pi\).
Since \(r>g\) only the unit term survives through degree \(g\).
Frobenius gives \(\lambda^Q=1\bmod u^Q\). The same bit is therefore
\[
 [u^g]\ \frac{\tau(u)}{u}\operatorname{tr}(\Pi M)\lambda^{-g-1}.
\]
All truncations beyond \(g\) give the same result, since the trace
pays at least the destination index in loss. Equivalently this is
coefficient \(g\) of one series in \(s=u\lambda(u)\), obtained by
dividing \((\tau(u)/u)\operatorname{tr}(\Pi M)\) by
\(\lambda+u\lambda'\) and substituting the inverse series.
Extracting this coefficient efficiently remains open.

## Checks

The replay certifies both coarse tables independently in two ways,
checks the strip on a small weighted transfer, and evaluates nine
small boundary blocks with their full left weights. Direct factorization
of the discriminants on the reduced fields matched all nine results,
including five ones. The small tests use \(m=9Q+r,\ B=8Q\) with
\(Q=4,8,16\). One low-priority thread took about 0.3 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_edge.py
~~~

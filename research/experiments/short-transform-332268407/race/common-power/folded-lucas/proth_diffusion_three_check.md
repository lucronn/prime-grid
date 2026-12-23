# An independent three-copy calculation by binary weight

For the product of [tagged factors](proth_diffusion_pairs.md),
the full \(T^3\) term gives **\((0,0,0)\)** at \(m=332192807\).
This calculation groups the indices by which binary weights
coincide. A single low-priority CPU thread took 0.5472 seconds
for the prize exponent. [Replay](proth_diffusion_three_check.py)

Each integer in the six middle columns packs bits at \(u=5,21,29\)
in positions 0, 1 and 2 respectively. The last column unpacks their
XOR. The table concerns one multiplicity of the expansion.

| \(m\) | Distinct weights | Pair at least as heavy | Lighter pair | Repeat below | Repeat above | Repeat same | \(T^3\) bits |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 27 | 1 | 6 | 6 | 1 | 2 | 2 | 0, 0, 0 |
| 93 | 1 | 0 | 0 | 2 | 2 | 4 | 1, 0, 1 |
| 1175 | 0 | 3 | 4 | 1 | 0 | 0 | 0, 1, 1 |
| 1191 | 2 | 2 | 6 | 0 | 4 | 0 | 0, 1, 0 |
| 332192807 | 2 | 2 | 1 | 1 | 0 | 0 | 0, 0, 0 |

## Separating equal indices and equal weights

Let \(m\ge15\) be odd, \(B=m-3\), \(w\) denote popcount and
\(p_a=3(a-1)\). For every positive odd \(d\) of weight \(a\)
put \(e_d=2^{p_a}d\). The desired coefficient is
\[
 [T^3 X^{u2^B}]\,S(X)\prod_{a\ge1} G_a(T,X),\qquad
 S(X)=\sum_{s>0\ {\rm odd}} X^{2^s},\qquad
 G_a=\prod_{w(d)=a,\ d\ {\rm odd}}\mathcal E(TX^{e_d})^{-H(d)} .
\]
Write \(A_a=\sum X^{e_d}\) in class \(a\), \(U_a\) for the
unordered sum of \(X^{e_d+e_{d'}}\) over distinct indices in that
class, and \(R_a=\sum \beta(d)X^{2e_d}\), where
\(\beta(d)\) is the parity of adjacent pairs of one bits in
\(\lfloor d/2\rfloor\). This is the second coefficient of the
single factor by the [local exponent rule](proth_diffusion_digit_check.md).
Thus \([T^2]G_a=U_a+R_a\).

In characteristic two, \(T\partial_T G_a/G_a\) begins
\(T A_a+T^2 A_a^2+O(T^4)\), by the logarithm of the Artin–Hasse
exponential and oddness of every \(H(d)\). Equating cubic terms
gives \([T^3]G_a=A_a(U_a+R_a)+A_a^3\). Therefore the full cubic
coefficient before multiplication by \(S\) is
\[
 \sum_{a<b<c} A_a A_b A_c
 +\sum_{a,b} U_a A_b
 +\sum_{a,b}(R_a+[a=b]A_a^2)A_b.                        \tag{1}
\]
These are the first column, next two columns and last three
columns of contributions in the table. In particular the
\(a=b\) terms of the two double sums can cancel each other.

## Carry matrix for three active indices

Use \(x,y,z\) to count one bits of three indices, and put
\(W=x+y,\ V=xy,\ A=W+z,\ C=V+zW,\ E=Vz\).
Use \(t\) to count binary columns. All three start positions
\(p_a\) are below \(B\). A start at or above \(B\) requires an
index at most 29 but weight at least five.

When the desired output bit is zero and the shift from \(S\)
is absent, the transitions from carry \(i\) to carry \(j\)
select \(2j-i\) one bits. With carry states \(1,2,3\), one
ordinary step and one step with the shift have matrices
\[
 M=\begin{pmatrix}A&E&0\\1&C&0\\0&A&E\end{pmatrix},
 \qquad M_s=\begin{pmatrix}1&C&0\\0&A&E\\0&1&C\end{pmatrix}.
\]
There are \(m-3c-1\) ordinary column positions strictly between
the last start \(p_c\) and \(B\). Write
\[
 \mathcal R=(I+tM)^{-1},\quad
 D=1+t(W+V+z+zW)+t^2 W(V+zW+z^2),\quad q=1+tE .
\]
The denominator for carries 1 and 2 is \(D\), and
\(\mathcal R=N/(Dq)\), where
\[
 N=\begin{pmatrix}
 q(1+tC)&qtE&0\\ qt&q(1+tA)&0\\
 t^2A&tA(1+tA)&D
 \end{pmatrix}.
\]
In particular
\[
 (1,V,0)\mathcal R=L/D,\qquad (0,1,0)\mathcal R=J_2/D,
 \quad L=(1+tzW,V(1+tW),0),\quad J_2=(t,1+tA,0).
\]

For high carry \(i\) define the \(i\)-th entry of the column
\(\mathcal H\) by extracting \([Y^{u-i}]\) from
\[
 \prod_{j=0}^4(1+W Y^{2^j}+V Y^{2^{j+1}})(1+zY^{2^j}).
\]
The column \(\mathcal H^+\) includes a factor \(Y^2+Y^8\) in
this extraction, covering every shift above \(B\).
For an equal pair, the representation in \(W,V\) records whether
each position is exclusive to one index or shared by both.
For a fixed set of \(J\) exclusive positions, equal weights
require \(J=2h\). When \(J=0\) the two indices coincide and are
excluded from \(U_a\). For \(h>0\) the number of unordered
orientations is \(\binom{2h}{h}/2\), odd precisely when \(h\)
is a power of two. This follows from \(\nu_2\binom{2h}h=w(h)\).
The test is applied after including the high digits.

## Three different weights

Take \(a<b<c\), with variables \(x,y,z\) in this order.
The only possible shift is \(s=p_a\), so \(a\) is even.
The first index then has \(3(b-a)\) forced ones. At \(p_b\)
the second starts with one and the first has zero. The next
\(3(c-b)-1\) bits each supply a \(W\). The compulsory \(z\) at
\(p_c\) gives carry row \((1,V,0)\) after removing that factor.

For high carry \(i=1,2\), let \(x_0,y_0,z_0\) be the weights of
three ordered high parts summing to \(u-i\). Take a term
\(t^T W^J V^K z^G\) of \(L_i/D\). Let \(l,r\) count the two
allocations of all \(W\) positions. Lucas requires
\(l\mathbin{\&}r=0\). Write \(d=b-a,\ f=c-b\). Matching weights
and lengths gives
\[
 \begin{aligned}
 b&=r+K+1+y_0, & c&=G+1+z_0,\\
 4d&=r-l+1+y_0-x_0,&
 l+r&=J+3f-1,\qquad T+3c=m-1.
 \end{aligned}
\]
Require \(d,f>0\) and \(4b-4d\equiv0\bmod8\). The congruence
ensures both integrality of \(d\) and evenness of \(a\).
These are two linear equalities, two inequalities and a test on
the first three bits. The replay uses the high parts directly
because these indices are ordered by their distinct weights.

## A pair of distinct indices with equal weight

Use \(x,y\) for the equal pair and \(z\) for the other index.
Define three series
\[
 P=Vz\, L\mathcal H/D,\qquad
 Q=Vz\,J_2\mathcal H/D,\qquad
 R=Vz\left(\frac{L\mathcal H^+}{D}
       +\frac{t L M_s N^2\mathcal H}{D^3 q^2}\right).             \tag{2}
\]
Here \(N^2\) is an ordinary matrix product. Use \(T,J,K,G\) as
the exponents of \(t,W,V,z\) in a term of a displayed series.

**Pair at least as heavy.** Let its weight be \(b\), the other
weight \(a\le b\). A single lower index forces \(s=p_a\) and
\(3(b-a)\) one bits of \(z\) before \(p_b\). If all weights
are equal, the three initial ones also force \(s=p_a\).
In either case \(a\) is even and \(p_b\) supplies \(Vz\)
with outgoing carry two. Thus use \(Q\) and require
\[
 J=2h,\quad b=K+h,\quad 4a=G+3b,\quad
 T+3b=m-1,\quad G\le b,\quad G+3b\equiv0\bmod8.
\]
Here and below \(h\) must have exactly one set bit.

**Lighter pair.** Write \(a<c\) for the pair and third weights
and \(d=c-a\). The first start contributes \(V\) and carry one.
In each of the following three cases, use an additional factor
\(W^f V^j\) outside the series in (2). Require
\[
 c=G,\qquad a=K+j+h,\qquad J+f=2h,\qquad T+3G=m-1 .
\]

| Series | Extra powers | Conditions |
|---|---|---|
| \(P\) | \(j\ge0,\ f=3d-2-j\) | \(f\ge0,\ \lfloor(f+1+(a\bmod2))/2\rfloor\) odd |
| \(Q\) | \(j\ge0,\ f=3d-j\) | \(f\ge1,\ a+f\) even |
| \(R\) | \(j=0,\ f=3d-1\) | \(d\ge1\) |

To verify the first two rows, suppose \(p_a<s<p_c\), and set
\(U=s-p_a-1,\ M_0=p_c-s-1\). Then \(U+M_0=3d-2\), and
\(a+U\) is odd. The \(U\) ordinary columns contribute \(W^U\).
At \(s\) the row becomes \((1,V)\). With just two indices active,
\[
 (1,V)\begin{pmatrix}W&0\\1&V\end{pmatrix}^{M_0}
 =\left(\sum_{j=0}^{M_0}W^{M_0-j}V^j,\ V^{M_0+1}\right).
\]
At \(p_c\) these entries are multiplied by \(z\) and the rows
\((1,V,0)\), \((0,W,0)\) respectively. In the first entry
\(0\le U\le f\) gives exactly the stated floor count. In the
second set \(j=M_0+1,\ f=U+1\). The endpoint \(s=p_c\) gives
the \(j=0\) term of the second row when \(c\) is even.

For \(s>p_c\) the earlier columns supply \(W^{3d-1}\).
A shift above \(B\) gives the first term of \(R\). For a shift
below \(B\), an even number of ordinary positions remain after
it, because \(s\) is odd and \(B\) even. The suffix therefore
has matrix \(\sum_{i\ge0}t^{2i} M^{2i}=\mathcal R^2\). Inserting
\(t M_s\) before it gives the second term of \(R\).

## Repeated index

The final sum of (1) uses a repeated weight \(a\) and a single
weight \(b\). Their start positions \(3a-2,\ 3b-3\) differ.
The lower one must equal \(s\). Write the upper index as
\(v2^{N+1}+r\), with \(N+1\) the distance from its start to
\(B\), \(r\) odd and \(0<r<2^{N+1}\). The lower index has high
part \(w_0=u-1-v\), followed by the \(N+1\) bit complement of
\(r\) and a run of ones of length equal to the difference of
the starts. Put \(x_0=w(v),\ y_0=w(w_0),\ g=x_0+y_0\), and
\(J(v)=w(v\mathbin{\&}(v\gg1))\). Binomials with negative
indices or lower index larger than the upper are zero.

* When \(a<b\), \(a\) is odd, \(b=m+g-1-4a\),
  \(N=m-3b-1,\ k=b-x_0-1\). The adjacent pairs in the repeated
  lower index, after removing bit zero, give
  \[
   (g+J(w_0))\binom Nk+(w_0\bmod2)\binom{N-1}k
                           +(1+g)\binom{N-2}k .
  \]
  The three terms count the end runs, the high boundary and the
  adjacent zeros inside the \(N\) free bits of \(r\). In particular
  the low run has length \(3(b-a)-1\) before deleting bit zero.
* When \(a\ge b\), \(b\) is even, \(a=m+g-4b\),
  \(N=m-3a-2,\ k=a-x_0-1\). The repeated upper index gives
  \[
   (J(v)+[a=b])\binom Nk+(v\bmod2)\binom{N-1}{k-1}
                           +(1+g)\binom{N-2}{k-2}.
  \]
  The lower endpoint of \(r\) is removed, and the high boundary
  and inner adjacencies now require selected ones. The equality
  indicator implements \(A_a^3\).

## Evaluating the sums

For each rational series \(P_0/D_0\) above, take one numerator
monomial and use
\[
 D_0^{-1}=\prod_{i\ge0} D_0(t^{2^i},W^{2^i},V^{2^i},z^{2^i}).
\]
Every nonconstant denominator monomial has positive \(t\)-degree.
Only \(\operatorname{bitlength}(m)\) choices of binary column
are needed, with one denominator monomial per column. The extra
counts \(l,r,j,h\) also fit in those columns. For each linear
equality add the current monomial and bit contributions to its
carry, reject an odd result, and halve. For each inequality
apply floor division without the parity test and check the
final sign. Track whether the unique bit in \(h\) has appeared.
Carry states with identical data are combined by XOR. The
repeated-index sums use the same digit principle on the two
parts of each binomial and the inequality on the weight.
For fixed labels the integer slopes and sets of monomials are
bounded. At each depth the carries deviate from the shifted
initial constants by bounded amounts, giving \(O(\log m)\)
steps on integers of \(O(\log m)\) bits.

The standard-library replay directly generated the odd indices
and used exact degree complements for the third factor at
\(m=15,17,19,21\). All 72 component comparisons passed.
The complete run took 1.8744 CPU seconds internally, 1.95 seconds
elapsed and 18,448,384 bytes peak resident memory.

~~~sh
rtk proxy nice -n 19 python3 -B proth_diffusion_three_check.py
~~~

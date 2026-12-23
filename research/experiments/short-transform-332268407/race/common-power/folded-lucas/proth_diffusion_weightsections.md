# Rank of the combined series within the target precision

Consider the [weight trace](proth_diffusion_weighttrace.md) at
offset one. Even after combining all signed frequencies before
taking binary sections, three series each have at least
**\(2^{110730924}\)** independent sections within the input
precision for the first prize label. These are the raw parity
series, the contribution of the reciprocal powers of \(\Delta\),
and the remainder after removing those powers. The full series
still has at least \(2^{27682734}\) independent sections after
restricting the integer argument to \(1\bmod2^{83048203}\).

This rules out a compact binary linear recurrence for these
entire prefixes in the variable \(T=\Delta(q)\). It does not
bound the cost of querying only the prize heights, or a nonlinear
calculation of their XOR. [Small rank controls](proth_diffusion_weightsections.py)

## The three series

Let \(Q(T)\) be the inverse of \(T=\sum_{x>0,\ x\ {\rm odd}} q^{x^2}\)
under composition. Put \(S=\sum_{i\ge0}T^{4^i}\),
\(P=2^s\), \(s\ge13\). The first series is
\[
 G(T)=\sum_{n\ge0} p(1+Pn)\, Q(T)^n,\qquad
 p(k)=[q^k]T S^{16}.
\]
For \(k=1\bmod8\) this is the raw parity, since the even
coordinate must be divisible by four. The requested coefficient
in the \(q\) coordinate is at \(29\cdot2^{m-s}\),
\(m=332192807\). In \(T\) one can take \(m-s\) even sections
before substituting \(\Delta(q)\) and reading degree 29.

At \(s=13\), the argument of the weight trace before taking any
levels is \(128n\). In the two levels with inverse terms, the
required residues of the signed odd \(t\) are \(17,33\bmod64\)
and \(1,57\bmod64\) respectively. Thus put
\[
 I(q)=\frac{\sum_{t=17,33\bmod64}q^{16t^2+t}}{T}
       +\frac{\sum_{t=1,57\bmod64}q^{64t^2+2t}}{T^2}.
\]
The second series is \((C^7 I)(Q(T))\), with \(C\) the even
section in \(q\). The third is its XOR with the first series.

For the first case let \(J=TS^{16}\). In the second use
\(Y_{j,b}=\sum_{x\in\mathbb Z,\ x=b\bmod2^j} q^{x^2}\) and set
\[
 J=qI^{64}
   =T^{-64}(Y_{11,545}+Y_{11,991})
      +T^{-128}(Y_{12,65}+Y_{12,447}).
\]
This follows by completing the squares \((32t+1)^2\) and
\((64t+1)^2\), using opposite residues for two representatives.
In the third case XOR the two choices of \(J\). In each case
the series under consideration, denoted below by \(G\), satisfies
\[
                 Q(T)G(T)^P=\Pi^{P}_1 J,
\]
where \(\Pi^b_r\) keeps the original degrees \(r\bmod b\) in
\(q\). For the inverse terms this keeps exactly the indices
\(1+64\cdot128n\).

The raw \(G\) is nonzero for every \(s\) under consideration.
Choose an odd positive \(y\) with \(17y^2=1\bmod P\), avoiding
multiples of 17 by adding multiples of \(P\). A root exists
because the required square is one modulo eight. The two-square
formula at \(17y^2\) gives odd parity. For \(s=13\) the linear
coefficient of the raw series is zero since \(8193=3\bmod9\).
The second series has linear coefficient one, from \(t=1\)
in the second sum and \([q^{31}]T^{-1}=1\). Thus the third
is nonzero too.

## Independence of every binary section at a given depth

Take \(D=2^d\), \(B=PD\), and write
\[
 G(T)=\sum_{r=0}^{D-1}T^r(\Lambda_r G)^D,\qquad
 g(W)=Q(T(1+W))/Q(T),\qquad J_r=\Pi_r^B J .
\]
For the rest of the proof use \(r\) as a residue modulo \(B\)
in \(J_r\). In the [theta field](proth_eta_field.md)
\(E_{s+d-1}\) over \(\overline{\mathbf F}_2(T)\), adjoin \(S\).
The degree of this compositum is \(B/4\), since the cyclic
theta field has degree \(B/8\) and its intersection with the
degree-four extension from \(S^4+S=T\) is the quadratic field
of \(S+S^2\), as in the [ratio proof](proth_diffusion_trace_ratio.md).

For \(0\le u<D\), let \(\sigma_u\) have square multiplier
\(1+Pu\bmod B\) on the theta indices and fix \(S\).
It fixes \(E_{s-1}\), hence preserves the intersection and
the inverse expression's individual residue classes.
The [inverse substitution identity](proth_diffusion_trace_ratio.md)
gives \(\sigma_u g=g^{1+Pu}\bmod W^B\).
Indeed \(g-1\) is the inverse under composition of
\(\Delta(q(1+V))/T-1\), whose coefficients through degree \(B-1\)
use the projections of \(T\) onto odd squares modulo \(B\).
Acting on them substitutes the reciprocal power of \(1+Pu\)
on \(1+V\), giving the stated action after reversion.

The projections obey \(\sigma_u J_r=J_{r(1+Pu)}\).
For \(TS^{16}\), split \(S^{16}\) into the powers \(T^{16\cdot4^i}\)
below \(B\) and the remaining Frobenius power of \(S\), supported
on multiples of \(B\). For the inverse case first multiply by
\(T^B\) to clear denominators, then refine each \(Y\) by the
residues of its square exponents modulo \(B\). These projections
transform by the same multiplier.

Consequently modulo \(W^B\) the following polynomial lies in
the compositum.
\[
 K(W)=Q(T)G(T(1+W))^P
    =\sum_{\substack{0\le r<B\\r=1\bmod P}} J_r\,g(W)^{r-1},
 \qquad \sigma_u K=g^{-Pu}K.
\]
For the equality group the defining \(q\)-series by exponents,
using \(g^B=1\bmod W^B\). The last identity follows by reindexing.
Set \(K_i=[W^{Pi}]K\) for \(0\le i<D\). In the matrix of
\(\sigma_u K_i\), replace row \(k\) by the sum over all binary
submasks \(u\) of \(k\) of the original rows. This invertible
triangular operation gives the coefficients of
\((1+g^{-P})^kK\). Since \(g=1+W+O(W^2)\), the resulting matrix
is triangular with nonzero diagonal \(QG^P\). The \(K_i\) are
therefore linearly independent over \(\overline{\mathbf F}_2(T)\).

Expanding \(G\) by its sections in the first expression for \(K\)
gives
\[
 K_i=Q\sum_{r=0}^{D-1}\binom ri T^{Pr}(\Lambda_r G)^B.
\]
The Pascal matrix is invertible. In particular the \(D\) sections
are linearly independent over the binary field.

## How soon does that rank appear?

Let \(C_*=\sum c_r\Lambda_r G\) be a nontrivial binary combination.
By the preceding argument
\[
 Z=T^{B+P(D-1)}Q C_*^B=\sum_{i<D}p_i(T)T^B K_i\ne0,\qquad
 \deg p_i<B .
\]
Here are bounds on that expression, normalizing the pole order
of \(T\) at infinity to one.

* Each \(T^B J_r\) is integral at finite places, with pole
  order less than \(2B^2\) at infinity. For the inverse series
  the cleared product uses a projected \(T^e\), \(0\le e<B\),
  and one refined \(Y\). The first costs at most \(B^2/24+B\)
  by summing \(B^2/(48\cdot2^b)\) on the split bits and \(2^b\)
  on the remaining bits, as in the
  [projection bound](proth_diffusion_weighttracecheck.md).
  The second costs less than \(B^2/48\). For the raw series,
  the same estimates apply to the two square factors, with
  extra cost \(B\) from clearing, and less than \(B\) for the
  remaining power of \(S\). Integrality follows from the monic
  theta quadratics and \(S^4+S=T\).
* Each coefficient through \(W^{B-1}\) of \(g^{r-1}\) is integral
  at finite places with pole order less than \(B^2\). For
  \(f_k=[V^k]\Delta(q(1+V))/T\), \(f_1=1\) and \(f_2,\ldots,f_7\)
  vanish. For \(k\ge8\), use the smallest \(2^{j+1}>k\).
  By Lucas the coefficient is a sum of \(Y_{j,b}/T\), integral
  by the [theta ratio product](proth_diffusion_fareycomplete.md).
  Its pole is bounded by \((4^{j-1}-1)/3\le(k-1)^2\).
  Reversion at degree \(k\) uses monomials in the \(f_l\) with
  \(\sum(l-1)=k-1\), by equating successive coefficients, so
  the same squared bound holds for \(g-1\). Multiplying series
  gives at most \(k^2\) at degree \(k<B\).
* Thus \(Z\) is integral at finite places, with pole order less
  than \(4B^2\). Its nonzero norm is a polynomial of degree
  less than \(B^3\). At the chosen branch over zero the order
  is at most this degree by integrality of all conjugates.
  As \(Q(T)=T+O(T^2)\), we get \(\operatorname{ord}_0 C_*<B^2\).

This proves rank \(D\) using only input coefficients below
\(DB^2=2^{2s+3d}\). The two parameters below both satisfy
\(2s+3d\le m-s+4\), within \(29\cdot2^{m-s}\).

| \(s\) | \(d\) | \(2s+3d\) |
|---:|---:|---:|
| 13 | 110,730,924 | 332,192,798 |
| 83,048,203 | 27,682,734 | 249,144,608 |

## Direct controls

The replay used 8,192 terms each of the three series at \(s=13\)
and the raw series at \(s=16,20\). It formed the raw coefficients
from ordinary squares and the inverse component from the reciprocal
of the triangular series. The conversion to \(T\) recursively writes
each input as \(a(q)^2+\Delta(q)b(q)^2\). Substitution back agreed
through degree 511 for all five series. Each binary matrix at widths
2, 4, 8, 16, 32 and 64 had full rank, giving 30 checks. These small
matrices test the construction. The norm bound establishes the
large ranks. The rank replay used 0.3497 internal CPU seconds in
the combined low-priority verification run.

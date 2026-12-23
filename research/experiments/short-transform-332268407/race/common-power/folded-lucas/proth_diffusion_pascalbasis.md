# Cancelling whole dyadic blocks of the odd-square table

The [28-level wheel](proth_diffusion_pascalarc.md) uses one polynomial
table with \(2^{332192867}\) rows. A change of basis pairs the two
halves of each initial interval of row indices. Applied to the actual
input, it gives the exact leading exponent **72,057,594,037,927,935**
of a block of **36,028,797,018,963,968** rows at the zero place.
The same result holds at every selected place on the wheel.
For the last injection alone the boundary contributions cancel for
a further **268,435,455** powers.

The computed block is near the beginning of the table. The prize
queries select deep Laurent coefficients outside this block.
In 12 small cases a higher polynomial term gave an earlier result than
the boundary calculation. [Reproducible comparison](proth_diffusion_pascalbasis.py)

## A trace basis

Use the [scalar tower](grid_parallel_pelldisklowlog.md) with
\(t=\Delta(z)\), \(P=2^h\), \(B_j\) the successive multipliers and
\[
 b_j=B_j/t^{2^j},\quad b_{-1}=1,\quad
 D_j=B_j^2/t,\quad H_j=D_j/(1+D_j),\quad
 g(i)=i\mathbin{\rm XOR}(i\gg1).
\]
The tower gives \(b_j=b_{j-1}(1+D_j)\). Write
\(\mathcal B_s=\prod_{j:s_j=1}B_j\) and define
\[
 T_d=\prod_{j<h}\big(1+H_j+g(d)_j\big)
     =b_{h-1}^{-1}\prod_{j:g(d)_j=1}D_j.
\]
These elements are self-dual for the field trace. At each level
relative conjugation exchanges \(B_j\) with \(t/B_j\), hence
\(H_j\) with \(1+H_j\). The relative traces of the two squares
are one, and that of the cross product is zero. Descending through
the tower gives
\(\operatorname{Tr}(T_d T_e)=[d=e]\).

Take the actual polynomial \(G=t(\sum_{a<H}t^{2\cdot4^a})^8\)
and the [normalized projection](grid_parallel_pelldisklowlog.md#normalization-retains-the-degree)
\(R_h=\sum_i C_{g(i)}\mathcal B_{g(i)}\).
For \(s_i=(i-\operatorname{wt}(g(i)))/2\) define
\[
 \widehat C_i=t^{-s_i}C_{g(i)},\quad
 P_d=\operatorname{Tr}(T_d R_h).
\]
Here \(P_d\) denotes a Laurent polynomial, distinct from the
width \(P\). Use the two mutually inverse triangular matrices of the
[Gray inversion](grid_parallel_pelldisklead.md#an-explicit-inverse-for-the-whole-block),
\[
 U_{di}=[\,g(d),g(i)\text{ agree on zero bits of }i\,],\qquad
 V_{id}=[\,g(i),g(d)\text{ agree on one bits of }i\,].
\]
Then
\[
 T_d=\sum_{i\ge d}U_{di}t^{s_i}\mathcal B_{g(i)},\qquad
 P_d=\sum_{i\le d}V_{id}\widehat C_i,\qquad
 \widehat C_i=\sum_{d\le i}U_{di}P_d.                              \tag{1}
\]

### Two-state proof and exact block sum

Put \(q_j=t^{2^{j+1}-1}\). The order \(s_i+g(i)\) equals the sum of
\(2^{j+1}-1\) over bits with \(i_j=1,\ i_{j+1}=0\).
Indeed a run of ones from l through j contributes
\(2^{j+1}-2^l\) to i and Gray boundaries at j and, if \(l>0\),
at \(l-1\). Substitution gives the claimed weight for that run.

For fixed \(d\), sum the terms of the first identity in (1) from
low bits to high. With row \(i_j\), column \(i_{j+1}\) and
\(e=g(d)_j\), the matrices are
\[
 M_j(0)=\begin{pmatrix}1&0\\q_j b_j&1\end{pmatrix},\qquad
 M_j(1)=\begin{pmatrix}0&b_j\\q_j b_j&1\end{pmatrix}.
\]
A zero input bit requires \(i_{j+1}=e\). Each Gray transition
contributes \(b_j\). A run ending at j also contributes \(q_j\).
As \(D_j=q_j b_j^2\),
\[
 (b_{j-1}^{-1},1)M_j(e)=D_j^e(b_j^{-1},1).
\]
Start with \((1,1)\) and take the column \(i_h=0\). This proves the
first identity of (1), and triangular inversion gives the others.

Now take \(A=2^l<P\). Stopping instead at \(i_l=1\) with all higher
bits zero gives the following identity for the **entire** block.
\[
 \boxed{\displaystyle
 S_A=\sum_{A\le i<2A}C_{g(i)}\mathcal B_{g(i)}
   =t^{A-1}B_l\sum_{d<A}(P_d+P_{2A-1-d})
                    \prod_{j:g(d)_j=1}D_j .}                    \tag{2}
\]
The last bit contributes \(q_l b_l=t^{A-1}B_l\).
The lower l Gray bits agree for each reflected pair. Formula (2)
keeps all higher polynomial coefficients in \(P_d\).

## Which coefficients can enter?

At the place indexed by \(0\le k<P\), write \(v_k\) for order in z.
The [orders of the scalar products](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
give \(\lambda_d(k)=v_k(\mathcal B_{g(d)})\) and
\[
 \begin{aligned}
 v_k(T_d)
 &=\sum_{j:g(d)_j\ne g(k)_j}|2v_k(B_j)-1|\\
 &=2(\lambda_d(k)-\lambda_d(d))+k-d\ \ge |k-d|.
 \end{aligned}
\]
For the second equality use \(v_k(b_{h-1})=-k\) and
\(2\lambda_d(d)=\operatorname{wt}(g(d))-d\).
In particular \(T_d\) has constant term one at its own place and
zero at all others.

Write \(d(d+1)/2=P Q_d+r_d,\ 0\le r_d<P\), and
\(p(n)=[z^n]G(\Delta(z))\) where G is the polynomial in t.
The projection at d is normalized by the odd-square series whose
leading exponent is \((2d+1)^2\). It follows that
\(v_d(R_h)\ge-Q_d\), and its coefficient at \(-Q_d\) equals
\(p(1+8r_d)\). As \(Q_k-Q_d\le k-d\) for \(k>d\), the trace has
order at least \(-Q_d\). Moreover
\[
       [t^{-Q_d}]P_d=p(1+8r_d)\qquad(r_d\le P-1-d).              \tag{3}
\]
Indeed every \(k<d\) gives strictly greater order. For \(k>d\)
a tie requires \(2r_d\ge(k-d)(2P-1-k-d)\), whose right side
is at least \(2(P-1-d)\). Equality can only give \(r_k=0\), where
\(p(1)=0\). This proves the one-sided reading including endpoints.
If also \(r_d\le d\), lower i in (1) cannot alter the answer,
by the same strict positivity bound for \(\widehat C_i\) or
[coefficient isolation](grid_parallel_pelldisklowrank.md#isolating-a-coefficient).

## Boundary terms and the 28-level calculation

Suppose \(2A(2A+1)\le2P\). For \(d<2A\) we have \(Q_d=0\) and
\(r_d\le P-1-d\). All relevant \(P_d\) are regular, with constant
term \(p((2d+1)^2)\) by (3). The boundary part of (2) replaces
each \(P_d\) by that constant. Equivalently keep only the coefficient
of degree \(s_i\) in each \(C_{g(i)}\). At place zero the order of
each product in the sum is
\(2g(d)-\operatorname{wt}(g(d))\), strictly increasing with the
integer mask \(g(d)\). The first unequal pair in increasing mask
order gives the exact boundary leader.

Take \(A=2^{55}\) for the last of the 28 injections. At mask zero
the inputs are 1 and \((4A-1)^2\). The former is unmarked. For
\(n=4A-1\), every positive pair \(n^2=X^2+Y^2\) with Y even has
\(4\mid Y\). An omitted point would have \(2^{30}\mid Y\), so
the positive factors \((n-X)/2,(n+X)/2\) of \(Y^2/4\) would
sum to n, with one odd and the other divisible by \(2^{58}\).
This is impossible at \(n=2^{57}-1\). The finite identity
\[
             2^{57}-1=7\cdot32377\cdot524287\cdot1212847
\]
has distinct prime terms, exactly one of them one modulo four.
The two-square count for \(n^2\) is thus 12 signed ordered points.
Four are on axes, and the other eight give one positive pair with
even second coordinate. Hence the constant at mask zero is one.
All positive powers in the \(P_d\) start later, so for the full
28-level input
\[
                v_0(S_A)=2A-1=72057594037927935.
\]
Every selected Gray mask on the wheel has at least 116,999,998
trailing zeros. For all \(j\le55\), the corresponding folded place
is zero at the lower \(j+1\) Gray bits, so \(v_k(B_j)=2^j\)
as at place zero. The calculation therefore holds at every selected
place. At the high reading these orders are positive while the
required order is negative. This particular block cannot decide the
mark. The table also has much larger blocks where (3) reads deep
poles and the square-boundary simplification does not apply.

### The last injection by itself

For a single level a take \(A=2^{2a+1}\). For odd \(n<4A\), with
\(\nu_2(Y)=a+2\), the even member of \((n-X)/2,(n+X)/2\) is
exactly \(2A\), since its valuation is \(2a+2\) and it is
smaller than \(4A\). The odd member is a square. Thus the marked
square indices are precisely \(d=A+2j(j+1)\), \(0\le j<2^a\).
The largest folds to \(2^{a+1}-1\), with Gray mask \(2^a\).
Every other folded index is at least \(2^{a+1}\), hence has larger
mask. The boundary order is exactly \(2A+2^{a+1}-2\).
At \(a=27\) this is **72,057,594,306,363,390**. Higher polynomial
terms must be considered separately for this restricted input.

## Checks

Direct multiplication of the scalar series agreed on 508 trace
basis elements and 94 whole dyadic blocks. Equation (3) matched
854 direct readings and the independent boundary formula matched
828 bits from the binary butterfly. The first five single-injection
boundary orders were 4, 18, 70, 270 and 1,054.
In 39 comparisons the boundary series differed from the full block
at the tested precision. In 12 the full block began earlier.
The replay also checked the prime identity and both 28-level
exponents. One low-priority M4 run took 0.354067 Python CPU seconds,
0.92 seconds elapsed and 72,138,752 peak resident bytes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalbasis.py
~~~

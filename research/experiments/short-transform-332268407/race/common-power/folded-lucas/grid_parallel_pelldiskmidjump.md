# Two ternary dissections of the first paired query

For the [first requested coefficient](grid_parallel_pelldiskmidprobe.md#the-first-unresolved-calculation)
\(V_{134201400}\), a dissection by three combines the actual scales in
one residue into a single sequence of powers. A second dissection gives
a four-state rule for the resulting coefficients. In the interval
before the first correction to the common shift, the plus residue has
166,096,406 terms after one dissection. After two, the minus residue
vanishes there and the plus residue has between \(2^{204597105}\) and
\(2^{204597106}\) nonzero terms.

This counts coefficients after the scale cancellations and residue
selection, before the final substitution weights. The [replay](grid_parallel_pelldiskmidjump.py)
evaluates that weighted sum on smaller queries. Computing the prize
query from the compressed representation remains open.
Applying the [final weights through Euler's series](grid_parallel_pelldiskmidweight.md)
determines one contribution to each bit.

## A common shift

Use \(q=332192808,\ H=2^{27},\ K=2^{q-3}\) and \(0\le j<H\).
All series are binary. Write
\[
  f(t)=\sum_{r\ge0}t^{4^r},\quad G(t)=t f(t)^8,\qquad
  \Delta(z)=z\psi(z)^8=\sum_{a>0\ {\rm odd}}z^{a^2},\qquad
  \Psi(\Delta(z))=\psi(z).
\]
Put \(E=4(H-j)2^q,\ L_\pm=1+(4H\pm1)2^q\). Then
\[
 V_j=\bigoplus_{\pm}[z^{L_\pm}]\Delta(z)^E G(\Delta(z)).
 \tag{1}
\]
Indeed \(G(\Delta)\) counts positive \(x^2+8y^2\) modulo two.
At \(1+(4\ell\pm1)2^q\) the weight from the shift is
\([z^{j-\ell}]\psi(z)^{8(H-j)}\) by Frobenius. All other positions
have weight zero since E is divisible by \(4\cdot2^q\). Up to degree
\(j<H\) the factor \(\psi^{8H}\) contributes only its constant.
This is the [inverse composition formula](grid_parallel_pelldiskmidprobe.md#how-an-isolated-mark-locates-itself).

## First dissection

Let \(B=\Delta(z^9),\ A=\Delta(z)+B\). The exponents of A are
1 modulo three. Then
\[
 A^3=\Delta(z^3),\qquad B=G(A).
 \tag{2}
\]
For a proof, the odd-square series satisfies
\(\Delta(z)\Delta(z^3)=\Delta(z)^4+\Delta(z^3)^4\).
On the left the coefficient at \(4m\) for odd m counts positive odd
\(a,b\) with \(a^2+3b^2=4m\). It equals the number of ideals of norm
m in the Eisenstein integers. Indeed this norm-Euclidean ring has six
units. Modulo two the units map two-to-one onto the three nonzero
elements of the field of four elements. For each ideal, four of the
six generators thus have odd a and b in the expression
\((a+b\sqrt{-3})/2\). Independent signs give four choices for each
positive pair. Counting ideals modulo two cancels conjugate pairs.
A conjugation-invariant ideal is an integer ideal times at most one
factor of the ramified prime over three, so the surviving norms are odd
squares and three times odd squares. These give the right side.

Use this equation at z and \(z^3\) and add. Dividing by A gives
\(A^3=\Delta(z^3)\). The second equation follows because
\((B/A)^4+B/A=A^8\), with \(B/A\) of positive order.
Additivity of f now gives
\[
 G(\Delta)=B+G(B)+A f(B)^8+A f(A)^{16}.
 \tag{3}
\]
The first two terms have support 0 modulo three and the third has
support 1. Only \(A f(A)^{16}=\sum_{r\ge0}A^{1+16\cdot4^r}\)
remains in residue 2. Equation (3) combines all scales before
selecting coefficients.

## Second dissection and weights

Take the ordinary ninth root \(T=B^{1/9}=z\psi(z^9)^{8/9}\) with
leading coefficient one. Put \(X=T^8,\ R(u)=(1+f(u))^{-1/3}\).
Then
\[
 f(A)=T R(T^3),\qquad
 C(X)=\Delta/T=X+R(X^3)^{-1},\qquad
 D(X)=G(\Delta)/T=X+C(X)f(X^9)+X^2R(X^3).
 \tag{4}
\]
Indeed, with \(x=f(T^3)\), set \(e=T(1+x)^{-1/3}\).
Then \(e^3=x+x^2+x^3\), so \(e^9(1+e^3)=T^9=B\).
The equation has a unique solution beginning with T, by extracting
the ninth root and solving successively for the coefficients.
Since \(f(A)\) satisfies it by (2), this proves the first identity.
Use \(A=B/f(A)^8\) for C and (3) for D.

Write \(J_\pm=K(4j\pm1)\). A complete reading of (1) is
\[
 \boxed{\displaystyle V_j=\bigoplus_{\pm}
 \bigoplus_{0\le 9d\le J_\pm}
   [X^{J_\pm-9d}]\,C(X)^E D(X)\ \cdot\
   [u^d]\,\Psi(u)^{L_\pm/9}.}
 \tag{5}
\]
For a term of degree s in the product, the T power is
\(m=E+1+8s\). Its z degrees are all m modulo 72. To reach
\(L_\pm\) we need \(m=L_\pm-72d\). Its weight is then
\([z^d]\psi(z)^{L_\pm/9-8d}\), giving the second coefficient in
(5) by substitution of \(\Delta\), since \(z\Delta'/\Delta=1\).
Fractional powers of units with odd denominator are unique over the
binary field.

## Counting the actual surviving coefficients

Set \(j=134201400=H-8\cdot2041\), so \(4j+1=536805601\).
We have \(E=2041\cdot2^{q+5}\) and
\((J_+,J_-)\equiv(2,4)\bmod9\). Thus \(C^E=1\bmod X^{2^{q+5}}\).
Both upper limits \(J_\pm\) exceed this interval. At the first
dissection the corresponding shift \((\Delta/A)^E\) likewise
starts with one and first changes at degree \(8\cdot2^{q+5}\) in A.
The plus residue there selects just the powers \(1+8s\) of A with
\(s=2\cdot4^r<2^{q+5}\). Their count is \(b=q/2+2=166096406\).

For the second dissection the terms \(X+C f(X^9)\) in D have
degrees 1 modulo nine or 0 modulo three. They miss both requested
residues. The last term \(X^2R(X^3)\) misses the minus residue.
For plus, we need exactly
\[
 s=2+3n,\qquad n\equiv0\bmod3,\qquad
 0\le n<2(4^b-1)/3,\qquad [u^n]R(u)=1.
 \tag{6}
\]
These are coefficients of the specific input, including its arithmetic
cancellations. Individual weights in (5) can still vanish.

Set \(S=(1+f)R,\ V=(1+f)^2R,\ W=(1+f)^3R\), using V locally for
the third state. Taking the four sections \(4a+d\mapsto a\) gives

| State | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| R | S | R | 0 | 0 |
| S | V | 0 | R | 0 |
| V | W | V | S | R |
| W | S | 0 | 0 | 0 |

Indeed \(R=(1+f)R^4\), \(f=u+f^4\) and \(W=S^4\).
All four states have constant one. Start at R and read n in base
four from the low end. A transition to zero rejects n. Track its
digit sum modulo three and whether the digits so far give a smaller
number than the same length of repeated twos. A digit other than
two overrides the earlier comparison. This gives 24 states. Raise
the transition-count matrix to b and sum the ending counts with
remainder zero and strict inequality. With 100-bit ball arithmetic
the replay encloses the base-two logarithm of the count in
\[
 204597105.68720742004871050809 \ \pm\ 4\cdot10^{-21}.
\]
An explicit list of these terms is infeasible. The count requires
only a small matrix because it omits the weights in (5).

## What changes when the weights are included

Keep the actual j fixed and write \(J_\pm=9a_\pm+r_\pm\) with
\(0\le r_\pm<9\). Put \(Z_r(u)=\sum_{d\ge0}u^d[X^{9d+r}]C^E D\).
The desired bit is the coefficient at \(a_+\) in
\[
 Z_{r_+}(u)Y^{L_+}+u^{a_+-a_-} Z_{r_-}(u)Y^{L_-},
 \qquad Y=\Psi(u)^{1/9}.
\]
The full weighted series is transcendental over \(\mathbf F_2(u)\).
Indeed C and D are algebraic by (4) and \(f^4+f=t\). Filtering by
ninth roots of unity and then taking \(X=u^{1/9}\) shows that every
\(Z_r\) is algebraic. The first has constant one at \(r_+=2\).
The [inverse odd-square variable](proth_eta_field.md#returning-to-the-normalized-series)
\(z(u)=u/\Psi(u)^8\) is transcendental, so Y is transcendental too.
The two exponents are distinct and positive, so the displayed
nonconstant polynomial in Y cannot have algebraic value.

In particular a finite-state rule on the digits cannot give every
coefficient of this weighted series. Otherwise its binary sections
would form a finite set. Their span over \(\mathbf F_2(u)\) lies in
the span of their squares by the even-odd decomposition. The latter
dimension is at most the former, by squaring a spanning set. Thus the
spans coincide, forcing linear dependence among iterated squares of
the weighted series and hence algebraicity. This leaves the cost of
reading one fixed position open.

## Checks

The replay compared the first 8,192 coefficients of R to an
independent fractional power, and the first 8,192 coefficients of
the first dissection's residue 2 to direct square-series products.
It substituted back both series in (4) through 1,024 compressed
positions each. The matrix counts agreed with enumeration at all
lengths 1 through 9. Finally (5) matched 76 paired coefficients
including 33 ones at \(q=4,6,8,10,12\) against the
[original generator](grid_parallel_pelldiskmidseries.py).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidjump.py
~~~

# A Frobenius trace and its twelve-element quotient

The [orbit test](grid_parallel_sqrootbridge.md) can be stated as equality of two polynomials, or as one coefficient of the first polynomial. I evaluated both for the prime 746,497 and the composite 3,779,137. The prime produced identical traces with 124,416 terms each. At the composite the traces differed at 69,024 positions. [Single-threaded replay](grid_parallel_sqfrob.py)

At a prize-size prime, even the first coefficient below the leading term of one relative irreducible factor has a large representation cost. Express it as \(A(\zeta)/B(\zeta)\) at a primitive N-th root of unity, with arbitrary exponents and coefficients in \(\mathbb F_5\). Either B needs **more than \(2^{83048200}\) terms** or A needs **more than \(2^{249144614}\) terms**. This allows all cancellations, including use of the full cyclotomic relation.

## One coefficient and one identity

Take a surviving [balanced label](grid_parallel_sqlines.md) and its [twelfth root](grid_parallel_sqgenerate.md). Use
\[
 N=1+36U^4,\quad D=6U,\quad s=D/12=U/2,\quad
 K=(N-1)/D=6U^3,\quad t=12K=72U^3,\quad q=5^s\bmod N .
\]
Write \(I=6U^2\) and \(2L=\epsilon 3U(I-1)-I\bmod N\), with \(\epsilon=1\) for \(U=3\bmod5\), and \(-1\) otherwise. At a prime five has order \(N-1\) and \(L=q^K\bmod N\). At a composite \(L\notin\langle q\rangle\bmod N\) by the [proper-divisor exclusion](grid_parallel_sqrootbridge.md).

In \(\mathbb F_5[X]/(X^N-1)\) form
\[
 T(X)=\sum_{i=0}^{t-1}X^{q^i},\qquad
 Y(X)=\sum_{j=0}^{11} X^{L^j},\qquad
 W(X)=\sum_{i=0}^{K-1}Y(X^{q^i}).
\]
Then
\[
 [N\text{ prime}]=[T=W]=[T(X^L)=T(X)]=[X^L]T(X),
\]
with the coefficient taken at the representative \(0<L<N\).

At a prime, q has order t. The pairs \(i+Kj\) in W run through the full orbit once, and L occurs exactly at index K in T. At a composite, T has support in \(\langle q\rangle\) and is nonzero since \(T(1)=t\ne0\bmod5\). Its L-translate has disjoint support, whereas W is invariant under multiplication of exponents by L. In particular L has coefficient zero in T. Both equalities can equivalently be tested modulo \(1+X+\cdots+X^{N-1}\) because the two sides agree at one and \(5\nmid N\).

## What survives the quotient

Suppose N is prime. For a primitive N-th root \(\zeta\) in characteristic five, the geometric polynomial is irreducible over \(\mathbb F_5\) since five is primitive. Consequently \(\zeta,\ldots,\zeta^{N-1}\) form a basis. Put
\[
 H=\langle q\rangle\subset\mathbb F_N^\times,\qquad
 \eta=T(\zeta)=\sum_{u\in H}\zeta^u .
\]
The s successive fifth-power conjugates of \(\eta\) sum disjoint cosets of H and are linearly independent. Thus \(\eta\) generates a normal basis of \(\mathbb F_{5^s}\) over \(\mathbb F_5\). Over \(\mathbb F_{5^s}\) the factor containing \(\zeta\) has degree t, with coefficient \(-\eta\) at degree \(t-1\).

Likewise \(Y(\zeta)\) generates a normal basis of degree \(M=(N-1)/12=3U^4\). First passing to the twelve-element quotient gives
\[
 \operatorname{Tr}_{\mathbb F_{5^M}/\mathbb F_{5^s}}\big(Y(\zeta)\big)=\eta.
\]
Thus the first coefficient of the corresponding degree-K factor after quotienting is again \(-\eta\).

The quotient degree exceeds \(2^{332192813}\) at the target height. In particular any nonzero linear image over \(\mathbb F_5\) of this field that respects multiplication by \(Y(\zeta)\) has dimension at least M. Indeed a kernel stable under that multiplication is stable under every element of the field, hence is zero or the whole field.

## Sparse rational representations

For \(c\ne0\bmod N\) put \(J_c=|H\cap(H+c)|\). The multiplicative characters of \(\mathbb F_N^\times\) trivial on H number s. Extend them by zero at zero, including the trivial character. Their average is the indicator of H. Expanding the two indicators in \(J_c\) and scaling the variable by c gives Jacobi sums times complex numbers of absolute value one. The pair of trivial characters contributes \(N-2\) before division by \(s^2\). Every other Jacobi sum has absolute value at most \(\sqrt N\), by the finite-field Jacobi sum bound. Hence
\[
 J_c\ \le\ (N-2)/s^2+\sqrt N\ <\ 151U^2 .
\]
Indeed \(s=U/2\), and the two terms are below \(144U^2\) and \(7U^2\).

Take \(\eta=A(\zeta)/B(\zeta)\) with \(B(\zeta)\ne0\), reducing all exponents modulo N and combining equal terms. Let b be the number of denominator terms. Suppose \(b\le U/5\). In cyclic multiplication \(B(X)T(X)\), each of the b translates of H has more than
\[
 t-(b-1)151U^2>t/2
\]
positions missed by every other translate. These singleton coefficients are nonzero regardless of the denominator weights.

The cyclic polynomial \(A-BT\) vanishes at \(\zeta\), hence is a constant multiple of \(1+X+\cdots+X^{N-1}\). If the constant is zero, A has more than \(bt/2\) terms by the singleton count. Otherwise A is nonzero at every position outside the union of the translates. That leaves at least \(N-bt>bt/2\) terms, since \(bt\le(72/5)U^4\). In both cases the numerator needs more than \(36U^3\) terms. With \(U\ge2^{83048203}\) these give the two bounds above. Changing the sign of the coefficient does not change the argument.

This limits explicit rational functions in the primitive root with prime-field coefficients. A compact circuit, a computation acting directly on one coefficient, or a different scalar identifying compositeness may bypass the representation.

## Checks

The replay factored geometric polynomials for \(N=37,73,97,157,193\) over the base field and in twelve extension-field cases with \(s>1,\ 12s\mid N-1\). All 71 relative factors had the expected degree, trace coefficient and full normal rank. These smaller auxiliary primes test the finite-field calculation using their own \(L=5^{(N-1)/12}\).

| U | N | Nonzero terms of T | Nonzero terms of W | Differences | Coefficient at L |
|---:|---:|---:|---:|---:|---:|
| 12 | 746,497 | 124,416 | 124,416 | 0 | 1 |
| 18 | 3,779,137 | 5,752 | 69,024 | 69,024 | 0 |

For \(U=12\), the six nonzero shift classes modulo H had overlaps \(21215,20652,20644,20640,20636,20628\). The replay tested every binomial denominator up to a monomial shift, scalar and multiplication of exponents by H. After allowing any constant multiple of the cyclotomic relation, the minimum numerator weight was 206,402. The complete replay took 3.71 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqfrob.py
~~~

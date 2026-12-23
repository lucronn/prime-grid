# Exact row support after reverse cancellation

After just **157 reverse steps**, the [binary transform](grid_parallel_pelldiskmix.md)
requires at least \(2^{130}\) distinct coefficient rows for each of the
8,334,407 trial survivors, and for **every nonempty XOR** of their marks.
This counts the formal requests after merging identical terms modulo two
and dropping every term with nonpositive order numerator. At a deeper
cut every one of the \(2^{166096405}\) rows occurs.

This rules out explicitly listing the surviving rows of that transform.
It is a bound on the linear map with the coefficients at the cut treated
as inputs. The actual coefficients come from a special scale polynomial.
A method using their correlations, the [mirror identity](grid_parallel_pelldisksecond.md),
arithmetic zero certificates or a structured sum can change the work.
The bound gives no lower limit on the cost of those methods.

[Replay](grid_parallel_pelldiskreversebound.py) ·
[High reading](grid_parallel_pelldisklead.md) ·
[Conjugate orders](grid_parallel_pelldisklowrank.md)

## Exact row test

Let \(N=1+4k\), \(0<k<2^{D-1}\), and \(2^{D+1}\mid k^2\).
The prize reading uses \(D=m+29=332192837\). Stop the reverse
calculation at any \(0\le h\le D\). Write
\[
 L=2^h,\quad v=k\bmod 2L,\quad u=\min(v,2L-1-v),\quad
 g(I)=I\mathbin{\rm XOR}(I\gg1),\quad w_I=\operatorname{popcount}(g(I)).
\]
For a bit at degree a of row \(g(I)\) at this cut, put
\[
 b=L(2a+w_I)-I(L-1-I).
\]
Use the [orders at zero](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
\(\lambda_I(u)=v_u(\mathcal B_{g(I)})\) and define
\[
 E_I(u)=2L(\lambda_I(u)-\lambda_I(I))+u(u+1)-I(I+1).
\]
The weighted minimum property gives \(E_I(u)\ge0\). The exact rule is
\[
 \boxed{\quad g(I)\text{ occurs iff } E_I(u)<k,\qquad
              b_{\max}(I)=k-E_I(u)\ \text{when it occurs}.\quad}
\]
For an XOR of readings with the same u, use the largest k in the XOR.

### Every positive input can be tested independently

Allow finite Laurent polynomials temporarily. One forward step consists
of row shifts, an invertible binary matrix, more shifts and an even/odd
split. These operations have a two-sided inverse. At size \(2L\) the
output index K folds to \(j=\min(K,2L-1-K)\). Upon merging even and odd
powers, the matrix in Gray indices is the [upper triangular matrix](grid_parallel_pelldisklead.md#one-step-back)
\(U_{ji}\) with unit diagonal. Its inverse is upper triangular too.
For an incident input i the weight relation \(2A_{\rm out}=A_{\rm in}+i\)
gives
\[
 b_{\rm in}=b_{\rm out}-(i-j)(2L-1-i-j).
\]
When inverting a unit output at j, the inverse uses only \(i\le j\),
so \(b_{\rm in}\ge b_{\rm out}\). Thus a single input monomial at
the cut with \(b>0\) lifts all the way to a finite polynomial
\(f\in t\mathbf F_2[t]\), since at depth zero \(b=2a\).
Running this polynomial forward recovers the monomial. In the forward
direction \(i\ge j\), so every path from it retains positive b. This
also shows that the reverse order test discards none of its contribution.

### Leading term of the selected projection

For this f let \(t=\Delta(z)\), \(G=t f(t)^8\). The
[projection identity](grid_parallel_pelldisklowlog.md#normalization-retains-the-degree)
and [high coefficient isolation](grid_parallel_pelldisklowrank.md#isolating-a-coefficient)
hold for every such polynomial. Indeed the zero-section identity uses
only \(G=t f^8\), and positivity in the isolation proof uses \(f(0)=0\).
Here \(k(k+1)/2\bmod 2^D=k/2\), so the single prescribed high
coefficient reads \([z^N]G(\Delta(z))\).

The selected exponent N is congruent to \((2u+1)^2\bmod 8L\).
Project G to this residue class. Its projection is the corresponding
projection of t times the \(8L\)-th power of the u-conjugate of
\(t^a\mathcal B_{g(I)}\). Its first z exponent is exactly
\[
 (2u+1)^2+8L(a+\lambda_I(u))=1+4(b+E_I(u)),
\]
using \(2\lambda_I(I)=w_I-I\). The leading coefficient is one.
Consequently no larger b than \(k-E_I(u)\) can contribute, and at
equality the contribution is one. The required a is integral because
\(k-u(u+1)\) is divisible by \(2L\). When b is positive, the inverse
argument ensures the monomial occurs in the polynomial input space.
This proves the row test, including cancellation of all duplicate paths.
The leading term for the largest k is beyond every smaller target on
the same projection, so it survives their XOR as well.

## How many rows are forced

For \(r\le h\), take all I in the aligned block of \(2^r\) consecutive
indices containing u. Their Gray words agree with \(g(u)\) at bits
\(i\ge r\). Writing \(g(I)_i\) for a bit and \(v_u(B_i)\) for its order,
\[
 E_I(u)=(I-u)(L-1-I-u)
 +L\sum_{i<r}(g(I)_i-g(u)_i)(2v_u(B_i)-1).
\]
The order formula gives \(|2v_u(B_i)-1|\le 2^{i+1}-1\). It follows that
\(E_I(u)\le3L(2^r-1)\). The entire block occurs if this bound is below k.

The [disk progression](grid_parallel_pelldisk.md) has
\(k=2^{m-2}\ell+2^{q-2}Z\), \(\ell=1+15t'\).
For \(t'=0,1,2,3\) the respective divisors 13, 19, 120907 and 11
exclude the first four labels. Hence every trial survivor has
\(k>61\cdot2^{m-2}\). All labels have the same u at \(h\le m-3\),
since their differences are multiples of \(2^{m-2}\). At both
\((h,r)=(m-128,130)\) and \((166096405,166096405)\) we have
\(3\cdot 2^{h+r}=48\cdot2^{m-2}\), giving the stated bounds.

For \(h\le q-3\), one can count a further explicit family. Then
\(u=0,\ n=k/(2L)\) is integral, and \(\lambda_I(0)=g(I)=s\).
The maximal requested degree in row s is \(a=n-s\) if b is positive.
Every \(0\le s< L\) with \(s\le n/2\) works, since the inverse Gray
index satisfies \(I\le2s\) and \(2(n-s)\ge2s\).
At \(h=q-3=330095653\) this gives more than \(61\cdot2^{2097151}\)
distinct rows. At \(h=166096417\) it gives more than
\(61\cdot2^{166096387}\).

## Reduced verification

The replay walked the [literal predecessor rule](grid_parallel_pelldisksecond.py)
and canceled repeated requests at every step. For all 83 admissible
top readings at depths 5 through 13 it compared the exact row sets
and maximum b values at 937 label/cut pairs, covering 5,185 occupied
rows and 111,225 surviving terms. It also checked 650 multi-label XOR
prefixes with a common u. At prize size the replay rebuilds Z and
checks the first four exclusions and the exponent inequalities directly.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskreversebound.py
~~~

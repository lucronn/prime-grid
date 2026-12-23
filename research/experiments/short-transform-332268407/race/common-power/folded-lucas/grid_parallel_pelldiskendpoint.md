# Cancelling the intermediate quintic levels

The entire product for the [shifted disk](grid_parallel_pelldisk.md)
can be expressed using two matrices, one at each endpoint, and a
permutation with monomial weights. After the terminal correction and
the initial projection, a **single column** suffices. The formula
below includes all powers at every site. Keeping only the easiest
repeated power missed 37 of 56 primes in one control.

This removes the explicit sequence of 143,067,654 substitutions.
The remaining column is expensive. To reduce all requested indices
to \(0,\ldots,71582788\) at once, the matrix has dimension
\(2^{332192806}\). A smaller matrix leaves much larger coefficient
indices. A fast method for evaluating the required product of one
row and one column remains open.

[All-path checks](grid_parallel_pelldiskendpoint.py) ·
[Grouped transfer and controls](grid_parallel_pelldiskjump.md) ·
[Earlier full-width transform](grid_parallel_pelldiskseries.md)

## A single column for the prime grid

Work over the binary field. Let \(S=K+B,\ B=2^{332192808}\),
\(K=1+Z_0 2^{330095656}\) with the [constructed integer](grid_parallel_pelldisk.py).
Put \(k=(S-17)/15+Bt\) and \(0\le t<71582789\).
Use the [theta coordinate](grid_parallel_pelldisketa.md) and the
[triangular series](grid_parallel_pelldisklambert.md#the-first-sections-of-the-disk)
\[
 u=\lambda(z)=\sum_{n>0}(z^{n^2}+z^{5n^2}),\quad
 \psi(z)=\sum_{j\ge0}z^{j(j+1)/2},\qquad
 C(u)=1+u+u^2,\quad Q(u)=1+u^3.
\]
Let \(\mathcal L(u)=u/z,\ \Psi(u)=\psi(z)\), using the inverse
of \(\lambda\). Put \(x(z)=u/(1+u)\) and \(W(z)=\psi(z)^2/Q(u)\).
The input required by the decoder is
\[
 J_t=[u^k]F,\qquad
 F=(1+u)^{98/15} C(u)^{14/3}\mathcal L(u)^{S/15}.
\]
Once J is known, \(Q(\lambda) J(\lambda)\) gives the raw marks.
Trial filtering and a separate [proof](grid_parallel_pelldiskfull.md)
are required.

For any power of two \(8\le h\le B\) set \(L=h/4\) and write
\(\Lambda_{L,j}\sum f_n z^n=\sum_{b\ge0}f_{Lb+j}z^b\).
Use the least nonnegative residues
\[
 a=15^{-1}\bmod 2L,\quad \eta=(a-1)/2,\qquad
 i=\frac{(-S/15\bmod h)-1}{4},\qquad
 \sigma=\frac{S/15+4i+1}{h}.
\]
Here \(i\) is even, \(0\le i<L\), and \(\sigma\) has odd denominator
after cancellation. Define a matrix and a row, indexed from zero:
\[
 D(z)_{bj}=\Lambda^z_{L,b}\big(W(z)x(z)^j\big),\qquad
 \ell_j(u)=(1+u)\Lambda^u_{L,L-1}
 \big(u^\eta (1+u)^{2/15} C(u)^{2/3}(u/(1+u))^j\big).
\]
Since \(x=z+\cdots\) and \(W(0)=1\), \(D(0)\) is lower triangular
with diagonal one. With \(e_i\) the i-th unit column, the answer is
\[
 \boxed{\displaystyle
 J_t=[u^{(k+4i+2+2a)/h-1}]
 \mathcal L(u)^\sigma\ \frac{\ell(u)D(z(u))^{-1}e_i}{1+u}.}       \tag{1}
\]
At \(h=B\), \(2a=(13B+2)/15,\ i=(B-K-15)/60\) and
\(\sigma=2/15\). The exponent in (1) is exactly t. For instance
taking \(h=2048\) instead gives dimension 512 and \(i=68\), with
the step between successive requested coefficients still
\(2^{332192797}\).

### Direct check independent of the tower

For any column \(c(z)\), interleaving \(D(z)c(z)\) gives
\(W(z)\sum_j x(z)^j c_j(z)^L\). For \(c=D^{-1}e_i\)
this equals \(z^i\). In the definition of \(\ell\), pull each
\(c_j^L\) inside the section. This gives
\[
 \ell c/(1+u)=\Lambda^u_{L,L-1}
 \big(u^\eta(1+u)^{2/15} C(u)^{2/3} z^i Q(u)/\Psi(u)^2\big).
\]
Pull \(\mathcal L^\sigma\) inside as well. Since
\(L\sigma-i=(S/15+1)/4\), the right side of (1) is
\[
 [u^{k/4}]\, f,\quad
 f=(1+u)^{2/15}C(u)^{2/3} Q(u)\mathcal L^{(S/15+1)/4}/\Psi^2 .
\]
The identity \(\Psi^8=\mathcal L(1+u)C(u)^5\) gives \(F=Q^3 f^4\).
The only exponent of \(Q^3=1+u^3+u^6+u^9\) divisible by four is
zero, proving (1). This also explains why the apparent elimination
of the long chain need not reduce the work of the original section.

## The product at both endpoints

Let \(y=e(z)\) be the [quintic parameter](grid_parallel_pelldisketa.md#a-degree-five-recursion-for-the-inverse),
\(A(y)=1+y+y^4,\ P(y)=y+y^4+y^5,\ v=\lambda(z^5)\).
Then \(x(z)=P(y)/A(y),\ x(z^5)=y^5,\ u=P(y)/(1+y^5)\).
Define the slope \(J(y)=C(y)^4/A(y)\), and the matrix of
[all nine powers](grid_parallel_pelldiskjump.md#the-nine-matrices)
\[
 N(y)_{ij}=\sum_{d=0}^8 y^d [w^{L(d+1)-2-5j}]
 C(w)^3 A(w)^i P(w)^{L-1-i}.
\]
For \(s=5^r\), define the monomial permutation
\[
 \mathcal P_s(z)e_j=z^{\lfloor(sj+(s-1)/4)/L\rfloor}
                     e_{(sj+(s-1)/4)\bmod L}.
\]
Along the correct branches the complete matrix product in increasing
order of j satisfies
\[
 \boxed{\displaystyle
 \prod_{j=0}^{r-1}\frac{N(e(z^{5^j}))}{J(e(z^{5^j}))}
       =D(z)^{-1}\mathcal P_s(z)D(z^s).}                        \tag{2}
\]
The first equation of the actual ladder uses \(u\) in place of
\(x(z)\). Its extra slope factor \(1+u\) is the denominator of (1).

To prove the one-step identity, reduce polynomials in w modulo
\(w^L-y^L=(w+y)^L\). In this ring
\[
 \sum_{i=0}^{L-1} x(z)^i A(w)^i P(w)^{L-1-i}
 =(P(w)+x(z)A(w))^{L-1}=J(y)^{L-1}(w+y)^{L-1}.
\]
The first equality uses odd binomial coefficients, the second the
simple root y with the displayed slope. Multiplying by
\(C(w)^3 w^{5j}\) replaces that factor by its value at y.
Reading the coefficient of \(w^{L-2}\) yields
\[
 \sum_i x(z)^i \left(N(y)_{ij}/J(y)\right)^L
      = y^{5j+1} A(y)/C(y).
\]
Indeed the coefficient of \(w^{L-2}\) in \((w+y)^{L-1}\) is y.
From the rational formulas for u and v,
\((u+u^4)/(v+v^4)=(C(y)/y)^4\) and \(A(y)=(1+u)/(1+v)\).
Also \(W(z)^4=(u+u^4)/(z(1+u)^4)\). It follows that
\(yA(y)/C(y)=zW(z^5)/W(z)\). Multiplication by W now interleaves
the columns of \(D(z)N(y)/J(y)\) as \(z W(z^5)x(z^5)^j\).
This is precisely the action of \(\mathcal P_5(z)D(z^5)\).
Telescoping proves (2), since
\(\mathcal P_s(z)\mathcal P_t(z^s)=\mathcal P_{st}(z)\).

## How the right endpoint disappears

Use even r, \(p=-S/(15s)=1+8b,\ p_0=p\bmod h\) and
\(\beta=(p-p_0)/h\). With \(V(z)=u/z\), the infinite correction
satisfies \(\mathcal C(u)=1/(\psi(z)V(z)^b)\). The
[finite cutoff](grid_parallel_pelldiskseries.md#removing-twelve-quintic-levels-at-the-prize-dimensions)
agrees on every requested coefficient, so use the infinite series
during the proof. Define
\[
 R(X)=X^{(p_0-1)/4}(1+X)^{-(p_0+3)/4}
             \mathcal C((X/(1+X))^2).
\]
The terminal vector has entries \((\Lambda_{L,j}R)(x(z^s))\).
Multiplying by \(D(z^s)\) interleaves it in the local variable w,
later set to \(z^s\), as
\[
 W(w)R(x(w))=w^{(p_0-1)/4} V(w)^{-L\beta}/C(\lambda(w)).
\]
The only even coefficient of \(1/C(\lambda(w))\) that can be
nonzero is its constant one. In fact \(w\lambda'=\lambda+\lambda^4\)
implies \((1+w\partial_w)(1/C)=1\).

All odd columns of \(\ell D^{-1}\) vanish. In the direct check above,
\(z Q(u)=u Q(u)^2/u'(z)\) has only odd powers of u since \(u'(z)\)
has only even powers of z. The exponent \(\eta\) is odd for
\(h\ge8\). Thus for odd column index the series inside the section
has only even powers. The permutation preserves parity for even r.
Only the single terminal index \((p_0-1)/4\) survives, with value
\(V(z^s)^{-\beta}\). Its image is index i with monomial
\(z^\rho,\ \rho=\lfloor(sp_0-1)/h\rfloor\).
The residual unit \((\lambda(z^s)/u^s)^\beta\) from the original
section cancels the terminal value. Using \(z^\rho=u^\rho V^{-\rho}\)
and \(-s\beta-\rho=\sigma\) gives (1).

## Independent calculations and cost

The [FLINT replay](grid_parallel_pelldiskendpoint.py) multiplied all
nine matrices at each site after solving for the roots. For
\(L=2,4,8,16\) and \(r=1,2,4\), both sides of (2) after multiplying
through by D agreed on **261,120 coefficients**, including nonzero
terms in every case. It then solved for one column by series
elimination, with no quintic roots, and compared the decoded marks
to direct circle counts on 1,024 requests across 14 parameter choices.
These reuse labels across block sizes. Both \(B=16\) and \(B=256\)
were tested with \(h=B\).

The last output index in (1) grows as \(B\cdot71582788/h+O(B/h+1)\).
For every allowed h, dimension times required prefix length is at
least \(B\cdot71582788/4>2^{332192832}\). Storing that prefix for
each entry of even one column is infeasible. This bound applies to
explicit storage. The open computational question is how to evaluate
the specific contracted column without generating either the entire
column or the long prefix.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskendpoint.py
~~~

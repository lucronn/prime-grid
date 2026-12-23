# Detecting a prime through cycles of a quadratic Fourier operator

A single operator for a product of Proth labels has a cycle of
length divisible by \(2^M\) exactly when at least one label is
prime. This gives a determinant test, a binary Jordan block test
and an exact product readout. For the [sieved labels](proth_cm58wrapchirp.md)
the exponent is \(M=332192807\).

A limitation of this approach is sharp. The parity of
**every** polynomial determinant on the permutation depends
only on the odd part of the longest cycle. Over characteristic
zero, a rational polynomial singularity test that isolates the
top power of two needs degree at least \(2^{M-1}\).
The polynomial attaining the bound has just two terms, but its
exponent still costs \(M-1\) ordinary repeated squarings. The
controls below establish the identities at reduced size.
[Replay](proth_cm58wrapadjoint.py)

## From a dense unitary matrix to cycles

On residues modulo odd \(n\), use \(e_n(x)=\exp(2\pi i x/n)\),
modular halves, and any \(w\) with \(\gcd(w^2-4,n)=1\). Set
\[
 U_{xy}=n^{-1/2}e_n(w x^2/2-xy),\quad
 (W(a,b)f)(x)=e_n(b(x-a/2))f(x-a).
\]
The \(n^2\) matrices \(W(a,b)\) form an orthogonal basis under
the trace inner product by summing additive characters on each
shift diagonal. Direct substitution gives
\[
 U W(a,b) U^{-1}=W(b,wb-a).
\]
In this basis the adjoint action \(Z\mapsto U Z U^{-1}\) is the
permutation matrix \(A\) of the linear map
\[
                  L=\begin{pmatrix}0&1\\-1&w\end{pmatrix}.
\]
All modular statements about \(A\) use this integral permutation
matrix. In particular \(\operatorname{Tr}A^t=|\operatorname{Tr}U^t|^2\)
counts the fixed vectors of \(L^t\). For \(w=58S\) of the
[original chirp](proth_cm58wrapchirp.md), this is the square of
its Lucas GCD.

For \(d\mid n\) write \(h_d=\operatorname{ord}_d L\), \(h_1=1\).
Every vector of additive order \(d\) has orbit length \(h_d\).
Indeed, dividing the coordinates by \(n/d\) reduces to primitive
vectors modulo \(d\). At \(p^a\parallel d\), adjoining a root
\(\lambda\) of \(X^2-wX+1\) splits the matrix with distinct
eigenvalues \(\lambda,\lambda^{-1}\) because their difference
is a unit. Use either a split root in the local ring or the
unramified quadratic extension. A primitive vector retains a
unit coordinate in an eigenbasis. Fixing it forces
\(\lambda^t=1\), hence \(L^t=I\). CRT gives the claim.

The number of such vectors is
\(J_2(d)=\prod_{p^a\parallel d}p^{2a-2}(p^2-1)\).
Consequently
\[
 \boxed{\det(I-X A)=
     \prod_{d\mid n}(1-X^{h_d})^{J_2(d)/h_d}}.
\]
The full \(h_n\)-cycle occurs, and every other length divides
\(h_n\). Write \(c_p=((w^2-4)/p)\) for the Legendre symbol.
Frobenius fixes \(\lambda\) or inverts it according to \(c_p\).
Thus \(h_p\mid p-c_p\) and
\(h_{p^a}\mid p^{a-1}(p-c_p)\), by raising an identity modulo
\(p^j\) to the \(p\)-th power to gain another digit. In particular
\(\nu_2(h_{p^a})=\nu_2(h_p)\).

## A coefficient that works on the whole family

Take distinct pairwise coprime labels
\(n_i=1+k_i2^M,\ k_i=29s_i^2,\ s_i\equiv1\bmod6\), with
\(M\ge3\) odd and \(n_i<(2^M-1)^2\). The size condition holds
at prize scale since \(k_i<2^{63}\). Every label is \(17\bmod24\).
Let \(H=\prod_i n_i\) and form the operator at modulus \(H\).

At a prime label the two conditions needed are
\[
     ((w^2-4)/n_i)=1,\qquad ((w+2)/n_i)=-1.
\]
The original coefficient can be restricted to labels having
these two Jacobi signs. Two alternative rational coefficients
work on **all** labels, using modular inverses of three.

| \(w\) | \(w^2-4\) | \(w+2\) |
|---|---|---|
| \(-2/3\) | \(-32/9\) | \(4/3\) |
| \(10/3\) | \(64/9\) | \(16/3\) |

The discriminants are units. The signs follow from the characters
of \(-1,2,3\) at \(17\bmod24\). For \(10/3\) the eigenvalues
are explicitly \(3,1/3\). At a prime \(n_i\) the split root
satisfies \(w+2=(\lambda+1)^2/\lambda\), hence
\(\lambda^{(n_i-1)/2}=-1\). It follows that
\(\nu_2(h_{n_i})=M\).

For a composite \(n_i\), a prime divisor \(p\) cannot have
\(2^M\mid p-c_p\). Otherwise \(p\) and \(n_i/p\) are each
congruent to \(c_p=\pm1\bmod2^M\), so both are at least
\(2^M-1\), contradicting the size condition. Thus the period
of every composite has two-adic valuation below \(M\).
Since \(h_H=\operatorname{lcm}_i h_{n_i}\),
\[
 \boxed{\exists\, i:\ n_i\text{ prime}
     \quad\Longleftrightarrow\quad \nu_2(h_H)=M
     \quad\Longleftrightarrow\quad
        \det(I+A^{2^{M-1}})=0 .}
\]
The last equivalence holds over characteristic zero, since
the eigenvalues of a full cycle include all \(h_H\)-th roots
of unity, and \(1+X^{2^{M-1}}\) vanishes exactly at primitive
\(2^M\)-th roots.

### Recovering the product

Write \(D=\operatorname{lcm}_i k_i\), which is odd. There is
also a \(2\)-by-\(2\) readout over the label ring,
\[
  \gcd\big(H,\det(I+L^{D2^{M-1}})\big)
              =\prod_{i:\ n_i\ {\rm prime}} n_i.
\]
At every prime label the power is \(-I\). At any prime divisor
of a composite, an eigenvalue of that power equal to \(-1\)
would require its initial order to have two-adic valuation \(M\).
This proves the formula. It uses the [common odd exponent](proth_cm58wraplcm.md)
and the same long power. With \(w=10/3\) it reduces to checking
the ordinary base-three power and its inverse.

### A low-degree test for some composites

On one label, a prime forces \(3\nmid h_n\) because \(h_n\mid n-1\)
and \(3\nmid29s^2\). For \(P(X)=1+X+X^2\), a cycle of length
\(h\) contributes zero to \(\det P(A)\) if \(3\mid h\), and
three otherwise. In the latter case cubing permutes the
nonidentity \(h\)-th roots, so the factors
\((1-\zeta^3)/(1-\zeta)\) cancel and \(P(1)=3\) remains.
Therefore
\[
 \det(I+A+A^2)=
 \begin{cases}
  0 & 3\mid h_n,\\
  3^{\#\text{cycles}} & 3\nmid h_n .
 \end{cases}
\]
A zero rejects the label. On the product, a zero means at least
one component fails this order test. The degree is small, but a
dense determinant has dimension \(n^2\). The cycle formula still
needs the divisibility of the unknown period.

## What the determinant loses

Over \(\mathbf F_2\), a cycle of length \(h=2^v o\) with \(o\)
odd is the cyclic module with polynomial
\[
                 X^h-1=(X^o-1)^{2^v}.
\]
The factor \(X^o-1\) is squarefree. At eigenvalue one this cycle
has a single Jordan block of size \(2^v\). Thus on the whole
permutation the largest such block has size \(2^{\nu_2(h_n)}\).
On a single cycle the nullity of \((I+A)^j\) is
\(\min(j,2^v)\). Consequently the presence criterion on \(H\)
is also equivalent to an increase in nullity from
\(j=2^{M-1}\) to \(j=2^{M-1}+1\). It is an exact rank criterion.

By contrast for **every** integer polynomial \(P\), with
\(o_n\) the odd part of \(h_n\),
\[
 \det P(A)\text{ even}
  \quad\Longleftrightarrow\quad
 \gcd_{\mathbf F_2[X]}(P,X^{o_n}-1)\ne1 .
\]
Indeed an eigenvalue giving a zero on any cycle also occurs on
the full cycle. All these parities together therefore depend
only on \(o_n\). Recovering the two-part using extra arithmetic
relations between the modulus and the odd part remains outside
this statement.

Two more congruences follow from the cycle counts. For \(d>1\),
\[
       J_2(d)/h_d\quad\text{is a multiple of}\quad
       \prod_{p^a\parallel d}p^{a-1}(p+c_p)\ \ge\ \varphi(d),
\]
since \(h_d\) divides the product of the local period bounds.
This multiplicity is even. If the determinant is even, every
full-period block contributes an even integer, so the determinant
is zero modulo \(2^{\varphi(n)}\). If it is odd, every block
determinant is odd and the groups for \(d>1\) contribute one
modulo eight, giving \(\det P(A)\equiv P(1)\bmod8\).

Over characteristic zero compare a period \(h\) of two-adic
valuation \(M\) with \(h/2\). The roots of unity lost by halving
all have orders divisible by \(2^M\). The degree over the rationals
of any such root is at least \(\varphi(2^M)=2^{M-1}\). Therefore
the singularity of any nonzero rational polynomial of smaller
degree is identical on the two cycle spectra. The binomial in
the boxed test attains the bound. This compares spectra, without
requiring both periods to occur among the labels. The degree
argument gives no general operation lower bound for sparse
polynomials, direct period tests or other ways of taking ranks.

## Independent computations

For both universal coefficients and
\(n=17,41,65,89,161,425\), the replay enumerated cycles by
moving every point of the two-dimensional grid. It compared
them with orders obtained by reducing the local group bounds
using direct modular matrix products. The last ring includes
\(425=5^2\cdot17\). It also formed the complex matrices \(U\),
checked four Weyl identities on each and compared 720 dense
spectral traces with the fixed-point counts. The largest
absolute error divided by one plus the count was below
\(3.2\cdot10^{-11}\).

For all 63 nonzero binary coefficient lists of length six on
each of 12 operators, integer cycle resultants, binary Gaussian
elimination on the longest cycle, and the odd-part polynomial
GCD agreed on determinant parity. The checks included the exact
three-cycle test, the two stronger determinant congruences and
the Jordan nullities through one beyond the block size.

At \(M=13\) the three labels for \(s=1,7,13\) are
237,569, 11,640,833 and 40,148,993. FLINT finds only the last
prime. The period and product readouts agreed on all seven
nonempty subsets for each coefficient. The pooled checks used
the \(2\)-by-\(2\) readout and the cycle singularity criterion.

| \(w\) | \(h_{237569}\) | \(h_{11640833}\) | \(h_{40148993}\) |
|---|---:|---:|---:|
| \(-2/3\) | 7,392 | 67,896 | 40,148,992 |
| \(10/3\) | 7,392 | 158,424 | 40,148,992 |

The replay used 0.546 internal CPU seconds, 1.49 seconds elapsed
and 68,616,192 peak resident bytes on one low-priority thread.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapadjoint.py
~~~

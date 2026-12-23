# Splitting the two weighted lines into binary sections

The [two-line search](grid_order_new_theta36_circle.md) needs one
52-bit word. Splitting the Euler and Jacobi factors by their lowest
\(s\) bits, then taking arbitrary rational linear combinations on each
side, requires exactly **\(2^{s-2}\) products** for the entire translated
series. The count holds even if all 45 million addresses agree on
those bits. A finite high-index table also has an exponential rank.
Both conclusions concern intermediate objects. The cost of computing
just the desired word remains open.

## The weighted series

Use \(R=2^s\ge4\), \(N=332192810\), \(X=2^N\), \(W=9699690\),
\(S=4Wq\), \(r=1+2Wq\), \(K=\lceil X/S\rceil\). Here q is the
product of 216,697 distinct 512-bit primes. Take \(K\le A_j<2K\),
\(2K\le B<3K\), \(L=22500000\). The addresses and weights are
\[
 k_{j,i}=(r+S(A_j+iB)-13)/24,\qquad
 w_{j,i}=u^{jL+i}\quad (j=0,1,\ 0\le i<L).
\]
The element u has order \(2^{26}+1>2L\) in \(F=\mathbf F_{2^{52}}\).
Merge coincident addresses and write \(w_k\) for their combined
weights. At most two distinct tags occur at an address, so these
weights are nonzero.

Let \(P_m=[t^m]E(t)^{13}\) modulo two, zero at negative indices.
By the [Euler and Jacobi identities](grid_order_new_theta36_line.md#which-coefficient-to-read)
this counts \(a+b=m\) modulo two for
\[
 a=(x^2-1)/24,\quad b=(y^2-1)/2,\quad
 x,y>0,\quad (x,6)=1,\quad y\text{ odd}.
\]
Write
\[
 U_\alpha(z)=\sum_{a\equiv\alpha\bmod R} z^{\lfloor a/R\rfloor},
 \qquad V_\beta(z)=\sum_{b\equiv\beta\bmod R} z^{\lfloor b/R\rfloor}.
\]
Take \(0\le\alpha,\beta<R\) with \(4\mid\beta\). All these classes
occur by the explicit representatives below. The desired word is the
constant coefficient of the Laurent series
\[
 \mathcal Y(z)=\sum_{n\in\mathbf Z} z^n\sum_k w_k P_{k+nR}
   =\sum_{\alpha,\beta} C_{\alpha\beta}(z) U_\alpha(z)V_\beta(z),
 \quad
 C_{\alpha\beta}(z)=\sum_{k\equiv\alpha+\beta\bmod R}
      w_k z^{(\alpha+\beta-k)/R}.
\]
The exponent includes the carry from adding the low residues.

The \(R\times R/4\) matrix C has full column rank over \(F(z)\).
At \(z=1\) it consists of selected columns of the cyclic convolution
matrix for \(D(t)=\sum_k w_k t^k\) with the column indexing reversed.
In \(F[t]/(1+t^R)\), where \(1+t^R=(1+t)^R\), this polynomial
is a unit because
\[
 D(1)=\sum_{a=0}^{2L-1}u^a=(1+u^{2L})/(1+u)\ne0.
\]
The full convolution is invertible, hence a maximal minor of C
survives specialization. Only the Laurent polynomial matrix is
evaluated at one.

## Independence of the products

At fixed R all \(R^2/4\) products \(U_\alpha V_\beta\) are independent
over \(F(z)\) even modulo rational functions. This adapts the
[ray-class isolation argument](grid_record_cartier13.md#even-the-univariate-products-are-independent)
to \(\mathcal O=\mathbf Z[(1+\sqrt{-3})/2]\).

Clear denominators in a proposed relation, combine identical terms,
and take sufficiently high coefficients. Each surviving term
\([z^{n+j}]U_\alpha V_\beta\) counts positive pairs in its two
specified coordinate classes for
\[
 x^2+12y^2=Q(n)=24\big(R(n+j)+\alpha+\beta\big)+13.
\]
Fix a target term. For each distinct competing form choose a different
prime \(\ell>3\) with \(\ell=2\bmod3\) avoiding the nonzero
intercept differences. All forms have slope \(24R\). Set the
competing value to \(\ell\bmod\ell^2\), thereby prescribing
\(n\bmod\ell^2\) and leaving the target a unit there. The competitor
cannot be a norm because this inert prime has valuation one.

For the target choose representatives x,y as below. Prescribe the
element \(\gamma=x+2y\sqrt{-3}\) modulo \(4\cdot24R\mathcal O\).
At each auxiliary \(\ell^2\) prescribe an element with norm the
required target value. The finite field norm is onto the units modulo
\(\ell\), and a nonzero coordinate permits lifting the norm one digit.
The Chinese remainder theorem combines these prescriptions into one
element coprime to the ray modulus \(4\cdot24R\prod\ell^2\).

The prime ideal theorem in ray classes gives arbitrarily large degree-one
prime ideals in the class of \((\gamma)\), since prime ideals of higher
residue degree have density zero. Each has a generator \(\gamma'\)
congruent to \(\gamma\) modulo the ray modulus by the definition
of that class. The factor four ensures that in
\(\gamma'=x'+2y'\sqrt{-3}\) both coordinates are integers with their
specified residues modulo \(24R\), even in the half-integral basis of
\(\mathcal O\). Its prime norm fixes a large integer n in the target
form satisfying every required congruence. Taking absolute coordinates
preserves the two square residues. A prime 13 modulo 24 has exactly
one positive pair by the [Eisenstein representation count](grid_order_new_theta36_line.md#which-coefficient-to-read).
This isolates the target even from terms with the same form, since
the two residues determine j once that form is fixed. Its coefficient
must vanish, proving independence.

Consequently any expression for \(\mathcal Y\) as a sum of products of
rational linear combinations of the U's with rational linear combinations
of the V's must realize the same coefficient matrix C. Each product
adds at most one to rank. Grouping by \(\beta\) achieves the lower
bound \(R/4\).

## The finite table before summing the antidiagonal

Set \(T=\max k\), \(r'=T\bmod R\), and use offsets \(g=T-k\).
Let c count distinct offset classes modulo four. Define
\[
 X_\alpha(h)=[z^h]U_\alpha,\qquad
 Y_\alpha(j)=\sum_g w_{T-g}\#\{b:g+b=Rj+r'-\alpha\},
 \quad H(h,j)=\sum_\alpha X_\alpha(h)Y_\alpha(j)
\]
over F at nonnegative indices. Summing H on \(h+j=\lfloor T/R\rfloor\)
gives the required word. Only \(\alpha\equiv r'-g\bmod4\) contribute,
so the table has rank at most \(cR/4\).

Suppose the minimum address and all gaps between distinct addresses
exceed \(32R^2\). An entire rank-\(cR/4\) minor then lies in
\(h+j\le\lfloor T/R\rfloor\).

* For \(R\le n<2R\), choose \(x=1+12n\). The resulting
  \(a=n+6n^2<24R^2\) runs through every residue once, since
  differences are an odd multiple of the difference of n's.
  Both adjacent admissible exponents are more than R away. Thus
  these high rows of X form a permutation matrix.
* Order offsets from least to greatest. At the first g in each new
  class use \(R/4\le m<R/2\), \(y=1+4m\). Then
  \(b=4m+8m^2<2R^2\) runs through every multiple of four modulo R
  once, by the same difference argument after dividing by four.
  Its adjacent exponents are more than R away. In column
  \(j=\lceil(g+b-r')/R\rceil\) the entry at
  \(\alpha=Rj+r'-g-b\) therefore gets the unique contribution
  \(w_{T-g}\) from g. Larger offsets cannot reach this column.
  Smaller offsets contribute only in previously encountered classes.
  This gives a block triangular minor with invertible diagonal blocks.

Every selected pair satisfies \(R(h+j)<26R^2+\max g+R\le T\).
The rank conclusion applies to any decomposition into products of
separate functions of h and j agreeing throughout this triangle.

At \(s=55366090\) the hypotheses hold for every draw since distinct
addresses differ by at least \(S/24=(W/6)q>2^{110732187}\).
At \(s=166096345=N/2-60\), the minimum address exceeds \(X/24\)
and different positions i have gaps at least \(SK/24\).
A nonzero gap at equal i can be at most \(32R^2\) only when
\(0<|A_0-A_1|\le 32\cdot24R^2/S\). For independent uniform starts
its probability is at most
\[
 \frac{2\cdot32\cdot24 R^2}{SK}\le1536\cdot2^{-120}<2^{-109}.
\]
Ties were merged. Thus with probability above \(1-2^{-109}\) this
finite table needs at least \(2^{166096343}\) separable terms.

## Small exact checks

The [replay](grid_order_new_theta36_section.py) used
\(W=6,\ q=503,\ X=2^{20},\ K=A_0=87,\ L=6\).
At \(R=4,8,16,32\), the products and their shifts by zero, one and
two had binary ranks 12, 48, 192 and 768 respectively, all full.
The five draws gave the following ranks at \(R=32\).

| B | \(A_1\) | Rank of C at one | Finite minor rank |
|---:|---:|---:|---:|
| 175 | 156 | 8 | 32 |
| 176 | 156 | 8 | 16 |
| 176 | 87 | 8 | 8 |
| 192 | 87 | 8 | 8 |
| 194 | 87 | 8 | 16 |

At \(B=192,\ A_1=87\) every target agrees modulo 32. Across all four
moduli, five draws and shifts from −2 through 2, **100 weighted words**
agreed with direct dense Euler products. Direct divisor-pair counts
confirmed all 352 distinct labels. There were 72 marks including 67
primes confirmed by FLINT. The replay took 0.254 single-thread CPU
seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_section.py
~~~

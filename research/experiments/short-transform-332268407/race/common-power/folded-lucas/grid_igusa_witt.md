# A filtered unit-root transfer and a sparse parity reader

For \(D=2m+1,\ q=2^D\), take the ordinary elliptic curves
\(E_t:y^2+xy=x^3+t\) over \(\mathbf F_q\), with \(t\ne0\).
Write \(z_t=q+1-\#E_t(\mathbf F_q)\) and let \(\alpha_t\) be the odd
root of \(X^2-z_tX+q\). Put \(\ell_t=-\log(\alpha_t)/4\).
Let \(\mathcal E\) be the binary Artin–Hasse exponential and form
\[
 T_m(W)=\sum_{t\ne0,\ 3\nmid z_t}\mathcal E(W)^{\ell_t}
                          \in\mathbf F_2[[W]].
\]

For the [two parity queries](grid_translate_family.md), put
\(R=166096393,\ L=2^R,\ m=166096419\). The entire readout reduces
to **at most \(3R\) individual high coefficients per query**. With
\(\tau(W)=\sum_{i\ge0}W^{2^i}\), and \(c=1,3\), the answer is
\[
 \boxed{\quad \sum_{a\in A_c}[W^{aL/4}]\,\tau(W)T_m(W),\qquad
            A_1=\{4,3,2\},\quad A_3=\{4,3,1\}.\quad}                 \tag{1}
\]
Equivalently one needs the coefficients at \(aL/4-2^i\), \(0\le i<R\).
The \(i=R,a=4\) term vanishes since \(m>0\) and \(T_m\) has order \(m\).

The series has an exact transfer with a sharp obstruction to
short linear recurrences. A monic recurrence in \(m\) over
\(\mathbf F_2[[W]]/(W^L)\) for the full series from \(m=0\)
requires order **exactly \(2^{83048196}\)**. Even starting at the
prize depth requires order greater than \(2^{83048195}\).
A direct way to compute just the high coefficients in (1) remains
open. [Replay](grid_igusa_witt.py) · [Single-coefficient formula](grid_igusa_code.md) ·
[Rank for isolated answers](grid_igusa_scalar.md)

An [unweighted cubic trace](grid_cube_trace.md) gives this series by
an even projection. At low precision the resulting [single eigenvalue
algorithm](grid_cube_pole.md) gives a table of grouped answers.

## From class numbers to the filter

For \(D\ge3\), \(z_t=1\bmod4\) since \(E_t\) has a rational point
of order four. The ordinary curves with the same nonzero \(j=1/t\)
are this curve and its quadratic twist, whose trace has opposite
sign. Thus the ordinary Deuring class-number theorem counts the
parameters for a fixed \(z=1\bmod4\) by the sum of class numbers of
the orders of discriminants \(-n/f^2\), \(f^2\mid n=4q-z^2\).
Since \(n=7\bmod8\), none of the extra-unit exceptions occurs.

For \(n=7\bmod24\) this sum modulo two equals the divisor-pair
parity of the [sphere](grid_sphere_tree.md). Indeed write
\(n=d s^2\), \(d\) squarefree. Genus theory gives even class number
for \(-d\) unless \(d=p\) is prime. The order of conductor \(u\mid s\)
has class number
\(h(-d)\prod_{\ell^j\parallel u}\ell^{j-1}(\ell-({-d}/\ell))\).
For \(d=p\), precisely the \(p\)-power conductors contribute odd
terms. Their number \(1+\nu_p(s)\) has the parity of
\(\#\{a:a\mid n\}/2\). For odd \(D\), the restriction \(3\nmid z\)
is exactly the condition \(n=7\bmod24\) among odd \(z\).

There is a direct test of this restriction in the parameter field.
Write \(t=b^3\), possible uniquely because \(D\) is odd. The
3-division polynomial is \(x^4+x^3+t\), by the doubling formula.
Its rational roots correspond to Frobenius-stable lines on \(E_t[3]\).
The determinant of Frobenius is \(-1\bmod3\), so a stable line is
equivalent to eigenvalues \(1,-1\), or \(3\mid z_t\).
Putting \(w=b/x\) gives \(w^4+w=b\). The kernel of this binary
linear map has two elements and its image is the trace-zero
hyperplane. Therefore
\[
             3\nmid z_t\quad\Longleftrightarrow\quad
             \operatorname{Tr}_{q/2}(b)=1.                          \tag{2}
\]

## Reading a class in the Artin–Hasse coordinate

The [unit-root identity](proth_diffusion_orbit_trace.md) gives
\(\alpha_t\in1+4\mathbf Z_2\). Assume \(R\ge3,\ D\ge R+2\).
Then \(\alpha_t=z_t\bmod 2^{R+2}\), so the target
\(z_t=1+2^R c\bmod 2^{R+2}\) is equivalent to
\(\ell_t=-cL/4\bmod L\). This uses the 2-adic logarithm on
\(1+4\mathbf Z_2\), which preserves valuations of differences.

Write \(X=\mathcal E(W)-1=W+\cdots\). The desired coefficient in
the basis \((1+X)^j,\ 0\le j<L\), is given by
\[
 [X^{L-1}](1+X)^{cL/4-1}T_m(W(X)),
\]
by the binary binomial theorem. Change formal residues back to \(W\).
Here \(X^{-L}=W^{-L}+O(1)\) and
\(dX/dW=\mathcal E(W)\tau(W)/W\). The result is
\([W^L]\tau(W)\mathcal E(W^{L/4})^c T_m(W)\).
Through degree three in \(u\), the series \(\mathcal E(u)\)
is \(1+u+u^2\) and its cube is \(1+u+u^3\). This proves (1).

## Two transfer matrices

Use the [Witt source identity](proth_diffusion_character.md) with
Teichmüller representatives \([t]\). It gives
\[
 \ell_t=\sum_{d>0\ {\rm odd}}\gamma_d
                 \sum_{i=0}^{D-1}[t^{d2^i}],\qquad
 \nu_2(\gamma_d)=\lfloor\log_2d\rfloor+3(\operatorname{popcount}(d)-1).
\]
For each set bit \(s\) of \(\gamma_d\) take the indicated factor in
\[
 G(W,t)=\prod_{d,s}\mathcal E(W^{2^s}t^d)
        =\sum_{k\ge0}g_k(W)t^k .
\]
Then \(\mathcal E(W)^{\ell_t}=\prod_i G(W,t^{2^i})\).
Indeed the characteristic-zero Artin–Hasse logarithm is
\(\sum_{j\ge0}Y^{2^j}/2^j\). In the product over conjugates the
Teichmüller sum is invariant under every such squaring shift.
Exponentiating and reducing gives the asserted factorization.
The standard product
\(\mathcal E(W)=\prod_{j\ {\rm odd}}(1-W^j)^{-\mu(j)/j}\)
also follows by taking logarithms.

Put \(e_k=[W^k]\mathcal E(W)\), with \(g_k=e_k=0\) at negative
indices. Write \(v\) for \(W\)-adic order. Then
\[
 v(g_k)\ge k,\qquad [W^k]g_k=e_k.
\]
Indeed \(2^s\ge d\), with equality only at \((d,s)=(1,0)\).
For \(i,j\ge0\), define
\[
 M_{ij}=W^{j-i}g_{2i-j},\qquad N_{ij}=W^{j-i}g_{2i-j+1}.
\]
Their row orders are at least \(i\) and \(i+1\) respectively.
The exact transfer is
\[
                   T_m=\operatorname{tr}((MN)^m M).                \tag{3}
\]

To show this, use (2) and replace \(\operatorname{Tr}(b)\) by
\(b\) in the sum over \(b\ne0\). The conjugate sums coincide since
the weight is Frobenius invariant and \(D\) is odd. A choice of
exponents \(k_i\) from the \(D\) factors survives precisely when
\[
          1+3\sum_{i=0}^{D-1}2^i k_i=h(q-1)
\]
for a positive integer \(h=1\bmod3\). Start at \(h+1\), successively
add \(3k_i\) and divide by two. Every step is integral by this
equality and the terminal state is \(h\). States alternate from
\(3j+2\) to \(3i+1\), then from \(3j+1\) to \(3i+2\). These steps
respectively require \(k=2i-j\) and \(k=2i-j+1\).
The initial and final quotient indices coincide. The factors
\(W^{j-i}\) telescope, proving (3). At precision \(W^L\), retaining
rows and columns \(0,\ldots,L-1\) suffices by the row orders.

## Exact spectral orders

Work first with the leading \(K\)-by-\(K\) truncations of \(M,N\),
and put \(B=MN\). The row-leading matrices of \(M,N\) have entries
\(e_{2i-j+\delta}\) for \(\delta=0,1\). Every leading principal
minor of either has determinant one. To see this, lift before
binary reduction. Factor the integral Artin–Hasse series over
\(\mathbf Q_2\) as \(\exp(W)\mathcal E(W^2)^{1/2}\).
The second factor acts by a lower triangular row transformation
of determinant one. The remaining \(n\)-row determinant, with
negative factorial indices interpreted as zero, is
\[
 \det\left(\frac1{(2i+\delta-j)!}\right)_{0\le i,j<n}
  =\frac{\prod_{0\le i<j<n}2(j-i)}
               {\prod_{i=0}^{n-1}(2i+\delta)!}.
\]
This follows by scaling the rows and taking the Vandermonde in
falling factorials. The expression has valuation zero because
\(\nu_2((2i+\delta)!)=i+\nu_2(i!)\).

Write
\[
 \det(I+zM(N+uI))=\sum_{n=0}^K(c_n+u d_n+O(u^2))z^n.
\]
Cauchy–Binet gives \(v(c_n)=n^2\) and
\(v(d_n)=n(n-1)\) for \(1\le n\le K\). For \(c_n\) the least-cost
row and intermediate sets are both \(0,\ldots,n-1\). For \(d_n\)
the \(M\) rows have this same least set. The \(n-1\) rows of \(N\)
must be \(0,\ldots,n-2\), and the identity row takes index \(n-1\)
since its column lies in the \(M\) row set. In both cases the
leading minors just calculated give the unique minimum contribution.

The successive Newton slopes are \(2i+1,\ 0\le i<K\), each of
multiplicity one. Thus the eigenvalues \(\lambda_i\) are simple with
\(v(\lambda_i)=2i+1\). They belong to \(\mathbf F_2((W))\), since
each scaled nonzero residual root is simple and equals one.
Writing \(T_m^{(K)}=\operatorname{tr}(B^m M)\), differentiation in \(u\)
gives
\[
 \sum_{m\ge0}T_m^{(K)} z^{m+1}
  =\frac{\sum_n d_n z^n}{\prod_i(1+z\lambda_i)}
  =\sum_{i=0}^{K-1}\frac{z w_i}{1+z\lambda_i}.
\]
At \(z=1/\lambda_i\) the numerator has order \(-(i+1)^2\), attained
only at \(n=i+1\). Removing the pole in the last expression gives
order \(v(w_i)-(2i+1)-i(i+1)\) for this same numerator. Hence
\(v(w_i)=i\). In particular \(T_m\) has order \(m\).

## Optimal monic recurrence precision

For a starting index \(s\ge0\) define
\[
 \Delta_n=\det(T_{s+i+j})_{0\le i,j<n},\qquad \Delta_0=1.
\]
In the finite truncation this expands over \(n\)-element sets of
eigenvalues as the product of the \(w_i\lambda_i^s\) times the
squared Vandermonde, summed over those sets. The unique least-order
set is \(0,\ldots,n-1\), since both the weight and eigenvalue orders
strictly increase. For every \(K\ge n\) this gives the same order.
The traces converge coefficientwise to (3), so
\[
 v(\Delta_n)=\frac{n(n-1)}2+s n^2+\frac{n(n-1)(2n-1)}3.
\]

For polynomials define the bilinear form
\(\langle X^i,X^j\rangle=T_{s+i+j}\). The monic degree-\(n\)
orthogonal polynomial \(Q_n\) is obtained by appending to the
first \(n\) rows of \(\Delta_{n+1}\) the row
\((1,X,\ldots,X^n)\) and dividing the determinant by \(\Delta_n\).
All coefficients are integral. Indeed the same Vandermonde
expansion for its numerator multiplies each set contribution by
\(\prod_{i\ {\rm in\ set}}(X+\lambda_i)\). Each coefficient has order
at least \(v(\Delta_n)\), also in the limit. Orthogonality follows
from repeated rows, and
\[
 v\langle Q_n,Q_n\rangle=v(\Delta_{n+1}/\Delta_n)
                =2n^2+n+s(2n+1).
\]
Every monic order-\(n\) recurrence polynomial \(Q\) has the same
pairing with \(Q_n\). Thus all residuals
\(\langle Q,X^j\rangle,\ j\ge0\), cannot vanish to any greater
precision. Conversely \(Q_n\) attains this precision since the
monic \(Q_j\) form an integral orthogonal basis. This proves the
sharp bound for recurrences with coefficients independent of \(m\).

For \(s=0\), the smallest \(n\) with \(2n^2+n\ge2^{166096393}\)
is \(2^{83048196}\). At \(s=166096419\) substituting
\(n=2^{83048195}\) still falls below the target. This concerns
full distribution recurrences over the indicated truncated ring.
Formula (1) permits other methods for the two isolated answers.

## Checks

The replay constructs (3) to 64 coefficients and separately computes
binary Kloosterman sums by cyclic convolution on eight fields of odd
degrees 1 through 15. It checked (2) at 43,682 nonzero parameters,
kept 21,845, and matched the full distribution on each field.
Direct factorization confirmed 96 reader answers including 39 ones.
Fourteen small Hankel valuations matched the formula. One thread
used about 0.8 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_igusa_witt.py
~~~

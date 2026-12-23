# A common binomial row for a Mersenne batch

One polynomial evaluated at the twelfth roots of unity gives an exact
primality decision for every member of a batch. The direct implementation
matched 2,985 batches. Its short evaluation still needs the Lucas chain.
For the full [December 20 selection](grid_inspector_mersenne_packet.md),
a fixed linear recurrence generating the normalized weights of the
entire polynomial needs order at least **\(2^{332237682}\)**.
Evaluating only the required residue is a different problem.

[Replay](grid_inspector_mersenne_binombatch.py) ·
[Single signed progression](grid_inspector_mersenne_sparsebinom.md) ·
[Earlier shared Lucas calculation](principal_mersenne.md)

## Combining the decisions

Take a set S of at least two odd prime exponents,
\(a=\min S,\ t=\max S\le 2a-2\). Write
\[
 M_p=2^p-1,\quad A_p=2^{p-1},\quad n=\sum_{p\in S} A_p,
 \quad F(Z)=\prod_{p\in S}(1+Z^{A_p}).
\]
Form one degree-\(2n\) polynomial
\[
 G(X)=X^n F((1+X)^2/X)
     =\prod_{p\in S}\left(X^{A_p}+(1+X)^{2^p}\right).
\]
Reduce G modulo \(X^4-X^2+1\) and \(P=\prod_{p\in S} M_p\).
**All four coefficients vanish modulo \(M_p\) exactly for the prime
members.**

Indeed let \(\zeta\) denote X in this quotient,
\(\alpha=2+\zeta+\zeta^{-1}\), so \(\alpha+\alpha^{-1}=4\).
Writing \(L_0=4,\ L_{j+1}=L_j^2-2\), we get
\[
 G(\zeta)=\zeta^n\alpha^{n/2}\prod_{p\in S}L_{p-2}.
\]
Both prefactors are units. If a prime q dividing some \(M_r\) divides
a trace \(L_{p-2}\), the root of \(Z^2-4Z+1\) in the corresponding
finite field has order \(2^p\). Frobenius fixes or inverts it, hence
\(q=\pm1\bmod 2^p\). The complementary divisor is then of opposite
sign modulo \(2^a\). A proper split requires
\(M_r\ge(2^a-1)^2>2^t-1\), impossible. Conversely a prime member
has its own zero by Lucas–Lehmer. This proves the claim even if
a composite member has repeated prime divisors.

One can also use the original signed sums
\(D_h=\sum_j(-1)^j\binom{2h}{h+6j}\). With independent signs on
the indices below t, set
\[
 h=2^{t-2}+\sum_{p<t,\ p\in S}\epsilon_p 2^{p-2}.
\]
These are distinct positive integers. Expanding the trace product
and pairing opposite signs gives
\[
 \prod_{p\in S}L_{p-2}
       =\sum_{\epsilon}(3D_h-2^h).
\]
The literal expansion needs \(2^{|S|-1}\) signed sums. Formula G
combines all the terms without listing them.

The fast trace implementation computes each selected trace while
advancing to \(L_{t-2}\). It can also use the
[existing two-endpoint test](grid_census_detect.md).
For variable starting trace u the product is a monic polynomial of
degree \(n/2\), strictly between \(2^{t-2}\) and \(2^{t-1}\).
Computing that formal polynomial with additions and binary products
therefore takes at least \(t-1\) multiplication layers. The bound
allows shared subexpressions. At the actual seed 4, one dense
residue modulo P for the 2,328,329-label selection already exceeds
96.69 decimal TB since \(\log_2 P>|S|(a-1)\).

## Replacing the product by a single weighted row

For a polynomial H of degree at most N put
\[
 H(X)=\sum_{k=0}^{N}\binom Nk w_k X^k.
\]
A recurrence of order r here means any nonzero coefficients
\(c_0,\ldots,c_r\) over a characteristic-zero field satisfying
\(\sum_{j=0}^r c_j w_{i+j}=0\) at all \(0\le i\le N-r\).
This includes periodic masks and sums of exponentials. The outer
coefficients may be zero. The matrix with entries \(w_{i+j}\)
then has dependent columns.

Existence of such a relation is invariant under every invertible
linear change of the two homogeneous variables. For the form
\(Y^N H(X/Y)\) take the rth derivatives with j derivatives in X
and \(r-j\) in Y. Their coefficient matrix has entries
\(N^{\underline r}\binom{N-r}i w_{i+j}\), with falling factorial
notation. Linear changes act by invertible transformations on both
the variables and the derivative operators. In particular, we may
shift X by minus one before testing for a relation.

Set \(A=A_a\). For **any** scalar c the weights of
\(H=G-cX^n,\ N=2n\) require order at least A. For \(c=1\)
the bound is \(2A+1\). Thus treating the central monomial as a
separate cheap correction still leaves a large order.

To prove this, observe
\[
 H(Y-1)=(1-c)(Y-1)^n+Y^{2A}(Y-1)^{n-A}
                  +O(Y^{2A+1}).
\]
For \(c=1\) the first nonzero coefficient occurs at \(2A\).
The square Hankel matrix with indices from 0 through \(2A\)
has a nonzero antidiagonal and zeros before it, so it is
invertible. The needed coefficients exist since \(n\ge 2A\).

Otherwise, after removing nonzero row and column factors, the
first A by A matrix has entries
\(\binom n{i+j}/\binom{2n}{i+j}\).
Divide each row by its first entry and clear its denominator
\((2n-i)^{\underline{A-1}}\). The columns now evaluate the polynomials
\[
 (n-i)^{\underline j}(2n-i-j)^{\underline{A-1-j}},
       \qquad 0\le j<A .
\]
At \(i=n,n-1,\ldots,n-A+1\) this is triangular with nonzero
diagonal. They form a basis through degree \(A-1\), so evaluation
at \(i=0,\ldots,A-1\) is also invertible. A shorter relation
could be padded with zeros and would contradict the full rank.

## Can another polynomial select the same orders?

Suppose a polynomial B over characteristic zero vanishes at
**every** primitive \(2^p\)-th root for each \(p\in S\) and
\(B(1)\ne0\). This tests the desired orders while excluding the
identity, which also occurs after early returns. Every such B has
at least **\(2^{|S|}\) nonzero coefficients**, attained by F.

Indeed, group coefficient sums by their indices modulo \(2^j\)
and start at \(j=0\) with \(B(1)\). On refining one level each
nonzero sum has at least one nonzero child. When \(j=p\in S\),
divisibility by \(1+Z^{2^{p-1}}\) forces the two child sums
to be equal. Every nonzero parent now gives two nonzero children.
This argument allows arbitrary signs and any finite degree.

There is a separate recurrence bound for the alternative masks.
Use a row of length parameter \(N=2^t=2D\), where \(D=2^{t-1}\).
Suppose \(\deg B\le N\), \(B(1)\ne0\) and \(1+Z^D\) divides B.
Even the largest selected order alone forces
\[
                         4r^2\ge D
\]
for the weights \(w_j=[Z^j]B/\binom{2D}j\).
At \(t=449999947\) this gives \(r\ge 2^{224999972}\).
This statement concerns the polynomial in Z, while the previous
bound concerns the explicit transformed polynomial in X.

### Proof using two segments of the same relation

For \(1\le k<D\) the coefficients at k and \(D+k\) coincide.
Consequently
\[
 w_{D+k}=R(k)w_k,\qquad
 R(k)=\frac{\binom{2D}k}{\binom{2D}{D+k}}
     =\prod_{j=1}^D\frac{k+j}{D-k+j}.
\]
Assume \(D>4r^2\). Trim i leading and b trailing zeros from a
relation of order r. The remaining relation has order
\(h=r-i-b\), nonzero ends and applies throughout
\([i,2D-b]\). This middle segment is nonzero. Each paired
coefficient has at least one index there, and the coefficient
at D is the sum of the two endpoints. If the middle vanished
then \(B(1)=0\). Hence \(h\ge1\), and h consecutive zeros in the
middle are impossible by propagation in both directions.

Let U be the h by \(2h\) matrix of h successive shifts of the
trimmed relation. For \(i+1\le k\le D-b-2h\), both
\((w_{k+j})_{j<2h}\) and \((R(k+j)w_{k+j})_{j<2h}\) lie in its
kernel. Thus the square matrix with U on top and
\(U\,\mathrm{diag}(R(k+j)/R(k+h))\) below is singular at
\(D-r-h\) distinct integers k.

Use
\[
 \frac{R(s+1)}{R(s)}
       =\frac{(2D-s)(D+s+1)}{(s+1)(D-s)} .
\]
Each diagonal entry uses a subset of the backward steps from h
to zero or the forward steps from h to \(2h-1\), starting at
\(s=k+h\). Clear the common denominator consisting of all
\(2h-1\) step denominators in their respective directions.
Each lower row now has degree at most \(4h-2\) in k.
The determinant has degree at most \(h(4h-2)\).

At \(k=-h\) none of those denominators vanish. The first h
diagonal ratios are zero and the last h are nonzero. The
top-left and bottom-right blocks are triangular with nonzero
diagonals, so the determinant polynomial is nonzero. Counting
its roots gives \(D-r-h\le h(4h-2)\), hence
\(D\le4h^2+r-h\le4r^2\), a contradiction.

These bounds concern exact polynomial representations. Evaluating
only at the particular twelfth root modulo P, exploiting modular
cancellations or computing a group decision by other means need
separate analysis.

## Checks

* Five batches through exponent 11 matched the integer signed
  progression expansion, polynomial reduction and direct Lucas
  trace products.
* The replay computed the four coefficients directly by modular
  polynomial powers for all 2,985 qualifying subsets of two through
  four prime exponents from 3 through 131. FLINT independently
  confirmed 2,226 prime occurrences and 414 multiple-hit batches.
* Modulo 65,537, all twelve combinations of four small batches
  and \(c=0,1,-3\) attained the maximum recurrence order \(n+1\).
  The respective values of n were 20, 68, 80 and 84. All 100
  alternate masks with \(D=4,8,16,32,64\) reached order \(D+1\).
  The ranks agreed before and after translation in every case.
  Nonzero minors in this field certify the same lower bounds over
  the rationals since the binomial denominators are units.
* The low-priority single-thread replay took 1.45 CPU seconds.
  Only counts and symbolic bounds were evaluated at prize scale.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_binombatch.py
~~~

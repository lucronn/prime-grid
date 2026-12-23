# A cancellation at the alternating grid index

For the [lifted trace calculation](grid_code_inverse.md), the first
product that can reach the prize-size index \(K\) is
\(P_{28}=P_{27}(1+y_{27})\). Sort each input by the number of set
bits in its exponent. **1,404,053,111,670 pairs of weight layers**
give exactly zero at \(K\), even with the true binary coefficients
of these inputs. The test below uses only **48 small coefficients**.

The count refers to parts of one intermediate convolution. The
columns with smaller weights can contribute, and the two requested
prime-search bits occur at much higher precision. For example at
\(D=9\) the leading two layers on either side give zero in total
and the full intermediate bit is one.

[Weighted proof replay](grid_carry_window.py) ·
[Run statistics](grid_code_carries.py) ·
[Independent unweighted count](grid_carry_symmetry.md)

## Target and scale

Let \(D=2m+1=332192839,\ N=2^D-1,\ K=(N-1)/3\) and
\(B=2^{27}\). A layer of weight \(a\) consists of indices with
\(a\) ones in a \(D\)-bit word, using weight zero at zero. In
the cyclic ring modulo \(X^N-1\), write \(L_a\) for this layer of
\(P_{27}\) and \(R_b\) for this layer of \(1+y_{27}\).
The bounds \(a\le B-1,\ b\le B\) follow below. Our result is
\[
 \boxed{\ [X^K]L_a R_b=0\quad\text{whenever}\quad
 0\le\delta=(B-1-a)+(B-b)\le1675739.\ }
\]
All earlier \(P_i\), \(i\le27\), miss \(K\) since \(B-1<m\).
There are \((1675740)(1675741)/2\) pairs in the triangle. This is
about 0.00779% of the bounding rectangle of weight pairs. The
individual layers have very different costs.

An [extended strip proof](grid_carry_edge.md) covers 49,208,255,936,413
pairs and reduces the first possible survivor to a smaller projector.

Even the corner \(a=B-1,\ b=B\) has more than \(2^{223329684}\)
nonzero summands before cancellations. Every coefficient in both
top layers is one. Choose \(j=a+b-m=102339036\) of the isolated
one-bits of \(K\), split each into two copies of the next lower
bit, one on each side, and distribute the remaining ones in the
required counts. This injects
\[
                     \frac{m!}{j!(a-j)!(b-j)!}
\]
choices. Arb interval arithmetic puts the base-two logarithm of
this lower bound between 223329684.12 and 223329684.13.

## Leading terms and run counts

The [reciprocal trace product](grid_igusa_code.md) generates
\(\binom{w}{j}\bmod2\) at degree \(j\). In a column of positive
weight \(a\), its first two terms are \(T^a+\rho T^{a+1}\),
where \(\rho\) is the parity of the number of cyclic runs of ones.
The degree-\((B-1)\) mask \(P_{27}\) is the sum of all binomials
through that degree by the binary binomial rule. Its second layer
therefore has value \(1+\rho\).

For \(k\ge2,\ b=2^k\), the polynomial \(\delta_0^k(t)\), with
\(\delta_0(t)=(t-t^2)/2\) and superscript denoting iteration, has
leading coefficient \(-2^{1-b}\) and next coefficient equal to
\(-b/2\) times the leading one, by squaring. In the binomial basis
the coefficients at \(b\) and \(b-1\) are then
\(-2^{1-b}b!\) and \(-2^{1-b}b!(b-2)/2\), both odd. All binomial
coefficients are integral by finite differences. Thus \(1+y_k\)
also has leading value one and second-layer value \(1+\rho\).

For an independent count, addition of two masks to the cyclic
output \(K\) has carry matrices
\[
 M_0=\begin{pmatrix}1&xy\\0&x+y\end{pmatrix},
 \qquad M_1=\begin{pmatrix}x+y&0\\1&xy\end{pmatrix}.
\]
Variables \(x,y\) record the two popcounts. A transition chooses
two bits and an outgoing carry with the indicated output.
The output from low to high is \((01)^m0\), so the generating
function is \(\operatorname{tr}((I+Z M_0M_1)^{-1}M_0)\). The
coefficient of \(Z^m\) closes the carry at the seam.
The all-ones representation of zero has weight \(D\), outside
the range used here.

For runs, remember the previous two bits as well as the carry and
multiply by \(1+\epsilon\) at each left start and \(1+\eta\) at
each right start, with \(\epsilon^2=\eta^2=0\). This gives eight
states and four statistics, including the product of run parities.
The script forms the numerator by extracting the linear term in
\(h\) from \(\det(I+ZM_0M_1+hM_0)\). Squaring the denominator
kills the marks and doubles the exponents. Thus after multiplying
the numerator by the denominator, keep just terms with the three
requested low bits and halve the exponents after subtracting these
bits. Repeat with the unmarked denominator. This takes 28 steps at
the actual index. The replay also groups all equal numerator states
at each binary digit to measure the entire weight rectangle.

| Statistic | Weight pairs with odd sum | First nonzero combined deficit |
|---|---:|---:|
| Constant one | 32,326,677,622 | 1,675,740 |
| Left run parity | 52,681,058,863 | 1,675,740 |
| Right run parity | 52,681,039,558 | 1,675,740 |
| Product of run parities | 61,591,656,637 | 1,675,740 |

All four leading layer combinations vanish. Extending to the true
weights farther down requires accounting for the other coefficients.

## Including the full weights

Use the [Witt transfer and source](grid_igusa_witt.md#two-transfer-matrices).
Write \(\mathcal E\) for the binary Artin–Hasse series and
\(\ell=-\log(\alpha)/4\), where \(\alpha\) is the elliptic unit root.
Since \(\alpha=1-4w\bmod 2^D\), the map from \(w\) to \(\ell\)
preserves valuations of differences through the precision here.
In particular incrementing \(\ell\) by \(B\) increments \(w\) by
\(B\bmod 2B\). Each application of \(\delta_0\) lowers a positive
difference valuation by one. Thus \(1+y_{27}\) toggles when
\(\ell\) increases by \(B\), and \(P_{27}\) depends just on
\(\ell\bmod B\).

The functions \([T^j]\mathcal E(T)^\ell\) are a unit triangular
change from \(\binom{\ell}{j}\bmod2\), since \(\mathcal E(T)-1\)
starts with \(T\). Those of index below \(B\) span the functions
of \(\ell\bmod B\). The index \(B\) function toggles on increment
by \(B\). Hence each left and right mask is a linear combination of
these functions with indices at most \(B-1\) and \(B\), respectively.

The source factorization is
\[
  \mathcal E(T)^{\ell(X)}=\prod_{i=0}^{D-1}G(T,X^{2^i}),\qquad
  G(T,X)=\sum_{k\ge0} g_k(T)X^k,\quad \operatorname{ord}_T g_k\ge k,
  \quad g_0=1,\quad [T]g_1=1 .
\]
The identity holds by evaluation at every nonzero field element.
For one factor of the product let \(r,r'\) be its entering and
leaving integer carries, \(x_0\in\{0,1\}\) its emitted bit.
Use terms \([T^d]g_k\) with \(k=2r'+x_0-r\ge0\). Record the bit
by \(x^{x_0}\), and the loss in degree by \(u^{d-k+r'}\).
The exponent of \(u\) is nonnegative and at least \(r'\). It sums
cyclically to the total series degree minus the mask weight.
This proves the promised weight bounds. The carries are unique
for a given exponent selection and a prescribed output mask since
their cyclic equations give the initial carry as the selected
integer exponent minus the output mask, divided by \(2^D-1\). They are nonnegative
by carrying the sum down to its binary digits. A positive selection
of total degree below \(D\) cannot reduce to the all-ones word.

Use a second copy with \(s,s',y_0,y,v\) on the right. Introduce
the outer addition carry \(c\) by \(x_0+y_0+c=i+2c'\), where
\(i=0,1\) is the desired bit of \(K\). Let \(A_i\) be the
transition matrix from \((r,s,c)\) to \((r',s',c')\) with these
weights. For combined loss \(t=\deg_u+\deg_v\le\delta\) the
matrices may be truncated to \(r+s\le\delta\), since every
visited state is paid for as a destination. The required sums
are coefficients of
\[
 \operatorname{tr}((I+ZA_0A_1)^{-1}A_0)=F/D_0,\quad
 D_0+hF=\det(I+ZA_0A_1+h A_0)\pmod{h^2}.
\]
The zero-loss denominator has only two possible destination states.
Putting \(S=x+y,\ P=xy\), it is
\[
              H=1+Z(S+P+SP)+Z^2PS^2 .
\]

## Degree bounds for the determinant

Take \(Q=2^{21}\), so \(m=79Q+421411\), \(B=64Q\).
At combined losses below \(Q\), Frobenius gives
\[
                 F/D_0=F D_0^{Q-1}/H(Z^Q,x^Q,y^Q).
\]
Consider a monomial of \(F D_0^{Q-1}\) at loss \(t\), of
\(Z,x,y\)-degrees \(n,a',b'\). In each determinant, selected
nonidentity steps have distinct destinations, and only two
destination states permit zero loss. There are \(n\) paired
steps and one terminal step across \(Q\) determinants. Hence
\(n+1\le 2Q+t\), and \(a',b'\le 2n+1\).

Each pair of output digits 0,1 has left and right weights
differing by at most one. Indeed if both left bits are one, the
outer carry after the first digit is one, so the second right
bit must also be one. The same holds with the roles exchanged.
Including the terminal zero gives \(|a'-b'|\le n+1\).

## The 48 coefficients

To contribute to \(Z^m x^a y^b\) the numerator needs
\(n=421411+sQ\) for \(s=0,1,2\), since \(t\le\delta<Q\).
Write the required indices in the reciprocal \(1/H\) as
\((79-s,64-i,64-j)\). Then \(iQ=B-a+a'\) and \(jQ=B-b+b'\).
Consequently
\[
 \max(i,j)Q\le\delta+2n+2<(2s+2)Q,\qquad
 |i-j|Q\le\delta+n+2\le(s+1)Q.
\]
The last inequality uses \(421411+\delta+2\le Q\). Direct
recurrence and binary sections independently check the 48 entries
with \(0\le i,j\le 2s+1,\ |i-j|\le s+1\). The recurrence for
the coefficient of \(Z^n\) in \(1/H\) is
\[
 H_n=(S+P+SP)H_{n-1}+PS^2H_{n-2},\qquad H_0=1,\ H_{-1}=0 .
\]

| \(s\) | Entries checked | Nonzero \((i,j)\) |
|---:|---:|:---|
| 0 | 4 | none |
| 1 | 14 | (1,3), (3,1) |
| 2 | 30 | (1,4), (4,1), (2,5), (5,2) |

All nonzero entries require \(|i-j|=s+1\). Equality forces
\(\delta=1675739\), \(a=B-1-\delta\), \(b=B\), and
\(a'-b'=n+1\). Indeed the only way to attain \(|a-b|=\delta+1\)
is for the entire deficit to be on the left. Thus every paired
step and the terminal step must have weight difference exactly one.

In a paired step with this difference the outer carry can stay at
zero, stay at one, or drop from one to zero. It cannot rise. For
example, starting with carry zero and ending with one would require
both first bits one and both second bits one, giving difference
zero. The terminal step with difference one has left bit one and
right bit zero and preserves carry one. Since determinant terms
are permutations, no carry drops are possible either.

Restrict the determinants to these maximal-difference transitions.
They split into the two carry sectors. Call the zero-carry
determinant \(C_0\), and the one-carry determinant \(C_1+hJ_1\)
modulo \(h^2\). The maximal part of the numerator is then
\(C_0^Q C_1^{Q-1}J_1\). A pair preserving carry zero has right
weight zero, while one preserving carry one has right weight one.
The terminal step has right weight zero. Thus \(n-b'\) comes
entirely from \(C_0^Q\) and must be a multiple of \(Q\).
But \(b'=jQ\) and \(n=421411\bmod Q\), a contradiction.
This proves the stated inclusive bound. The full \(P_{28}\)
coefficient remains unknown.

## Replay

Literal mask addition at degrees 3 through 19 agreed with all
four run statistics on 1,329 weight pairs. A separate evaluation
of the two input polynomials at degrees 9 through 17 checked the
leading blocks. At depths 88, 96, 104 and 112 with \(B=64,Q=8\),
the direct weighted transfer checked all 280 predicted zeros for
losses through four, without taking a determinant or using the
coarse recurrence. Five more checks at \(m=317,B=256,Q=4\)
exercise the equality case. [Exact basis inversion](grid_carry_truth.py)
independently compared 71 weighted blocks at small degrees, including
12 nonzero answers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_code_carries.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_window.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_symmetry.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_truth.py
~~~

# The product at a fixed trace after sieving

## Protocol · 2026-12-16

Split the [quaternion norm](quaternion.md) \(Q=2^{n-2}k\)
at \(U=2^{\lfloor(n-2)/2\rfloor},\ V=Q/U\). Use one row
for each norm-\(U\) element up to right multiplication
by a unit. Use every norm-\(V\) element as a column.
Count exactly those products of trace one with coordinates
\(a+b\omega+(c+d\omega)j\) satisfying \(b>0,\ c>0,\ d\ge0\)
and \(\gcd(b,c,d)=1\). These conditions should take one
twelfth of the optimal trace-one elements. If each element
factors uniquely in these conventions, the sum of matrix
entries is the desired primitive parity. This is an attempt
at sharing the row computation over all the actual
7,766,338 TF28 survivors of the single-witness block.

* Count the edges via embeddings of quadratic orders,
  including conductors. Derive an explicit class-number
  lower bound by multiplying the Dirichlet series of two
  distinct quadratic characters. Allow at most one
  exceptional survivor. Try to prove more than
  \(2^{0.46n}\) edges per remaining multiplier.
* Bound maximum row and column degrees by slicing the
  trace hyperplane using a short congruence in its four
  coefficients. Reduce each slice to a binary norm and
  charge every representation including common factors.
  A bound below \(2^{0.22n}\) on each side would give a
  very large diagonal minor even after both unit choices.
  Test what this says about a sum with fixed field weights
  and about constructing the arithmetic circuits themselves.
* For \(n=5,7,9,11\) and \(k=1,4,7,10,13,16\), exhaust
  all row-column pairs in these conventions. Count all
  trace-one products and optimal products before and
  after taking the sign and unit sector. Detect duplicate
  products. Compare the optimal counts with primitive
  reduced form classes from discriminant \(1-4Q\), and
  the final parity with Lucas proofs and independent
  replay, including any multiply represented conductors.
  Check rank over the binary field by elimination, greedy
  induced matchings and both maximum degrees. Compare
  the screened concatenation with the norm-one sum over
  the same inputs after trial division through 16, using
  a nonzero field tag at each position. Test the degree
  and character estimates by integer inequalities at full
  height and check the signs of the local factors of the
  two-character Dirichlet series through exponent 20.

These are deterministic controls for an exact method.
No new ranking, exponent holdouts, GPU runs or target
classification. Keep the TF28 budget unless the product
gives a scalable evaluator.

## A matrix for the actual selected sum

Fix \(n=332192807,\ H=2^n,\ 1\le k\le 2^{28}\) from
the [sieved single-witness population](eta.md). Set
\(N=Hk-1,\ Q=(N+1)/4\) and use the order \(O\) and the
coordinates above. Here \(N=7\bmod24\). Each block of
columns is indexed by \(k\) and a norm-\(V\) element \(B\).
Rows index the chosen representatives \(A\) of norm \(U\).
An entry is zero unless \(AB\) meets all the trace,
sector and gcd conditions in the protocol. In that case
use the nonzero field element \(z^{k-1}\) of the
[degree-56 decoder](dyadic.md).

### Canonical factorization

Write \(U=2^a\). Take any \(x\in O\) of trace one and
norm \(Q\). At two the order is the full matrix ring,
as shown in [the trace calculation](quaternion.md).
The image of \(x\) on \(\mathbb Z_2^2\) has cyclic
cokernel of order \(2^{v_2(Q)}\) since trace one
forces a unit entry. Thus it lies in a unique intermediate
sublattice of index \(2^a\), namely its image plus
\(2^a\mathbb Z_2^2\). Right ideals here impose the
same column lattice on both columns. At the other primes
a norm-\(U\) generator must be a unit.

It follows that \(xO+UO\) is the only possible \(AO\).
This right ideal has index \(U^2\), and is principal by
norm-Euclidean division. The norm of a generator is \(U\)
since left multiplication by \(A\) has determinant
\(\operatorname{Nm}(A)^2\). Our right-unit choice makes
\(A\) unique, and \(B=A^{-1}x\) is integral of norm \(V\).
There is one matrix position per such product.

The sign of \(b\) and the six unit choices on \(c+d\omega\)
act freely, preserving trace, norm and optimality. The
sector \(b>0,\ c>0,\ d\ge0\) selects one in twelve.
The [conjugation argument](quaternion.md) gives the
primitive bit for this sector, including any nonmaximal
quadratic orders. Thus the sum of **all** matrix entries
in characteristic two is the exact masked prime syndrome.
This statement uses the established absence of higher
prime powers on the target family.

### Number of contributing positions

In fact the number of nonzero entries in the \(k\)-block
is \(h(-N)\), the proper ideal class number of the order
\(R=\mathbb Z[(1+\sqrt{-N})/2]\) in
\(K=\mathbb Q(\sqrt{-N})\). The following local argument
gives the multiplicities, including the factor at three.

Embed \(K\) in the rational quaternion algebra by the
pure quaternion in [the shell proof](quaternion.md).
A fractional right \(O\)-ideal \(I=gO\) has the required
optimality when
\[
 K\cap\{x:xI\subset I\}=R.
\]
It gives the embedding \(r\mapsto g^{-1}rg\), up to
conjugation by \(O^\times\). Conversely every embedding
arises in this way. Two pure quaternion images \(x,y\)
of \(\sqrt{-N}\) are conjugate since \(x(x+y)=(x+y)y\)
when \(x+y\ne0\), and a nonzero perpendicular pure
quaternion anticommutes with \(x\) in the other case.
The centralizer is \(K\), so the equivalence on ideals
is precisely left multiplication by \(K^\times\).

At every prime \(p\ne3\), \(O_p=M_2(\mathbb Z_p)\).
As at two, act on the Eisenstein ring by multiplication
and send \(j\) to conjugation times a unit of norm
minus one. The auxiliary quadratic ring is split or
unramified. Norm surjectivity on units follows from the
residue fields and nonsingular lifting. After reduction,
the two multiplier summands span the full endomorphism
ring, by the two coordinate projections in the split case
and the independence of the identity and Frobenius over
the quadratic field otherwise. This gives the integral
matrix ring.

Identify the two-dimensional local vector space with
\(K_p\) under its regular action, using a cyclic vector.
The column lattice has multiplier ring \(R_p\) and is
a scalar multiple of it. Indeed extend the lattice to
the maximal order and scale the resulting principal
fractional ideal to the unit ideal. The scaled lattice
contains a unit, also in the split case since two proper
subspaces cannot cover its reduction. Rescale by that
unit to contain one. Every intermediate lattice between
\(\mathbb Z_p\) and the maximal quadratic order is
\(\mathbb Z_p+p^e O_{K,p}\), by taking the quotient by
the first coordinate. It is a ring and hence equals its
multiplier ring. This gives a single local orbit.

At three write \(\Pi=\sqrt{-3}\).
The order is \(\mathbb Z_3[j]+\mathbb Z_3[j]\Pi\),
where \(\mathbb Z_3[j]\) is unramified quadratic.
For \(x+y\Pi\) its norm valuation is
\(\min(2v_3(x),1+2v_3(y))\). A least-valuation
element generates each fractional right ideal, which
is \(\Pi^e O_3\) for an integer \(e\). The field
\(K_3\) is unramified since \(-N=2\bmod3\), and
\(R_3\) is maximal. Its nonzero scalars change \(e\)
by even integers, leaving exactly two local orbits.

Patch the lattices in either choice at three, keeping
\(O_p\) at all but finitely many primes. This uses the
ordinary Chinese remainder theorem between common lower
and upper integral lattice bounds after clearing
denominators. Within one choice, all other local ideals
are obtained by multiplying by \(\lambda_p\in K_p^\times\)
determined up to \(R_p^\times\) by optimality. These
multipliers specify exactly the invertible fractional
\(R\)-ideals, by patching \(\lambda_p R_p\).
Quotienting by global \(K^\times\) gives \(h(-N)\)
classes per orientation. There are twelve units in \(O\),
six on each Eisenstein summand. The stabilizer is
\(R^\times=\{\pm1\}\) since the squarefree kernel of \(N\)
is seven modulo eight. Consequently there are
\(2h(-N)\cdot6=12h(-N)\) optimal elements, giving the
claimed count after the sector choice.

## A finite lower bound with one possible exception

Let \(D=2^{n+28}\). For each candidate use the possibly
imprimitive character \(\chi(a)=(a/N)=(-N/a)\) with
the Kronecker convention. The imaginary quadratic
Dirichlet class number formula gives
\[
 h(-N)=\sqrt N\, L(1,\chi)/\pi .
\]
For clarity, writing \(N=d f^2\) with \(d\) squarefree
changes the primitive class number by
\(f\prod_{p\mid f}(1-\chi_{-d}(p)/p)\). This follows
also by extending proper classes to the maximal order:
the map is onto by replacing local principal lattices
by the corresponding order lattices. The kernel has
size the product of local unit indices, with no global
unit correction here. Counting units modulo each prime
power of \(f\) gives the factors. They match the omitted
Euler factors of \(L(1,\chi)\).

The squarefree kernels in the block are distinct. If two
agree, their odd square factors satisfy \(f_1^2=f_2^2
\bmod H\), hence \(f_1=\pm f_2\bmod H/2\), forcing
equality by their sizes. Alternatively every proper
prime factor must exceed \(2^{28}\) and a common factor
would divide a smaller nonzero multiplier difference.
For different kernels the product of the two characters
is nonprincipal by prescribing a nonresidue at a prime
of odd combined multiplicity and ones at the other primes.

### Explicit two-character estimate

Here is a direct exceptional-character argument so no
ineffective class-number constant is used. Let
\(\delta=1/4096,\ X=D^{64}\). Consider either
\[
 F(s)=\zeta(s)L(s,\chi)
 \quad\text{or}\quad
 F(s)=\zeta(s)L(s,\chi)L(s,\psi)L(s,\chi\psi).
\]
All Dirichlet coefficients \(a_m\) are nonnegative,
including at primes dividing the moduli. The local
generating functions are powers of \(1/(1-z)\) or
\(1/(1-z^2)\), by considering values \(0,\pm1\).
The constant coefficient is one.

Write \(b_m\) for the coefficients after removing zeta
and \(B(y)=\sum_{m\le y} b_m\). For every \(y\ge1\),
\[
 |B(y)|\le 3D^2 y^{2/3}(1+\log y).
\]
In the triple convolution fix the two variables other
than the largest, breaking ties by position. Their product
is at most \(y^{2/3}\). For each such pair the remaining
interval sum is bounded by its nonprincipal period, at
most \(D^2\). The single-character bound is immediate.

Let \(C\) be the product of the non-zeta factors at one,
also \(\sum b_m/m\) by convergence and continuity from
the right. Put \(T=y^{3/4}\). The hyperbola decomposition
at \(T\) for \(b\) and \(y^{1/4}\) for zeta gives
\[
 A(y)=\sum_{m\le y}a_m=Cy+E(y),\qquad
 |E(y)|\le64D^2 y^{3/4}(1+\log y)^2 .
\]
In detail, replacing the floors in the long sum by
\(y/m\) costs at most \(T(1+\log T)^2\) by counting
triples. The short sum of \(B(y/j)\) costs at most
\(9D^2 T(1+\log y)\) and the overlap costs at most
\(3D^2 T(1+\log y)\). The tail
\(y\sum_{m>T} b_m/m\) costs at most
\(3D^2 y T^{-1/3}(13+4\log T)\) by partial summation.

For real \(1-\delta\le s<1\), continuation of partial
summation gives
\[
 F(s)=\sum_{m\le X}a_m m^{-s}
       -\frac{C X^{1-s}}{1-s}
       -E(X)X^{-s}+s\int_X^\infty E(y)y^{-s-1}\,dy .
\]
The last two terms together have magnitude below
\(512D^2 X^{-1/8}<1/4\). Indeed
\((1+\log y)^2<y^{1/16}\) for \(y\ge X\) and
\(s-13/16>1/6\). The finite sum is at least one.

If \(L(1,\chi)\le D^{-1/32}\), the pole term in
the single case at \(1-\delta\) has magnitude at most
\(4096D^{-1/64}<1/4\). Hence \(F(1-\delta)>0\).
Zeta is negative between zero and one by the alternating
series, so \(L(s,\chi)\) has a real zero \(\beta\)
between \(1-\delta\) and one. If a second such character
\(\psi\) exists, evaluate the product case at \(\beta\).
By splitting the differentiated series at \(D\) and
using the interval bound \(D\) on the decreasing tail,
\[
 \frac{L(1,\chi)}{1-\beta}
 \le 4(1+\log D)^2D^\delta .
\]
The head is bounded by \(D^\delta\log D(1+\log D)\)
and the tail by \(D^\delta\log D\).
Splitting at \(D^2\) likewise gives
\(|L(1,\chi\psi)|\le 2(1+\log D)\). The product pole
term is then at most \(8(1+\log D)^3 D^{-63/4096}<1/2\).
This contradicts \(F(\beta)=0\). Thus on **all but
at most one** surviving multiplier
\[
 h(-N)>\sqrt N\,D^{-1/32}/\pi > 2^{155715374}.
\]
The exception need not be identified to get a minor
in the concatenated matrix. This is a lower bound on
the number of contributing positions before parity,
with no information about which of those parities are one.

## Bounding every row and column degree

Hold either factor fixed, norm \(M\), and let the other
have coordinates \(x\) of norm \(W\). Both norms lie
between \(2^{166096402}\) and \(2^{166096431}\). Ignore
the sector and optimality restrictions to upper bound
the number of neighbors. In our coordinates twice the
norm is \(x^\top Gx\) with two diagonal blocks
\(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\).
The trace constraint has the form \(L\cdot x=1\),
where \(L\) is \(G\) times the quaternion conjugate of
the fixed vector. The eigenvalues of \(G\) are one and
three. Thus \(2M\le\|L\|^2\le6M\) and, writing
\(F=\max_i|L_i|\),
\[
 2^{83048200}\le F<2^{83048217},\qquad
 \|x\|\le Y=2^{83048216}.
\]
If any solution exists then the coordinates of \(L\)
have gcd one.

Use a pivot of absolute value \(F\) and put
\(T=\lfloor(F-1)^{1/3}\rfloor\). Partition the cube of
the three nonpivot residues modulo \(F\) into \(T^3\)
equal boxes. Among multiples \(0,\ldots,T^3\) of \(L\)
two land in one box. Their difference gives
\(1\le\lambda<F\) and a nonzero vector
\(r=\lambda L\bmod F\) with zero pivot and
\(|r_i|\le4F^{2/3}\). It cannot vanish by the gcd.
Consequently the possible equations
\(r\cdot x=\lambda+Fj\) divide the solutions into at
most \(24Y/F^{1/3}+2<2^{55365490}\) affine slices.

### The integral binary form on one slice

Let \(v,w\) be a basis of the saturated integer kernel
of the two rows \(L,r\). Its squared Euclidean covolume
is the sum of squares of their six two-by-two minors
divided by the square of the gcd of the minors. Indeed
the exterior product of \(v,w\) is primitive because
the kernel is saturated and extends to an integral basis.
It is proportional to the complementary signed minors
by orthogonality, giving the formula after removing
their common factor. Every minor is divisible by \(F\)
and at most \(8F^{5/3}\) in magnitude.

Use the \(G\) inner product on the kernel. Its Gram
matrix in this basis has entries \(A,B,B,C\) and
determinant \(D_0=AC-B^2<2^{12}F^{4/3}\), since the
metric inflates squared area by at most nine. The two
integers \(m=\langle x,v\rangle_G,\ l=\langle x,w\rangle_G\)
determine \(x\) within the affine slice, and satisfy
\[
 C m^2-2Bml+A l^2=D_0\|\operatorname{proj}x\|_G^2.
\]
The right side is constant there since the perpendicular
component is fixed and \(x^\top Gx=2W\). Its value is
less than \(2^{276827400}\). Zero gives at most one
point. Otherwise divide out the form content, obtaining
a primitive positive binary form representing a positive
integer \(h\) below this same bound.

A primitive positive form \([a,b,c]\) represents \(h\)
at most \(6\tau(h)\) times. In its order of discriminant
\(\Delta=b^2-4ac\) use \(I=(a,(b+\sqrt\Delta)/2)\).
Then \(I\bar I=aO_\Delta\) since the scaled product
contains \(a,b,c\). Thus the extension \(I'\) to the
maximal order has norm \(a\). Each vector gives an
element \(\alpha=am+(b+\sqrt\Delta)l/2\) of norm \(ah\),
hence an integral ideal \((\alpha)/I'\) of norm \(h\).
At most \(\tau(h)\) ideals have this norm by prime ideal
factorization, with at most six generators per principal
product. This also counts imprimitive vectors.

For exponents \(e\ge0\), \(e+1\le18\cdot2^{e/18}\)
by writing \(e=18u+v\). At \(p\ge 2^{18}\) use
\(e+1\le p^{e/18}\). There are at most \(2^{17}\)
smaller primes by parity. Therefore
\[
 \tau(h)<2^{5\cdot2^{17}+276827400/18}=2^{16034660}.
\]
Including the factor six and all slices gives maximum
degree **below \(2^{71400153}\)** on either side of
a fixed multiplier block.

## What the bound rules out

Choose one nonexceptional block. Take an edge and remove
all edges with a row neighboring its column or a column
neighboring its row. At most twice the product of the
two maximum degrees disappears per step. The resulting
induced matching has size greater than
\[
 2^{155715374-2\cdot71400153-1}=2^{12915067}.
\]
It is a diagonal minor with the same nonzero tag on
every diagonal entry. Concatenation with all other
screened blocks preserves it. This proves a rank bound
on the **actual masked product**, including the unit
conventions, without using any prime labels or any
model of primality.

Consequently an exact separation into a sum of products
of a row function and a column function needs at least
this many terms. A linear representation reading one
norm factor before the other needs at least this width
at their boundary. A direct evaluation of the scalar
with both sets of weights fixed might use a different
identity. In particular, forgetting the individual
products before applying a second symmetry can change
the problem.

## Finite controls and budget

Run [python3 -B quaternion_product.py](quaternion_product.py).
Across 24 matrices the 1,695,168 raw pairs gave 8,076
distinct trace-one products within their respective
blocks. There were 8,028 optimal products. The sector
had 673 ordinary and 669 optimal products. The latter
sum and each individual count matched a separate
[reduced-form enumeration](eta_forms.py). At \(n=9,k=13\)
the discriminant is \(-6655=-5\cdot11^3\). The 576
trace-one products included 528 optimal ones. All 24
prime bits matched the Lucas trace and U replay.

For increasing \(n\) the row counts were 3, 7, 15, 31.
After TF16, the four concatenated matrices had binary
ranks 3, 6, 12, 24 and greedy induced matching sizes
3, 5, 12, 24. There were 11 prime occurrences among 15
surviving positions. Some inputs repeat across exponents,
so these are matrix checks only. All four weighted sums
agreed with the prime tags. Only the last block was
within decoding capacity, and both primes were recovered.
The script also verifies the target exponent inequalities
and all local sign combinations through degree 20.
On Apple M4 with Python 3.14.6 the final run used 0.18
seconds wall, 0.17 CPU and 25,427,968 bytes peak RSS.

No new classification at target size follows from
the number of products or the rank. The [TF28 cost
model](eta.md) still has 20,632,909 seconds for selection
at the historical rate after reserves, proof and replay,
and a conditional 57.51549% success estimate if such a
method exists. Running the historical throughput model
on uniform tests instead gives about 325,150 T4-years.

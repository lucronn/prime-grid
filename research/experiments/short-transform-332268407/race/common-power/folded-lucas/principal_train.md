# Compressed prime certificates in a dyadic field

A modular certificate of rank at most two at the four-row split yields an order proof from **at most 32 coefficients**. I tested the conversion on three 512-coefficient examples and 2,516 sets of frequencies. The coefficients in those examples came from already known roots of unity. At prize size the final checks would still take roughly 111 million modular squarings. The cost of producing suitable samples for an unknown prime remains open.

Requiring exact equality over the rationals instead forces a large number of states in an explicit product of digit matrices. This also applies when rational denominators are allowed.

[Exact verifier and small search](principal_train.py) · [Modular examples](principal_train_mod.py) · [Extraction and independent scalar checks](principal_train_extract.py)

## Two certificates

Use a power of two \(B\ge4\), \(N=1\bmod B^2\), \(1<N<B^3/2\) and a power of two D divisible by B. Put \(K=\mathbb Q(\zeta)\) where \(\zeta\) has order \(2D\). The involution \(\tau\) sends \(\zeta\) to \(-\zeta\). The [divisor argument](principal_flat.md) shows that a composite N has no prime divisor congruent to either sign of one modulo B. Thus for each prime divisor q, a power of q is \(1+D\bmod 2D\). Every prime ideal over q is fixed by \(\tau\).

**Exact relative norm.** It suffices to give rational polynomials A and Q of degree below D, with Q nonzero, such that
\[
             A(X)A(-X)=NQ(X)^2\bmod (X^D+1).
\]
Indeed N is nonsquare, since a square root greater than one would be at least \(B^2/2-1\), whose square exceeds the size cap. For a composite choose q of odd multiplicity in N. At any ideal above q the valuation of the left side is even and that of the right side is odd. The valuation argument uses the fact that odd q are unramified.

For prime p with \(2D\mid p-1\), choose \(\chi\) of order \(2D\) and quadratic \(\eta=\chi^D\). The Jacobi sum \(A=J(\chi,\eta)\) works with \(Q=1\). Its conjugate by \(\tau\) is \(J(\chi\eta,\eta)\), so the product cancels to \(G(\eta)^2=p\) using the Gauss sum identity.

**Modular zero product.** It also suffices to give coefficients of A modulo N with
\[
             A(X)A(-X)=0\bmod (X^D+1,N),\qquad \gcd(N,a_0,\ldots,a_{D-1})=1.
\]
If N were composite, each root x of \(X^D+1\) over a residue field at q would have \(-x\) in its Frobenius orbit. Vanishing at either root would imply vanishing at both. Thus A would vanish at all D distinct roots, contradicting the gcd. This relaxation changes the compression problem considerably.

## Splitting the coefficient array

Let \(D=UV\) with \(U=2^s\). Form the U by V array \(a_{i+Uj}\). Its rank r bounds from below the dimension at that cut in any expression \(a_k=M_{0,k_0}\cdots M_{t-1,k_{t-1}}\), where \(k_j\) are the index bits, \(t=\log_2 D\), and the outer dimensions are one. The matrices may depend on both level and digit.

For prime p with \(2D\mid p-1\), group the roots x into fibers \(x^U=y\) where \(y^V=-1\). The polynomial of degree below U that gives A on this fiber has coefficients \(\sum_j a_{i+Uj}y^j\). It belongs to the column space. Call a fiber active if this polynomial is nonzero.

### At most four active fibers for modular rank two

Take any r-dimensional space of polynomials P of degree below U over \(\mathbb F_p\). Consider the y values admitting a nonzero P in the space with \(P(X)P(-X)=0\bmod X^U-y\). Either
\[
              U\le 2^{r-1}
    \quad\text{or there are at most}\quad r2^{r-1}\text{ such y}.
\]
The proof is over the algebraic closure. The coefficient equations are quadratic in the coordinates of P and linear in y. In the geometric generic fiber, each pair of opposite roots requires a zero at one member. Thus the solution is a union of projective linear subspaces. If nonempty it has at most \(2^{r-1}\) irreducible components by the degree of the quadratic Veronese embedding of \(\mathbb P^{r-1}\).

Each generic component has a nonempty set of root positions where its general member is nonzero. This set is disjoint from its negative. The cyclic Galois action on the U roots of \(X^U-y\) over \(\overline{\mathbb F}_p(y)\) acts freely on such sets, since every nontrivial subgroup contains negation. Hence any generic component has at least U distinct translates.

If U exceeds the degree bound the generic fiber is empty. The equations cut the product \(\mathbb P^1\times\mathbb P^{r-1}\) by hyperplanes in its bidegree \((1,2)\) embedding. Its degree is \(r2^{r-1}\), the coefficient of \(a b^{r-1}\) in \((a+2b)^r\). Successive hyperplane intersections cannot increase the sum of component degrees, including when a component is contained in a hyperplane. Every component lies over one y, proving the bound.

For the modular test use the column space modulo p. At \(U=4,\ r\le2\), at most four fibers are active. There are examples attaining four.

### Recovering a direct check from eight columns

Write the columns as vectors \(c_j\). Inverting the length-V evaluation transform on the active fibers gives
\[
        c_j=\sum_{i=1}^k b_i\lambda_i^j,\qquad
        \lambda_i=y_i^{-1},\quad 1\le k\le4 ,
\]
with nonzero vectors \(b_i\) and distinct rates of order \(2V\). For \(V\ge32\) read columns 0 through 5 and the two columns starting at \(V/4\). At four coefficients per column this uses 32 field elements.

The stacked vectors \((b_i,\lambda_i b_i)\) are independent. To see this, treat each \(b_i\) as a cubic of degree at most three. No two are proportional, since otherwise a single nonzero product \(P(X)P(-X)\) of degree at most six would vanish on two quartic fibers. Any dependence among the stacked vectors gives two independent relations among the participating \(b_i\), by multiplying the coefficients by the distinct rates. Thus four terms must participate.

In that case write the dependence coefficients as \(z_i\ne0\). The rows of the matrix with columns \(z_i b_i\) lie in the kernel of the two rows \(1,\lambda_i\). This kernel has basis with entries \(1/f'(\lambda_i)\) and \(\lambda_i/f'(\lambda_i)\) for \(f(T)=\prod_i(T-\lambda_i)\), by Lagrange interpolation. Consequently each \(b_i\) is proportional to \(P_0+y_iP_1\) for two fixed cubics. But the remainder of
\((P_0(X)+yP_1(X))(P_0(-X)+yP_1(-X))\) modulo \(X^4-y\) has coefficients of degree at most three in y. They vanish at all four distinct \(y_i\), hence identically. Substituting \(y=X^4\) gives a zero product of two nonzero polynomials, a contradiction.

The matrix of columns \((c_j,c_{j+1})\), \(0\le j<4\), now has rank k by the Vandermonde identity. Its first k columns are independent. Choose k independent rows on these columns and call the resulting square matrix C. With the same entries shifted by j, \(C^{-1}C_j=L^j\) for a common matrix L with eigenvalues \(\lambda_i\). The first six columns give C and L. The other two give the first column of \(L^{V/4}\). Since \(L e_j=e_{j+1}\) for \(0\le j<k-1\), its remaining columns follow by multiplying by L. Squaring gives \(L^{V/2}\). Extraction assumes a prime. The final scalar or trace test alone certifies the input and can be applied to values from any source.

For a rate of order O, its scalar value z has \(z^{O/2}=-1\). Its trace \(z+z^{-1}\) reaches zero after \(\log_2 O-2\) applications of \(x\mapsto x^2-2\). At any odd prime divisor the scalar condition forces \(q=1\bmod O\). The trace condition forces \(q=\pm1\bmod O\), by taking the roots of \(Z^2-xZ+1\) and observing that Frobenius fixes them or exchanges them. Either certifies N for \(O\ge B\).

* For odd k use \(\det L\), of order \(2V\).
* For two rates, one of the product and ratio has order V. Use the product if \(\det(L^{V/2})=-1\). Otherwise take the trace of the ratio, \((\mathrm{tr}L)^2/\det L-2\).
* For four rates, if \(L^{V/4}\) is scalar, all four rate exponents relative to a generator agree modulo eight. Their sum is four modulo eight. Use \(\det L\) of order \(V/2\).
* Otherwise let J be the first nonscalar matrix among \(L^{V/2}\) and \(L^{V/4}\). Its eigenvalues have the two signs of a common value. With a three-to-one split the majority value is \(m=\mathrm{tr}J/2\). Return the singleton rate \((\mathrm{tr}L-\mathrm{tr}(JL)/m)/2\).
* In a two-to-two split the two rates in each group have exponents equal modulo four. Both group products have order V. Their sum is
\[
       b=\big((\mathrm{tr}L)^2+(\mathrm{tr}(JL))^2/c\big)/4
               -\mathrm{tr}(L^2)/2,\qquad J^2=cI .
\]
If \(\det(L^{V/4})=-1\) use \(\det L\) of order \(V/2\). Otherwise \(b^2/\det L-2\) is the trace of their ratio, of order \(V/2\).

Take \(B=2^{110730946}\) and \(D=8B\) in the prize progression. Then \(V/2=B\), so every output order suffices. The final check takes 110,730,944 to 110,730,947 squarings, depending on the branch. The [previous quarter-length verifier](mixed_suffix.md) already checks a supplied witness with fewer squarings. An improvement here would have to come from producing the samples cheaply or sharing them across candidates.

### Actual checks

At \(N=12{,}289,\ B=64,\ D=512\), three modular rank-two examples attained four active fibers. To generate them at this known prime take \(\rho=11^{(N-1)/(2D)}\) and \(i=\rho^{D/2}\) in the residue field. For four specified roots x, find a linear combination of two cubics vanishing at both x and ix. This places their coefficients in a common two-dimensional space while killing one root of each opposite pair. The replay builds the two cubics from known roots and reconstructs the array by summing geometric sequences. Independent scalar checks gave the following results.

| Last root exponent after 1, 3, 5 | Extracted value | Type | Order |
|---:|---:|---|---:|
| 15 | 10,704 | trace | 64 |
| 19 | 6,512 | scalar | 64 |
| 33 | 339 | scalar | 256 |

The extractor passed all 2,516 subsets of size one to four drawn from 16 specified rates, exercising all seven branches. Separate validation rejected all 1,414 scalar and trace residues on the small composites 65, 129 and 513. The modular replay also recovered the common recurrence from eight columns on 80 random examples. The rank-one geometric proposal passed exactly the 12 primes among 56 small candidates. For this proposal \(a_j=w^j\) and the modular identity is precisely \(w^D=-1\); constructing \(w=a^{(N-1)/(2D)}\) by powering recovers the full Euler test cost.

## Why the exact certificate remains large

For rational coefficients work over \(\mathbb Q_p\) and reduce the saturated lattice of the rank-r column space, giving r independent vectors over \(\mathbb F_p\). For each y lift the roots to the p-adic roots of unity. At a root x the equation \(A(x)A(-x)=pQ(x)^2\) makes the sum of the two valuations odd. Both factors are nonzero since \(X^D+1\) is irreducible over the rationals. Divide the polynomial on the fiber by p to the minimum valuation of its evaluations. The evaluation matrix on the U roots has unit determinant up to a p-adic unit, since their reductions are distinct. The scaled coefficients are therefore integral with at least one nonzero residue. No opposite pair can attain the minimum simultaneously. The result after reduction is a nonzero P in the reduced column space with the modular zero product.

This works on **every fiber**, so \(2^s\le2^{r-1}\) or \(2^{t-s}\le r2^{r-1}\). At \(t=110{,}730{,}946\) the middle rank is at least **55,365,448**. For every cut up to \(t-26\) the rank is at least \(1+\min(s,t-s-26)\), using \(r<2^{26}\) whenever this bound might fail. Summing gives at least **3,065,334,161,011,600** internal states. An explicitly stored chain requires at least that many nonzero transition entries across levels, since the rank at a cut cannot exceed the number of reachable coordinates. Algorithms reusing or implicitly generating matrices require a different cost analysis.

### Stronger bound for the standard Jacobi sums

For \(\chi(g)=\zeta,\ \rho=g^{(p-1)/(2D)}\), the sum \(J(\chi,\eta)\) reduced at \(\zeta=\rho^a\) vanishes exactly at the odd \(a<D\). Expand \(\sum_x x^{am}(1-x)^{Dm}\) with \(m=(p-1)/(2D)\). Below D no exponent is a positive multiple of \(p-1\). Above D exactly one is, and its binomial coefficient is nonzero. The same interval holds for \(J(\chi,\chi)\) by the [earlier proof](principal_flat.md).

Every fiber thus has \(U/2\) consecutive zeros in a progression of ratio \(\omega=\rho^{2V}\), with nonzero entries elsewhere. For \(r\le U/2\) choose a basis \(P_1,\ldots,P_r\) of the reduced column space with distinct leading degrees. The determinant
\[
             \det(P_i(X\omega^j))_{1\le i\le r,\ 0\le j<r}
\]
is nonzero by its leading Vandermonde coefficient. Any nonzero term in the expansion uses r distinct powers of X, so its exponent range has width at most \(r(U-r)\). Every start of r consecutive zeros in the indicated half is a nonzero root of this determinant. Counting distinct starts gives
\(V(U/2-r+1)\le r(U-r)\).
At the balanced cut this requires \(r>2^{55{,}365{,}471}\). This inequality holds over the prime field itself.

### The original mixed-parity criterion

For the [integer flat certificate](principal_flat.md) the equation is instead \(A\bar A=p\) with both coefficient parities present. Write \(S\) for the roots where A vanishes modulo p. Every inverse pair has exactly one zero since p splits without ramification. Let b count the roots in S whose negatives are outside S. The denominator ideal of \(u=\tau(A)/A\) has norm \(p^b\). All conjugates have magnitude one. The earlier Frobenius argument at 5 gives \(5^D\le2^Dp^{6b}\), since a root of unity would force single parity. Thus \(b>D/2^{31}\).

There are more than \(V/2^{31}\) mixed fibers. On each one take independent polynomials P and R in the same column space, from y and its inverse, so that \(P(X)R(1/X)=0\) but \(P(-X)R(1/X)\ne0\) modulo \(X^U-y\). The generic component argument holds with two projective spaces. A nonempty set of positions witnessing the inequality is disjoint from its negative and has U distinct translates. The degree of the generic Segre embedding is \(\binom{2r-2}{r-1}\). After clearing y the equations are trilinear, giving at most \((2r-1)\binom{2r-2}{r-1}\) vertical components. Components where the inequality always fails cannot contribute any mixed fiber.

Using \(\binom{2r-2}{r-1}\le2^{2r-2}\) gives \(r\ge1+\min(s,t-s-60)/2\) for \(1\le s<t-60\), by contradiction with the two degree bounds. This gives rank at least **27,682,708** in the middle and at least **1,532,666,139,293,124** internal states summed across the cuts, including for flat witnesses other than the standard Jacobi sums.

## Verifier and timing

The verifier reads a matrix product for each coefficient vector without expanding either vector. For each output bit of the convolution, keep a matrix for each of the two possible addition carries. Input matrices L and R update the state by \(S\mapsto L^\mathsf{T} S R\), summed over input bits giving that output and carry. The low bit of the second input supplies the sign for \(A(-X)\). Keep a basis for the span of all output prefixes by row reduction over the rationals. The final carry contributes a minus sign. A zero final functional on the whole basis proves the identity. A supplied nonzero coefficient checks Q.

On 56 inputs with \(B=D=8,16,32,64\) and \(N=1+hD^2\), \(1\le h<D/2\), a seeded character sum, exact compression and verification agreed with direct polynomial multiplication and FLINT on every case. All 12 primes passed, all 44 composites failed. The largest observed digit rank was eight. A separate mixed-parity witness for 257 had all three ranks equal to two. Nonconstant Q examples and altered coefficients tested the two sides of the exact equation.

One local run used 1.01 CPU seconds to produce the sums, 0.0064 to compress, 0.139 for the compressed identities, and 0.00043 for direct Euler tests. These implementation timings concern small inputs. The underlying producer touches every nonzero residue and chooses a seed by powering, so it already exceeds the available work at prize size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_train.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_train_mod.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_train_extract.py
~~~

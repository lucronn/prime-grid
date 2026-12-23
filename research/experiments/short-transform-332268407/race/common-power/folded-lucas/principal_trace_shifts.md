# One Lucas–Lehmer ring for many circular shifts

For each exponent p, the same formal variable evaluates to a different
bit rotation. This gives an exact shared recurrence and **four terminal
dot products** for the 39,197 archived Mersenne candidates. Five small
packets recovered all eight prime occurrences. At archive size the
balanced state alone costs **1.692 decimal TB**, before arithmetic
workspace. No prize-size orbit was run.

A smaller shared representation faces an obstruction. If the archive
contains a prime, two polynomials with \(2^{20}\) signed 64-bit
coefficients apiece must miss **at least 17 out of every 29** early
levels, even with free choice of the polynomials at each level.
At level 29 a separate unconditional bound requires a
**1,020,037,890-bit coefficient** for a common ratio with at most
6,636 coefficients on each side.

[Replay](principal_trace_shifts.py) · [Shared seed-four checkpoint](principal_trace_fold.md) · [Endpoint identity](principal_mersenne.md) · [Earlier packet benchmark](principal_packet.md)

## A shared multiplication and a scalar readout

Let \(C_0=4,\ C_{j+1}=C_j^2-2\), \(M_p=2^p-1\), and take pairwise
coprime odd exponents \(p\ge5\). Fix d coprime to every p and put
\[
 \beta=2^{1/d},\quad R=\mathbf Z[\beta],\quad
 b_p=2^{[d^{-1}]_p}\bmod M_p,\quad
 \Pi=\prod_p(1-\beta^p),\qquad P=\prod_p M_p .
\]
Here \(X^d-2\) is Eisenstein. At \(b_p\), the d-th power is 2 and
the p-th power is 1 modulo \(M_p\). Multiplying by \(\beta\) thus
performs the corresponding circular shift in every component.
Conjugates of \(\beta^p\) run through all roots of \(X^d-2^p\),
so \(1-\beta^p\) has norm \(-M_p\).
The substitutions give an isomorphism
\[
 R/(\Pi)\simeq\prod_p\mathbf Z/M_p\mathbf Z .
\]
Indeed integers already map onto the product by CRT, and the
multiplication determinant gives the same cardinality P on the left.
One repeated update \(A\leftarrow A^2-2\bmod\Pi\) therefore computes all
residues. In the d-coordinate basis, multiplication wraps \(X^d\) to 2.

For any band W of the exponents restrict the two products to W and set
\[
 U_W=\prod_{p\in W}\sum_{j=0}^{d-1}\beta^{pj},\qquad
 \Pi_W U_W=(-1)^{|W|}P_W .
\]
Let b be the CRT integer with residues \(b_p\) for this band.
Since \(\beta-b\in(\Pi_W)\), one has
\(\beta U_W=bU_W\bmod P_W R\). Thus consecutive coefficients obey
\(u_{i-1}=bu_i\bmod P_W\). All are units modulo \(P_W\).
Otherwise a prime q dividing the modulus divides every coefficient,
so \(\Pi_W(U_W/q)=\pm P_W/q\), contradicting the ring isomorphism.

If \(A=\sum a_i\beta^i\) is the shared state at level j, then
\((A-2)U_W=(C_j-2)U_W\bmod P_W R\). Read its last coefficient to get
\[
 G_W(j)=\gcd\left(P_W,\sum_{i=0}^{d-1}(a_i-2[i=0])u_{d-1-i}\right)
       =\gcd(P_W,C_j-2).
\]
The weights can be divided by their common unit \(u_{d-1}\) and
streamed as successive powers of b modulo \(P_W\). This saves storage
of a giant exact cofactor. It still takes large arithmetic.

Take \(a=\min W,\ t=\max W\le2a-2\).
The [Lucas endpoint identity](principal_mersenne.md) gives
\(G_W(t)/G_W(a-1)=\prod_{p\in W,\ M_p\ {\rm prime}}M_p\).
Indeed the new factors in \(C_t-2\) are squares of \(C_i\) for
\(a-2\le i\le t-2\). A prime q dividing one of these traces sees
\(2+\sqrt3\) of order \(2^{i+2}\), so \(q=\pm1\bmod 2^a\).
If q properly divides \(M_p\), the complementary factor has the
opposite sign modulo \(2^a\), impossible by the bound on t.
An early factor at trace 2 never reaches zero later. At a prime
\(M_p\) the zero occurs at \(p-2\). In the archived list the bands
are 332,237,359–661,666,661 with 38,755 exponents and
665,000,029–999,999,751 with 442.

## Balanced reduction without an exact giant reciprocal

Let \(d=2^k,\ T=\sum p,\ B=\lceil T/d\rceil+1,\ \ell=2B+2k+8\).
Use the submultiplicative norm \(\|A\|=\sum |a_i|2^{i/d}\).
Set \(Z_0=(-1)^m\beta^{-T}\), m the exponent count, and
\(h=\lfloor\min p/d\rfloor-\lceil\log_2(2m)\rceil\ge3\).
By expanding the product and using \(e^x-1\le2x\) for \(0\le x\le1\),
\[
  \|1-\Pi Z_0\|\le \prod_p(1+2^{-p/d})-1\le 2^{-h},
  \qquad \|\Pi\|\le (9/16)2^B.
\]
The starting reciprocal is exact with \(\ell\) fractional bits.
Iterate \(Z\leftarrow\operatorname{round}_\ell(Z(2-\Pi Z))\)
coefficientwise. Each rounding has norm at most \(d2^{-\ell}\).
With \(\delta=d2^{B-\ell}\), the errors \(e_r=\|1-\Pi Z_r\|\)
satisfy \(e_{r+1}\le e_r^2+\delta\). Induction gives
\(e_r\le 2^{-h2^r}+2\delta\), since \(4(2^{-h}+\delta)<1\).
Stop at \(h2^r\ge\ell-B-k\), so \(e_r\le3\delta\).

For input coefficients of magnitude below \(2^B\), form
\(Y=A^2-2,\ Q=\operatorname{round}(Y Z_r),\ A'=Y-\Pi Q\).
Congruence is exact regardless of rounding. The coefficients of Y
are bounded by \(4d2^{2B}\). Those of \(Y(1-\Pi Z_r)\) are at most
\(24d2^{2B}\delta=(24/256)2^B\). The rounding contribution
\(\Pi(Y Z_r-Q)\) has each coefficient bounded by \(\|\Pi\|\)
since the wrap factor is two. Thus \(A'\) again fits.

The archive has \(T=13,538,476,106,069\). With \(d=2^{20}\)
the replay gives \(B=12,911,298,\ \ell=25,822,644,\ h=299\),
16 reciprocal iterations and \(d(B+1)/8=1,692,309,782,528\)
bytes per signed dense state. This method rearranges essentially
the same number of bits as a dense CRT state.

## Can two much smaller polynomials represent the shared trace?

At a chosen level j allow any integer polynomials A,D of degree below d,
with coefficient magnitudes below \(2^b\). Require \(D(b_p)\) a unit
and \(A(b_p)/D(b_p)=C_j\bmod M_p\) at every archived p.
The shared formula can vary with j. This concerns expanded coefficients,
including those computed by a circuit, and gives no lower bound on
circuit size or the time of arbitrary algorithms.

Write \(S=\sum(p-1)=13,538,476,066,872\), so \(P>2^S\).
For the d embeddings \(\rho\) of \(K=\mathbf Q(\beta)\), put
\(L_\rho=|\rho(A)|+|\rho(D)|\) with evaluation at \(\beta\) understood.
Fourier orthogonality gives
\(d^{-1}\sum|\rho(A)|^2=\sum_i a_i^2 2^{2i/d}<4d2^{2b}\).
Consequently the geometric mean of \(L_\rho\) is less than \(2^U\)
for \(U=b+2+\frac12\log_2 d\).
Any nonzero element of R vanishing at all archive substitutions
has absolute norm at least P.

**At one level.** Let \(C_j\) have bit length l. The norm of
\(A-C_j D\) has magnitude below \(2^{d(l+U)}\).
If \(d(l+U)\le S\), the difference vanishes in K and equality holds
coefficientwise. Some coefficient in A then has at least l bits.
The formula \(C_j=(2+\sqrt3)^{2^j}+(2+\sqrt3)^{-2^j}\) gives
\(l=1,020,037,890\) at \(j=29\) by 160-bit interval arithmetic.
Taking \(b=l-1\) excludes every \(d\le6,636\).
At \(d=8,192\) even \(b=510,018,945\), the full step-28 width, fails.

**Across several levels.** For levels separated by g steps write
\(n=2^g\) and let \(A',D'\) represent the later state. The defect
\[
   \operatorname{Tr}\left(\begin{bmatrix} A&-D\\D&0\end{bmatrix}^n\right)
           D'-D^n A'
\]
vanishes at all substitutions by the Chebyshev trace formula for
\(F(x)=x^2-2\). Its absolute norm is below \(2^{d(1+(n+1)U)}\)
since the matrix eigenvalues have modulus at most \(L_\rho\).
Whenever \(d(1+(n+1)U)\le S\), the two represented traces must
therefore satisfy the same recurrence **exactly in K**.

## Why this exact orbit cannot last

Use \(d=2^{20}\) and levels \(0\le j\le\min p-4\).
Suppose one archived \(M_p\) is prime. Write \(\alpha=A/D\in K\),
\(\theta+\theta^{-1}=\alpha\). The trace modulo that prime comes
from \(z^{2^j}\), \(z=2+\sqrt3\), of order \(2^{p-j}\).
The order follows from the ordinary Lucas–Lehmer zero and
\(z^{2^p}=1\). Frobenius inverts z, so both roots of the trace
quadratic are outside the prime field at these levels. Hence
\(\theta\notin K\). Indeed the substitution prime of K has residue
degree one, since the discriminant of \(X^d-2\) is a power of two,
and a root in K would be integral there by the monic equation.
Also \(\theta\) cannot be torsion. A torsion trace in K is totally real.
Writing it as \(\sum c_i\beta^i\), real values at every embedding force
\(c_i\beta^i=c_{d-i}\beta^{d-i}\) by Fourier symmetry.
Only indices 0 and \(d/2\) can survive, since all other matching
ratios are irrational. Thus the trace lies in \(\mathbf Q(\sqrt2)\),
forcing order at most 12 by the totient formula, below \(2^{p-j}\).

For the absolute logarithmic Weil height in bits we have
\[
                         1/32\le h_2(\theta)< U .
\]
For the upper bound use \(|\theta|\le1+|\alpha|\) at infinity
and \(|\theta|\le\max(1,|\alpha|)\) elsewhere. Applying the product
formula to D gives the geometric mean bound above.

For the lower bound take the smallest dyadic divisor e of d with
\(\alpha\in K_e=\mathbf Q(x),\ x=2^{1/e}\).
If \(e\le2\) and either root is nonintegral, its finite height is at
least \(1/4\) by the degree bound. Otherwise \(\alpha=a+b\sqrt2\)
with integers a,b. If \(|a|+\sqrt2|b|\le2\), the trace is one of
\(0,\pm1,\pm2,\pm\sqrt2\), all torsion. Otherwise some absolute
conjugate is at least \(1+\sqrt2\) and one quadratic root there has
modulus above \(\sqrt2\), giving height above \(1/8\).

For a dyadic field of degree at least two let \(\sigma x=-x\).
First suppose \(F(\alpha)\ne F(\sigma\alpha)\).
If \(D_2=F^2(\alpha)-F^2(\sigma\alpha)\ne0\), use \(r=2\).
Otherwise use \(D_1=F(\alpha)-F(\sigma\alpha)\) and \(r=1\).
Here superscripts denote iteration. With
\(R_v(\alpha)=\max(1,|\theta|_v,|\theta|_v^{-1})\), the local ratio
\[
 \frac{|D_r|_v}{(R_v(\alpha)R_v(\sigma\alpha))^{2^r}}
\]
is at most 4 at infinity by the trace formula and at most 1 at finite
places. At the unique place over 2 it is at most \(2^{-3}\).

To see the extra factor, normalize \(v_2(2)=1\).
In the power basis distinct coefficients have distinct fractional
valuations after multiplying by \(x^i\). Thus a 2-integral element has
2-integral rational coefficients. Both its sum and difference with
its conjugate under \(\sigma\) have valuation at least one.
Write \(u=\alpha,\ u'=\sigma\alpha\). For 2-integral u,
\(D_2=(u-u')(u+u')(u^2+u'^2-4)\) has valuation at least three.
For nonintegral u divide by \(u^4u'^4\) and use the same three factors
on \(1/u,1/u'\), with the last constant replaced by \(4/(u^2u'^2)\).
For the exceptional case \(D_2=0,\ D_1\ne0\), put
\(a=(u+u')/2,\ b=(u-u')/2\). Then \(a^2+b^2=2\), and their valuations
are distinct by the even and odd basis positions. Both are at least
\(1/2\), hence \(D_1=4ab\) has valuation at least three.

The weighted log mean of \(R_v(\alpha)\) over all places is
\(2h_2(\theta)\), by the product formula for \(\theta\).
The same holds for \(\sigma\alpha\).
Applying the product formula to \(D_r\) now gives
\(0\le 2-3+2^{r+2}h_2(\theta)\), hence \(h_2(\theta)\ge1/16\).

The remaining case at minimal \(e\ge4\) has
\(F(\alpha)=F(\sigma\alpha)\), so \(\alpha=-\sigma\alpha\).
Write \(\alpha=x(A+x^2B)\) with \(A,B\in K_{e/4}\) and put
\(\eta=F(\alpha)\in K_{e/2}\). Let \(\tau\) send \(x^2\) to \(-x^2\)
there. Equality \(\eta=\tau\eta\) would force
\((A+x^2B)^2=-(A-x^2B)^2\) over the reals.
Equality \(\eta=-\tau\eta\) forces \(x^4AB=1\), so the two summands
of \(\alpha\) are mutual inverses in K, contradicting nonsplitting.
Thus \(F(\eta)\ne F(\tau\eta)\), and the preceding estimate applied
to \(\theta^2\) gives the claimed \(1/32\).

## Consequences and the all-composite case

Let g be the largest allowed gap in the norm test and L the smallest
integer with \(2^L\ge32U\). In a chain with gaps at most g,
corresponding roots square up to inversion at every lifted step.
Their heights double. A chain spanning L steps would contradict
the height bounds. Every \(L+g\) levels therefore omit at least g,
since fewer omissions leave at least \(L+1\) represented levels
with gaps at most g. A final shorter block of r levels loses at least
\(\max(0,r-L)\). Every \(L+2g-1\) levels also contain g **consecutive**
omissions, since otherwise both end gaps have length at most \(g-1\).

| Coefficient b | L | g | Misses per 29 levels | Minimum misses over 332,237,356 levels |
|---:|---:|---:|---:|---:|
| 64 | 12 | 17 | 17 | 194,759,824 |
| 1,024 | 16 | 13 | 13 | 148,933,980 |
| 65,536 | 22 | 7 | 7 | 80,195,220 |
| 1,048,576 | 26 | 3 | 3 | 34,369,380 |

A verified denser covering would itself prove the whole archive
composite. Producing and verifying such a covering is open.
One special exit is a torsion trace. The possible orders with
totient at most four are \(1,2,3,4,5,6,8,10,12\), and orders
5, 10, 12 require \(\sqrt5\) or \(\sqrt3\). Among the remaining
traces only **2** could occur this early, even on a composite.

Indeed \(C_j+2\) is a square and \(C_j-2\) is three times a square
for \(j\ge1\). Since \((3/M_p)=(-1/M_p)=-1\), this excludes
\(1,-1\). If \(C_i=0\bmod M_p\), at each prime \(q\mid M_p\)
the order of z is \(r=2^{i+2}\). Put \(\epsilon=(3/q)\).
Since 2 has odd order modulo q, it is a square, so
\(z^{(q-\epsilon)/2}=\epsilon\) by \(2z=(1+\sqrt3)^2\).
Thus \(q=1\bmod 2r\) for \(\epsilon=1\) and \(q=r-1\bmod 2r\)
for \(\epsilon=-1\). The latter occur an odd number of times counted
with multiplicity by the Jacobi symbol. Multiplying gives
\(2^p\equiv r\bmod 2r\), so \(i=p-2\).
This excludes early zero, its successor \(-2\), and its predecessors
\(\pm\sqrt2\). A shared early state 2 would remain 2 and preclude
every prime endpoint.

## Replay

Five tiny packets gave 5,828 matching state projections, 14 matching
endpoint gcds and eight prime occurrences verified by FLINT.
One packet included a nontrivial early gcd that canceled.
Across all odd exponents 5–199 the code checked 9,702 early traces,
10 prime endpoints and 84 local signs at exponents through 63.
Exact resultant valuations checked 336 ordinary dyadic differences.
Additional controls cover 56 anti-invariant cases, three forced
second-step equalities and three split traces that descend repeatedly.
The archive calculations use only hashes, exponent arithmetic,
bit lengths and interval logarithms.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_shifts.py
~~~

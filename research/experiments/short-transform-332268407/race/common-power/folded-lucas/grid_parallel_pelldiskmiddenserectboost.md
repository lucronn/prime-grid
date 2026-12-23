# How much can two power sums improve prime yield?

For five new Proth grids the largest possible improvement from
unscreened local divisibility patterns after a \(2^{26}\) sieve is
**under 1.067×**. At degree twelve it is under **1.002064×**.
The reduced grids gave 410 proved primes in 20,480 positions.

A broader result covers nonlinear polynomials that have an absolutely
irreducible factor defined over the rationals. Their complete local
multiplier is below **148.795**, or **4.639×** relative to the
\(2^{26}\) screen, under the size and sampling conditions below.
This bound uses no hypothesis on zeros of zeta functions. It grants
free screening through \(2^{118}\) and at \(2^{78}\) arbitrary
larger primes. It extends the unconditional part of the
[earlier adaptive calculation](principal_adaptive_density.md).

The results bound a product of local probabilities. Applying it to
the chance of finding an actual prime on a fixed grid is a heuristic.
Using the general ceiling gives a modeled probability cap of
\(148.795/(99999999\log 10)<6.463\cdot10^{-7}\) per attempt. Reaching 50%
would require **1,072,637 independent attempts** or at least **773,745**
by the union bound with the same marginal ceiling.

[Offline replay](grid_parallel_pelldiskmiddenserectboost.py) ·
[Existing grid and trial cutoff](grid_parallel_pelldiskmiddenserectwheel.md)

## Explicit nonlinear grids

Take \(d=4,6,12,24,60\), \(m=332192810,\ T=2^{22},\ W=8192\).
For \(0\le i,j<W\) put
\[
 x=6i,\quad y=6(T+j)+1,\quad k=x^d+y^d,\qquad n=1+2^m k .
\]
Each grid gives 67,108,864 distinct labels. Indeed
\(6d(6T)^{d-1}>(6W)^d\), so one row step exceeds the entire column
variation. Here \(2^m>10^{100000000}\), k is odd and \(k<2^m\).
Since \(n=5\bmod12\), three is a nonsquare at every prime label.
The test \(3^{(n-1)/2}=-1\bmod n\) proves primality. On a pass every
prime divisor is one modulo \(2^m\), so the product of two would exceed n.

At each prime \(p>B=2^{26}\) take uniform independent residues
of i and j. Their affine images x and y are uniform too. In projective
coordinates the equation for a strike is the smooth Fermat curve
\[
                   2^m(X^d+Y^d)+Z^d=0.
\]
Smoothness follows from the partial derivatives, and two distinct
components would intersect by Bézout. Its genus is
\((d-1)(d-2)/2\). Hasse–Weil gives at least
\(p+1-(d-1)(d-2)\sqrt p\) rational points. Removing at most d
at infinity leaves a lower bound on the number of striking pairs.
This forces a strike somewhere in every complete local square at
every prime above B, even at degree 60.

Write \(\rho_p\) for the number of affine points divided by p.
For any finite cutoff above B, the log multiplier beyond the screen
is bounded by
\[
 \sum_{p>B}\log\frac{1-\rho_p/p}{1-1/p}
 \le (d-1)(d-2)U(B)+(d-1)/B,\qquad
 U(X)=\frac{2.766(1+1/X)}{\sqrt X\log X}.
\]
Here and below the left sum can be stopped at any finite cutoff.
Use \(\log(1+z)\le z\) and
\(\sum_{p>X}1/(p(p-1))\le1/X\).
For the other sum,
\[
 \sum_{p>X}p^{-3/2}
 =-\pi(X)X^{-3/2}+\tfrac32\int_X^\infty\pi(t)t^{-5/2}\,dt
 <\frac{3\cdot1.25506-1}{\sqrt X\log X},
\]
so \(\sum_{p>X}1/((p-1)\sqrt p)\le U(X)\).
[Rosser and Schoenfeld, prime-count bounds](https://doi.org/10.1215/ijm/1255631807)

| d | Relative multiplier below | Reduced survivors through 4,096 | Proved primes |
|---:|---:|---:|---:|
| 4 | 1.000113 | 935 | 199 |
| 6 | 1.000375 | 822 | 107 |
| 12 | 1.002064 | 930 | 65 |
| 24 | 1.009526 | 765 | 27 |
| 60 | 1.066214 | 834 | 12 |

The smaller grids used \(m=14d,\ T=1024,\ W=64\). Every survivor
was tested at base three. A different quadratic nonresidue selected
by its Jacobi symbol and a separate integer power verified each prime.
FLINT checked every survivor at degrees four and six. The different
degrees give different bit lengths. The sample tests the construction
and proof procedure.

## A broader unconditional bound

Let P and Q be nonzero integral polynomials in \(r\le2^{256}\)
variables with total degree at most \(D=2^{29}\) and each coefficient
at most \(2^D\) in absolute value. Suppose a nonconstant primitive
integral factor F of P remains irreducible over the algebraic closure
of the rationals and does not divide Q. The result allows further
factors of P. A dummy variable can be added for a one-variable input.

At a fresh prime p require a strike probability of at least
\[
  \rho_p/p=\Pr[P(z)=0,\ Q(z)\ne0],\qquad z\text{ uniform in }\mathbb F_p^r.
\]
Sampling uniformly subject to \(Q\ne0\) suffices whenever the
conditional domain is nonempty. This includes prime input parameters
modeled as independent uniform units when Q includes their product.
For rational expressions include the denominator in Q. A selector
may use earlier answers to choose P, Q and the next trial prime.
Each terminal path fixes one pair P and Q for all unqueried primes.
The estimate holds along each path provided the fresh local law
holds conditional on the path and every queried prime counts against
the screening allowance. [Adaptive sampling assumptions](principal_adaptive_density.md#composition-adaptive-queries-and-exceptions)

The proof uses affine planes \(z=u+vX+wY\). For a random plane,
every fixed pair \((X,Y)\) maps to a uniform z since u is uniform.
Thus the expected number of counted plane points is \(p\rho_p\).
The main issue is certifying that almost all planes retain a
geometrically irreducible factor.

### A rank test with a small certificate

Write \(f=F(u+vX+wY)\), \(q=Q(u+vX+wY)\), and \(d=\deg F\).
Over the algebraic closure of the characteristic-zero rational
function field in the plane parameters, f is irreducible by Bertini
irreducibility for general linear sections. Indeed the projective
closure is geometrically integral, and successive general hyperplanes
reduce dimension to one. At two variables it suffices that the affine
change of variables is invertible. The coefficient of \(Y^d\) is the
top homogeneous part of F at w, generically nonzero.

Consider the linear map on pairs of polynomials of degree below d,
\[
   (g,h)\ \longmapsto\ f(g_Y-h_X)-g f_Y+h f_X.
\]
Its domain has dimension \(a=d(d+1)\). In characteristic zero the
kernel has dimension one. To see this, a kernel vector gives a closed
form \(\eta=(g\,dX+h\,dY)/f\). Put \(\lambda=h/f_Y\). Then
\[
       \eta=\lambda\,df/f + (g_Y-h_X)dX/f_Y .
\]
The second summand is regular at the generic point of f. Differentiate
and multiply by f. Modulo f this gives \(d\lambda\wedge df=0\).
Consequently the restriction of \(\lambda\) has zero differential in
the curve function field, hence is constant in characteristic zero.
Now \(g-\lambda_0 f_X,h-\lambda_0 f_Y\) vanish on f for this constant
\(\lambda_0\), and have degree below d. Thus the kernel is generated
by \((f_X,f_Y)\).

Choose a nonzero \((a-1)\)-minor of this map. Form a polynomial C
in the plane parameters by multiplying it by the leading coefficient
of \(Y^d\) and the two resultants in Y, all taken at \(X=0\),
\[
                  \operatorname{Res}(f,f_Y),\qquad
                  \operatorname{Res}(f,q).
\]
The resultants are nonzero generically. In the polynomial ring with
u and w as variables, \(u\mapsto u+wY\) is an automorphism preserving
irreducibility and coprimality with Q. The transformed F has positive
Y degree, so Gauss's lemma and separability give the claim over the
fraction field.

At any reduction and plane where C survives, f has full Y degree,
is squarefree, and has no component dividing q. In fact its leading
Y coefficient is constant in X, so every positive-degree factor
has positive Y degree retained at \(X=0\). The two resultants then
give these properties. If f has two distinct geometric factors A
and B, the forms \(dA/A,dB/B\) give independent kernel vectors
after multiplication by f. Reducing their numerators modulo the
respective factors proves independence since the factors have
nonzero gradient there. This contradicts the surviving minor.
We use only primes larger than d.

### How many primes or planes can spoil the certificate?

The total size in determinant rows, counting the single coefficient
as one row, is at most
\[
 (a-1)+1+(2d-1)+(d+D)\le D^2+5D.
\]
Each entry has degree at most D in the plane parameters. Hence
\(\deg(CP(u))\le D(D^2+5D+1)=M<2^{88}\).
A nonzero polynomial of that degree has a nonvanishing evaluation
on \(\{0,\ldots,M\}^{3r}\). Fix one such evaluation. This bound
also handles a factor F whose coefficients were not separately bounded.

At these parameters the specialized P and Q have coefficient 1-norm
at most \(2^{348D}\). The original norm is at most
\(2^D(r+1)^D\le 2^{258D}\), and each linear substitution has norm
at most \(3M<2^{90}\). The specialized P is nonzero by \(P(u)\ne0\).
Substitute \(X=Z,\ Y=Z^{D+1}\). Distinct monomials of degree at most
D stay distinct. The resulting f divides the nonzero univariate P
over the integers. By multiplicativity of Mahler measure and its
coefficient norm bound, each coefficient of f has at most
\(2^{D(D+1)+348D}\) in absolute value. Indeed the degree is at most
\(D(D+1)\), each elementary symmetric coefficient costs at most two
to that degree, and the other nonzero integral factor has measure
at least one.

In C the matrix dimensions are below \(2^{59}\), and the derivative
weights cost a factor of at most \(2D\le2^{30}\). Bounding the
determinants by the products of their row 1-norms gives
\[
 \log_2 |C| \le (D^2+5D)(D(D+1)+348D+59+30)<2^{117}
\]
at the chosen evaluation. Above \(X_0=2^{118}\) there are at most
\(2^{117}/118\) primes dividing this integer. At every other prime
C is a nonzero polynomial. The probability of a bad plane is at
most \(M/p\) by the polynomial zero bound.

### Counting and summing

On a good plane the smooth projective normalization has genus at most
\((d-1)(d-2)/2\). Hasse–Weil gives at least \(p+1-D^2\sqrt p\)
rational points. Discard points above infinity, the zeros of \(f_Y\)
and the zeros of q. Their pullback divisors have total degree at most
\(d+d(d-1)+dD\le2D^2\) by Bézout. Every remaining point has a
distinct smooth affine image and contributes to the count. Averaging
over planes gives
\[
             \rho_p\ge 1-D^2/\sqrt p-(M+2D^2)/p .
\]

Give every prime up to \(X_0\) its maximal factor \(p/(p-1)\),
as well as the exceptional primes and \(2^{78}\) further primes.
At all other primes use the preceding inequality. This bounds the
log multiplier above \(X_0\) by
\[
 A=D^2 U(X_0)+
 \frac{2^{88}+2D^2+2^{117}/118+2^{78}}{X_0}.
\]
The initial product is at most
\(e^\gamma(\log X_0+0.2/\log X_0)\). Multiplying by \(e^A\) gives
148.794094 rounded upward. Dividing by the corresponding lower
bound \(e^\gamma(\log B-0.2/\log B)\) gives 4.638450 rounded upward.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

The replay uses 144-bit ball arithmetic. It verified 139 finite-field
point counts and 132 rank tests, including reducible controls obtained
by deleting the constant term. It took 1.148 CPU seconds on one
low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectboost.py
~~~

# Extracting individual balanced pairs with Taylor series

The [replay](proth_diffusion_shortdigit.py) recovered six planted
factor pairs and found zero pairs in six nearby controls. At the
largest size each instance covered \(2^{51}\) signed odd offsets.
The two positive instances at this size returned the correct offsets
\(-1905201761888979\) and \(1341928971340803\). A separate calculation
using the sum and difference of the two factors reproduced all six.
The plants use adjusted multiplier widths to obtain examples.
These counts describe a restricted search for balanced factors.

## One algebraic branch

Use the [two-digit reduction](proth_diffusion_digitcertificate.md),
\(c=-1,\ C=-1,\ B=2^t,\ K=4(n-1)/B^6\). Thus
\(d=-1+Bu+B^2a,\ e=-1-Bu+B^2b,\ a+b=B-u^2\) and
\(r=(u(b-a)-1)/B\). Suppose \(d<e<4d\), with odd u satisfying
\(|u|<\sqrt{B/8}\). At prize size \(K=k/2^{29}<1\) is necessary.
The exact curve is
\[
 F(u,r)=B^2((1-K)u^2-r^2)-2B(u^4+r)+u^6+4u^2r-1=0 .
\]
Let \(Z=2^{\lfloor t/2\rfloor},\ z=u/Z\) for odd t. The gap
\(e-d>0\) selects one branch even for negative u, since
\(r+1/B-2u^2/B^2=u(e-d)/B^3\). Hence
\[
 r/Z=f(z)=-1/(BZ)+2Zz^2/B^2+
 z\sqrt{1-K-4/B^3+(2/B^3-1)z^2+z^4/4}.
\]
Choose a disk radius \(\rho\le1/2\) with
\(\rho^2+\rho^4/4\le(1-K-4/B^3)/2\). The square root is analytic
there on the positive branch and \(|f|<1\). At prize size
\(\rho=2^{-16}\) suffices since \(1-K\ge2^{-29}\).
For an offset bound X take \(\delta=X/(Z\rho)=2^{-g}\le1/2\).

## Constructing an integer equation

Use monomials \(u^a r^b,\ a<6,\ a+b\le D\) with count N and
\(S=\sum(a+b)\). For \(D\ge5\), \(N=6D-9,\ S=3D(D+1)-20\).
In the variable \(v=u/X\) the coefficient of degree j in a monomial
is bounded by \(Z^{a+b}\delta^j\) by Cauchy's estimate.
Multiply the first N coefficients by \(L=N\delta^{-N}\) and
round to integers with certified error below one using Arb.
Append a separate diagonal column per row containing
\(3N Z^{a+b}\). This covers rounding and the tail on \(|v|\le1\).

Reduce the resulting rectangular lattice. A nonzero vector with
1-norm below L gives an integer polynomial P by taking the same
combination of the original monomials. At every solution in the
range, \(|P|<1\), so \(P=0\). The implementation checks the transformation
and the norm explicitly. A sufficient inequality from standard LLL is
\[
 \frac{g(N-1)}2>
 \frac{S\log_2 Z}N+\frac{N-1}4+\log_2(6\sqrt2\,N).
\]
Indeed, dividing the rows by L, each maximal minor has absolute
value at most \(Z^S(3\sqrt N)^N\delta^{N(N-1)/2}\), by factoring
out each row's scale and the indicated powers of \(\delta\) in the
columns, then applying Hadamard. Cauchy–Binet introduces a factor
at most \(2^N\) in covolume. The LLL Euclidean length factor is
\(2^{(N-1)/4}\), and conversion to 1-norm costs at most \(\sqrt{2N}\).

The resultant in r of P and F is nonzero. The discriminant of F
in r is \(4u^2\) times
\[
 B^2u^4+(4-2B^3)u^2-4B+B^4(1-K).
\]
The constant term differs from that of the possible square
\((Bu^2-B^2+2/B)^2\) by \(-4n/B^2\ne0\).
So F is irreducible and has degree six in u, while P has degree
at most five in u. Extract integer roots of the resultant. For each
admissible odd root the positive difference \(b-a<B\) is the inverse
of u modulo B. Recover a and b from the sum, then check the product,
orientation and gcd exactly.

For fixed \(\epsilon>0\) and sufficiently large t, some fixed D
therefore covers \(X\le B^{5/12-\epsilon}\) in polynomial time in t
per multiplier. At the real exponent the degree-32 bound covers
\(X=2^{22449713}\) with dimension 183. This is a size calculation.
At that bound just the scale L has over 957 million bits.
Constructing these matrices for millions of multipliers and handling
the other residues remain out of reach.

## Checks

At the original 31-bit normalization, direct inversion over the
specified range for \(t=17,19,\ldots,31\) gave 3,877 coprime
prefix matches. Four satisfied the full product congruence, three
at 17 and one at 19.

For the extraction experiment, vary the normalization to
\(n=1+k2^{4t-1}\), retaining \(k=2\bmod3\).
Plant from \(b-a=u^{-1}\bmod B\) and pass only n, t and public
bounds to the solver. At \(t=61,101,201\) use X exponents 10, 21,
51 and degrees 3, 4, 4 respectively. Select one plant for each sign
of u and change k by six for each control. The four smallest cases
also agreed with exhaustive square-discriminant checks. At \(t=201\)
the four extractions each used about 11–12 ms of CPU time in one
low-priority run. These are timings for this family of inputs.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_shortdigit.py
~~~

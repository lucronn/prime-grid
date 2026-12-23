# Exact real norm quotients and a quadratic certificate

I constructed a rational element of signed real cyclotomic norm
**6,222,618,706,916,347,496,420,353** on a reduced Pell instance.
Rotating its denominator gave 32 exact matches. In 31 of them the
coefficients had denominator 257. I also tested a conversion from
Jacobi sums to a quadratic norm and then to a global norm times a
rational square. Two small examples let me cancel the square exactly.
[Replay](grid_pell_normratio.py)

The constructions used a supplied high-order residue or character data
from small known primes. Computing those inputs and handling the size
of the field at prize scale are unresolved. A bound below shows why a
short quotient in the quadratic certificate cannot achieve that scale.

## A real quotient on an actual reduced Pell label

Use \(R=2^m,\ \zeta\) a primitive R-th root,
\(T_j=\zeta^j+\zeta^{-j}\), and \(K=\mathbf Q(T_1)\). Write a vector
\((a_0,\ldots,a_{R/4-1})\) for \(a_0+\sum_{j\ge1}a_jT_j\).
For \(s=4,\ u=161,\ m=2s-1=7\), put
\[
 b=2^su,\qquad p=1-44b^2+21296b^6.
\]
Take

~~~text
A = (1,0,-1,-1,0,0,-2,4,-1,1,3,-2,2,1,-3,2,
     1,3,0,-3,0,-2,-1,-1,-4,0,1,1,-1,2,-2,1)
B = -T2 + T4 + T14 + T15
~~~

The signed norms of \(A,B,T_1\) are \(257p,514,2\). Thus
\[
                 \operatorname{Norm}_{K/\mathbf Q}
                 \frac{A T_1}{\sigma(B)}=p
\]
for **every** automorphism \(\sigma\). Each quotient was checked
twice by multiplying conjugates and by a resultant against the
degree-32 trace polynomial. FLINT separately proved p prime.
The small instance exercises norm equality. The sufficient size
inequality for the [full Pell prime criterion](grid_pell_normlift.md)
fails here.

I obtained A and B by lattice reduction. For \(n=p,257\), respectively,
use \(x=5^{(p-1)/R}\bmod p,\ 3^{256/R}\bmod257\), giving
3,331,587,657,547,242,740,181,673 and 9. Each has \(x^{R/2}=-1\).
Take the integer lattice of coefficients whose evaluation with
\(T_j=x^j+x^{-j}\) vanishes modulo n. The triangular basis has first
row \(n e_0\), then \(e_j-[x^j+x^{-j}]_n e_0\). Each reduced row has
norm divisible by n. The two displayed vectors reappeared in the
replay. The first lattice also yielded a row of absolute norm p,
so the denominator example demonstrates flexibility of the formula.

## Reducing the global identity to one quadratic product

Now take the [prize parameters](grid_pell_normlift.md), \(m=110730871\),
\([K:\mathbf Q]=2h=R/4\), and a target N. Let \(\sigma\) be raising
\(\zeta\) to 5 on the real subfield, a generator, and let
\(\tau=\sigma^h\), sending \(\zeta\) to \(-\zeta\) on restriction.
The fixed field of \(\tau\) is \(K_0=\mathbf Q(T_2)\).

For these N, the following are equivalent.

1. N is prime.
2. Some real \(\delta\in K\) has signed absolute-field norm N.
3. Some real \(\gamma\in K\) satisfies \(\gamma\tau(\gamma)=N\).

The equivalence of the first two is the cyclic norm argument in the
[original proof](grid_pell_normlift.md#what-exact-equality-would-prove).
For the third use \(P(x)=\prod_{j=0}^{h-1}\sigma^j(x)\).
Starting from the second, \(\gamma=P(\delta)\) works.
In the reverse direction Hilbert 90 has the explicit form
\[
 \alpha=1+\frac{\gamma}{\sigma(\gamma)},\qquad
 \frac{\tau(\alpha)}{\alpha}=\frac{\sigma(\gamma)}{\gamma},\qquad
 \frac{P(\alpha)}{\gamma}=c\in\mathbf Q^\times .
\]
Indeed if \(\sigma(\gamma)=-\gamma\), then even h gives
\(\gamma^2=N\). This is impossible since N is an odd nonsquare,
and every odd prime is unramified in K. For the last equality apply
\(\sigma\) and telescope. Consequently
\[
                   \operatorname{Norm}_{K/\mathbf Q}\alpha=N c^2 .
\]
This already proves primality. Some odd prime in N occurs with odd
valuation, hence has odd valuation in the norm of \(\alpha\).
Its residue degree divides that valuation and is a power of two, so
it is one. The [Pell split exclusion](grid_pell_normlift.md#what-exact-equality-would-prove)
forces that prime to be N.

For an exact lift, \(c\) is itself a norm from \(K_0\). In fact at an
odd prime of residue degree \(f>1\) in K, the valuation of N is zero,
so \(f\mid2v(c)\). The degree in \(K_0\) is \(f/2\). At split primes
there is no restriction. Thus c is locally a norm at all odd primes
by unramifiedness, and at infinity since the fields are real.
Reciprocity gives the last place at two, and the cyclic Hasse norm
theorem applies. Given \(w\in K_0\) of norm c, the quotient
\(\alpha/w\) has signed norm N. Finding w efficiently in general is open.

All relative solutions differ by \(v/\tau(v)\). For a ratio y of
two such solutions, take \(v=1+y\) if \(y\ne-1\) and \(v=T_1\)
otherwise. Such a twist can change a representation while preserving
the exact quadratic test. Global units of norm one can likewise alter
the final quotient.

## Constructing a real solution from two Jacobi sums

For \(p=1\bmod R\) prime, let \(\chi\) have order R and
\(\eta=\chi^{R/2}\). Start with the
[complex relative solution](principal_train.md#two-certificates)
\(J=J(\chi,\eta)\). The Gauss sum identity gives
\(J\,J(\chi\eta,\eta)=p\), and \(J\bar J=p\). Write
\[
 J=A+iB,\quad i=\zeta^{R/4},\qquad
 J(\chi^{R/4},\eta)=a+ib .
\]
Here \(A,B\in K,\ a,b\in\mathbf Z,\ A^2+B^2=a^2+b^2=p\).
The extension \(\zeta\mapsto-\zeta\) fixes i and sends J to its
conjugate, hence \(\tau(A)=A,\ \tau(B)=-B\).
Change the sign of a if needed so \(A+a\ne0\). Then
\[
       \boxed{\gamma=\frac{p+aA+bB}{A+a}},\qquad
       (p+aA)^2-b^2B^2=p(A+a)^2 .
\]
This converts the sum of squares to the required real quadratic norm.
The replay checked eight \((m,p)\) pairs for \(4\le m\le7\).
Two exact lower-field corrections were

| m | p | c | w |
|---:|---:|---:|---|
| 4 | 97 | \(-4/97\) | \(2/(1+7T_2)\) |
| 5 | 257 | \(-16/641\) | \(2/(1-5T_2+4T_4+4T_6)\) |

Both corrected quotients gave p by the two norm calculations. For
\(m=7,p=257\) the naive correction c already had a 69-bit denominator.

## Required support with arbitrary rational denominators

Suppose \(\gamma=A/B\) solves \(\gamma\tau(\gamma)=N\), now even
allowing the full complex field with \(\tau(\zeta)=-\zeta\).
Let \(d=2^k,\ 1\le k\le m-1\), and write A and B using powers
\(\zeta^j\) for \(0\le j<d\) with arbitrary coefficients from
\(\mathbf Q(\zeta^d)\). The number s of **distinct exponents in
the union** of both supports is at least \(k+1\). At rational
coefficients this means at least **110,730,871** distinct positions.
This is a bound on the relative quotient. Passing from an absolute
norm to the relative product P can expand the support.

The proof adapts the [collision determinant](principal_flat.md) to two
rational sides. Write the distinct indices as a column \(u\).
Expand \(A\tau(A)-NB\tau(B)\) and take all pairs of monomials with
equal exponent modulo d. For each such collision add a row
\(e_i+e_j-e_\ell-e_n\) to a matrix M. Thus \(Mu=dv\) for an integer
column v. Its rank r is at most \(s-1\) since rows sum to zero.
Any nonzero maximal minor \(\Delta\) satisfies
\(|\Delta|\le2^r\) by expanding each row as a sum of two directed
incidence rows and using total unimodularity.

If \(r<k\), solve \(My=v\) with denominators dividing \(\Delta\)
by using that minor and setting free variables to zero. At rank zero
use \(y=0,\Delta=1\). Let t be the odd part of \(|\Delta|\).
Then \(w=tu-tdy\) is integral, \(Mw=0\), and \(w_j\equiv u_j\bmod2\)
since \(v_2(\Delta)<k\). Apply the automorphism with exponent t and
replace each \(\zeta^{tu_j}\) by
\(\zeta^{tu_j-w_j}X^{w_j}\), producing Laurent polynomials
\(A_*,B_*\) over \(\mathbf Q(\zeta^2)\). Their values at \(\zeta\)
are nonzero. Every original collision still has equal X exponent.
Within a collision class the original signed sum vanishes by basis
independence, so after the automorphism and removal of that common
power the identity holds coefficientwise. Parity gives
\[
             A_*(X) A_*(-X)=N B_*(X) B_*(-X).
\]
Compare lowest powers. Their exponents on the two sides must agree,
so the signs agree and N is a square in \(\mathbf Q(\zeta^2)\).
Odd primes are unramified there, contradicting an odd valuation of
N. Hence \(r\ge k\), as claimed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_normratio.py
~~~

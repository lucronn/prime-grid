# Short substitutions for the cubic group test

A rotation recovers a nontrivial conjugate on exactly \(2/(p+1)\)
of irreducible cubics at a prime label p. Restricting the probes to
this family also makes the substitution pass at **every composite
label** in the [rectangle](grid_parallel_pelldiskmiddenserectangle.md).
The [replay](grid_parallel_pelldiskmiddenserectproject.py) checked the
fraction on all 29,912 irreducible cubics in five small fields and the
local identity at 19 reduced labels, including 16 composites.

For a possible prime label p in the rectangle, the following lower
bounds allow \(2^{64}\) formulas, arbitrary selection among them after
seeing the input, and free polynomials through degree \(2^{32}\).
The last column counts layers of binary polynomial multiplication.
Linear operations are free. For fractions the degree budget applies
to numerator and denominator after clearing internal divisions.

| Required behavior at p | Minimum depth |
|---|---:|
| Obtain either other root for at least half the irreducible cubics | 332,192,715 |
| Obtain the Frobenius image for at least half | 332,192,716 |
| Obtain a zero for every input from polynomials each nonzero formally modulo p | 332,192,717 |

The third row applies to primitive polynomial combinations of the
[projected products](grid_parallel_pelldiskmiddenserectmark.md).
An algorithm computing only the final group decision could avoid all
three requirements. The bounds address degree, independently of the
[width of an explicit shared residue](grid_parallel_pelldiskmiddenserecttraffic.md).

## A symmetry and its limit

Write \(H(T)=T^3+c_2T^2+c_1T+c_0\), \(v=-c_2/3\) in \(\mathbb F_p\).
Take a primitive cube root \(\omega\) of one, possible since every
prime label is one modulo three. Try
\[
       F(X)=v+\omega(X-v).
\]
If H is irreducible, its roots lie outside the base field and this map
fixes none of them. If F sends one root to another it cycles all
three, since it commutes with Frobenius. Hence
\(H(T)=(T-v)^3-u\). Conversely such a cubic is preserved under F.
The irreducible cases have u a noncube. There are p choices of v and
\(2(p-1)/3\) of u among \((p^3-p)/3\) irreducible cubics overall.

At any label \(n=1+3t^2\) we can supply \(\omega=(3t-1)/2\bmod n\).
Then \(\omega^2+\omega+1=3n/4=0\bmod n\). For the selected family
\(H(F(X))=H(X)\) holds identically in the local ring even at composites.
A group product using this replacement for every label always vanishes
at each included local modulus. This loses the original unit witness
for an empty group.

| p | Irreducible cubics | Rotation gives \(X^p\) | Rotation gives \(X^{p^2}\) |
|---:|---:|---:|---:|
| 7 | 112 | 14 | 14 |
| 13 | 728 | 52 | 52 |
| 19 | 2,280 | 114 | 114 |
| 31 | 9,920 | 310 | 310 |
| 37 | 16,872 | 444 | 444 |

FLINT computed both powers in the cubic quotient for every irreducible
H. In all cases, either conjugate having an affine expression in X
was equivalent to the rotation succeeding.

## Rational formulas with access to all three coefficients

Let \(A(X,c)/B(X,c)\) have numerator and denominator of total degree
at most d, \(d\ge1\). Coefficients can depend on the label and any
fixed side information. Signed powers are included after clearing
denominators. A successful evaluation must have nonzero denominator.

Introduce independent variables \(x,y,z\) and substitute the
coefficients of \((T-x)(T-y)(T-z)\) for c, and x for X. Denote the
resulting polynomials by \(A_*,B_*\). Each has degree at most d in
each variable separately since the elementary symmetric polynomials
are multiaffine. If \(B_*=0\) the formula has no successes. Otherwise
\[
                  A_*-yB_*\ne0
\]
as a formal polynomial. Indeed swapping y and z would also give
\(A_*=zB_*\) if equality held, contradicting independence.

For a forward hit choose y as the desired output, put \(y=U\),
\(x=U^{p^2}, z=U^p\). For a reverse hit use \(x=U^p,z=U^{p^2}\).
In either case, if \(d+1<p\), the polynomial remains nonzero.
Distinct monomials give distinct exponents by uniqueness of base-p
digits. Its degree is at most \(d(p^2+p+1)+1\). Every irreducible
hit supplies three roots of this univariate polynomial, one for each
choice of the conjugate input. Thus the fraction of irreducible cubics
hit in **one** direction is at most
\[
 \frac{d(p^2+p+1)+1}{p^3-p}<\frac{3d}{2p}\qquad(p\ge7).
\]
This counts a formula successful when it acts on the class of X in the
cubic quotient. The bound also applies to a uniformly random individual
root. The case \(d+1\ge p\) satisfies the last bound trivially. Sum over
the allowed formulas and double for either direction. The simple
rotation thus has the best possible order in p for bounded degree.

Put \(k=332192812\). Interval arithmetic gives \(p>D>(3/2)2^k\)
where \(D=2^{166096406}3^{104795165}\). At depth t take
\(d=2^{32+t}\) and \(L=2^{64}\) formulas. Forward success has fraction
below \(2^{96+t-k}\), and either direction below \(2^{97+t-k}\).
The first two depth bounds follow. A free oracle supplying roots or a
family chosen using additional unrestricted functions of H falls
outside the model.

## Which cancellations can give a group zero?

Call an integral polynomial primitive if its coefficients have gcd
one. Every coordinate of
\(E_n(H)=H(X^n)\bmod H(X)\) is primitive in the cubic coefficients.
For odd \(n>1\), these three specializations leave exactly the indicated
coordinate nonzero as a formal polynomial in a.

| H | Coordinate | Value |
|---|---:|---|
| \(X^3-a\) | constant | \(a^n-a\) |
| \(X^3-aX\) | X | \(a^{(3n-1)/2}-a^{(n+1)/2}\) |
| \(X^3-aX^2\) | \(X^2\) | \(a^{3n-2}-a^{2n-1}\) |

Direct composition checked all three identities for every a in
\(\mathbb F_{101}\) and every odd n from 3 through 31, totaling
4,545 evaluations.

For a nonempty subset S take the projected products
\[
     B_j=\prod_{n\in S}(c_j\cdot v_n)
\]
of the original marker. Here \(v_n\) stacks the coordinates over one
or more symbolic cubic probes and the independent projection rows
\(c_j\) are variables. For every prime p each factor is a nonzero
formal polynomial modulo p by the specializations. Hence each product
is nonzero there, even with probes shared across all labels.

In fact \(P(B_1,\ldots,B_r)\) is primitive for **every primitive
integral P**. Modulo any p each \(B_j\) is homogeneous of degree
\(|S|\) in its own projection row and uses no other row. Distinct
monomials of P therefore have distinct multidegrees in the rows.
At least one term survives and cancellation cannot remove it.

When S contains a prime p, every \(B_j\) is zero as a **function**
modulo p at every input. The same holds for any P with zero constant
term. A short replacement retaining at least one nonzero formal
coefficient modulo p must have degree at least p. More generally,
if one of L such polynomials vanishes for each input, their product
is a nonzero formal polynomial vanishing on the whole field grid.
Its degree is at least p by univariate interpolation in each variable.
Consequently \(Ld\ge p\), giving the third row. Equivalently, below
that threshold some branch must acquire coefficientwise divisibility
by p. The argument permits a different encoding that achieves this
or computes a Boolean result by another route.

## Small auxiliary residues can lose the unit decision

Take the eight composites in each of the six-by-six reduced panels
with origins \((22,13)\) and \((74,45)\), screened through 256.
Write M for their product and \(Q=\operatorname{lcm}(1,\ldots,256,2^{64})\).
Compare \(H=X^3+c\) for \(c=1\) and \(c=1+Q\). Both coefficients
are in the canonical range modulo M and the inputs coincide in
every indicated auxiliary ring. All intermediate powers computed
within those rings coincide as well. For odd labels the sole projected
coordinate is \(c-c^n\).

| Origin | M bits | Q bits | Product at 1 | Product at \(1+Q\) |
|---|---:|---:|---|---|
| (22, 13) | 570 | 419 | zero | unit modulo M |
| (74, 45) | 1,361 | 419 | zero | unit modulo M |

The shared cubic walk agreed with direct scalar powers at all 32
label/probe pairs. These collisions rule out exact recovery of this
specific early exit from those auxiliary data alone, even with
nonlinear decoding. The underlying groups are empty in both trials.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectproject.py
~~~

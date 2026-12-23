# A 97-bit deterministic test for two search families

Four small residues suffice for primality on both the
[screened quartics](grid_inspector_cube_periods.md) and the
[modeled Mersenne schedule](grid_inspector.md). The earlier
[single circle remainder](grid_inspector_cube_precision.md)
used 17,110 bits on the quartic grid. Generating even the first
of the four counts remains expensive. The measured change concerns
the amount of data returned per candidate.

[Replay](grid_inspector_cube_four.py) · [One pair histogram](grid_inspector_cube_three.md)

## Four values and a slope

For a candidate \(n>1\), define the integer polynomial
\[
 T(X)=\prod_{q^e\parallel n}(1+eX),\qquad
 T(k)=\tau(n^k),\qquad T'(0)=\Omega(n)=\sum e .
\]
Put \(L=24\cdot30^4=19{,}440{,}000\).
The screened quartics are below \(2^{332436920}\) with every prime
factor above \(2^{21}\). For \(M=2^p-1\) at prime exponents in
the direct schedule through 464,061,209 or the
[constant-cost selection](grid_inspector_mersenne_budget.md)
through 500,000,117, each prime divisor has
order p for the base two and hence exceeds \(2p>2^{29}\).
Both \(332436920/21\) and \(500000117/29\) are below L.
This gives \(1\le\Omega(n)<L\) in each family.

Obtain each \(T(k)\) modulo \(m_k=12L/\gcd(w_k,12L)\).
The four binary fields use 97 bits. A single mixed-radix packing uses 95.

| k | Weight \(w_k\) | Modulus \(m_k\) | Bits | First check modulo |
|---:|---:|---:|---:|---:|
| 1 | 48 | 4,860,000 | 23 | 60 |
| 2 | −36 | 6,480,000 | 23 | 45 |
| 3 | 16 | 14,580,000 | 24 | 5 |
| 4 | −3 | 77,760,000 | 27 | 25 |

Require \(T(k)=k+1\) modulo the last column, which divides
the modulus in each row. Then accept exactly when
\[
         \frac{48T(1)-36T(2)+16T(3)-3T(4)-25}{12}
                        \equiv1\bmod L .
\]
Each supplied residue fixes its weighted term modulo \(12L\),
so exact integer division before reduction is well defined.

## Why this works

For each \(r=2,3,5\), the first checks through \(k=r-2\)
exclude every exponent residue modulo r except zero and one.
Indeed for any other residue choose \(k=-1/e\bmod r\) in that
range. Then \(T(k)=0\bmod r\), contradicting the check.
At \(k=r-1\) the check requires \(T(k)=r\bmod r^2\), so exactly
one exponent is one modulo r. Thus for every \(j\ge1\) each product
of j distinct exponents is divisible by \(30^{j-1}\), even if the
exceptional exponent differs among the three primes.

The displayed expression differentiates the interpolation polynomial
on \(0,1,2,3,4\) at zero, using \(T(0)=1\). For \(X^j,\ j\ge5\),
the interpolant is the remainder after division by
\(D(X)=X(X-1)(X-2)(X-3)(X-4)\). The quotient has integer
coefficients and \(D'(0)=24\), so the derivative of the remainder
at zero is a multiple of 24. Each such term of T contributes a
multiple of \(24\cdot30^4=L\). Consequently the expression recovers
\(\Omega(n)\bmod L\). A prime passes all checks and has slope one.
The size bound makes slope one modulo L sufficient as well.

A symbolic profile with one exponent one and 324,000 exponents
equal to 30 gives residues \((2,3,4,38880005)\), with slope
9,720,001. Thus the first three residues at these precisions
do not suffice on the space of exponent profiles. A single exponent
\(L+1\) gives all four prime residues beyond the proved bound.
Neither example requires realizing the profile on the search grid.

## Producing the counts

Both families allow a geometric check. The quartic \(n=1+(8t)^4\)
has all prime divisors \(1\bmod4\). Each prime divisor of an odd
Mersenne number with odd exponent splits in \(\mathbf Z[\sqrt2]\),
since \(2^{(p+1)/2}\) squares to two. Both quadratic rings are
norm-Euclidean by rounding the two coordinates. For each prime
exponent e, allocating \(0,\ldots,e\) copies to one of the conjugate
prime ideals gives exactly \(T(1)\) ideals in total.

For the Gaussian case enumerate \(x^2+y^2=n\) with
\(x=1\bmod4\) and y even, retaining both signs of y.
Each ideal has exactly one such generator. For the real case
enumerate \(x^2-2y^2=n,\ x>0,\ 2y^2<n\). The unit \(1+\sqrt2\)
has norm minus one, and the totally positive units are generated
by \(3+2\sqrt2\). Choose a totally positive generator z with
\[
             (1+\sqrt2)^{-1}<z/\sqrt n<1+\sqrt2 .
\]
The endpoints would require \(2y^2=n\), impossible at odd n.
This gives exactly the stated interval and one generator per ideal.
Products of two reduced generators require at most one adjustment
by the totally positive generator of the unit group or its inverse.

Multiply base representatives repeatedly and deduplicate. Every
allocation in \([0,ke]\) splits into k allocations in \([0,e]\),
independently at each prime, so this enumerates all ideals of norm
\(n^k\). The [pair histogram](grid_inspector_cube_three.md) recovers
the same counts with fewer products. Both implementations first
form the norm-n set, whose exact size already decides primality.

## Verification and cost

Checks passed on 19,447 small exponent profiles and 66 long profiles
constructed to pass the initial checks. For 18 small labels all 72
sets at the four powers matched direct enumeration of the points,
and all counts matched an independent integer divisor loop.

The table reports one M4 replay in milliseconds per group, median
of three low-priority single-thread CPU rounds. FLINT used 100
repetitions per round. Every decision agreed.

| Reduced sample | Labels | Primes | Four counts | Base alone | FLINT primality |
|---|---:|---:|---:|---:|---:|
| \(1+(8t)^4\) | 32 | 8 | 36.194 | 35.828 | 0.00550 |
| \(1+16t^2\) | 512 | 109 | 110.189 | 20.424 | 0.05974 |
| Mersenne, prime p from 3 through 37 | 11 | 7 | 35.297 | 39.507 | 0.00177 |

The last row shows timing variation at nearly equal costs. The code
explicitly performs the base enumeration inside the four-count method.
The reduction from 17,110 to 97 bits gives no measured saving over
a conventional primality test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_cube_four.py
~~~

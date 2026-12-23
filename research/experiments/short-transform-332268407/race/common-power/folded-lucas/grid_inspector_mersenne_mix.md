# Combining the sphere walk with periods 3, 9 and 27

Period 27 distinguishes the [earlier matching block](grid_inspector_mersenne_sphere.md)
at exponents 521 and 1,033. The 27-bit rows are
0x16d16c2 and 0x2253483. Even the full row of **3,538,944 bits**
at period \(27\cdot2^{17}\) gives identical values for two other
prime/composite pairs. Their exact Mersenne parity bits are opposite.

| Known Mersenne prime exponent | Composite label's prime exponent | Divisor of composite label | Common row modulo 27 |
|---:|---:|---:|---|
| 37,156,667 | 367,458,107 | 9,553,910,783 | 0x26c16c3 |
| 77,232,917 | 407,534,357 | 64,390,428,407 | 0x3291449 |

These equalities hold simultaneously at every period dividing
\(27\cdot2^{17}\). Thus even arbitrary processing of these rows
alone cannot recover the exact screen over all prime exponents.
The two positive controls are below the prize size.

[Replay](grid_inspector_mersenne_mix.py) ·
[Published primes](https://www.mersenne.org/primes/) ·
[Dyadic lift](grid_inspector_mersenne_lift.md)

## What the odd periods retain

Write \(p=2k+1,\ k\ge2,\ n=k-2\) and take the
[Laurent polynomial](grid_inspector_mersenne_sphere.md#folding-the-binary-count-onto-a-sphere)
\(D_k(w)=\sum w^u\) over the binary field.
For each normalized triple at height k, the two outputs have
\(4u+1=\xi=\delta x-y\) with \(\delta=\pm1\).
A row of period L means the coefficients modulo \(w^L-1\).
Bit zero in a hexadecimal row represents \(u=0\bmod L\).

Let m be a power of two. At \(k>m\), with \(m\ge4\), the
entire row is zero for both m and \(3m\). By contrast the
rows at \(9m\) and \(27m\) are nonzero at every height.
The span of their cyclic shifts has dimension \(6m\) and \(24m\)
respectively for \(k>m,\ m\ge4\).

For example, the period-27 rows at exponents 332,192,831 and
334,424,399 are 0x301b483 and 0x269329a. These rows are available
from a single 252-step cycle.

## One marked move at period three

The walk starts at \((x,y,z)=(2,-3,1)\). Its moves are
\((2y,3z+\epsilon x,\epsilon x-z)\) for \(\epsilon=\pm1\).
Modulo three, two successive moves multiply the first coordinate
by the negative of the first sign. Exactly one of the first two
coordinates is zero modulo three. With signs numbered from one,
\[
 \xi\bmod3=
 \begin{cases}
 (-1)^{r+1}\delta\prod_{i\ {\rm odd}}\epsilon_i & n=2r,\\
 (-1)^r\prod_{i\ {\rm odd}}\epsilon_i & n=2r+1 .
 \end{cases}
\]
In particular only \(u=0,1\bmod3\) occur. Over the binary field
the indicator of either class is a constant plus the sum of
individual minus-sign indicators appearing in this product.
Thus its polynomial is a possible copy of \(D_k\), plus one
walk for each indicated position with just that sign fixed.

In the [filtered transfer](grid_inspector_mersenne_sphere.md#the-linear-update),
a free step raises the leading order by one on these walks.
In detail, let the current leading order be d and divide by
\(J^d\). On the resulting degree-zero part, a free step acts by
\[
               f\longmapsto\frac{b+c}{\ell}f(0,a,b+c),
                     \qquad\ell=a+b+c .
\]
Fixing one sign instead preserves order and gives just
\(f(0,a,b+c)\), since its weight starts at one.
Starting at one, both rules stay in
\(\{1,(b+c)/\ell\}\), as the substituted value of either is one.
A free readout gains one order and a fixed sign readout gains
zero, in both cases evaluating at \((0,1,0)\) to one.
Every single marked walk therefore starts at degree \(k-2\)
with coefficient one, while the unrestricted walk starts at \(k-1\).
The number of marks is \(\lfloor k/2\rfloor\).

Write \(\Phi_q\) for the qth cyclotomic polynomial. At a primitive
cube root \(\omega\), replacing w by \(\omega(1+t)\) weights
the two class polynomials by 1 and \(\omega\), linearly independent
over the binary field. If the marks cancel, at least one class
has a one at \(k-1\), since their sum does. Consequently
\[
 v_{w+1}(D_k)=k-1,\qquad
 v_{\Phi_3}(D_k)=k-1-(\lfloor k/2\rfloor\bmod2).
\]
For \(k=m+1,\ m\ge4\) the correction vanishes, proving the stated
cutoff for \(3m\). For \(k\ge m+2\) both valuations are at least m.

## Finite odd transfers

For q equal to 9 or 27 store
\(2^{-n}(x,y,z)\bmod q\) after n moves. Starting with the initial
point, close its orbit under
\[
              (x,y,z)\mapsto(y,(3z+\epsilon x)/2,(\epsilon x-z)/2)
                              \pmod q.
\]
Let T send each basis vector to the sum of its two images.
The replay constructs the entire matrix, verifies equality of
every column of \(T^{4+P}\) and \(T^4\), and restores the factor
\(2^n\) at the readout.

| q | Reachable points | P | Order of 2 | Period bound for readout |
|---:|---:|---:|---:|---:|
| 9 | 108 | 4 | 6 | 12 |
| 27 | 972 | 28 | 18 | 252 |

The orders shown make \(\Phi_q\) irreducible over the binary
field. A q-bit row vanishes at a primitive qth root precisely
when it consists of three identical blocks, by
\(\Phi_q=1+w^{q/3}+w^{2q/3}\). The replay checks the four
initial rows and one entire subsequent cycle for each q. None
has this repetition. This proves \(v_{\Phi_9}=v_{\Phi_{27}}=0\)
at every height.

For \(q=3,9,27\), multiplication by D on the cyclic ring of
length \(qm\) has rank
\[
   (q-3)m+\max(0,m-k+1)
     +2\max(0,m-k+1+(\lfloor k/2\rfloor\bmod2)).
\]
Indeed its image is the span of the shifts, of codimension
\(\deg\gcd(D,w^{qm}-1)\), and \(w^{qm}-1=(w^q-1)^m\).
Laurent powers can be cleared by a unit shift.
The replay independently formed the unscaled integer walks
through height 15 and checked 252 ranks by polynomial division.

## How the period lifts to every dyadic precision

Track one copy of the unnormalized three-variable polynomial
\(H_n\) for each normalized point modulo q, retaining total
degrees below m at \(A=B=C=1\). This suffices for all joint
residues. At each point the odd label \(u\bmod q\) of either
output is determined by the point, the output sign and \(2^n\).
The corresponding substitution at \(w=1+t\) through degree
\(m-1\) retains all \(u\bmod m\) parities, since
\((1+t)^m-1=t^m\). Together these give \(u\bmod qm\).

Call the resulting linear step W. It preserves the filtration
by minimum degree. On each associated homogeneous space its
action is \(T\otimes L\), where \(Lf=f(0,a,b+c)\). Both branches
have this same linear substitution and both weights start at
one. Since \(L^2=L^3\), the operator \(W^4(W^P+I)\) increases
minimum degree by at least one. Applying it m times and using
Frobenius gives
\[
                        W^{4m}(W^{Pm}+I)=0
\]
in the truncated space. Restoring the powers of two in the
readout makes \({\rm lcm}(Pm,{\rm ord}_q(2))\) a period from
\(n=4m\) onward. These bounds are \(12m\) and \(252m\), with
possible shorter periods. Independent exponent walks modulo
18 and 36 verified 24 and 48 repeated rows respectively.

For each pair in the table, both heights are past the cutoff
and differ by exactly \(5\cdot252\cdot2^{17}\). This proves the
full-row collision without forming a table of that width.
The replay checks the known exponents in the saved catalog,
verifies primality of the other exponents and their listed
divisors, and checks divisibility to exactly the first power.
Each listed divisor is two modulo three. Since \(2^p-1\)
is one modulo three, the complementary divisor is two modulo
three and cannot be a square. There are at least two prime
divisors of odd multiplicity, so the composite has even
\(\tau(2^p-1)/2\). The known prime has odd parity.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_mix.py
~~~

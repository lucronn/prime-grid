# A rank bound for a single ternary prefix

Even a single [prime-count prefix](grid_sphere_hurwitzprefix.md)
containing two or more grid positions has binary rank greater than
\(2^{29529810}\) when represented by the word matrix below. The result
allows keeping just one member of each cyclic orbit. It also holds for
an arbitrary subset of at least two positions, including an ordinary
folded bin at the first requested depth.

Reflection changes the calculation substantially. Among the hits
of the original matrix it leaves at most \(2^{12917757}\), reducing
the support by a factor above \(2^{153178571}\) whenever the remaining
support is nonempty. These are counts of *matching words*. Direct
construction still visits \(3^{104795184}\) reflection-fixed words
before the test. The rank argument rules out short separated
expressions that preserve the raw matrix. It leaves open direct
evaluation of the scalar parity after cancellation.

[Replay](grid_sphere_hurwitzcut.py) · [Quaternion construction](grid_sphere_hurwitz.md)

## A matrix for the exact requested bit

Use \(k=104795184,\ D=2k+1\). Select any subset of the
[49,706,071 grid positions](grid_sphere_hurwitzproof.md) and write
\(s=|1+2\cdot3^{k-15}j|\) for a selected absolute trace.
Let the rows G and columns H run over words of lengths k and
\(k+1\) in the three norm-three letters. Enter one if
\[
               2GH\Omega=(\pm s,x,y,z)
\]
for a selected s and \(\gcd(x,y,z)=1\). Call this matrix M.
Its XOR is the prime-count parity. Dropping the gcd gives the
ordinary mark parity, with the same lower rank bound.

For a fixed s put \(N=4\cdot3^D-s^2=11\bmod24\). The number of
ones for s is exactly the number of ordered positive primitive
three-square representations of N. To see this, take
\(P=(s+xI+yJ+zK)/2\) from a signed representation. All three
coordinates are odd by reduction modulo eight. Then \(P\Omega^{-1}\)
has integer coefficients exactly when
\(s+x+y+z=0\bmod4\). Exactly one of P and its conjugate passes.
Conjugation by \(1,I,J,K\) preserves this congruence and acts
transitively and freely on the four projective lines modulo three.
Each nonidentity action has no fixed line since the corresponding
matrix squares to minus the identity and \(-1\) is nonsquare.

The matrix P modulo three has rank one and unit trace. Exactly one
of those four sign choices puts its image at \(L=(1,0)\), and it
cannot kill L. The unit \(\Omega\) preserves L, so the
[inverse word rule](grid_sphere_hurwitz.md#why-the-inverse-exists)
recovers a unique length-D word up to the overall product sign.
Conversely a word determines the sign by requiring real part \(s/2\).
The initial conjugation and four line choices use all eight sign
patterns, proving the count. Gauss's three-square formula, restricted
to primitive solutions, gives
\[
       \#\{\text{hits at }s\}=r_3^{\rm prim}(N)/8=3h(-N).
\]
Here h is the class number of the order of discriminant \(-N\).
Equivalently use the full formula \(r_3(N)=24\sum_{a^2\mid N}
h(-N/a^2)\) and remove common divisors. All discriminants in this
sum avoid the extra-unit exceptions since \(N/a^2=11\bmod24\).

Two symmetries preserve both the absolute trace and the gcd condition.

* Moving the first letter to the end and adding one to its index
  modulo three conjugates the product with its twist by that letter.
  After D moves every index has increased by one, so orbit sizes
  divide \(3D\) and are odd. One representative per orbit preserves
  parity.
* Reversing the word and swapping the last two letters of the alphabet
  acts by the [quaternion reflection](grid_sphere_hurwitz.md#from-the-prime-mark-to-a-palindrome)
  followed by conjugation by \(\Omega^{-1}\) on the twisted product.
  Its fixed words give the primitive binary form in the
  [prefix calculation](grid_sphere_hurwitzprefix.md#an-exact-bit-for-this-family).
  This proves the matrix XOR claim.

In both cases the map on imaginary coordinates and its inverse have
denominators supported at two and three. Neither prime divides N.

## At least one of two traces supplies many words

Distinct selected s have distinct squarefree parts of N. If
\(N=d v^2\) with d squarefree, the algebraic integer
\((s+v\sqrt{-d})/2\) has norm \(3^D\). Three splits since
\(d=11\bmod24\). The trace is a unit at three, so the principal
ideal is the Dth power of just one of the two primes above three.
Generators for the same d are therefore equal up to conjugation
and sign. Taking the absolute trace determines s uniquely.

Take any two selected positions and put \(\chi_i=(-N_i/\cdot)\),
using the Kronecker symbol. Both characters and their product are
nonprincipal, including when the characters are imprimitive, by
the distinct fundamental discriminants. Each has a period m with
\(\log m+4<2^{30}\), since \(16\cdot3^D<2^{332192880}\).
For real \(\sigma\ge1\),
\[
 |L(\sigma,\chi)|<2^{30},\qquad |L'(\sigma,\chi)|<2^{60}.
\]
Indeed the first period costs at most \(1+\log m\) or
\((1+\log m)\log m\). Partial sums after the period are bounded
by m. Summation by parts with the decreasing weights beyond m
bounds the two tails by 1 and \(\log m\), respectively.

At \(\sigma=1+2^{-160}\) all Euler factors of
\[
 \zeta(\sigma)L(\sigma,\chi_1)L(\sigma,\chi_2)
 L(\sigma,\chi_1\chi_2)
\]
are at least one. This follows prime by prime by inserting the two
values in \(\{0,1,-1\}\). Since \(\zeta(\sigma)<2^{161}\), one
of the first two character values \(L(\sigma,\chi_i)\) exceeds
\(2^{-191/2}\). The derivative bound loses at most \(2^{-100}\)
on moving to one. Consequently \(L(1,\chi_i)>2^{-96}\).

The quadratic order class-number formula gives
\(h(-N_i)=\sqrt{N_i}L(1,\chi_i)/\pi\), including the conductor
Euler factors of the imprimitive character. Since
\(N_i>10^{100000013}>2^{332192852}\), the selected set has
**more than \(2^{166096328}\) hits** before any cancellation.

## The maximum in one row or column

Freeze either word, of length l. The other word is an integer vector
X of length \(R=3^{(D-l)/2}\). A given signed trace is one equation
\(X\cdot B=\pm s\), where B is twice the quaternion conjugate of the
frozen word times the twist in the appropriate order, by cyclicity.
Its length is \(V=2\cdot3^{l/2}\). B has odd coordinates and is
nonzero modulo three by the common image line property. Its squared
length has no other prime divisors, so B is primitive.

The lattice perpendicular to B in \(\mathbf Z^4\) has covolume V.
This follows by adjoining a vector pairing to one with B, of height
\(1/V\). By Minkowski's second theorem its successive minima have
product at most \(6V/\pi<2V\). Choose independent u,v at the first
two minima. Their area \(A\le(2V)^{2/3}\) and \(|u|\le(2V)^{1/3}\).
Parallel planes spanned by u,v through lattice points of one affine
slice have separation at least \(V/A\), by the volume of u,v and
a lattice displacement. At most
\[
             1+2RA/V <2^{55365483}
\]
planes meet the sphere, using \(R<2^{83048220},\,V>2^{83048219}\).

In one plane, write C for the Gram matrix of u,v. The coordinates
\(Y=(X\cdot u,X\cdot v)\) are injective there. The squared length
of the projection of X to their span is constant on the intersection
of that plane with the sphere. Therefore
\[
 Y^t\operatorname{adj}(C)Y=M_0\le A^2R^2.
\]
Zero gives at most one point. Otherwise write the form after a
coordinate exchange as \(a r^2+2b r t+c t^2\), with \(a=|u|^2\).
Each solution determines a distinct algebraic integer
\(ar+bt+t\sqrt{-(ac-b^2)}\) of norm
\[
                  aM_0\le(2V)^2 R^2=16\cdot3^D.
\]
In the maximal imaginary quadratic order at most \(\tau(aM_0)\)
ideals have that norm, by prime ideal decomposition, and each
principal ideal has at most six generators. Thus a plane contributes
at most \(6\cdot2^{12917731}\) points by the bound below. Fewer
than \(2^{27}\) signed traces are allowed. Every row and column
therefore contains fewer than \(2^{68283244}\) ones.

## A finite divisor bound

For \(m<2^{332192880}\), bound \(\tau(m)m^{-1/27}\) locally.
At primes below \(2^{16}\) each factor is at most 16 by maximizing
\((e+1)2^{-e/27}\) over real \(e\ge0\). Above that cutoff the
maximum occurs at zero or one since \((3/2)^{27}<2^{16}\).
Primes at least \(2^{27}\) cost nothing. A prime in
\([2^i,2^{i+1})\) costs at most \((27-i)/27\) bits. Summing,
\[
 \log_2\tau(m) <
 4\pi(2^{16})+
 \frac{332192880+\sum_{i=17}^{27}\pi(2^i)}{27}
 \le12917731 .
\]
The replay counts primes by sieving the distinct integer quotients
of each endpoint. For powers 16 through 27 the counts are
6,542, 12,251, 23,000, 43,390, 82,025, 155,611, 295,947, 564,163,
1,077,871, 2,063,689, 3,957,809 and 7,603,553.

## Rank and the effect of reflection

A row basis must meet every nonzero column. Dividing the hit count
by the maximum column weight gives a lower bound on the number of
such columns. Dividing again by the maximum row weight gives
\[
       \operatorname{rank}_{\mathbf F_2} M >2^{29529840}.
\]
Cyclic reduction decreases the hit count by at most \(3D<2^{30}\)
and cannot increase either maximum, giving \(2^{29529810}\) as a
strict lower bound. A sum of separated products \(f_i(G)g_i(H)\)
representing every entry needs at least that many terms.

In contrast, reflection fixes only words whose right half after
the middle letter is determined by the left half, and vice versa.
The middle letter is forced. The resulting matrix is a partial
permutation, with rank equal to the number of surviving hits.
The binary form ideal count gives at most \(\tau(N)\) per selected
trace, even without primitivity. Fewer than \(2^{26}\) positions
give the stated cap. Locating this sparse support directly would
bypass the large rank of the original cut.

## Checks

Independent positive three-square counts, reduced quadratic forms
and the word construction agreed at all 219 absolute traces through
\(D=9\), including the primitive class counts. The primitive matrices
below use \(s=\pm1\bmod3^{k-2}\) up to sign. The replay tested all
entries, kept the first cyclic representative in lexical order,
and separately applied reflection to the original matrix. All three
sums agreed modulo two. Direct primitive binary forms and FLINT
gave the same prime bits on all 31 positions per row.

| k | Hits | Rank | Cyclic hits | Cyclic rank | Reflected hits and rank |
|---:|---:|---:|---:|---:|---:|
| 3 | 2,184 | 4 | 104 | 4 | 26 |
| 4 | 6,534 | 46 | 242 | 10 | 26 |
| 5 | 19,899 | 216 | 603 | 23 | 19 |
| 6 | 60,801 | 729 | 1,559 | 57 | 35 |
| 7 | 177,885 | 2,187 | 3,953 | 162 | 31 |

The replay took 0.777031 CPU seconds on a low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_hurwitzcut.py
~~~

# Which bit patterns can occur halfway through the quartic test?

## Protocol · December 20, 2026

For a prime \(p=1+LM,\ X=2^a,\ L=X^2,\ M=L+tX+v\)
in the [native panel](prime_norm_window_wheel_quarticrows.md),
let \(b\) range over all quadratic nonresidues. The
full Euler condition is \(b^{LM/2}=-1\). Can a
guaranteed bit-pattern exclusion follow already from
the halfway values \(z=b^M\) and \(x=-b^{L/2}\)?
Treat the exact base as a separate input. Seek support
even for simultaneously observing short bit windows
of \(b,z,x\). A proof must allow nonprimitive odd
components. This is a test of necessary conditions
common to all nonresidues, with no assumption that
the particular bases three and six are random.

Derive an explicit additive energy bound by imposing
simultaneous multiplicities for the largest translated
subgroup intersections. Check every rounding inequality
and the sparse noncancellation argument. Use the
multiplicative decomposition of \(b\) to control joint
additive frequencies, then bound arbitrary disjoint
runs of specified bits of canonical residues.
Record the largest guaranteed contiguous and
scattered sizes at the lowest physical exponent.
Scope the resulting obstruction to what can be
deduced using only the stated subgroup constraints.

For small \(a=4,\ldots,10\) and all signed native
multipliers with \(|v|<X\), use trial-proven prime
values. Test decomposition, collisions, both marginal
orders, additive energy, ordered overlap and complete
joint character sums by two methods at the smaller
sizes. Compare observed supports to full bit cubes,
recording missing small patterns as well as complete
cases. Include an invalid base-choice control and an
independent check by explicit auxiliary polynomial
construction at a small physical-ratio subgroup.
Use seeded or exhaustive checks with no fitted
labels. Retain the original calendar and proof
requirements. Use a single low-priority M4 thread,
no cloud, GPU or target-size powers.

### Finite controls before measuring

Use exact trial labels on the stated range. At
every prime verify the order decomposition on
the two fixed nonresidues and the invalid square
base four. At \(a=4\) enumerate all nonresidues
twice, once via powers and once via the direct
product. Compare low 2, 3, 4 and 5 bits per
coordinate for all three coordinates. Check
the frequencies \((1,0,0),(0,1,0),(0,0,1),
(1,2,3),(3,-2,5)\). At larger sizes use
analytical bounds and explicit base samples.
Build auxiliary polynomials for group sizes 32
and 64 with one and three cosets, using the
first prime above the squared group size that
is one modulo that size. Confirm multiplicities
by polynomial division independent of the
constraint system.

## Result

At any prime on the 159-row physical panel, every
pattern on **364,246 arbitrarily selected bits**
of the three canonical residues \(b,z,x\) occurs
for some quadratic nonresidue \(b\). A single
contiguous window can instead fix **20,761,988
bits**. Use positions 0 through \(4a-1\) of
each integer. The result permits adaptive choice
of the next position, provided no other information
about the base determines that choice.

Thus the halfway subgroup conditions, even with
a short view of the input base, supply no forbidden
bit pattern at these resolutions. A rule specific
to the exact base three or six can use information
outside this result. The theorem says nothing about
the relative frequency of these patterns on
composites. The [12-release calendar](prime_norm_window_wheel_quarticreserve.md)
retains its original charges and conditional odds.

### Halfway values at a prime

Write \(h=L/2\). In the cyclic multiplicative group
of a prime \(p=1+LM\) the factors of orders \(L\)
and \(M\) form a direct product. A nonresidue is
uniquely \(b=sd\) with \(s\) primitive of order
\(L\) and \(d\) arbitrary of order dividing \(M\).
The first set is a coset of a subgroup of size \(h\).
The second is a group of size \(M\). Then
\[
 z=s^M,\qquad x=d^h .
\]
Both maps permute the respective sets, including
\(x=1\). This gives a bijection to all \(hM\)
ordered pairs, and \(b\) is the product of the
two inverse images. The fixed bases satisfy the
Euler condition at every prime, but the bijection
requires varying the base. In a chain for \(b^M\),
the power \(b^{L/2}\) can be retained while computing
\(b^L\) and the corrections from \(b^X\) and \(b^v\).
Any additional products and storage would need pricing.

### Explicit additive energy

Here is a self-contained Stepanov argument in the
range required for the two sets. For a multiplicative
subgroup \(H\) of order \(n\ge4096\) with
\(n^2/8<p<8n^2\), write
\(r(w)=\#\{u,v\in H:u-v=w\}\).
The nonzero shifts have a common count within
each multiplicative coset. Order the coset counts
\(r_1\ge r_2\ge\cdots\). Then \(\sum r_i=n-1\).
For \(1\le t\le\lfloor\sqrt n\rfloor\) show
\[
 \sum_{i\le t} r_i \le 5(nt)^{2/3}.
\]
For a representative shift \(w\), put \(y=v/w\).
The points satisfy \(y^n=(y+1)^n=w^{-n}\), and
different cosets have different right sides.

Use \(B=\lceil(nt)^{1/3}\rceil,\ A=\lfloor n/B\rfloor,\)
\(D=\lceil A/2\rceil\) and the polynomial
\[
 F(Y)=\sum_{i<A,j,k<B} c_{ijk}Y^{i+jn}(1+Y)^{kn}
\]
with all indices nonnegative. For each of the
\(t\) right sides and derivatives of orders \(l<D\),
multiply by \(Y^l(1+Y)^l\), then replace both
nth powers by the given right side termwise.
The remaining polynomial has degree at most
\(A-1+l\). Force its coefficients to vanish.
There are at most \(t(AD+D(D-1)/2)<AB^2\)
conditions since \(tA\le B^2,\ A\ge16,\ D\le17A/32\).

The resulting nonzero vector gives a nonzero
polynomial. At the smallest active \(k\), the
coefficient of \((1+Y)^{kn}\) is a nonzero sum
of at most \(AB\le n\) distinct monomials with
exponents below \(p\). Its multiplicity at minus
one is less than \(AB\) by the falling-factorial
Vandermonde determinant. Terms with larger \(k\)
cannot cancel it. Here \(B\le17(nt)^{1/3}/16\)
and \(2nB<p\). Each selected point has multiplicity
at least \(D\), so their count is at most
\(2nB/D\le5(nt)^{2/3}\), using
\(A\ge15n/(16B)\). The argument also bounds all
positive counts if there are fewer than \(t\)
nonempty cosets.

For \(T=\lfloor\sqrt n\rfloor\), use
\(r_i\le5n^{2/3}i^{-1/3}\) through \(T\), then
\(r_{T+1}\le n/(T+1)\) for the rest. Therefore
\[
 \sum_{i\le T}r_i^2\le75 n^{3/2},\qquad
 \sum_{i>T}r_i^2\le n^{3/2},\qquad
 E(H)=\sum_w r(w)^2\le77n^{5/2}.
\]
Scaling by a nonzero constant preserves energy.

### Joint additive frequencies and bit windows

For any nonzero additive frequency the sum over
a coset has at least \(n\) equal occurrences over
the frequency orbit. Its fourth power is at most
\(pE(H)/n\) by orthogonality, so its normalized
magnitude is below \(5n^{-1/8}\). Both \(h,M\)
are at least \(2^{2a-1}\) and in the required
size range throughout this panel. Frequencies
with zero coefficient on \(b\) separate into the
two marginal sums.

If the coefficient \(r\) of \(b\) is nonzero,
the sum has form
\[
 \sum_s A_s\sum_d B_d \exp(2\pi i rsd/p),
 \qquad |A_s|=|B_d|=1 .
\]
Hölder in \(s\), extending the fourth moment to
all field elements, bounds its fourth power by
\(h^3 p E(H_M)\). The weighted fourth moment
is bounded by dropping phases on each additive
quadruple. Dividing by \((hM)^4\) yields at most
\(77p/(hM^{3/2})<231M^{-1/2}\).
Every nontrivial joint normalized Fourier
coefficient is consequently below \(2^{3-a/4}\).

A run of specified bits ending just before bit \(j\)
is the restriction of an interval modulo \(2^j\).
Use the sum of absolute values of normalized Fourier
coefficients as the norm. An interval on a cycle
of size \(q\) has norm at most \(2+\log q\)
by the geometric sum and the harmonic series.
A pure frequency of this cycle, restricted to
\(0,\ldots,p-1\), has norm at most \(4+\log p\)
in the \(p\)-point basis. Indeed each coefficient
is bounded by the lesser of one and the reciprocal
of twice the circular distance in bins to its
frequency. Keep the two nearest bins and sum
the remaining harmonic tails. Each of the two
norms is below \(2^{28}\) at \(j\le4a\) over the
whole range. Products multiply the norm bounds
by convolution. For \(k\) runs the discrepancy
from independent uniform residues is therefore
less than \(2^{3-a/4+56k}\).

For \(m_i\) prescribed bits in one coordinate the
full \(4a\)-bit cube contains \(2^{4a-m_i}\) matches.
At most \(2^{3a+1}\) positions are removed if
\(p<2^{4a}\). If \(p\) is larger, the denominator
is less than \(2^{4a+1}\). Either case gives
density at least \(2^{-m_i-1}\) for \(m_i\le a-2\).
For total \(m\) across three coordinates the
uniform mass is at least \(2^{-m-3}\). Hence
\[
 m+56k\le\lfloor a/4\rfloor-6
\]
suffices for positive actual mass. At \(a=83048202\)
this gives 20,761,988 bits in one run, 20,761,876
in three runs or 364,246 arbitrary bit positions.
Each consistent adaptive transcript fixes just
such a pattern along its path. A possible extra
top bit at position \(4a\) is outside the claim.

### Evidence and controls

The [replay](prime_norm_window_wheel_quarticbits.py)
built auxiliary polynomials by finite-field linear
algebra. Independent division by the product of
the required linear factors with multiplicity
passed in every case.

| \(p\) | \(n\) | \(t\) | Depth | Points | Degree | Nullity |
|---:|---:|---:|---:|---:|---:|---:|
| 1153 | 32 | 1 | 4 | 4 | 128 | 90 |
| 1153 | 32 | 3 | 3 | 12 | 93 | 87 |
| 4289 | 64 | 1 | 8 | 4 | 384 | 109 |
| 4289 | 64 | 3 | 5 | 12 | 315 | 184 |

Trial division on 633 small candidates found 90
primes and 543 composites. All 1,266 base-three
and base-six tests agreed. Four violated the
nonresidue premise at every prime. The two primes
at \(a=4\) yielded 65,536 nonresidues in total.
Every tuple agreed between direct powers and
the product construction, as did ten character
sums to absolute tolerance \(10^{-7}\). Both
primes gave every low-bit triple at two and
three bits per coordinate. At four and five bits
the combined missing patterns numbered 42 and
27,968. These small cases check the identities
and show the effect of over-resolving a finite
pool. The physical guarantee follows from the
inequalities, independent of the toy counts.

The test grants free bit inspection and auxiliary
values. Even then no bit pattern can be discarded
by the stated prime subgroup condition. Actual
base information, a different condition or a more
expressive test would change the question. Next
check the agent's proposed conic argument for two
successive powers of the **same** halfway value.
These do not form a Cartesian product.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticbits.py
~~~

One M4 run used .62 CPU and .74 wall seconds,
peak RSS 77,709,312 bytes. No GPU, cloud,
target-sized powers or new search labels.

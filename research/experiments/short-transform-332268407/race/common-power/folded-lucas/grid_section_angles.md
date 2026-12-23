# Which grid diagonals can carry a prime signal?

A search over **21 directions** recovered the 1,670 primes on the
[viewer’s two diagonals](grid_joint_diagonals.md) and 1,574 primes
on their next extension. It was slower than direct modular powering.
At prize size these directions miss every eligible candidate, even
when we enlarge the search to include all integer directions of
length at most 17. This follows from a calculation with 16 square
roots that applies to every label at once.

On the [first scan](grid_joint_diagonals.md) the method gives an exact
contribution of one from 139 two-square points on 113 labels. Other
points can still contribute at those labels. All **254,672 input
parities** remain unresolved. The proof below also excludes short
rational rotations as a way to pair off individual points between
distinct eligible labels.

[Replay](grid_section_angles.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Recovering the visible primes

Write \(M=2^r,\ k=3u+1,\ N=1+M^2 k\). The visible tracks use \(r=7\),
\(0\le u<10922\). At \(N=17\bmod24\) the two-square bit
\(b(N)=\tau(N)/2\bmod 2\) counts positive pairs
\(x^2+y^2=N\) with \(x\) odd, \(y\) even, modulo two.
All these \(y\) are multiples of four. Every prime has one point.
Removing all multiples of prime squares from the odd counts gives
exactly the primes by the [two-square criterion](grid_run_theta.md).

Look for a nonzero integer direction \((a,b)\) of length at most \(H\)
such that
\[
                         M\mid ax+by.                                \tag{1}
\]
This condition is visible in the grid of residues of the coordinates.
For \(M=128\), the slope \(y/x\bmod128\) takes one of 32 multiples
of four. The largest minimum squared length for these 32 congruences
is 137. Length 12 covers them all.

Write \((a,b)=d(A,B)\) with \(\gcd(A,B)=1\),
\(g=\nu_2(d)\), \(q=M/2^g\), \(h=A^2+B^2\). Here \(q\ge4\).
Then \(A=0\bmod4\) and \(B\) is odd. Use \(B>0\) by flipping signs.
For each primitive direction we need only the largest \(g\) allowed
by the length constraint. Define
\[
             A x+B y=qt,\qquad w=B x-A y .
\]
Then
\[
 w^2+q^2 t^2=hN,\qquad w^2=h\bmod q^2.                               \tag{2}
\]
Generate \(w\) from its two classes modulo \(q^2/2\) by lifting a
square root. Integrality fixes \(t=-Bw/(Aq)\bmod h\), with no
constraint at \(h=1\). The label progression also requires
\[
 t^2=h4^g-(w^2-h)/q^2\bmod 3\cdot4^g.
\]
Since \(h\) is odd and the primitive pair cannot both be multiples of
three, the two moduli are coprime. Combine the classes, enforce the
size limit in (2), and recover
\(x=(Aqt+Bw)/h,\ y=(Bqt-Aw)/h\). Deduplicate triples \((u,x,y)\)
before taking parities.

| Sample | Directions | Values of \(w\) | Trials of \(t\) | Unique points | Primes | Geometry, ms | Base-three powers, ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Visible tracks | 21 | 3,190 | 45,492 | 11,373 | 1,670 | 10.748 | 6.439 |
| Next 10,922 values | 21 | 4,518 | 91,704 | 11,553 | 1,574 | 17.394 | 7.348 |

The times are median CPU milliseconds from eight alternating runs per
method. The extension enumerates up to the new endpoint and discards
the first interval. The viewer’s progression code and FLINT agreed on
every prime flag. A separate enumeration by \(x^2\bmod128^2\) returned
the identical set of 11,373 points on the original tracks. At length
11 the direction test reached only 10,657 of them.

## A shared certificate for the large grid

Take \(R=166096403,\ 1\le k<2^{29}\). For every \(64\le r\le R\)
and \(H=17\), (1) forces \(k\) to be a square.

Indeed \(g\le4\), so \(|w|<2^{r+20}\) and
\(w^2=h\bmod2^{2r-8}\). The nonsquare primitive norms through
289 with \(4\mid A\) and \(B\) odd are
\[
 17,41,65,73,89,97,113,137,145,185,193,233,241,257,265,281.
\]
They are all squarefree. For each such \(\delta\), take the square
root \(\alpha\) of \(\delta\) congruent to one modulo four, at the
precision below. Odd square roots modulo \(2^n\) agree up to sign
modulo \(2^{n-1}\), by factoring their difference of squares.
Thus \(w=\pm\alpha\bmod 2^{2r-9}\), up to the available precision.
The bits from \(r+20\) through \(2r-10\) of the root would have to
be all zero or all one wherever computed.

Starting at \(s=64\), use intervals
\([s,t]\) with \(t=\min(R,\lfloor(3s-48)/2\rfloor)\), then start
at \(t+1\). In each interval test the first at most 40 bits from
\(t+20\) through \(2s-10\). Both bit values occurred in all 640
checks. The square case \(h=c^2\) forces \(w=\pm c\) by size,
hence \((Ax+By)^2=c^2 M^2 k\), proving the claim.

### Allowing much longer directions

At \(r=R\) allow any direction shorter than \(2^{65536}\) whose
squared length has squarefree part at most 289. Write
\(h=\delta c^2\). As \(h\) is a primitive sum of two squares and
\(h=1\bmod8\), each prime in it is 1 modulo four, and
\(\delta=1\bmod8\). Enumerating these squarefree parts gives the
same list plus 1.

Put \(C=65536,\ D=R+15+C,\ T=D+C+64,\ L=2^T\).
Here \(2(R-g)\ge T+1\), \(|w|<2^D\), \(c<2^C\), and \(c\) is odd.
For each nonsquare class the replay finds an integer root
\(\alpha^2=\delta\bmod 2L\) and relatively prime \(p,q_0\) with
\[
 q_0\ge 2^C,\qquad 2^C |q_0\alpha-pL|+2^D q_0<L.
\]
If \(c\alpha-jL=\pm w\), this forces
\(|jq_0-pc|L<L\) and hence \(q_0\mid c\), a contradiction.
For \(\delta=1\) the earlier square argument still applies.

The [inverse-square-root iteration](proth_eta_valuation.md) uses
\(v\gets v+v(1-\delta v^2)/2\). The replay verifies each final
square and separately lifts 512 low bits. It selects a fraction using
the top \(2C+64\) bits and checks the displayed inequality with the
entire root. The 16 denominators have 65,567 or 65,568 bits.

### Consequence for mixed rotations

The [first product](grid_joint_form.md) represents the two-square
point together with extra coordinates divisible by \(M\). The
coefficients of three in the norm can be implemented by repeating
a coordinate three times. Suppose a rational orthogonal matrix of
common denominator at most 17 sends such a vector to another vector
whose extra coordinates are again multiples of \(M\). Clearing
denominators in any extra output row gives (1) on its first two
entries if either is nonzero. Their length is at most the denominator.

At a nonsquare multiplier this forces the lower-left block to vanish.
Orthogonality also kills the upper-right block, so the map preserves
\(x^2+y^2\) and the label. At a trial survivor the two-dimensional
block can only permute coordinates and signs. Its entries are dot or
cross products of integer vectors divided by \(N\), which has no
prime factor through 17. Compositions with the same intermediate
constraints obey the same limitation. The result concerns individual
linear moves that preserve the scaled coordinates.

## Computing the contribution at square multipliers

For \(k=s^2\), write \(z_0=1+iMs\). Every prime divisor of \(N\) is
1 modulo four, and \(z_0,\overline{z_0}\) are coprime in the Gaussian
integers. For each \(d\mid N\), take the Gaussian divisor \(\gamma\)
of \(z_0\) of norm \(d\), unique up to units. Then
\(z=z_0\overline{\gamma}/\gamma\) is integral of norm \(N\), with odd
real part and even imaginary part. Its rotation relative to \(z_0\)
has reduced denominator \(d\), since
\(\overline{\gamma}/\gamma=\overline{\gamma}^2/d\)
has no common rational prime in numerator and denominator.

Distributing each split prime between its two conjugates gives every
point this way. Taking absolute values identifies complementary
divisors \(d,N/d\). For a direction with \(h=c^2\) and \(w=\pm c\),
\[
 (B+iA)(x+iy)=\pm c\ \pm i cMs.
\]
Thus its primitive length \(c\) is exactly one of the two reduced
denominators. Conversely a rotation of denominator \(d\) gives a
direction of length \(d\) satisfying (1), after the appropriate sign
choices. Since \(N>217733^2\), the number of distinct positive points
with a direction of length at most 217,733 and squarefree part of the
squared length at most 289 is precisely the number of divisors up to
217,733. The nonsquare classes were excluded above.

Count this subset after zeroing entire labels with the verified
[divisor masks](grid_joint_diagonals.md). On the first read, 113 of
254,672 labels have square \(k\). The other 254,559 give no point in
the subset. Of the 113, 101 give one point, eleven give three each,
and one gives five. The resulting **139 points contribute one** to
the first XOR. The replay enumerated the allowed denominators directly
for all twelve exceptional inputs. Other coordinates remain unknown,
including at the 113 labels.

Over the 10,523,161 possible parity labels through the 34-bit screen,
1,026 have square multipliers. They supply 1,273 points and 1,025 odd
contributions. Label 43,396,033 has two qualifying denominators.
No square multiplier is in the eligible selection mask.

## Applying all 297 scheduled weights

For each of these 1,025 odd labels add \(z^u\) to \(A(z)\) over
the binary field. The contribution at index \(n\) in the
[doubled schedule](grid_scalar_double.md) is
\[
 [z^n]A(z)H_{1375}(z) S(z)^{-n-2/3-1375}.
\]
The last exponent is a multiple of \(2^{15}\) in the 2-adic integers.
All indices have the same residue modulo \(2^{15}\), so only 4,096
terms of the product \(A H_{1375}\) need to be retained after extracting
this residue. The replay used ordinary binary polynomials for the
remaining shifts. An independent calculation expanded the mixer as
integer bit shifts and looked up each label in the full packed array.

Each word below packs the contribution for a stage in its low bit
and the 26 possible follow-ups in bits 1 through 26. The 150 ones
are partial parities. They cannot trigger the decoder without the
remaining contributions.

~~~text
24329617 11514889 30587739 105313568 76643202 45595765
93697237 35998475 83542225 37166308 16474809
~~~

## Cost of a complete direction list

A universal cover of all local slopes exists at \(H=\sqrt{2M}\).
For a slope \(\lambda\) compare \(a+b\lambda\bmod M\) for
\(0\le a,b\le\lfloor\sqrt M\rfloor\). Two of these residues must
coincide. Subtracting gives a nonzero direction within the bound.

For \(r=R\) every multiple of four modulo \(M\) is locally possible,
since \(1+\lambda^2\) has an inverse square root modulo \(M^2\).
A direction with \(g=\nu_2(\gcd(a,b))\) covers at most \(2^g\) slopes,
as its normalized \(B\) is odd. Drop odd common factors and choose
\(B>0\). With \(X=H/2^g\ge1\), at most
\((2\lfloor X/4\rfloor+1)\lfloor X\rfloor\le 3X^2/2\)
primitive choices exist, since \(4\mid A\). Thus all \(g\ge6\)
together cover at most \(3M\sum_{g\ge6}2^{-g}=3M/32\)
slopes. Covering the remaining \(5M/32\) requires at least
\(5M/1024>2^{166096395}\) directions. This counts explicit lists
covering all local slopes. A method using the restricted global
labels or summing many directions implicitly could have a different cost.

The other tested approaches included [two recursive section substitutions](grid_section_tower.md),
[moving the query to a smooth index](grid_section_index.md) and
[a common parity stream](grid_section_unit.md). Each has a size
obstruction for the tested representation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_section_angles.py --full
~~~

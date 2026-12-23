# Reading one coarse cell across the signed strip

The [signed strip](grid_translate_family.md) has an exact prime test by
counting primitive points. Grouping them by their low bits originally
used \(2^{166096419}\) [phases](grid_record_phasepair.md). I can read
one of **\(2^{124572327}\) coarser cells** with a single three-dimensional
lattice reduction and at most two proposed points. This reads across
the full strip at once. A cell needs at most two lookups in the saved
candidate mask. The reduction of the number of possible cells by
\(2^{41524092}\) still leaves an impractical exhaustive search.
Finding the occupied cells cheaply remains open.

On the real strip, rational cells immediately above the viewer cutoff
excluded **42** further 100-million-digit numbers, including a pair
with the same divisor 536,862,679. The updated set contains 13,075,745
possible primes. These exclusions can also be obtained by trial division.
[Decoder](grid_sphere_bucket.py) · [Full-size special cases](grid_sphere_rational.py) · [Verified records](grid_sphere_rational.tsv)

## What a cell contains

Let \(B=2^b,\ T=2^r,\ K=BT,\ J=\lfloor B\sqrt2\rfloor\).
For odd \(|j|\le J\), take \(z=1+Tj\) coprime to three and
\(n_j=2K^2-z^2\). Retain positions screened through at least \(2J\).
Here \(r=166096393,\ b=27,\ J=189812531\), and the
[original mask](grid_record_normscan.md) screens through 536,838,145.

Use the primitive points
\[
 V=(x,y,z),\quad x^2-2y^2-z^2=-2K^2,\quad
 0<|x|<y,\quad (x,y)=1,\quad x-y\equiv1\pmod4.
\]
Every prime divisor of \(n_j\) splits in \(\mathbf Z[\sqrt2]\).
Choosing the entire power on one side of each split and identifying
conjugates gives \(2^{\omega(n_j)-1}\) points, by
[Pell reduction](grid_record_phasepair.md#a-phase-that-can-be-read-from-the-ordinate).
Proper powers are impossible since \(2T\mid n_j+1\) and any base of
an odd power would also be \(-1\bmod 2T\), too large for a cube.
Thus an odd count means prime. The reduction of \(z+K\sqrt2\)
gives a known point at every label. The reader returns only the
additional points. Even one proves compositeness. Proving the lack
of any others for a particular label would also suffice for primality.

Assume \(k\ge0,\ b\ge1,\ r\ge4k+4b+24\). Put
\[
 S=2^k,\quad M=T/S,\quad h=M/2,\quad \rho=4BS .
\]
At fixed residues \(x_0,y_0\) modulo M use representatives in
\([0,M)\). Since z is 1 modulo T, \(x_0^2-2y_0^2=1\bmod 2M\).
For each even \(y_0\) there is exactly one \(x_0\bmod M\) satisfying
this condition and \(x_0-y_0=1\bmod4\), by the two signs of an odd
square root modulo M with its square specified modulo \(2M\).
This gives \(M/2\) cells. The largest k allowed here is 41,524,065.

## Two projections

Write \(V=(x_0,y_0,1)+M(X,Y,Z)\). Then \(Z=Sj\).
All three coordinates of V have magnitude below \(\sqrt2K\).
Consequently \(\|(X,Y,Z)\|<\rho\). Expanding the equation gives
\[
 x_0X-2y_0Y-Z =
       -(x_0^2-2y_0^2-1)/(2M)\pmod h,\qquad S\mid Z.
\]
Since \(x_0\) is odd the homogeneous lattice has volume \(hS=T/2\).
Reduce a basis \(u,v,w\) in this order by LLL. Write the lengths of
its orthogonalized vectors as \(l_1,l_2,l_3\). Use
\(l_{i+1}^2\ge l_i^2/2\) and size reduction coefficients of magnitude
at most \(2/3\). The usual LLL parameters suffice. The replay
verifies the needed distances and lengths by integer arithmetic.

If \(l_3\le 2\rho\), then \(T/2=l_1l_2l_3\le\sqrt8(2\rho)^3\),
contrary to the size condition. Rounding the component of the
affine origin normal to \(u,v\) therefore fixes the sole possible
coefficient of w. Reject if the distance is too large.

If \(l_2>2\rho\), rounding in the plane fixes the coefficient of v
as well. Substitute the remaining line in the original equation.
An ordinary quadratic or linear equation gives at most two points.
A line contained entirely in the surface is treated by the rational
line rule below. If \(l_2\le2\rho\), both \(u,v\) have length below
\(4\rho\). In this case the next argument avoids a two-dimensional search.

## The only possible plane passes through the origin

Write \(W=u\times v/S\). Its first two components are integers since
the last coordinates of u and v are multiples of S. The first
coordinates are proportional to the second modulo S, since
\(S\mid h\) and \(x_0\) is odd. This gives integrality of the last
component too. We have
\[
 \|W\|\le (4\rho)^2/S\le512 B^2 S,\qquad
 W=g(a,f,c),\quad g>0,\quad \gcd(a,f,c)=1.
\]
For any feasible V, both u and v are orthogonal to \((x,-2y,-z)\)
modulo h. Because x is odd, their cross product is proportional to
that vector modulo h. Thus W is proportional to it modulo \(h/S\).
In particular \(2W_x^2-W_y^2-2W_z^2=0\bmod h/S\). The absolute
value is at most \(5(512B^2S)^2<h/S\). This forces
\[
 2a^2=f^2+2c^2.
\]
Primitivity gives a and c odd and \(4\mid f\). A failed equality
certifies an empty cell. Put \(d=ax+fy+cz\), fixed on the plane,
and \(E=fx+2ay,\ F=cx+az,\ s=\nu_2(g)\).

The stronger congruence \(h\mid gE\) follows directly from
\[
 gE=(u_z/S)(x v_x-2y v_y)-(v_z/S)(x u_x-2y u_y).
\]
Also \(h/S\mid gF\). Here \(s\le k+2b+9\), so the latter congruence
implies \(\nu_2(gcx-gaz)=s+1\). In the identity
\[
 (gc x)^2-(ga z)^2=(2ga y-gf x)gE/2-2(gaK)^2
\]
the first factor on the right is \(4ga y-gE\), divisible by
\(2^{s+3}\) since y is even. Hence \(2h\mid gF\).
Now
\[
 (gE)^2+2(gF)^2=4g^2 a(xd+aK^2)
\]
implies \(2^{2r-2k-4}\mid g^2d\), since a and x are odd.
In particular \(2^{2r-4k-4b-22}\mid d\), so \(h\mid d\).

The vector \(L=S(a,-f/2,-c)\) is therefore in the homogeneous lattice.
It lies in the span of u and v by the displayed null identity.
Since \(u,v,w\) form a basis, L is an integer combination of u and v.
One of \(u,v\) is independent of L and its cross product with L is
a nonzero multiple of \(u\times v\). Taking lengths gives
\(Sg\|(a,f,c)\|\le4\rho S\|(a,f,c)\|\), or \(g\le4\rho\).
Finally
\[
 |g^2d|\le g\|W\|\|V\| < 2^{16} B^4S^2T < 2^{2r-2k-4}.
\]
This proves \(d=0\). A nonzero offset can be rejected immediately.

## Rational lines

In the plane case take \((p,q,D)=(a,-f/2,-c)\). For a line wholly
in the surface take its primitive integer direction \((p,q,D)\).
In either case \(p^2-2q^2=D^2\) and \(px-2qy=Dz\). In the line case
these identities follow from the vanishing quadratic and linear terms.
Thus D is odd and nonzero, q is coprime to D, and the only possibilities are
\[
 Dx=pz+2\sigma qK,\qquad Dy=qz+\sigma pK,\qquad
 \sigma=\mathrm{sign}(pD).
\]
Indeed \((py-qx)^2=D^2K^2\), and \(y>0\) fixes the sign since
\(|qz|<|p|K\). Integrality forces \(D\mid n_j\) by squaring the
second congruence modulo D. At \(|D|=1\) the multiplier is a unit
and this is a known representation. For \(1<|D|\le2J\) the original
screen rejects the label. Otherwise
\[
 j=-T^{-1}-\sigma pB/q\pmod{|D|}
\]
gives at most one j in the allowed interval. Checking the original
equation, signs, coprimality, mask and known representation completes
the read. A single cell across all surviving labels thus produces at
most two additional points.

## Actual rational cells

For \(D>2J,\ |p|,|q|,D<2^{64}\), take the cell
\((p/D,q/D)\bmod M\) directly. With \(z=1\bmod M\) we have
\(M\mid Dx-pz,Dy-qz\). Expanding their signed norm gives
\[
 M^2\mid -2D^2K^2-2Dz(px-2qy-Dz).
\]
The term in parentheses has magnitude below \(2^{r+b+68}\).
Since D and z are odd, \(M^2/2\) divides it, forcing it to be zero.
The rational line formula therefore reads the whole cell using
only short residues and the fixed exponents.

I used every prime D in \((536838145,2^{29})\). Of 1,652 primes,
812 split. For a generator of norm D, its square gives \(p+q\sqrt2\).
Try both signs of q and reduce the resulting point by units to the
real cone and signed convention. This only requires comparing integers
of the form \(a+Tb\) with small coefficients. All 42 surviving hits had
\(D\parallel n_j\). Thus each point is primitive. Away from D the
multiplier is a unit locally, and at D common divisibility would require
\(D^2\mid n_j\). Its denominator D distinguishes the point from the
known one, whose [two denominators](grid_record_normblocks.md#points-and-denominators)
are 1 and \(n_j\). Each divisibility witness also certifies even
divisor-pair parity by the [order bound](grid_sphere_order.md).

The reader and an independent scan using ordinary square roots modulo
each prime recovered identical pairs. Each hit passed a further
trial-division check of D and a modular check through \(D^2\).
The [table](grid_sphere_rational.tsv) gives D, j, the nonzero residue
of \(n_j\bmod D^2\) divided by D, p and q. The two cells at
\(D=536862679\) have \(p=-635788857,\ q=\pm240838052\) and reject
\(j=-168190857,10299959\) respectively. They illustrate the
[shared-divisor reflection](grid_sphere_mirror.md).
Use grid_sphere_rational.remaining_labels() for the four arrays at
this cutoff. The [subsequent difference scan](grid_sphere_cross.md)
uses grid_sphere_cross.remaining_labels() for its smaller list.

### Separate check of the unresolved composites

The earlier parity mask also held 913,538 known composites with a
square small-prime part. Restoring that mask from the archived records
and applying the same interval to it found three more witnesses.
Each new divisor occurs exactly once, which settles the parity at
zero by the [order bound](grid_sphere_order.md).

| Signed index j | Previous square factor | New prime D | \( (n_j\bmod D^2)/D \) |
|---:|---:|---:|---:|
| 129,168,039 | \(7^2\) | 536,839,087 | 129,959,792 |
| −113,710,941 | \(7^2\) | 536,851,729 | 272,284,580 |
| 161,392,515 | \(41^2\) | 536,866,151 | 481,813,204 |

The last divisor is also the [grid edge prediction](grid_sphere_tracegroup.md)
\(2^{29}-69^2\). The updated total is **13,989,280 unresolved terms**,
comprising 13,075,745 possible primes and 913,535 known composites.
The replay checks the earlier and updated hashes of both masks in memory.

## Reduced checks and cost

For each row below, a separate enumeration by split prime orientations
supplied the cells containing points, including the known ones. I also
queried 128 random valid cells per row. Every returned point matched.
Toggling the initial prime flag once per additional point agreed with
FLINT on all 42 reduced labels.

| r | b | k | Screened labels | Primes | Queried cells | Additional points |
|---:|---:|---:|---:|---:|---:|---:|
| 40 | 4 | 0 | 9 | 1 | 199 | 68 |
| 44 | 3 | 2 | 5 | 1 | 144 | 14 |
| 48 | 5 | 1 | 13 | 2 | 208 | 77 |
| 56 | 5 | 3 | 15 | 2 | 243 | 111 |

The 794 queries took 13.32 CPU ms in one replay, excluding the reference
that supplied the occupied addresses. Direct FLINT primality checks on
the 42 labels took 1.22 CPU ms in total. At full size only the rational
specialization was evaluated. The general reader still requires
arithmetic on numbers with hundreds of millions of bits. Enumerating
all \(2^{124572327}\) cells is far more costly than direct
[Lucas tests](grid_sphere_lucas.md). The next computational question
is how to sum or identify occupied cells without visiting the empty ones.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bucket.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_rational.py --check-parity
~~~

# A quartic sign and a primitive Gaussian ray readout

The [157,282 disjoint prime groups](grid_parallel_sqjointmarks.md)
certify at least **78,832 distinct primes** at which six is a square
but fails to be a fourth power, and at least **78,450** at which it is
a fourth power. For the first group, signed \(t=1\bmod27\cdot2^{28}\),
\[
                    6^{(p-1)/4}=-1\bmod p .
\]
All the primes meet the [size bound](grid_parallel_sqjointsize.md).
The exact Gaussian directions would yield the prime values directly.
Only low residues of those directions are available in the joint
calculation. The examples below show what information can be lost.

[Single-thread replay](grid_parallel_sqjointangle.py)

## A sign that follows from t alone

Write \(e=2m+1,\ R=3^m,\ n=6R^2-t^2=p s^2\) for an odd t signed
one modulo three. The prime \(p=5\bmod24\), so \(p=1\bmod4\) and
\((3/p)=-1\). Set \(r=t/R\bmod p\), a square root of six.
By quadratic reciprocity and \(p s^2=6R^2\bmod |t|\),
\[
 \boxed{\quad
       6^{(p-1)/4}=(r/p)=(-1)^m(6/|t|)\bmod p .
       \quad}
\]
The symbols use the Jacobi convention, including denominator one.
Indeed \(\gcd(t,s)=1\) because any common prime would divide \(6R^2\).
This also proves that the formula applies when \(p\mid s\).

The choice between the two roots r is specified by
\[
 ( (2+r)/p )=(-1)^m(2/|t+2R|).
\]
The same argument applies because \(p s^2=2R^2\bmod |t+2R|\).
The other root has opposite sign by \((4-6)/p\) in the Legendre
symbol, since \((-2/p)=-1\).

At \(E=3^{201326595}\) we have m odd. The four possible signed t
residues modulo 24 are \(1,19,13,7\) in order of increasing residue
modulo eight. The first two give the negative sign. Factoring the
source complements by the [joint sieve](grid_parallel_sqjointmarks.py)
and removing the 25 inherited terms gives populations
\(39483,39349,39330,39120\), respectively. Every mark in one
cell has the same sign, and different cells have distinct underlying
primes. The two signs both occur even within the one congruence
class \(p=5\bmod24\). Among primes up to 100,000 in that class,
604 have negative sign and 602 have positive sign.

## Reading a prime from exact angles

For each positive representation \(x^2+y^2=n\) with x odd, divide
\(x+iy\) by \(g=\gcd(x,y)\). The squared length of the primitive
direction is \(D=n/g^2\). If n has a single odd prime exponent, say
\(n=p s^2\), then
\[
                       \min_{\mathrm{directions}}D=p.
\]
Indeed \(g\mid s\) by valuations and a Gaussian representation of p
scaled by s attains equality.

There is also a linear readout over the binary field that cancels
every unmarked label. Define \(b(D)\) by repeatedly taking any exact
integer root of exponent greater than one until none exists. It is
the unique base that is not a perfect power. For every representation
toggle the bucket indexed by \(b(D)\), or by its residue modulo a
chosen integer. This rule only needs integer gcds and exact roots.

For each \(D\mid n\) with \(n/D\) a square, the multiplicity of D
equals the number of primitive oriented representations of D.
An inert prime prevents a primitive representation. Otherwise,
in the Gaussian integers each split prime power must be assigned
wholly to one of its two conjugate factors. Conjugation pairs the
choices and the parity convention fixes the coordinate order.
Thus the multiplicity is \(2^{\omega(D)-1}\), with no axis cases
since \(D=5\bmod24\). Only prime powers can remain after XOR.

If \(n=p s^2\), the surviving primitive squared lengths are
\(p,p^3,\ldots,p^{1+2v_p(s)}\). All share the same base p, so the
bucket is odd exactly when \(v_p(s)\) is even. Otherwise n has at
least two odd prime exponents and every bucket cancels.
This is precisely the [mark criterion](grid_parallel_sqfamily.md).
The corrected groups at E would additionally require removing the
inherited terms for any residue query where they occur.

For example, \(n=125\) gives primitive norms 5 and 125 and no mark.
At \(n=3125\) the additional norm 3125 leaves one mark at five.
At \(n=4205=5\cdot29^2\) the norms are 5, 4205 and 4205, again
leaving just five. The replay compared the rule with direct integer
factorization at all 8,036 labels for odd \(e=1,\ldots,17\), using
9,841 representations. All 1,697 marked labels agreed, including
251 with \(s>1\). At each exponent the combined set of primes
also agreed. The root loop is a reduced-size reference implementation.

## What the low Gaussian angle reveals

Normalize signs so that \(t,x,y=1\bmod3\) in the sphere walk. Put
\(\sigma=(-1)^m(6/|t|)\). Then every representation, including at
unmarked labels, satisfies
\[
                        2x+\sigma y=0\bmod8 .
\]
This finite identity can be proved by closure. Start at depth parity
zero with \((1,1,-2)\). Store the three coordinates modulo 24 and
the depth parity. Flip one coordinate, apply
\(3I-2\mathbf1\mathbf1^\top\), and toggle the parity.
The [complete walk](grid_parallel_sqfold.md) reaches only sixteen
such states, and direct substitution on each proves the congruence.
Thus the signed Gaussian slope \(y/x\bmod8\) repeats the quartic sign.

Even if an individual primitive ray has squared length at most H,
a modulus \(M>H\) suffices for uniqueness of its slope among rays
of that size with denominator invertible modulo M. For two such rays,
the determinant is divisible by M but has magnitude at most H by
the norm bound, forcing equality of directions. This observation
requires a bound on the actual primitive ray being read.

At exponent 27 the following two **singleton** representations have
the same entire signed coordinate triple \((1,1351,4558)\) modulo
\(6912=2^8\cdot27\).

| t | x | y | p | s | p mod 16 | p mod 9 |
|---:|---:|---:|---:|---:|---:|---:|
| −1,714,175 | 2,710,855 | −2,228,018 | 12,312,799,039,349 | 1 | 5 | 8 |
| −3,186,431 | 1,390,663 | −1,778,738 | 2,757,086,237 | 43 | 13 | 2 |

Both p values are prime. Since 43 is inert in the Gaussian integers,
each has exactly one representation with the indicated convention.
Their common quartic sign is negative. The missing factor of 43 in
the second primitive direction changes both ordinary prime residues.

## The fourth ternary digit with the extra angle constraint

The [two undetermined bits](grid_parallel_sqjointternary.md) persist
when the modulo-eight angle rule is imposed on every modular input
and every later branch. Here is a modified construction at binary
precision 28, exponent 27 and odd m.

Set y=2. On each binary t residue \(1,3,5,7\bmod8\), respectively,
choose \(x(t)=1,5,3,7\bmod8\) solving
\(x^2=2\cdot3^{27}-4-t^2\) over the binary integers.
The signs give exactly the four indicated solutions modulo eight,
one root branch per class. Both this triple and the exchange of
t and x satisfy the angle rule and lie in the sixteen-state closure
when the ternary coordinates are all one modulo three.

The shift \(\Delta=(E-27)/2\) is even. Any product of two branch
matrices has all off-diagonal entries divisible by four, since
every diagonal entry is odd and every off-diagonal entry is two
modulo four. This property persists over even-length words.
Consequently both first-coordinate maps
\[
       at+bx(t)+2c,\qquad ax(t)+bt+2c
\]
permute the odd binary residues. Indeed a is odd and b is divisible
by four. On each class modulo eight both maps are isometries, by
subtracting the square equations as in the earlier construction.
Modulo eight the b term is constant and both \(t,x(t)\) permute the
four classes. Thus every word has exactly one hit at output one
for each map separately.

Fix ternary coordinates \(t_3=1+27i,\ x_3=4+27j\) for
\(0\le i,j<3\), and the unique \(y_3=1\bmod3\) satisfying the cone
equation modulo 81. For each pair of indices take the full binary
family with this ternary triple, plus its coordinate exchange.
The [projected recurrence](grid_parallel_sqjointternary.py)
gives the following target bit masks, with weights 1, 2, 4 for the
children \(1,28,55\bmod81\) at binary output one.
\[
              \begin{pmatrix}7&4&1\\2&7&1\\2&4&7\end{pmatrix}.
\]
For \(j=1,2\), XOR the four entries whose row indices are 0 and 1
and column indices are 0 and j. Each row and column then appears
twice. This preserves the source t histogram, including the exchanged
points. The four families agree at lower ternary precision, and
each cancels on dropping one binary bit. As before the corrections
have zero diagonal, preserve the y histogram, and are symmetric.
Their target masks are 6 and 5, generating all four even changes.
Thus the coarse data plus the angle constraint still permit all
four odd child patterns. The alternatives are modular controls.
The original integer-tree refinement remains open.

The one-thread replay took 0.38 CPU seconds.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointangle.py
~~~

# A component of the prime test that contracts to a small index

For the [linear family](grid_record_linear.md) put
\(p=136279841,\ P=2^p-1,\ s=59633129,\ k=3j+2,\ B=2^s k\) and
\(N=1+BP^2\). The [quaternary theta test](grid_record_eta.md)
counts solutions of
\[
                  x^2+y^2+z^2+3w^2=N
\]
with all signs and zeros allowed. Write this count as \(R(N)\).
Primality is equivalent to \(R(N)=0\bmod P\).

The contribution with just **one coordinate nonzero modulo \(P\)**
reduces to a ternary calculation at \(2k\le402653182\). This piece
is strictly between zero and \(P\) at **every** label. At each prime
the remaining coordinates must therefore supply an exact cancellation.
A scaled pair with the same reduced count has opposite primality
outcomes even after both candidates pass trial division through
1,048,575. [Replay](grid_record_axis.py)

## Which terms contract

Let \(\theta(x)=\sum_{a\in\mathbf Z}x^{a^2}\).
For a specified unit-weight coordinate the desired series is
\[
 \theta(x)\theta(x^{P^2})^2\theta(x^{3P^2})
       \equiv\theta(x)^{1+2P^2}\theta(x^3)^{P^2}\pmod P .
\]
Thus raising three theta factors to the \(P^2\)-th power implements
the restriction by Frobenius. Since \(P=7\bmod12\), three is a
nonsquare and the weight-three coordinate alone cannot supply the
residue one. For any of the three remaining choices the free
coordinate must square to one modulo \(P^2\). Only \(1,-1\) fit
because \(\sqrt N<P^2-1\). This bound holds when \(0<B<P^2-2\).
At equality the next pair, \(\pm(P^2-1)\), contributes too.

Let \(r(n)\) count all integral solutions of \(x^2+y^2+3z^2=n\),
and \(a(n)\) those with \(x,z\) of opposite parity.
The entire one-coordinate count is \(6r(B)\).
For \(t=(s-1)/2\) it is exactly
\[
       6r(B)=6r(2k)+24(2^t-1)a(2k).                         \tag{1}
\]

Indeed \(r(4n)=r(n)+4a(n)\) and \(a(4n)=2a(n)\). At \(4n\) the
all-even solutions contribute \(r(n)\). Otherwise \(z\) and exactly
one of \(x,y\) are odd. For the case with \(x\) odd, start with a
solution at \(n\) having \(x,z\) of opposite parity and take
\[
         (X,Y,Z)=(x+3z,2y,\pm(x-z)).
\]
The sign is recovered by choosing between \(Z,-Z\) to give the
residue of \(X\bmod4\). Then division by four in the inverse
recovers the two integral inputs, necessarily of opposite parity.
This branch gives \(2a(n)\), as does switching the first two
coordinates. Exactly the second branch contributes to \(a(4n)\).
Iteration gives (1).

## Positivity and size

Here \(B=1\bmod3\). Every positive integer \(n=1\bmod3\) is
represented by the ternary form above. To see this, first remove
powers of four. At two the remaining residues modulo eight are
\(1,2,3,5,6,7\), represented by
\((1,0,0),(1,1,0),(0,0,1),(1,2,0),(1,1,2),(2,0,1)\).
An odd coordinate lifts the value one bit at a time. At three
use \((1,0,0)\) modulo three. At every other odd prime the
nonsingular ternary form represents every residue with a nonzero
vector over the finite field, which lifts by Hensel's lemma.

For completeness the genus has one class. A positive integral
lattice of Gram determinant three has a vector of squared length
one. In fact if the shortest squared length is \(d\), the
projection perpendicular to a shortest vector has minimum squared
length at least \(3d/4\), by lifting and subtracting a nearest
multiple of the vector. Its area is at least \(\sqrt3/2\) times
that minimum by binary basis reduction. Thus
\(\sqrt3\ge(3\sqrt3/8)d^{3/2}\), forcing \(d=1\).
Split this unit vector off. A reduced binary Gram matrix with
diagonal \(b\le c\), off-diagonal \(u\) and \(2|u|\le b\) satisfies
\(bc-u^2=3\). It gives either \(\operatorname{diag}(1,3)\) or
the matrix with diagonal \(2,2\) and off-diagonal \(\pm1\).
After adjoining the unit vector, the latter has a nonsingular
zero modulo three and the former does not. Only the first
belongs to this genus.

Local integral representation thus gives global representation.
More explicitly, Hasse–Minkowski supplies a rational representing
vector. At each of its finitely many denominator primes move the
local lattice by an isometry taking a local representing vector
to this rational vector. Such an isometry exists by Witt extension.
Intersecting the specified local lattices with the rational space
gives an integral lattice of the same genus containing the vector.
The one-class result proves the assertion.

There are at most \((2\sqrt B+1)^2\) choices of \(x,y\), and at
most two for \(z\). Hence \(0<6r(B)\le108B<P\) throughout the grid.
Any linear combination of the four one-coordinate counts is just
a scalar multiple of \(r(B)\), since three are equal and the
fourth is zero. Its zero test is constant across these labels.

## A matched prime and composite

For both \(j=579\) and \(j=803\), \(r(2k)=a(2k)=192\).
These two labels pass trial division through 1,048,575 at the
record exponent. Their exact contribution is the same
integer \(1152(2^{29816566}-3)\). Their full counts remain open.

Use \(P=2^{61}-1,\ s=3\) for a smaller experiment at these same
indices. Both candidates again pass through 1,048,575.
The one-coordinate count is 5,760 for each.

| \(j\) | Candidate | \(R(N)\bmod P\) | Result |
|---:|---:|---:|---|
| 579 | 73968879509438998431193279402118794458713 | 727495791252905369 | Composite |
| 803 | 102552598330797829337324322391321686854489 | 0 | Prime |

The first has factor 3,077,693. The second has a nontrivial
\(P\)-th root of unity obtained from base three, verifying primality
by the [divisor exclusion](grid_record_divisors.md). The replay
checks both against FLINT and evaluates the complete counts modulo
\(P\) from the signed divisor sums. It also verifies the ternary
recurrences through input 25,000 by exact integer convolutions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_axis.py
~~~

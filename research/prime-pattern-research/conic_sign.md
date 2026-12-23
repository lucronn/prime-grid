# Sign of a fixed matrix on a norm-one conic

## Protocol · 2026-12-16

The [half theta experiment](half_theta.md) made the
condition \(p=-1\bmod 2^s\) on hidden prime divisors
visible to a weighted parity. Try obtaining it from
a permutation of a conic. Use the [TF28 population](eta.md)
with \(N=2^n k-1,\ n=332192807,\ k=1\bmod3\).
The first negative Jacobi witness is three. Put
\[
 C_N=\{(x,y)\bmod N:x^2-3y^2=1\},\qquad
 M=\begin{pmatrix}2&3\\1&2\end{pmatrix}.
\]
Study the permutation induced by \(M\) on **all**
these points, including nonunit coordinates.

* Is the sign negative precisely on primes in this
  family? More generally, test whether the parity
  of cycles of length divisible by \(2^s\) gives
  the same exact decision for all \(1\le s\le n\).
  Analyze CRT products, powers of a prime, point
  counts, split and nonsplit fibers. Compare the
  simpler permutation \(x\mapsto3x\) on the projective
  line over \(\mathbb Z/N\mathbb Z\). Include lines
  admitting neither standard unit chart. Check the
  different source of two-parts in these two actions.
* Seek a direct sign calculation by decomposing the
  matrix into reflections, or by a rational
  parametrization \(t\mapsto((1+3t^2)/(1-3t^2),
  2t/(1-3t^2))\) and its point at infinity.
  Derive the induced fractional linear action. Count
  holes, collisions, nonunit denominators and the
  sign of what the affine computation leaves out.
  Check if any implicit resultant or character identity
  still requires counting square roots of one or
  isolating prime-power components. Try to extend
  a parametrization to an explicit permutation on
  a known-size set with a cheaply computed correction.
  Price construction as well as sign evaluation.
* For every odd \(5\le N<256\) coprime to six,
  enumerate the conic directly and compute cycle
  counts, signs, reflections and affine charts.
  Independently build projective lines by CRT and by
  canonical unit orbits. Check thresholds \(s=1,\ldots,8\).
  Include squares, repeated factors and split cases.
  For the existing 25 TF64 survivors at odd
  \(7\le n\le11,\ 1\le k\le64,\ k=1\bmod3\), compare
  factor-assisted local signs, uniform and TF997,
  including factorization, full Lucas proof and U replay.
  Avoid constructing quadratic-size objects on that grid.
* Require an input-only sign computation within the
  [priced TF28 selection budget](binomial_probe.md)
  before crediting speed. If the direct approaches
  require exponential scans, retain the exact mathematical
  reductions and move to a scalar algorithm. Keep the
  existing holdouts and avoid large new searches.

## Extension protocol · 2026-12-16

Use the parametrization matrix \(B=\left(\begin{smallmatrix}
3&1\\3&3\end{smallmatrix}\right)\) on **all** \(N^2\)
vectors. This gives a domain of known size without
factoring \(N\). For a permutation let \(V_s\) be the
parity of the number of cycles with length divisible
by \(2^s\). Compare direct enumeration with prime-power
formulas on the same grid through 255, at all eight
thresholds. For \(3\le L\le7\) test the identity
\[
 V_{L+1}(B)+V_L(6\text{ on residues}) =
 \sum_{p^e\parallel N} e [p=-1\bmod2^L][(3/p)=-1]
 \pmod2.
\]
Use the [new divisor bound](conic_divisor.md) to assess
the required threshold at target size. Guard against
discarding nonprimitive vectors or zero coordinates.
Price any reduction to a shorter power chain. Require
a genuine saving after all selection costs.

## Signs and high cycles

Let \(\chi_p=(3/p)\) and \(\delta_p=(6/p)\).
Write \(V_s\) for the cycle parity in the protocol.
On a transitive translation of a group by a fixed
element, or on the whole group translated by the
element, all cycles have length equal to its order.
Thus \(V_s=1\) precisely when the index of the element's
subgroup is odd and the order is divisible by \(2^s\).

For a direct product of two even-sized permutation
sets, every \(V_s\) vanishes. A pair of cycles of
lengths \(a,b\) gives \(\gcd(a,b)\) cycles of length
\(\operatorname{lcm}(a,b)\). Two even lengths give even
multiplicity. In the remaining contributing pairs
one length is odd, and the number of odd cycles in
that factor is even. This also applies to products of
more factors by grouping them.

### Norm-one conic

Over \(p\) the norm-one group is cyclic of order
\(p-\chi_p\), either split or the norm kernel in
\(\mathbb F_{p^2}^\times\). Each point has \(p\)
lifts at the next level since one partial derivative
is a unit. Thus \(C_{p^e}\) has
\(p^{e-1}(p-\chi_p)\) points with an odd reduction
kernel. The matrix \(M\) acts as translation by
\(\gamma=2+\sqrt3\). From
\((\gamma+1)^2=6\gamma\) one gets
\[
 \gamma^{(p-\chi_p)/2}=\delta_p .
\]
In the split case take the Legendre symbol in one
component. In the nonsplit case the norm of
\(\gamma+1\) is six, so raising both sides to
\((p+1)/2\) gives the identity. Consequently on a
single prime power
\[
 V_s(M)=[\delta_p=-1][2^s\mid p-\chi_p].
\]
With two distinct prime divisors all bits vanish.

TF28 primes have both characters negative and
\(2^{332192807}\mid N+1\). The candidates cannot
be proper powers. Even powers fail modulo eight.
For odd \(a>1\), \(N=z^a\) would imply
\(v_2(z+1)=v_2(N+1)\) by the odd alternating sum,
so \(z^a\ge(2^{332192807}-1)^3>N\).
Thus **every** threshold from one through 332192807
gives an exact prime indicator on this family.

At \(s=1\) the bit records a negative permutation
sign. Let \(J(x,y)=(x,-y)\). Both \(J\) and \(MJ\)
are involutions. The first has \(2^{\omega(N)}\)
fixed points from \(x^2=1\) and the second requires
\(x=3y,\ 6y^2=1\), impossible when \((6/N)=-1\).
The sign of their product asks for precisely the
[earlier square-root parity](quadratic_floor.md).

### Projective parametrization and missing lines

Use primitive pairs \([r:s]\) up to common unit
scaling. On \(s^2-3r^2\) a unit, the parametrization
is
\[
 (x,y)=\frac{(s^2+3r^2,\,2rs)}{s^2-3r^2}.
\]
Its inverse locally is \([y:x+1]\) if \(x+1\)
is a unit and \([x-1:3y]\) otherwise. In the second
case \(x-1\) is a unit locally. The charts agree
where both apply and CRT glues the local pairs.
Multiplication of \(s+r\sqrt3\) by \(3+\sqrt3\)
induces \(B\) on the lines and \(M\) on the conic
since \((3+\sqrt3)/(3-\sqrt3)=\gamma\). The rational
map is \(t\mapsto1-2/(3(t+1))\) wherever defined.

All omitted projective lines reduce to one of the two
eigenlines at some split prime. Choose the least such
prime per line. This choice and the eigenline are
constant along a \(B\)-cycle. Negating \(r\) interchanges
the two eigenlines and conjugates \(B\) to its inverse
projectively. It pairs omitted cycles of every length.
Thus the full projective permutation has the same
cycle counts modulo two as the conic for each length.

There are \(\Psi=\prod p^{e-1}(p+1)\) lines, but
only \(\prod p^{e-1}(p-1-\chi_p)\) regular affine
parameters. Adding one infinity still misses some
regular points at repeated or mixed factors. Even
allowing both unit charts gives just \(2N-\varphi(N)\)
lines. The remaining lines have neither coordinate
a unit, although locally at each prime one is a unit.

For the ordinary sign, decompose the rational map
on the full projective line as translations, inversion
and scaling by \(-2/3\). Translations have odd order.
For diagonal scaling by any unit \(a\), the lines
outside the both-unit set pair by swapping coordinates.
That swap conjugates scaling to its inverse and
exchanges the disjoint local sets of primes dividing
each coordinate. On the units, CRT gives all bits
zero with multiple prime factors. On a prime power
the bits are \([(a/p)=-1][2^s\mid p-1]\).
In particular scaling by \(-2/3\) has positive sign
on TF28. Scaling by three gives only the ordinary
sign bit on TF28 primes. Equivalently that bit is
the parity of the reduced residues in \((N/6,N/3)\),
by counting sign flips on pairs of opposite units.

Inversion has positive sign on units for \(N=7\bmod24\):
the transposition count is
\((\varphi(N)-2^{\omega(N)})/2\), even both for a
single prime base and for more. The two standard
charts add \(N-\varphi(N)\) transpositions, an odd
number. Every line outside both charts moves under
inversion. Here
\(\Psi-2N+\varphi(N)\) is zero on prime powers
and two modulo four with multiple distinct factors.
This missing set supplies the entire sign distinction.
The argument restricts **inversion** to the charts,
which need not form a \(B\)-invariant set.

## A permutation on a known-size set

On all vectors modulo \(N\), partition by additive
order \(d\mid N\). Each order layer is the primitive
vectors modulo \(d\) scaled by \(N/d\). The origin
contributes nothing and mixed layers vanish by the
product rule. At a single \(p^j\), consider the two
splitting types.

* When \(\chi_p=-1\), the primitive vectors are units
  in the unramified quadratic ring. The multiplier
  \(3+\sqrt3\) has norm six. Modulo \(p\) its quadratic
  character is \(\delta_p\) by taking the norm.
  The lift kernel has odd order. This gives
  \([\delta_p=-1][2^s\mid p^2-1]\).
* When \(\chi_p=1\), diagonalize over the local ring.
  Partition by the two coordinate valuations. If
  both coordinates are nonzero, each valuation set
  has even size and the product rule applies. On
  an axis the other coordinate is a unit. Summing
  the two axis bits uses the product of the eigenvalues,
  six, giving \([\delta_p=-1][2^s\mid p-1]\).

Each prime has \(e\) identical contributions. For
\(L\ge3\), any split contribution at level \(L+1\)
would need \(p=1\bmod8\), forcing \(\delta_p=1\).
In the nonsplit case \(2^{L+1}\mid p^2-1\) exactly for
\(p=\pm1\bmod2^L\). Multiplication by six on all scalar
residues at level \(L\) cancels precisely the positive
class by the same additive-order decomposition.
This proves the extension identity. For
\(83065262\le L\le332192807\) the divisor exclusion
makes even the **vector bit alone** exact on TF28.

## Measurements and limits

Run `python3 -B conic_sign.py`. On 84 rings, seven
with repeated factors, the direct enumeration checked
11,404 conic points and 11,878 projective lines. The
474 omitted lines contributed even counts at every
cycle length. The affine-plus-infinity parametrization
missed 926 points. Both standard projective charts
together missed 74 lines. On 1,842,204 vectors all
eight threshold bits agreed with the local calculation.
The combined identity matched 420 comparisons with
30 positive bits. An independent agent also checked
the projective and conic identities on smaller inputs.

On 54 distinct small progression inputs, 25 survived
TF64. Uniform selection used 25 tests. TF997, complete
factorization, factor-assisted conic and diagonal signs
each used 19 and retained all 19 primes, a descriptive
\(25/19\) lift against uniform and one against TF997.
Including generation, selection, V proofs and U replay,
one low-priority run took 0.281, 4.408, 0.378, 0.394
and 0.463 ms respectively. Scheduling noise dominates
such small times. Factoring alone supplied every label.

A known-size permutation still has \(N^2\) entries.
For a prime, every nonzero vector has cycle length
divisible by \(2^{v_2(N+1)+1}\). A shorter two-part
would witness compositeness, but arbitrary short
iteration does not find such a cycle. If a nonzero
vector is fixed by \(B^j\), then
\(\gcd(N,\det(B^j-I))>1\). A proper gcd already splits
the input. If the gcd equals \(N\), some nonsplit
prime divisor exists by \((3/N)=-1\). At that prime
the multiplier to the \(j\)-th power must be one,
so the prime divides \(6^j-1\). For \(0<6^j-1<N\)
this again yields a proper factor. Even an ordinary
chain of \(83065262\) scalar squarings costs a projected
6.43 T4-days per position, over 190,000 times the
revised 2.86-second allowance. Neither the direct
enumerations nor the local formulas deliver a fast
input-only computation of this bit.



# A fixed witness for \(X^2-X+1\)

For the family below, the point \(P=(4,1)\) on \(65y^2=x^3+1\)
produces a witness using a multiplier of at most 36 bits. The test
still takes **166,096,403 doublings**, or **664,385,612 modular
products** after that multiplier. The three Jacobi symbols for
halving points along the chain are determined on every candidate.
They reject zero composites by a discrepancy in sign.

The [small replay](fixed_twist.py) matched FLINT on 43 primes and
864 composites. A separate affine calculation confirmed every
intermediate doubling on those primes. These are small controls and
a target-size operation count. [Recorded results](fixed_twist.json)

## Criterion

For \(s>0\) divisible by 12 and \(j\ge0\) put
\[
 B=2^s,\quad u=3+390j<B-2,\quad X=Bu,\quad n=X^2-X+1,
 \quad w=-X\bmod n.
\]
The target has \(s=166096404,\ 0\le j<2^{27}\). The maximum
\(u\) is 52,344,913,533. Applying interval logarithms to
\((3X/4)^2<n<X^2\) bounds the family between 100,000,001 and
100,000,021 decimal digits. One immediate exclusion is
\(u=3v^2\), including \(j=0\). Then \(Y=2^{s/2}v\) gives
\(n=(X+1-3Y)(X+1+3Y)\), with both factors greater than one.

We have \(n\equiv1\bmod24,\ n\equiv7\bmod65\), since
\(2^{12}\equiv1\bmod65\). At each prime divisor \(q\), the
curve is smooth and \(w\) is a primitive cubic root of unity.
Use \(\rho(x,y)=(wx,y)\) and put \(S=[u]P\). The criterion is
\[
 \boxed{\quad n\text{ is prime}\quad\Longleftrightarrow\quad
 [B/2]S=(1-X,0).\quad}
\]
For a projective abscissa \((x:z)\), the right side means
\(\gcd(z,n)=1\) and \(x=(1-X)z\bmod n\). The point is
\(T_{w^2}\) where \(T_\zeta=(-\zeta,0)\).

### A passing input is prime

Over every \(\mathbf F_q\) the point \(S\) then has order \(B\).
The last nonzero doubles of \(S,\rho S\) are distinct nonzero points
of order two. They are independent in the group of 2-torsion.
If a relation between \(S,\rho S\) had coefficients with minimum
2-adic valuation \(r<s\), multiplication by \(2^{s-1-r}\) would
contradict this independence. Thus the group contains at least
\(B^2\) points. Hasse gives
\[
 q\ge(B-1)^2>Bu>\sqrt n.
\]
This excludes every composite, including a prime power.

### A prime reaches the prescribed point

Write \(\mathcal O=\mathbf Z[\omega]\) with
\(\omega^2+\omega+1=0\). Evaluate \(\omega\) at \(w\) on the
residue field and at \(\rho\) on the curve. For Jacobi symbols use
\(\chi(a)=(a/n)\). Reciprocity gives
\[
 \chi(5)=\chi(13)=-1,\qquad \chi(65)=1.
\]
In particular at a prime the twist is isomorphic over the field
to \(E:y^2=x^3+1\) by scaling the ordinate.

On \(E\), the endomorphism \(\pi=1+X\omega^2\) has degree
\(\pi\bar\pi=n\) since the dual of \(\rho\) is \(\rho^2\).
Its differential vanishes because \(1+Xw^2=0\bmod n\). Thus it is
the \(n\)-power Frobenius followed by an automorphism. It fixes
\(E[2]\) and \(\ker(1-\rho)=\{O,(0,\pm1)\}\) by its congruences
modulo \(2\) and \(1-\omega\), respectively. Frobenius fixes these
points too. Only the identity among the six automorphisms fixing
the origin acts trivially on both groups. Hence \(\pi\) is
Frobenius and the rational points are \(E[X]\).

At the point of \(E\) with coordinates \((4,\sqrt{65})\) the three
halving radicals square to \(5,4+w,4+w^2\), respectively. Their
signs under Frobenius are \((-,+,-)\). Indeed \(d=X/4-1\) is odd
and positive, \(n\equiv13\bmod d\), and \(4d\equiv-1\bmod13\).
Consequently
\[
 \chi(4-X)=\chi(d)=(13/d)=(d/13)=1,
 \qquad (4+w)(4+w^2)=13\bmod n .
\]
These Jacobi calculations also hold for composites.

Let \(H\) be a half of this point over the algebraic closure.
Flipping the two radicals at \(-1,-w^2\) adds \(T_w\) to \(H\).
In detail, number the roots \(e_1=-w,e_2=-1,e_3=-w^2\) and
choose \(r_i^2=4-e_i\) with \(r_1r_2r_3=-\sqrt{65}\).
The halving formula gives
\(x(H)-e_1=(r_1+r_2)(r_1+r_3)\). The product of this expression
before and after the two flips is \((e_1-e_2)(e_1-e_3)\),
the translation formula for \(T_w\). Both points double to the
same point of nonzero ordinate, resolving the sign ambiguity.
Thus
\[
 (\pi-1)H=T_w,\qquad [X/2]P=\rho T_w=T_{w^2}
\]
after identifying the twist with \(E\). This proves necessity.

### Arithmetic

The [quartic calculation](../quartic-cm/proof.md) gives these same
formulas on abscissas since twisting changes only the ordinate.
For a doubling compute
\[
 g=x(x-2z),\quad h=z(x+z),\qquad
 (x':z')=(g(g+4h):4h(g+h)).
\]
Expansion gives \((x(x^3-8z^3):4z(x^3+z^3))\). No projective
input makes both entries zero away from characteristics 2 and 3.
For the initial ladder maintain consecutive multiples of \(P\).
If their abscissas are \((x:z),(y:v)\), put
\(A=(xv-yz)^2,\ U=2(xy(xv+yz)+2z^2v^2)\).
The sum and difference solve the homogeneous quadratic with
coefficients \(A,-U,x^2y^2-4zv(xv+yz)\). The difference has
abscissa 4, so the sum is \((U-4A:A)\). If \(A=0\), the pair
is opposite since its difference is \(P\). The points then have
finite equal abscissas away from the 2-torsion and \(U\ne0\).
This also justifies the ladder componentwise on composites.

## What early Jacobi symbols reveal

For a prime factor \(q\), take squareclasses in \(\mathbf F_q\).
Use the standard three 2-descent maps for the twist,
\[
 \delta_\zeta(Q)=65(x(Q)+\zeta)
 \quad(\zeta=1,w,w^2).
\]
The value at \(O\) is 1 and the value at \(T_\zeta\) is
\(3\zeta^2\) modulo squares. Indeed \(x'=65x,\ y'=65^2y\)
gives \(y'^2=x'^3+65^3\), and the exceptional value is the
derivative at the root up to a square. Each map is a homomorphism
by evaluating the line through a triple summing to zero at that
root, with the derivative used for a removed zero.

Form the product of local signs with multiplicities \(v_q(n)\).
Where the affine differences are units this is the ordinary Jacobi
symbol. For \(P\) the product triple is \((-,+,-)\) by the
calculation above. Rotation cycles the entries since \(w\) is a
square at every \(q\). For each \(T_\zeta\) all three products
are positive. In fact \(\chi(3)=\chi(-1)=\chi(65)=1\) and
all nonzero differences of the three roots are signed powers of
\(w\) times \(1-w\), with
\[
 \chi(1-w)=\chi(X+1)=(3/(X+1))=1
\]
by \(n\equiv3\bmod X+1,\ X+1\equiv1\bmod12\).
Thus for every \(a,b\in\mathbf Z,\ T\in E[2]\) the entire product
triple on the twist is
\[
 [a]P+[b]\rho P+T\ \longmapsto\
 \big((-1)^{a+b},(-1)^b,(-1)^a\big).
\]
Every half of a known double differs from the known half by such
a \(T\). A nonunit may still disclose a factor by a gcd.

### Rational formulas for further halves

The following limit concerns rational identities obtained by
replacing 2 in \(X=u2^s\) with a symbolic variable. At target \(s\)
fix an allowed \(u\) outside the explicit \(3v^2\) exclusion and
let
\[
 K=\mathbf Q(\omega),\quad \alpha^s=-\omega/u,\quad F=K(\alpha).
\]
Any rational identity modulo \(u Z^s+\omega\) with invertible
denominators specializes at \(Z=\alpha\). Every point rational
over \(F\) whose \(2^k\)-multiple belongs to
\(M=\mathcal O P+E[2]\) on the twist belongs to \(M\) itself.

First, any nonsquare of \(K\) with even valuations outside
\(2,3,5,13\) stays nonsquare in \(F\). Let \(L/K\) adjoin its
square root. There is a rational prime \(\ell\nmid2\cdot3\cdot5\cdot13\)
of odd valuation in \(u\). Otherwise \(u\) would be a square or
three times a square, since \(u\) is odd and coprime to 65.
Squares are excluded by \(u\equiv3\bmod5\).
At \(\ell\) the extension \(L/\mathbf Q\) is unramified, so
\(-\omega/u\) has odd valuation there. The binomial irreducibility
criterion of Capelli now excludes a square and the exceptional
case of \(-4\) times a fourth power. For the odd primes dividing
\(s=2^2\cdot3^2\cdot19\cdot37\cdot6563\), a \(p\)-th power
in \(L\) would require \(u\) to be an integer \(p\)-th power,
since all ramification indices over \(\mathbf Q\) divide 4.
For \(p=3\) it would then require a cube root of \(-\omega\),
a primitive 18th root of unity of degree 6. For \(p\ge19\) the
only possible power divisible by 3 in range is \(3^{19}\),
which is 2 modulo 5. Thus \(Z^s+\omega/u\) is irreducible over
\(L\). The degrees give \([FL:F]=2\), proving the assertion.

For a point of \(M\) reduce its coefficient of \(P\) modulo 2.
The three nonzero classes are represented by \(1,\omega,\omega^2\),
so subtracting a known double and rotating reduces the possible
parents to \(T\) or \(P+T\). A nonzero \(T\) would require
\(\sqrt3\), absent by the preceding paragraph. At the inert prime 5
the parity pattern of the three valuations for \(P\) is
\((0,1,1)\). For \(T_\eta\) it is zero at \(\eta\) and one
elsewhere. Only \(T_1\) cancels this pattern, but the first entry
for \(P+T_1\) then has class \(65\cdot5\cdot3\) of odd valuation
above 13. All these classes are supported at the listed primes.
Therefore the only divisible parents are already doubles in
\(\mathcal O P\). All their halves lie in \(M\), proving the
claim by induction.

This argument covers rational abscissas as well. In the primed
model \(x'(4P)=-28299376/450241\), so \(P\) has infinite order by
Lutz–Nagell. If \(2^k Q\in M\) has infinite order and \(x(Q)\in F\),
the conjugates \(\pm Q\) fixing this multiple must fix \(Q\).
For a torsion target in \(M\), any higher 2-power order would
supply a rational abscissa of order four. Doubling to \(T_\zeta\)
requires \(x=\zeta(-1\pm\sqrt3)\), also excluded. These statements
concern the symbolic identities over \(F\).

### Multiplicative characters of the tower of halves

There is a second limit, for products of local Frobenius characters
in the fields generated over \(K\) by all the \(2^h\)-division
points of \(P\). Choose a compatible sequence of halves. Galois
acts on the resulting torsors by
\[
 (t,a)\in V\rtimes(\mathcal O\otimes\mathbf Z_2)^\times,
 \qquad V=T_2(E_{65}),
\]
where \(E_{65}\) denotes the twist, \(t\) is translation and \(a\)
acts on the Tate module. The linear action commutes with \(\rho\).
Indeed \(V\) has rank one over \(\mathcal O\otimes\mathbf Z_2\)
because a lift of any nonzero element modulo 2 and its rotation
give a \(\mathbf Z_2\)-basis. The linear images commute and act
trivially modulo 2 because \(E_{65}[2]\) is rational over \(K\).

The image contains every pure translation. At 5 and the two primes
above 13, the untwisted curve has good reduction. Its 2-power
torsion is unramified there. Inertia elements changing the sign of
\(\sqrt{65}\) hence have linear part \(-1\) on the twist.
On the first halves, the three radical squareclasses
\(65(4+\zeta)\) have valuation parities \(011,101,110\) at
those respective primes, in some order. This uses
\((4+\omega)(4+\omega^2)=13\). At odd residue characteristic
inertia fixes square roots of units. The three inertia elements
thus give distinct nonzero translations modulo 2 by the halving
formula. Products of pairs have linear part 1 and span \(V/2V\).
Two such translations generate \(V\) topologically, and the
Galois image is closed.

Commuting a pure translation with a lift of \(-1\) gives twice
that translation up to sign. Conversely \((t\bmod2,a)\) is an
abelian quotient. Thus the commutator subgroup is exactly \(2V\)
as pure translations. Every abelian character of this image
factors through first halving and the linear part.

At each \(q^e\parallel n\) use the prime of \(K\) defined by
\(\omega\mapsto-X\bmod q\). The selected primes with multiplicities
give the ideal \((\pi)\), since \(\pi\) has norm \(n\) and its
conjugate cannot vanish there as \(q\nmid3X\). For the untwisted
curve the Frobenius at each such prime is the generator congruent
to 1 modulo 2 and \(1-\omega\), by the same degree and differential
argument as above. This generator exists uniquely since the
Eisenstein integers are Euclidean and the six units give all six
invertible pairs of residues. The generators multiply to \(\pi\).
Twisting contributes the product \(\chi(65)=1\).
The translations modulo 2 combine by addition and give the
first halving signs already computed. Hence the product of any
one such local character over the selected primes, including
multiplicities, equals its predicted value on a prime input.
The restriction here is to multiplicative characters of this
Galois image.

## Replay

The controls use \(s=12,24,\ldots,96\), with \(0\le j<128\)
and \(u<B-2\). They recorded all passing pairs and checked
2,381 affine doublings. For the 43 inputs with \(s\le24,\ j<32\)
the code also factored each \(n\) and checked 2,752 whole descent
triples using 8,832 local triples. These include repeated factors.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B fixed_twist.py
~~~

# A sign-reduced Eisenstein product for the selector at three

## Protocol · 2026-12-19

Take even \(y>0,\ 3\nmid y,\ x=1\bmod4,\ N=2y^2-x^2>0\).
Try the CM extension \(\mathbb Q(\sqrt2,\sqrt{-3})\) of
the field in the [ideal formula](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md).
The working prediction is that a product and a reflected
copy at scale three give the full signed ideal sum divided
by two. The unit and conjugation choices should be removed
by residues alone, even at nonprimitive inputs. The
selection would then be automatic at \(x\ne0\bmod3\).
Try reducing the first index to \(y/2-1\) and the second
to \((x-1)/4\) before the address wrap.

Compare direct enumeration of Eisenstein pairs, a product
of two series and the ideal formula at every signed position
on centers through 48 and then 128. Check the six possible
orientations modulo two, both whole signs, and the full and
empty bins at physical depths 3, 5, 7, 9. Compare with
primality by trial division. Include rejected slots and
common factors. Test omitting the reflection, keeping only
nonnegative even coordinates, and ignoring common content.
Reject the identities at one discrepancy. Determine whether
the cancellation on an ordinary shell leaves a small number
of shifted monomials in each factor, and bound their size
at production precision. Use only small low-priority checks.

## Additional tests after the first product replay

Predict an exact directed shell size \(2^{j-1}\sigma_1(m)\)
at \(y=2^jm,\ m\) odd and prime to three. For an actual
selected slot under the 55M draws, predict a mean of
\(3\sqrt2/4\) up to the Euler tail beyond \(2^{20}\) and a
small discrepancy. Check the single-factor map, matched
sections and quadratic correction to the final congruence
through modulus 32. Compare the dual quadratic identities
and check complete odd-prime counts at three, five and
small good primes. Verify shell counts at even centers
through 128 and then 512. Price a list cap only if the
mean holds on the actual start law. A uniform mean over
unrestricted slots alone would be insufficient.

## The product

Define
\[
 L(a,b)=a^2+b^2,\quad W(a,b)=b^2+2ab-a^2,\qquad
 F(q,X)=\sum_{a>0\ {\rm odd},\,b\ {\rm even}}q^{L(a,b)}X^{W(a,b)} .
\]
Let \(I=(x+y\sqrt2)\), write \(\mathrm n\) for absolute
ideal norm and let \(\chi_{-3}(z)=(z/3)\) on integers
prime to three. At the stated inputs the following is
an equality of **integers**:
\[
 \boxed{
 [q^{2y}X^{2x}]F(q,X)F(q^3,X^{-3})
       =\frac12\sum_{J\mid I}\chi_{-3}(\mathrm nJ).}           \tag{1}
\]
The sum uses ideals of \(\mathbb Z[\sqrt2]\), including
every possible content. Since \(3\nmid y\), the label is
always a unit at three. When \(3\mid x\), \(N=2\bmod3\)
and complementary characters cancel. Otherwise \(N=1\bmod3\)
and the two characters agree. Reducing (1) modulo two on
these selected positions gives the [real divisor bit](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md).
Every selected prime gives one and any marked composite
is a prime times a nontrivial square.

For a physical address \(x=\beta\bmod 2^k,\ \beta=1\bmod4\)
put
\[
 G(q,X)=\sum_{m\ge0,\ r\in\mathbb Z}
 q^{m(m+1)+r^2}X^{(r(r+2m+1)-m(m+1))/2}.
\]
Use \(a=2m+1,\ b=2r\), so \(F=q X^{-1}G(q^4,X^8)\).
The whole answer is the bit
\[
 \boxed{
 [q^{y/2-1} X^{(\beta-1)/4}]
        G(q,X)G(q^3,X^{-3})\quad
                \bmod(2,\ X^{2^{k-2}}-1).}                    \tag{2}
\]
Every product term has \(W(a,b)-3W(c,d)=2\bmod8\)
and gives a positive norm, so no sign or endpoint padding
is needed. The first index ends in at least 55,745,322
ones on the [scheduled law](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md).
Only the optional strike at seven needs any further mask.

## Norm proof and orientation

Put \(\pi_2=\sqrt2,\ \epsilon=1+\sqrt2,\ \xi=x+y\sqrt2\)
and \(\alpha=\epsilon\xi\). This is totally positive with
norm \(N\). Take \(E=\mathbb Q(\sqrt2,\omega)\), where
\(\omega=(-1+\sqrt{-3})/2\). The two quadratic discriminants
8 and \(-3\) are coprime, so
\(\mathcal O_E=\mathbb Z[\sqrt2,\omega]\) and its absolute
discriminant is 576. The Minkowski bound is
\(36/\pi^2<4\), with \(\pi\) the circle constant.
No ideal has norm two or three. The polynomial of \(\omega\)
is irreducible over \(\mathbb F_2\), and that of \(\sqrt2\)
is irreducible over \(\mathbb F_3\). Thus the class number
is one.

Integral ideals of \(E\) of relative norm \(I\) number
\(\sum_{J\mid I}\chi_{-3}(\mathrm nJ)\). Indeed at each
prime ideal of the base away from two and three, the two
roots of the polynomial of \(\omega\) lie in the residue
field just when its size is one modulo three. The local
counts are then the usual split or inert divisor sums.
Each ideal has a generator of relative norm \(\alpha\).
The initial generator has norm differing by a totally
positive unit, a power of \(\epsilon^2\), and multiplication
by the appropriate power of \(\epsilon\) corrects it.
The remaining units of relative norm one have all
conjugates on the unit circle, hence are roots of unity.
There are six. The quadratic subfields exclude \(i\),
and the biquadratic Galois group excludes the cyclic
quartic field of fifth roots.

Reduce modulo \(\pi_2\), with residue field \(\mathbb F_4\).
The six units hit its three nonzero residues twice each.
Keep the two generators \(\gamma\equiv1\bmod\pi_2\).
Write \(\gamma=A+B\omega\) and set
\[
 V=B/\pi_2,\qquad U=\pi_2 A-V,\quad
 \gamma=(U+V\sqrt{-3})/\pi_2,\qquad U^2+3V^2=2\alpha .
\]
In \(A^2-AB+B^2=\alpha\) modulo two the right side is
\(1+\pi_2\). Thus the constant coefficients of \(V,U\)
are both odd and their \(\pi_2\)-coefficients have
opposite parity, since \(A=(U+V)/\pi_2\equiv1\bmod\pi_2\).
Write
\[
 U=a+b+b\pi_2,\qquad V=c-d+c\pi_2 .
\]
For a square \(R+S\pi_2\) use the coordinates
\((R-S,2S-R)\). On these two squares the pairs are
\((L(a,b),W(a,b))\) and \((L(c,d),-W(c,d))\).
On \(2\alpha\) the pair is \((2y,2x)\). Within each
pair the two arguments have opposite parity. Then
\(W=-1\bmod8\) for odd first argument and \(+1\bmod8\)
for even first argument. The equation \(2x=2\bmod8\)
forces \(a,c\) odd and \(b,d\) even. Conversely these
parities give integral \(A,B\) with the required residue.
The independent signs on \(U,V\) preserve the equation
and the residue. Choosing \(a,c>0\) divides the generator
count by four, proving (1). This proof also permits
\(a=c=1\bmod4\) in place of the positive signs.

For a separate enumeration write \(\gamma=A+\epsilon C\)
with \(A,C\in\mathbb Z[\omega]\), using fresh variables.
In the basis \(1,\omega\) let
\(A=(a,b),\ C=(c,d),\ E_0(a,b)=a^2-ab+b^2\). The
relative norm equation becomes
\[
 y=E_0(A)+E_0(C),\qquad
 x=2ac-ad-bc+2bd+E_0(C)-E_0(A).
\]
The two vectors modulo two are distinct and nonzero by
the two parities. Units and conjugation permute the six
ordered pairs transitively, leaving both whole signs.
The replay checks each pair separately against twice (1).

## The full shell and the two factors

Put \(S(q)=F(q,1)\). An odd sum of two squares has one
odd coordinate, hence
\(4S(q)=\vartheta(q)^2-\vartheta(q^2)^2\), with
\(\vartheta(q)=\sum_{j\in\mathbb Z}q^{j^2}\).
The even sums of squares correspond bijectively to twice
a sum of squares by taking the half sum and difference.
For \(E_2(q)=1-24\sum_{n\ge1}\sigma_1(n)q^n\),
\[
 S(q)S(q^3)=
 -\frac{E_2(q^4)-E_2(q^8)-3E_2(q^{12})+3E_2(q^{24})}{24}.
\]
Indeed the two theta squares have character \(\chi_{-4}\),
so the product has weight two and trivial character at
level 24. On the right the anomalous transformation terms
cancel since \(1/4-1/8-3/12+3/24=0\), equivalently a linear
combination of the modular differences
\(E_2(q^d)-2E_2(q^{2d})\) or \(E_2(q^d)-3E_2(q^{3d})\)
with appropriate divisors of the level. The index is 48,
so the Sturm bound is eight. Both expansions through eight
are \(q^4+2q^8\). Comparing divisors at \(t=y/2\) gives
\[
   [q^{2y}]S(q)S(q^3)
       =\sum_{\substack{d\mid t\\2\nmid t/d,\ 3\nmid d}}d
       =2^{j-1}\sigma_1(m)
       \quad (y=2^j m,\ \gcd(m,6)=1).
\]
This agrees with the [other shell](quadratic_line_radius_strip_singular_grid_cmspinoddquad.md)
when \(5\nmid m\). On the complete shell the total exceeds
\(2^{K-1}\). The average at an addressed slot needs an
additional argument.

The individual map \((a,b)\mapsto(L,W)\) is injective
at positive \(a\), by recovery of \(U^2\) and the sign.
Take \(k_0=166490620\) and \(V_0=2^{k_0/2-3}\).
For odd \(0<a<V_0\) and even \(0\le b<V_0\), even
\(3L<6V_0^2\) and \(|W|\le\sqrt2 L\). All terms with
that same first exponent are within the same no-wrap range
at physical depth \(k\ge k_0\), including the reflected
factor. Each list has at least \(2^{166490612}\) terms
after binary reduction and truncation. The compression
in (2) preserves distinctness.

## Mean on one fixed selected slot

Use \(K=166490646,\ h=55745323,\ D=2^h,\ B=2^{20}\)
and \(C\) the odd primorial through \(B\). As in the
[earlier mean proof](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
use the independent uniform draws
\[
 x=x_0+45D^2 v,\qquad y=2^{K+1}-DCu,\quad
 0\le v<2^M,\quad 0\le u<2^U,\quad
 (M,U)=(54999925,108648096).
\]
Fix any selected slot at lags 19 through 22 before the
distance check, strikes or physical sieve. Let \(T(x,y)\)
be the integer in (1). Then
\[
 \boxed{\mathbb ET(x,y)=
   \frac{3\sqrt2}{4}\prod_{p>B}(1-p^{-2})^{-1}
                   +\varepsilon,\qquad |\varepsilon|<2^{-1900}.}       \tag{3}
\]
The product runs over primes. This counts returned
representations with multiplicity. It makes no prime-density
or slot-independence assumption.

### Volume and odd residues

Use
\[
 Q=L(a,b)+3L(c,d),\qquad H=W(a,b)-3W(c,d)
\]
and orient \(a,c=1\bmod4,\ b,d\) even. The real box on
\((H/2,Q/2)\) has widths
\(\Delta_x=45D^2 2^M,\ \Delta_y=DC2^U\), with half-open
intervals starting at the least progression values. Scale
\(c,d\) by \(\sqrt3\), then diagonalize the two opposite
symmetric matrices of \(W\) orthogonally. Both have
eigenvalues \(\pm\sqrt2\). The two planar squared radii
are \(y\pm x/\sqrt2\), both positive, hence the volume
in the original coordinates is
\(\sqrt2\pi^2\Delta_x\Delta_y/3\).

Tile by cubes of side \(DC'T_0\), with \(C'=3C\) and
\(T_0=2^{15000000}\). A displacement within such a cube
changes either physical coordinate by less than
\(256DC'T_0 2^{K/2}\) by expanding the quadratics,
since each coordinate in the original box has absolute
value at most \(2^{K/2+1}\). This is below \(2^{-10402760}\)
of the smaller width. Indeed \(\Delta_y\le\Delta_x\)
by \(C<2^{2B}\), and \(C\) cancels in the ratio.
Both radii remain positive under enlargement by the
[endpoint bounds](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md).
Shrinking and expanding both intervals therefore controls
the volumes of the inner and touching cubes to relative
error below \(2^{-10402750}\).

The odd residue conditions fix \(Q\bmod C,\ H\bmod45\).
Their density is \(W_o/(45C)\) with
\[
              W_o=2\prod_{5\le p\le B}(1-p^{-2}).
\]
For \(p\ge7\) the nonzero prescribed value of \(Q\)
gives \(p^3-p\) points by the four-variable finite-field
quadratic count with square determinant nine. At three
\(Q,H\) depend only on \(a,b\). Each target with both
entries nonzero gives two choices there and nine for
\(c,d\). The gradient of \(H\) is nonzero so the lift
of \(H\) to nine costs one third. At five work over
\(\mathbb F_{25}\) with \(s^2=2\). Then
\[
 Q+H/s=(1-1/s)\big((a+(1+s)b)^2+
                   3((1+s)(c+(1-s)d))^2\big).
\]
The two linear coordinates independently traverse this
field. The target is nonzero because \(Q\ne0\bmod5\),
and \(-3\) is a square there. Factoring into two
linear terms gives 24 choices, as required.

### Binary matches and the last lift

For \(m=2^r,\ r\ge2\), the oriented map
\[
    (a,b)\bmod m\longmapsto (L(a,b),W(a,b))\bmod 2m
\]
is bijective onto \(L=1\bmod4,\ W=-1\bmod8\).
At four the two values of \(b\) separate by \(L\bmod8\).
The next lift by \(m(i,j)\) changes the next bits by
\((i,i+j)\bmod2\). Thus the first pair is uniquely
determined by the second when matching \(Q,H\) to \(2y,2x\)
modulo \(2m\). For \(m=D\) there are \(D^2/8\) matched
low tuples \(r=(a,b,c,d)\).

Inside each cube write a full tuple as \(r+DC't\), now
including the prescribed odd residues in \(r\). Each
coordinate of \(t\) has a consecutive interval of length
\(T_0\). The only remaining constraint is \(H=2x_0\bmod
2D^2\), giving one equation modulo \(D\) whose slope after
dividing by the odd unit \(C'\) is
\[
  g+(D/2)(1,1,1,1),\qquad g=(b-a,a+b,3(c-d),-3(c+d)).
\]
Indeed the quadratic remainder is \((D/2) C'H(t)\),
and \(H(t)\) reduces to the sum of the coordinates modulo
two. The zero frequency gives the binary density
\(1/(8D^3)\). The short intervals require checking the
other frequencies.

### Short-frequency bound

Use the [two-sided integer smoothing](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
with 1,024 convolutions at radius \(T_0/2^{2048}\),
enlarging or shrinking each interval by the total radius
before convolution. The relative mass error is below
\(2^{-2032}\). A nonzero frequency \(\lambda\bmod D\)
has centered vector
\(\eta=\lambda(g+(D/2)\mathbf1)\bmod D\).
If any coordinate exceeds \(L_0=D2^{100000}/T_0\)
in absolute value, the same geometric-sum bound gives
total relative cost below \(2^{-44000000}\).

Otherwise put \(s=\gcd(\lambda,D),\ q=D/s,\ \mu=\lambda/s\)
and \(\eta'=\eta/s=(i,j,k,l)\). Each coordinate is odd,
so \(q\ge T_0/2^{100000}\). Modulo \(q/2\) the last lift
drops out. The matrix of \(W\) squares to twice the
identity, hence
\[
 \begin{aligned}
 P(\eta')&=3L(i,j)+L(k,l)=6\mu^2 Q(r)=0\bmod q/2,\\
 3W(i,j)-W(k,l)&=6\mu^2 H(r)=12\mu^2 x_0\bmod q/2 .
 \end{aligned}
\]
Thus the odd square \(\mu^2\bmod q/8\) is fixed, with
at most 32 choices for \(\mu\bmod q\). Both gradient
blocks have determinants of valuation one, so \(r\bmod q/4\)
is fixed. Its first pair has at most \((4s)^2\) lifts,
each with a unique matched second pair.

For \(n>0\) the count of \(P=n\) is at most
\(17n(1+\log n)^3\). Indeed the sum-of-two-squares count
at \(v>0\) is bounded by \(4\tau(v)\), and at zero is
one. Cauchy bounds the convolution by
\(1+16\sum_{v\le n,\ v>0}\tau_4(v)\) as in the
[previous dual estimate](quadratic_line_radius_strip_singular_grid_cmspinoddgeometry.md).
Sum over positive multiples of \(q/2\) through
\(8(L_0/s)^2\), where \((1+\log n)^3<2^{81}\).
Multiplying by the lift counts and summing over dyadic
\(s\) with \(\sum 1/s<2\) costs less than
\(2^{112} L_0^4/D\) low-tuple and frequency pairs.
Dividing by \(D^2/8\) gives relative error below
\(2^{-3854500}\). All bounds are uniform in the odd
classes and interval phases.

Multiply volume by both densities and divide by \(2^{M+U}\).
The widths cancel the \(45CD^3\) and the remaining
constant is \(\sqrt2\pi^2 W_o/24\). Since
\(\prod_{p\ge5}(1-p^{-2})=9/\pi^2\), this proves (3).

## Output budget and checks

Replacing the tail by the product over **all integers**
above \(B\) bounds it by \(1+1/B\). At lag 21 the
15,817,711 selected positions therefore have between
**16,777,216.06 and 16,777,232.07** expected hits.
Across ten unstruck groups, the 126,541,686 selected
positions give fewer than **134,217,855** expected
hits. A cutoff at \(2^{37}\) returned hits, if each
is counted once, loses less than .000977 by Markov.
Even after this debit, the [conditional 28-answer floor](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
would exceed .52556. Finding those hits within the
6.40904–7.23562 T4-day allowance per answer remains open.
The mean counts integer outputs before parity, including
multiple representations of the same label.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.py)
found 5,856 occupied orientations with 18,108 occurrences.
All 1,962 positions agreed, including 970 negatives,
158 with common factors and 653 rejected at three.
All 555 selected primes gave one, and all 68 marked
composites had the charged form. Ordinary divisor parity
differed at 92 selected positions. All 7,310 bin counts
agreed, including 5,134 zeros. Omitting the reflection
changed 1,326 parities, keeping only nonnegative even
coordinates changed 1,268, and doubling a whole sign
changed 1,296.

All 170 low matches, 2,720 final lifts, 46,309 odd-field
tuples and 256 complete shell counts passed. Omitting
the quadratic correction spoiled 1,360 lifts. Independent
paper checks reproduced the norm orientation, local
counts, volume and dual bound. Initial and expanded runs
used **.16 M4 CPU seconds**, .19 summed wall with peak RSS
20,889,600 bytes. No target powers or fitted ranking.

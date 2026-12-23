# Primitive multiplicity before class reduction

## Protocol · 2026-12-19

For \(N=7\bmod8,\ 5\nmid N\), let \(H=N-20c^2>0\), \(c\ge0\).
Use every \(g^2\mid H\) with \((g,c)=1\), every root \(y^2=-5\bmod R\)
at \(R=H/g^2\), and the odd \(b\bmod2R\) with \(b=2cy\bmod R\).
Predict that the [primitive multiplicity](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
is exactly the number of these roots with the prescribed
[binary class](quadratic_line_radius_strip_singular_grid_cmspintheta.md),
counting collisions and halving at zero cross. Test every coefficient
at all splits for odd lengths 3 through 11, then 13. Compare directly
to rotated words. Test dropping collisions, using all \(g\), dropping
the zero correction and retaining the ordinary bit.

For **every** proper primitive binary form class of discriminant \(-N\),
predict that the sum over all crosses is constant on a single genus
and zero elsewhere. More precisely, take a represented integer \(u\)
prime to \(N\). Require \((u/\ell)=(-5/\ell)\) at each prime of \(N\).
Predict multiplicity \(2^{\omega(N)-1}\) when all tests pass. Compare
with direct enumeration of reduced forms at every \(N=7\bmod8\)
prime to five through 511, then 2047, including both characters at five,
proper powers and nonfundamental discriminants. A missing class or a
wrong weight rejects the conjecture. Test which of the three choices
of root direction in a ternary lattice gives the required odd leading
coefficient. Check the order of its integral symmetry group. Price the
remaining cost of a single trace and of a group. No production powers,
prime search, accelerator or cloud.

## Counting before reduction

Let \(N=7\bmod8,\ 5\nmid N\). Fix **any** primitive positive binary
form \(F\) of discriminant \(-N\), considered up to determinant-one
substitution. For \(c\ge0\) with \(H=N-20c^2>0\) take
\[
     g^2\mid H,\qquad (g,c)=1,\qquad R=H/g^2,\qquad
     y^2=-5\bmod R .
\]
For each such root let \(b\) be the odd lift of \(2cy\bmod R\)
modulo \(2R\). Form
\[
        F_{g,y,c}=[R,b,C],\qquad C=(b^2+N)/(4R).
\]
Here \(R=3\bmod4\) and \(C\) is integral. Count one for each
root whose form is properly equivalent to \(F\), **including
repeated images**. At \(c=0\) divide the count by two.
Denote this coefficient by \(P_F(c)\).

For the [dyadic split](quadratic_line_radius_strip_singular_grid_cmspintheta.md)
take \(F=[2^q,-z,2^p]\) with the signed convention at \(q=1\).
Then \(P_F(c)\) is exactly the primitive word count at the indicated
cross. There is no need to recover either short label or to compute
a multiplicity after reduction. In particular, reduced forms alone
suffice for the comparison.

To see the local mechanism, let \(g=\gcd(t,s)\) in a solution
\(F(t,s)=H\). If a prime divides both \(g,c\), it divides \(J\)
and is absent from \(D_1\), so [primitive multiplicity](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
vanishes. Otherwise let \(L=\gcd(N,c)=\gcd(R,c)\).
The positive part of the primitive formula requires \(J=G\),
equivalently \(G=L\) by the completed squares there. Use a
determinant-one basis with columns \((t/g,s/g),(r,k)\) giving
\([R,b,C]\). Then
\[
       2^p=Rr^2-br(t/g)+C(t/g)^2,\qquad
       4C-g^2=(b^2+20c^2)/R .
\]
When \(G=L\) the gradient of \(F\) at \((t,s)\) is divisible
by \(L\), so \(L\mid b\). Since \(t\) is a unit there, \(L\mid D_1\)
now gives \(L\mid4C-g^2\). Conversely \(RL\mid b^2+20c^2\)
implies \(L\mid b\) as \(L^2\mid RL\). The same identity gives
\(L\mid D_1\), hence \(G=L\). Thus the required lift of the
congruence is exactly
\[
                         RL\mid b^2+20c^2 .                   \tag{1}
\]
Every \(b\) produced by the root map satisfies (1). Its form is
primitive, since a prime dividing \(R,b\) must divide \(c\) and
then \(4C=g^2\) modulo that prime.

Conversely, at \(\ell^e\parallel R\) put \(j=v_\ell(c)\).
For \(j<e\), (1) permits division by \(\ell^{2j}\), giving
a root of minus five modulo \(\ell^{e-j}\) by dividing \(b\)
by \(2c\) after cancelling \(\ell^j\). This root lifts uniquely
through \(e\), since \(\ell\nmid10\). For \(j\ge e\) the image
is zero modulo \(\ell^e\), with \(1+(-5/\ell)\) possible roots.
These are exactly the primes of \(L\) absent from \(N/L\).
The number of preimages is therefore the primitive product.
At zero cross \(g=1\), the one image is
\([N,N,(N+1)/4]\), principal since it represents one at
\((1,-2)\). The roots pair freely by sign before halving.

## The sum in every proper class

If \(u\) is any integer represented by \(F\) and coprime to \(N\),
then
\[
 \boxed{\displaystyle
 \sum_{0\le c<\sqrt{N/20}}P_F(c)=
 2^{\omega(N)-1}
 \prod_{\ell\mid N}\left[\left(\frac{u}{\ell}\right)
                         =\left(\frac{-5}{\ell}\right)\right].}      \tag{2}
\]
Products over \(\ell\) use distinct primes. The tests are independent
of \(u\), because at each such prime a primitive binary form of
discriminant \(-N\) reduces to a nonzero multiple of a linear square.
One can take the value on \((1,j)\) with \(j\) chosen by the Chinese
remainder theorem to avoid its zeros. For \(N\) a nonsquare at
five the class set is one genus. For \(N\) a square at five
the root list is empty, since \(R=3\bmod4\) and
\((-5/R)=-(R/5)=-1\). Equation (2) handles either case.

### The ternary lattice

Use the integral lattice
\[
 \mathcal L=\{(t,a,b)\in\mathbb Z^3:a=b\bmod4,\ t=a\bmod2\},
       \qquad Q=(2t^2+a^2+5b^2)/8 .
\]
Use the bilinear pairing with squared length \(2Q\).
In the basis \((1,1,1),(2,0,0),(1,-3,1)\) the Gram matrix is
\[
                      \begin{pmatrix}2&1&1\\1&2&1\\1&1&4\end{pmatrix}.
\]
It is the unique positive even ternary lattice of determinant ten.
Indeed Minkowski's convex body theorem on a ball of radius two
gives a vector of squared length two. Project off this primitive
root. The projected rank-two lattice has Gram determinant five.
A disk of squared radius three has area greater than \(4\sqrt5\).
Lift the resulting nonzero vector with squared length increased
by at most \(1/2\) by adding a multiple of the first root.
This gives a second independent root.

After a sign choice these roots span \(A_1^2\) or \(A_2\).
Neither has a proper integral even extension in its plane, by
the nonzero discriminant norms \(1/2,1\) or \(2/3\) modulo two.
If \(w\) generates the perpendicular line, the index \(m\)
over the orthogonal sum divides the exponent of the plane's
discriminant group and \(w^2=10m^2/\det(\text{plane})\).
Indeed each projection of the added cosets to the two discriminant
groups is injective by primitivity, and the line group is cyclic.
For \(A_1^2\) this forces \(m=2,w^2=10\), with no even glue
since \(10/4+1/2\) and \(10/4+1\) both fail. For \(A_2\) it
forces \(m=3,w^2=30\). The unique glue up to sign works since
\(2/3+30/9=4\).

The six roots are the three axes represented by
\((2,0,0),(1,1,1),(-1,1,1)\) and their negatives. They form
\(A_2\), with perpendicular vector \((0,-10,2)\).
The twelve symmetries of the hexagon extend uniquely,
using the sign on the perpendicular line that acts compatibly
on the order-three glue. Hence the full group has size twelve
and acts transitively on the three unoriented root axes.

### Primitive embeddings

Take the binary lattice of \(F\) with its basis fixed. A primitive
embedding into \(\mathcal L\) has rank-one perpendicular complement.
The order of its discriminant group on the binary side is \(N\)
and this group is cyclic by primitivity of the form. As above
the index \(m\) of the orthogonal sum divides \(N\), and the
perpendicular generator \(w\) has \(w^2=10m^2/N\).
Also \(m\mid w^2\) by the other injection. Thus \(N\mid 10m\)
and \(m=N\), since \((10,N)=1\).

In a basis giving \([u,B,C_0]\) with \(u\) prime to \(N\),
the vector \((-B,2u)/N\) generates the binary discriminant
group with squared length \(2u/N\). The added cosets identify
this generator with \(j w/N\). The sum of their squared
lengths must be even, precisely
\[
                           u+5j^2=0\bmod N .
\]
Each solution is a unit and defines an even overlattice with
both summands primitive. All are isometric to \(\mathcal L\)
by uniqueness. There are zero solutions if any local test in
(2) fails, otherwise \(2^{\omega(N)}\) by lifting. The choice
of sign of \(w\) identifies \(j,-j\). Since the binary domain
is marked, these are all the identifications up to target
isometry. Each orbit has size twelve, as a target symmetry
fixing the plane pointwise would have to fix the glue and
therefore \(w\) too. The total embedding count in the successful
case is \(12\cdot2^{\omega(N)-1}\).

### Matching the roots to the embeddings

Select one axis \(e=(2,0,0)\). The pairing with \(e\) reads
the first coordinate \(t\). For an embedded plane choose an
oriented basis \(v_1,v_2\) with \(t(v_1)=0,\ t(v_2)=g>0\)
and with middle coefficient in \((-R,R]\), \(R=Q(v_1)\).
Exactly one third of the embeddings have **odd** \(R\).
Indeed modulo two the plane is nonsingular and hyperbolic
since its Gram determinant is seven modulo eight. The three
root axes project to its three distinct nonzero vectors.
To see this, both the root plane and the embedded plane
map bijectively onto the quotient by the radical of the
ambient bilinear pairing. The functional of each axis on
the plane is nonzero, so \(g\) is odd. The line of its
kernel modulo two is spanned by the projection of that
axis, since the pairing is alternating. Just one of the
three nonzero vectors in a hyperbolic plane has odd quadratic
value. Transitivity gives the fraction for the specified axis.

In the odd case write \(v_1=(0,2a,2b_1), v_2=(g,x,d)\).
The relations are
\[
 a^2+5b_1^2=2R,\quad ax+5b_1d=2b,\quad
 ad-b_1x=4s,\quad N=Rg^2+20s^2 .
\]
Both \(a,b_1\) are odd. Since \(x=d\bmod4\) are odd and
\(b\) is odd, \(a=b_1\bmod4\), which gives the stated factor
four in the cross. The plane is primitive exactly when
\((a,b_1)=1\) and \((g,s)=1\), by its three two-row minors
at odd primes. The odd Gram determinant ensures primitivity
at two. Put \(c=|s|\).

For \(c>0\) send this basis to the root
\(y=-\operatorname{sgn}(s)a/b_1\bmod R\). The denominator
is invertible by primitivity, and the dot and cross give
\(b=2cy\bmod R\). Conversely each root of minus five gives
one primitive pair \(a,b_1\) up to simultaneous sign with a
specified ratio \(a/b_1\). This follows from the
[norm ideal construction](quadratic_line_radius_strip_singular_grid_cmappell.md)
by taking the ideal \((R,\theta-a/b_1)\) with the given
residue and multiplying by the prime above two to generate
\(a-b_1\theta\). The quotient is cyclic of order \(R\)
before that multiplication, so the generator is primitive
at odd primes. Conjugating gives the opposite ratio. Of these
ratios exactly one has \(a=b_1\bmod4\), which fixes the sign
of \(s\). Then
\[
                 x+d\theta=(a+b_1\theta)(b+2s\theta)/R .
\]
Both coordinates are integral by the root congruence and
odd by the norm \(8C-2g^2\); the cross gives \(x=d\bmod4\).
This constructs the embedding. At \(c=0\) exactly one of
the two opposite ratios is used, giving the halved count.

For each matched form the domain basis can be chosen in
exactly two ways, since its proper automorphisms are the
two signs at discriminant \(-N\le-7\). There are also two
simultaneous signs on the norm pair. Thus each unit of
the corrected root count gives four marked embeddings
with odd \(R\). Dividing the total first by three and
then by four proves (2).

## Replay and consequence for the search

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinclass.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinclass.py)
matched 541 classes on 51 initial discriminants and 3,945 classes
on 154 fresh ones. Of these 205 discriminants, 29 were nonfundamental
and 102 were residues at five. Total mass 1,851 occupied 1,229
classes. Ignoring individual local signs would have filled 622
additional classes among the nonsquares at five. There were
94 extra roots with the same positive-cross image and 104 roots
forbidden by shared content. Zero-cross division removed 125
extra terms. All six roots, twelve symmetries and 18 ordered
hyperbolic basis pairs modulo two passed. Independent paper
review supplied the lattice uniqueness and checked the sign
and local lifting arguments.

At all signed splits through length thirteen, 22,191 coefficients
agreed with 642 direct word pairs, of which 613 were primitive.
The positive-cross map had 146 extra equal images. The first replay
charged 39,088,691 small root trials including rejected inputs.
An alternate replay supplied the roots by enumerating coprime
positive odd \(a,v\) with \(2R=a^2+5v^2\le65536,\ 5\nmid R\),
inserting \(\pm a/v\bmod R\) at each modulus. These 7,776 distinct
roots at 2,147 moduli reproduced all counts. The added ordinary
control changed 29 coefficient bits. The two runs used 1.17 and
.08 M4 CPU seconds, **1.25 seconds** total, 1.27 summed wall,
peak RSS 20,103,168 bytes. No production powers, cloud, GPU or training.

For any prime \(N\) selected by the schedule, every single
proper class contributes exactly once. For a composite with
at least two distinct prime factors every class contributes
evenly. The [depth bound](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
rules out proper powers. Thus **any one prescribed class**
per trace has the desired parity, and the choice may depend
on the trace. One may also use a set of classes whose size
is odd on every selected prime. The dyadic splits supply
just some of the permitted classes. For the actual splits,
\(u=2^q\) is a square at every prime of \(N\), by
\(z^2=2^{n+2}\bmod N\) with \(n\) odd. Evaluating the local
product in (2) directly requires the prime support of \(N\).
The other implementation still visits over \(2^{166490632}\)
cross coordinates per trace before root generation. Neither
method currently meets the [24-answer price](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
A useful next question is whether a whole set of classes with
the required odd size can be recognized and summed over \(c\)
by a short congruence calculation.

# Which signed symmetries can move the exceptional pair?

Changing the twist of the [signed diffusion sum](proth_diffusion_signed.md)
moves the two exceptional residues at a prime to **the known pair
\(1,-1\)**. They give the same contribution at every composite.
Any additional exceptional residue gives a proper factor with one gcd.

There is a constraint on using more transformations to cancel the
unknown pairs. At a squarefree input surviving the
[trial cutoff](proth_eta_shift_extract.md), any rational permutation
of degree at most 32,767 preserving each signed value on its support
either keeps every opposite pair of exceptional roots in place or
reveals a proper factor at the known input 1. This applies to
arbitrarily long compositions of such generators. The result concerns
pointwise sign preservation. An unsigned degree-five example below
can move the original pair. [Replay](proth_diffusion_symmetry.py)

## Twists with a known representative

Let \(n=17\bmod24\), \(\chi\) be its Jacobi symbol, and
\(S_n(z)=\sum_x\chi(f_z(x))\) with \(f_z=x(zx^2-1)\). For a unit
\(z\), work on the support where \(f_z\) is also a unit. The four
maps \(x,-x,1/(zx),-1/(zx)\) preserve the sign since
\(\chi(-1)=1\) and
\[
          f_z(1/(zx))=-f_z(x)/(z^2x^4).
\]
Negation has no fixed point there, and the fixed points of
\(1/(zx)\) are excluded. The remaining involution fixes precisely
\(zx^2=-1\). All other orbits have size four. Consequently
\[
        S_n(z)=\#\{x:zx^2=-1\bmod n\}\pmod4.
\]
The [twist identity](proth_diffusion_signed.md) gives
\(S_n(-1)=S_n(1)\bmod4\). More generally a supplied exceptional
root \(u\) forces \(z=-u^{-2}\), and substituting \(x=us\) gives
\(S_n(z)=\chi(u)S_n(-1)\) exactly.

Thus all known-root versions reduce to counting \(x^2=1\).
There are \(2^{\omega(n)}\) roots by CRT, since each odd prime
power has precisely the roots \(1,-1\). The known pair contributes
two modulo four. Every other root \(x\) gives \(1<\gcd(x-1,n)<n\)
by selecting a nonempty proper subset of the prime powers. The
[target progression](proth_eta_shift_extract.md) excludes proper
prime powers.

## All projective symmetries of the original support

At each prime \(q\mid n\), the original support in the projective
line omits \(0,\infty,1,-1\). A Möbius permutation of the support
permutes those four points. Their cross-ratio takes exactly the
three values \(-1,2,1/2\) under reordering since \(q>3\). Exactly
eight permutations preserve a chosen cross-ratio. A projective map
is fixed by the first three images, so the following eight maps
exhaust the possibilities:
\[
       r^j,\quad r^j s,\qquad r(x)=(x-1)/(x+1),\quad
       s(x)=-x,\qquad 0\le j<4 .
\]
They form a dihedral group. For \(f=x^3-x\), \(f(r(x))=-4f(x)/(x+1)^4\);
hence the global Jacobi signs agree. Since \(r^2(x)=-1/x\), every
nonidentity rotation fixes exactly \(x^2=-1\). The two reflections
with supported fixed points give \((x-1)^2=2\) or \((x+1)^2=2\).
Those points have orbits of size four. Only the size-two orbits
of \(x^2=-1\) contribute modulo four.

Over \(\mathbf Z/n\), consider an invertible projective matrix
\(M\) preserving this support. At each prime it reduces to one of
the eight maps by CRT and reduction. For each canonical matrix
\(C\), take the gcd of \(n\) with the six two-by-two minors of
the two rows formed by flattening \(M,C\). A prime divides this gcd
exactly when the reductions agree projectively. A gcd of \(n\)
means the original matrices agree projectively modulo \(n\), since
\(C\) has an entry \(1\) or \(-1\) and both determinants are units.
Otherwise one of the eight gcds is a proper factor. This also
covers nontrivial lifts at repeated prime factors.

Even without the sign hypothesis, if a degree-\(d\) rational
permutation \(R\) on the original prime support satisfies
\(R^{\circ4}=x\) there and \(d^4+1<p-3\), the identity holds as
rational functions by the polynomial root bound. Degrees multiply
under composition, forcing \(d=1\).

## A degree bound independent of the order of a signed permutation

Use \(F_c(x)=x^3+cx\) with \(c=-1\) for the original sum and
\(c=1\) for the known-root twist. A fixed overall minus sign is
irrelevant. Let \(q>3\) be prime. Suppose a rational map
\(R=A/B\) of degree \(d\) permutes the support over \(\mathbf F_q\),
with the sign ratio \(\chi_q(F_c(R))/\chi_q(F_c)\) a constant
\(\epsilon=\pm1\) there. Assume
\[
                         (4d+2)\sqrt q<q-3.
\]
Then \(R\) preserves the supported set \(x^2=c\).

To prove this, the polynomial
\[
         G=F_c(x) A B (A^2+cB^2)
\]
has degree at most \(4d+3\). Its quadratic character is \(\epsilon\)
on the support and zero elsewhere. The Weil bound for a multiplicative
character sum would give absolute sum at most \((4d+2)\sqrt q\)
unless \(G\) is a constant times a square. Thus
\(F_c(R)=a H^2 F_c(x)\) with \(a\) a nonzero scalar and \(H\)
rational, \(\chi_q(a)=\epsilon\). This lifts \(R\) to the map
\[
       (x,y)\longmapsto(R(x),H(x)y),\qquad
       E:y^2=F_c(x)\longrightarrow E':a y^2=F_c(x).
\]
It extends over the smooth projective curves. By the elliptic-curve
morphism theorem the map is a homomorphism \(\gamma\) followed by
translation by the image of the origin. Commutation with negation
makes that image a point of order dividing two.

Write \(T=(0,0)\). The doubling formula on both curves gives
\[
                  x(2P)=\frac{(x(P)^2-c)^2}{4F_c(x(P))}.
\]
Hence \(x^2=c\) on the support is precisely the projection of
\(2P=T\), allowing points over the algebraic closure. We show
\(\gamma(T)\in\{O,T\}\).

* If \(q=3\bmod4\), the original set \(x^2=-1\) is empty.
  For \(c=1\), the only nonzero rational two-torsion point on
  \(E'\) is \(T\).
* If \(q=1\bmod4\), the support has size \(q-3=2\bmod4\).
  Negation pairs equal signs, so the signed sum is two modulo four.
  Permuting the support cannot reverse every sign. Thus \(a\) is
  a square, identifying \(E'\) with \(E\) by scaling \(y\).
  Every endomorphism over \(\mathbf F_q\) commutes with
  \(\iota(x,y)=(-x,iy)\), where \(i^2=-1\). This automorphism
  fixes just \(O,T\), giving the claim.

For the last commutation assertion choose an odd prime
\(\ell\ne q\) with \(q\) nonsquare modulo \(\ell\). One can take
\(\ell=3\) when \(q=17\bmod24\). In general choose an odd
nonsquare representative modulo \(q\), factor it, and use quadratic
reciprocity on a nonsquare prime factor. The action on the
\(\ell\)-adic Tate module is faithful since a nonzero endomorphism
has finite kernel. Frobenius has determinant \(q\) by the Weil
pairing, hence is nonscalar on this two-dimensional space. All
endomorphisms defined over the base field commute with Frobenius,
whose matrix centralizer is commutative. This proves the assertion.

Doubling kills the translation. If \(\gamma(T)=O\), every point
over a supported \(x^2=c\) maps to a branch point, contrary to
support preservation whenever this set is nonempty. Thus the
exceptional set is preserved. At a prize-size prime
\(p>2^{332192808}\), moving the pair with a pointwise sign-preserving
rational permutation requires \(d\ge2^{166096402}\). This bounds
the formal degree and hence the depth of a binary arithmetic circuit
representing that rational function, since each layer at most
doubles degree.

## What a composite generator can do

Let \(n\) be squarefree. A rational permutation on the support of
\(F_1\) with denominator everywhere invertible there induces a
permutation on each prime component. If the global Jacobi sign is
preserved, each local sign ratio is constant by varying one CRT
coordinate at a time. The degree inequality holds for
\(d\le32767,\ q>2^{34}\). Therefore the map acts on each local
pair \(1,-1\) by a fixed sign. On the entire set of roots of one
its action is exactly
\[
                             x\longmapsto R(1)x.
\]
If \(R(1)=\pm1\), every opposite pair is preserved. Otherwise the
generator itself supplies a proper gcd. At \(1241=17\cdot73\),
\(R(x)=1021x\) preserves all signs and exchanges the two opposite
pairs. Indeed \(\gcd(1021-1,1241)=17\).

## Unsigned maps and small targets

At \(p=17\), \(R(x)=x^5-5x^3+5x\) permutes the original support
and sends the exceptional root 4 to 10. This Dickson polynomial
changes individual signs. More generally if any rational permutation
of the original support sends a root \(i^2=-1\) to a known fraction
\(u/v\), reduce \(vA-uB\) modulo \(x^2+1\) to \(a+bx\).
Then \(b\ne0\bmod p\), since otherwise both roots would have the
same image. It follows that \(i=-a/b\bmod p\).

If the degree is \(d\), the integer coefficients have height
\(\le H\), and \(|u|,|v|\le B_0\), then
\[
                    p\le a^2+b^2\le8(d+1)^2 H^2 B_0^2.
\]
The first inequality follows by divisibility and the second by
bounding the alternating sums defining \(a,b\). This also covers
rational changes of coordinates. Over a composite admitting roots
of minus one at two or more distinct prime factors, two different
CRT roots agree at one prime \(q\). Their images still agree there.
They cannot both be distinct fractions of height \(B_0\) with unit
denominators when \(2B_0^2<q\), by cross multiplication.

## Exhaustive controls

The replay enumerated 280,920 projective maps at primes 5 through
43. Each prime gave exactly eight support symmetries. At moduli
425 and 833 it tested every projective lift of the local symmetries.
Each gave eight global maps, with 7,992 and 21,944 factor recoveries
respectively. Across 85 moduli \(17\bmod24\) below 2,048 there
were 84, 66 and 8,086 original orbits of sizes two, four and eight.
The twist gave 38 inputs with two exceptional roots, 43 with four
and four with eight. Every extra root gave a proper factor.

A higher-degree signed control is the tripling map
\[
       x\left(\frac{x^4-6cx^2-3}{3x^4+6cx^2-1}\right)^2 .
\]
At primes \(17\bmod24\) its denominator has no root since the
quadratic in \(x^2\) has discriminant 48. Thus neither the curve
nor its quadratic twist has a rational point of order three,
so tripling permutes both groups and their projected support.
It fixes every \(x^2=c\) individually. All 266,852 supported inputs
on the two curves for 71 primes through 4,095 passed. For the 34
primes in this sample with \(5\) coprime to \(p^2-1\), the Dickson
polynomial permuted the support and moved the exceptional pair in
each case, changing 30,456 signs in total.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_symmetry.py
~~~

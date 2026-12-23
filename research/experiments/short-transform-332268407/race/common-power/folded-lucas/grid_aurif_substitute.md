# Exact factor degrees under power substitutions

For the signed Aurifeuillean grid, the [existing algebraic screen](grid_aurif_quintic.md#rejecting-reducible-parameters-before-exponentiation)
already detects **every factorization over the rationals obtained by a monomial substitution**.
The [level-five grid](grid_aurif_tower.md#screening-the-grid) has 14,088,848
signed entries after that screen. Further substitutions of this form
eliminate **zero** of them. Divisibility by a fixed prime in particular
residue classes is a separate screen.

## Degree formula

Write \(f(T)=25T^4+25T^3+15T^2+5T+1\). Let \(A,B\) be integers,
\(\sigma\in\{-1,1\}\), and \(d\ge1\). Remove all factors of 5 from
\(\gcd(A,2B+1,d)\) to obtain \(g\), and put \(D=d/g\). Then
\[
 f(\sigma 2^A5^B Z^d)
\]
has exactly one irreducible rational factor for each \(t\mid g\),
with degree \(4D\varphi(t)\). In particular it is irreducible when
\(g=1\), even when \(d\) contains arbitrarily large powers of 2 and 5.

For several Laurent variables, replace \(Z^d\) by
\(\prod_i Z_i^{e_i}\) with some \(e_i\ne0\). The criterion is the same
with \(d=\gcd_i |e_i|\). A primitive exponent vector extends to an
integer lattice basis, so an invertible monomial change of variables
reduces this to one variable. Adjoining the other independent variables
and their inverses preserves irreducibility. The degree formula is in
the reduced variable. This covers in particular grids defined by affine
progressions in the exponents, with the variable powers of 2 and 5
treated as formal multiplicative parameters.

## Proof

Take a primitive fifth root \(\zeta\) and
\(s=\zeta+\zeta^{-1}-\zeta^2-\zeta^{-2}\) so \(s^2=5\).
The four images of \(1+s\zeta T\) under the embeddings of
\(K=\mathbf Q(\zeta)\) multiply to \(f(T)\) by expansion. Thus one root in the
variable \(Z^d\) is
\[
 \beta=-\sigma\,2^{-A}s^{-(2B+1)}\zeta^{-1}.
\]
It generates \(K\), since a rational multiple of \(\beta^2\) is
\(\zeta^{-2}\). The other three roots are its distinct conjugates.

Choose \(v g\equiv1\bmod5\), put
\(U=A/g,\ V=(2B+1)/g\), and set
\(\gamma=-\sigma\,2^{-U}s^{-V}\zeta^{-v}\). Since \(g\) is odd,
\(\gamma^g=\beta\). Every solution to \(Z^d=\beta\) satisfies
\(Z^D=\alpha=\gamma\xi\) for a root of unity \(\xi\) of exact order
\(t\mid g\). Write \(L=K(\xi)=\mathbf Q(\zeta_{5t})\).
Here \(t\) is odd and prime to 5. In particular \([L:\mathbf Q]=4\varphi(t)\).

For every prime \(p\mid D\), neither \(\alpha\) nor \(-\alpha\) is
a \(p\)-th power in \(L\).

* At primes over 2 and 5, the normalized integer valuations are
  \(-U\) and \(-2V\) respectively. Indeed 2 is unramified in \(L\)
  and 5 has ramification index 4 by cyclotomic ramification. For odd
  \(p\ne5\), divisibility of both valuations by \(p\) would imply
  \(p\mid\gcd(U,V,D)\), contradicting removal of the entire non-5
  part of the gcd.
* For \(p=5\), those divisibilities would leave a primitive fifth
  root as a fifth power after removing the rational, \(s\), sign
  and \(\xi\) contributions. This requires a primitive 25th root
  in \(L\), impossible since adjoining it increases the degree by 5.
* For \(p=2\), \(U\) must be even. All roots of unity of odd order are
  squares in \(L\), and \(V\) is odd. Thus one of \(s,-s\) would be
  a square in \(L\). Adjoining \(i\) would then put the positive
  fourth root of 5 in an abelian extension of the rationals. This
  is impossible because \(\mathbf Q(\sqrt[4]{5})\) is real and
  misses the nonreal conjugates of the Eisenstein polynomial
  \(x^4-5\), whereas every subfield of an abelian extension is Galois.

These exclusions give irreducibility of \(Z^D-\alpha\) over \(L\)
by successively adjoining roots of prime degree. For clarity, suppose
\(Z^m-\alpha\) is irreducible and \(mp\mid D\), starting at \(m=1\).
A root \(y\) has norm \((-1)^{m+1}\alpha\) down to \(L\), so \(y\)
cannot be a \(p\)-th power in \(L(y)\). If a \(p\)-th root of \(y\)
had degree \(r<p\) over \(L(y)\), its norm raised to \(p\) would be
\(y^r\). Since \(\gcd(r,p)=1\), this would make \(y\) a \(p\)-th
power. The full degree therefore grows by \(p\) at each step.

A root \(z\) of \(Z^D-\alpha\) contains \(K\) in \(\mathbf Q(z)\)
via \(z^d=\beta\), and then \(\xi=z^D/\gamma\) gives the rest of
\(L\). Its absolute degree is \(4D\varphi(t)\). Under conjugacy,
\(\gamma\) travels with \(\beta\) because \(\gamma\in K=\mathbf Q(\beta)\),
and the order of \(\xi\) is preserved. There are exactly
\(4D\varphi(t)\) roots of this type across the four conjugates of
\(\beta\), giving precisely one irreducible factor. Summing over \(t\)
accounts for all \(4d\) roots.

## Applying the formula to a point

If \(2^a5^b=2^A5^B z^d\) for a nonzero rational \(z\), its valuations
give \(a\equiv A,\ b\equiv B\bmod d\). Thus the \(g\) above divides
the non-5 part \(G\) of \(\gcd(a,2b+1)\). The same argument applies
with several rational monomial parameters. Conversely the choice
\[
 d=G,\quad A=0,\quad B=(G-1)/2,\quad
 z=2^{a/G}5^{((2b+1)/G-1)/2}
\]
attains \(g=G\) for \(a,b\ge0\). If \(G>1\), the \(t=1\) factor
specializes to the proper divisor \(f(\sigma(G/5)z)\), with
\((G/5)\) the Legendre symbol, by the signed norm identity.

On the level-five grid,
\(\gcd(625a,2(625b+312)+1)=625\gcd(a,2b+1)\).
Removing all 5s leaves exactly the earlier test. For the entire
one-variable level-five polynomial \(f(\sigma5^{312}Z^{625})\)
the formula gives one irreducible factor of degree 2500. This still
allows individual composite values under specialization.

## Checks

The [control script](grid_aurif_substitute.py) used Python 3.12
and python-flint 0.9.0 with one thread. Independent polynomial
factorization agreed on 360 signed examples up to degree 108.
There were 258 irreducible polynomials, 94 with two factors, six
with three, and two with four. The script also checked the proper
divisor formula on 696 signed points with \(0\le a\le64,\ 0\le b\le32\).
A local run used 0.18 CPU seconds. The degree-2500 conclusion follows
from the proof.

# A strong CM witness for each all-plus height

Use the [all-plus sequence](../plus-spectrum/proof.md). Every candidate
comes with a cubic root of unity and a point on the fixed elliptic curve
\(E:y^2=x^3+8\). A prime must send this point to a specific point of
order two by an explicit endomorphism. The same data give a route to
a deterministic certificate when a suitable large prime factor of
the predicted curve order is known.

## Two small coordinates

Set \(U_0=0,\ U_1=1,\ U_{i+2}=U_{i+1}-2U_i\) and
\[
 C=U_{h+2},\qquad D=U_{h+1}.
\]
The pair starts at \((1,1)\), updates to \((C-2D,C)\), and consists
of coprime odd integers. Directly,
\[
 C^2-CD+2D^2=2^{h+1},\quad X_h=(C-D)^2+D^2,\quad
 U_{2h+3}=C^2-2D^2 .
\]
The first identity doubles under the update. The second follows by
substitution in the recurrence for \(X_h\), and the third is Lucas
doubling. Hence
\[
 N=N_h=C^4+2C^2D^2+4D^4,\qquad
 w=C^2/(2D^2)\pmod N,\qquad w^2+w+1=0\pmod N.
\]
The denominator is a unit. Also \(N\equiv7\bmod16\) and \(3\nmid N\).

Let \(\omega\) be a formal primitive cubic root of unity, acting on
\(E\) by \((x,y)\mapsto(wx,y)\) over the residue ring. Choose
\(\eta\in\{1,-1\}\) with \(C^2+D^2\equiv\eta\bmod3\), and put
\[
 \pi=\eta(C^2-2D^2\omega),\qquad
 \alpha=(\pi-1)/2=A+B\omega,\quad
 A=(\eta C^2-1)/2,\quad B=-\eta D^2.
\]

## A necessary equality including the sign

For prime \(N\) one has
\[
 \boxed{\displaystyle [\alpha](2,4)=(-2,0)\quad\text{on }E(\mathbf F_N).}
\]
A nonmatching endpoint or a proper factor from a failed inversion
proves compositeness. The test needs no order factorization.

First, \(\pi\) has norm \(N\), so the associated isogeny has degree
\(N\). Here the degree on the Eisenstein endomorphism ring is the
ordinary quadratic norm, since the dual of \(\omega\) is \(\omega^2\).
Its action on differentials is zero by \(C^2-2D^2w=0\).
It is therefore the \(N\)-power Frobenius followed by a curve
automorphism. The congruences \(\pi\equiv1\bmod2\) and
\(\pi\equiv1\bmod(1-\omega)\) make it the identity on \(E[2]\)
and on \(\ker(1-\omega)\). All these points are rational. In fact
the three nontrivial 2-torsion points have abscissae \(-2,-2w,-2w^2\),
and the points \((0,\pm2\sqrt2)\) exist since
\(X_h/2^{h+1}\) is a square root of 2 modulo \(N\).
The only one of the six automorphisms fixing both groups pointwise
is the identity. Thus \(\pi\) is Frobenius.

Take any half \(Q\) of \(P=(2,4)\). In the halving formula the three
radicals \(r_i^2=x(P)-e_i\) at the listed roots are square roots of
\(4,-2w^2,-2w\). The first is rational. The other two change sign
under Frobenius since \(2\) and \(w\) are squares and \(-1\) is a
nonsquare. Changing these two signs adds \(T=(-2,0)\) to \(Q\).
For example choose \(r_1r_2r_3=-y(P)\). The abscissa of \(Q\)
satisfies \(x(Q)-e_1=(r_1+r_2)(r_1+r_3)\). After both sign changes
the product of the old and new differences is
\((e_1-e_2)(e_1-e_3)\), the translation formula for \(T\).
Both points double to \(P\), which resolves the remaining sign
because \(P\ne-P\). It follows that
\((\pi-1)Q=T\), giving the boxed equality.

For an abscissa-only preliminary check write \(x([j]P)=X_j/Z_j\),
including \(Z_j=0\) for infinity. Translating by \(T\) gives
\[
 (X_A+2Z_A)(wX_B+2Z_B)=12 Z_A Z_B\pmod N .
\]
The full endpoint test also checks the sign. The [program](check.py)
uses simultaneous binary multiplication for \([A]P+[B]\omega P\).

## What an actual certificate requires

The predicted order is
\[
 M=\operatorname{Norm}(\pi-1)=N+1-2\eta(C^2+D^2)
   =(C^2+D^2-\eta)^2+3D^4=4\operatorname{Norm}(\alpha).
\]
It equals \(\#E(\mathbf F_N)\) for prime \(N\), and \(M\equiv12\bmod24\)
at every height. The prime examples \(h=2,5\) have orders 84 and
7500 with gcd 12, so no larger fixed divisor works for all primes.
The common integer content of the two coordinates of \(\alpha\) is
\(g=\gcd((C^2-\eta)/2,D^2)\).
One has \(\gcd(C^2-\eta,D)=\gcd(2^{h+1}-\eta,D)\).
For \(2\le h\le1000\), the content was one at 563 heights and its
largest bit length was 89 at \(h=839\).

If a known prime \(\ell\mid M\) exceeds \((N^{1/4}+1)^2\), compute
\(R=[M/\ell]P\). Require \(R\) finite at every prime factor of \(N\)
and \([\ell]R=O\). The latter follows from the boxed equality, since
\([\pi-1]P=O\), and can also be checked directly. Each prime
\(q\mid N\) then has \(\#E(\mathbf F_q)\ge\ell\).
Hasse's bound excludes \(q\le\sqrt N\), proving primality.
This requires a nonsingular curve modulo each factor, automatic
because \(N\) is coprime to 6. In affine arithmetic a finite point is
valid across all factors when every inversion used is by a unit.

The controls factored only small example orders. They produced
three certificates, with the large factors independently checked.

| \(h\) | \(N\) | \(\ell\) | \(M/\ell\) |
| ---: | ---: | ---: | ---: |
| 9 | 466,423 | 38,977 | 12 |
| 12 | 68,591,527 | 816,763 | 84 |
| 16 | 22,687,744,999 | 20,776,471 | 1,092 |

Across \(2\le h\le180\) the strong test accepted all 11 primes.
It exposed proper factors on 125 composites and endpoint mismatches
on 43 more. FLINT independently checked primality. At the single
local factor 7, 285 of the 570 heights with that factor through
1000 satisfied the equality modulo 7. Thus a local equality can hold
on a composite input. [Recorded checks](result.json)

## Can the small coordinates collapse the long operation?

The following limits apply to three specific models. Set
\(d=\operatorname{Norm}(\alpha)\).
Since \(N>4^h\), one has
\(d\ge(\sqrt N-1)^2/4>2^{2h-3}\) for \(h\ge2\).

* **Group operations.** A straight-line addition chain for the
  Eisenstein multiplier \(\alpha\), with free units and reuse, reaches
  absolute value at most \(2^j\) after \(j\) additions by the triangle
  inequality. Reaching \(\sqrt d\) requires at least \(h-1\) additions.
* **Rational formulas on a variable abscissa.** The map
  \(x(P)\mapsto x([\alpha]P)\) has degree \(d\) by composition with
  the degree-two abscissa map. A field straight-line calculation
  with \(j\) products or divisions, allowing linear operations, has
  graph of degree at most \(2^j\). Indeed each product or division
  adjoins a coordinate via a quadratic equation. On the open set
  where the divisions exist, keep the component dominating the input
  and apply Bézout at each step. Linear projection to input and
  output cannot increase the degree. Thus \(j\ge2h-2\).
* **Exact algebraic formulas at the fixed point.** Suppose the
  starting coordinates and constants have joint logarithmic projective
  height \(H_0\) in bits, including the coordinate 1. With \(s\)
  additions or subtractions and \(j\) products or divisions, the
  joint height stays at most \(2^j(H_0+s)\). Adjoining an addition
  costs at most one bit by the triangle inequality at the archimedean
  places. Adjoining a product at most doubles the height. For a
  division, homogenize all old coordinates by multiplying by the
  denominator, again at most doubling. This also bounds the height
  of any output ratio. For \(h\ge5\), the abscissa of \([\alpha]P\)
  over the number field has height greater than \(2^{2h-4}\), as
  shown below. With the illustrative allowance \(H_0+s\le2^{40}\),
  at least \(2h-43\) products or divisions are needed.

At the first target height these bounds are 166,096,403 group
additions, 332,192,806 field products or divisions for the variable
map, and 332,192,765 for the indicated exact fixed-point formulas.
The costs are in different operation models. They leave open
congruences exploiting the particular modulus, direct decisions of
the equality, and methods avoiding this endomorphism evaluation.

### Height of the fixed point

Write \(h_x\) for absolute logarithmic height of the abscissa in
bits, including \(h_x(O)=0\). On projective coordinates the doubling
map is
\[
 (f,g)=\left(X(X^3-64Z^3),\,4Z(X^3+8Z^3)\right).
\]
Normalize each local absolute value by
\(\max(|X|,|Z|)=1\). At an archimedean place
\(1/16\le\max(|f|,|g|)\le65\).
For the lower bound use \(|g|\ge28\) if \(|Z|=1\), use \(f\)
if \(|X|=1,\ |Z|\le1/5\), and otherwise use
\(4Zf-Xg=-288XZ^4\).

At each finite place the corresponding bounds are \(|288|\) and 1.
If both coordinates have absolute value one use the same identity.
If \(|Z|<1\), then \(|f|=1\). If \(|X|<1\), then \(|g|=1\)
away from 2. Above 2 use \(|f|=|X|^4\) when \(|X|\ge|2|\),
and \(|g|=|32|\) otherwise. By the product formula,
\[
 |h_x(2Q)-4h_x(Q)|<13
\]
since \(16\cdot288<2^{13}\).
Consequently \(\tilde h(Q)=\lim 4^{-n} h_x(2^n Q)\) differs from
\(h_x(Q)\) by at most \(13/3\). This is twice the canonical height,
so \(\tilde h([\alpha]Q)=d\,\tilde h(Q)\). Equivalently this scaling
follows by applying the degree-\(d\) abscissa map before the limit
and dividing its bounded height error by \(4^n\).
Now \(x(4P)=31073/2704\), so
\(\tilde h(P)>(14-13/3)/16>3/5\).
Thus \(h_x([\alpha]P)>(3/5)d-13/3>d/2>2^{2h-4}\) for \(h\ge5\).

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~

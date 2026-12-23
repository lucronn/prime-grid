# A limit on discriminants of the folded elliptic test

The [elliptic criterion](proth_eta_elliptic.md) asks for a solution on
every component. Taking one discriminant of the full polynomial loses
that information. All 27 monic cubic substitutions give the same list
of answers for every \(n=17\bmod24\).

There is a larger obstruction. Over \(\mathbf F_3\), **all rational
substitutions of degree at most three and all polynomial substitutions
of degree at most six** have discriminants determined by just 105
evaluations of the folded polynomial. For every residue class available
after removing factors 5, 7, 13 and 41 from the [prize family](proth_eta.md),
the [replay](proth_eta_disc.py) certifies a small Proth prime with those
same evaluations. A necessary condition on these data alone, valid
uniformly over these Proth exponents, accepts every surviving class.

## The discriminant of the entire cubic

Write \(D=(n-1)/2\), \(Z=X+X^{-1}\) and
\[
 F_D(Z)=1+\sum_{i=1}^{D}(X^i+X^{-i}).
\]
This monic polynomial has as roots the reciprocal pairs of nontrivial
\(n\)-th roots of unity. Here \(D=8\bmod12\). The recurrence with
initial values \(1,Z+1\) and step \(F_j=ZF_{j-1}-F_{j-2}\) gives
\((F_D(-1),F_D(0),F_D(1))=(-1,1,1)\) in characteristic three.
Squaring permutes the pairs since \(n\) is odd. Matching roots and
leading coefficients gives
\[
 F_D(Z)F_D(-Z)=F_D(Z^2-2).
\]
Thus the full polynomial for \(Z^2=U^3+U^2+U+1\) is
\(F_D(U^3+U^2+U-1)\).

Over the integers \(\operatorname{disc}(F_D)=n^{D-1}\). Indeed
\(G_n=(X^n-1)/(X-1)=X^D F_D(X+X^{-1})\) has discriminant
\((-1)^D n^{n-2}\) by differentiation. Its quadratic factors
\(X^2-\alpha X+1\) for roots \(\alpha\) of \(F_D\) contribute
\(F_D(2)F_D(-2)=(-1)^D n\). Each pair has resultant
\((\alpha-\beta)^2\), so the remaining factor is
\(\operatorname{disc}(F_D)^2\). All roots of \(F_D\) are real and
distinct, fixing the positive sign. Reduction modulo three gives
\(\operatorname{disc}(F_D)=-1\).

## Pulling back by a rational function

Let \(A,B\in\mathbf F_3[U]\) be relatively prime with
\(d=\max(\deg A,\deg B)\ge1\), and set
\[
 H=B^D F_D(A/B),\qquad
 \Delta(Z)=\operatorname{disc}_U(A-ZB).
\]
Then
\[
 \operatorname{disc}(H)=(-1)^d\operatorname{Res}(F_D,\Delta).
\]
Indeed \(H=\prod_\alpha(A-\alpha B)\), and each factor has degree
\(d\) because \(F_D\) has no base-field root. The resultant of two
factors is \((\alpha-\beta)^d\) times the resultant of the degree-\(d\)
homogenizations of \(A,B\), up to sign. This follows by subtracting
the two forms and using homogeneity of the resultant. That fixed
resultant is a nonzero base-field element, whose square is one.
The squared pairwise resultants therefore give
\(\operatorname{disc}(F_D)^d\), proving the formula.

The discriminant in the coefficients has total degree \(2d-2\), hence
\(\deg\Delta\le2d-2\) when nonzero. The resultant can be evaluated
by multiplying \(F_D\) at the roots of \(\Delta\) with multiplicity.
The sign from swapping resultant arguments and the leading coefficient
raised to \(D\) both equal one. When \(\Delta=0\) the discriminant vanishes.

For \(A=Q,\ B=1,\ Q'\ne0\), the derivative formula for the discriminant
instead gives
\[
 \operatorname{disc}(F_D\circ Q)=(-1)^d\prod_{Q'(r)=0}F_D(Q(r)).
\]
The fixed nonzero scalars again disappear on raising to \(D\).
An identically zero derivative gives zero. For \(d\le6\) the derivative
has degree at most four since the sixth power differentiates to zero.
In particular for \(Q=U^3+aU^2+bU+c\) the answer is \(-F_D(Q(b/a))\)
when \(a\ne0\), minus one when \(a=0,\ b\ne0\), and zero otherwise.
The elliptic cubic gives plus one. Across all 27 monic cubics there
are six plus ones, eighteen minus ones and three zeros.

## What the 105 evaluations reveal

Every required value lies among \(F_D(\gamma)\) for
\(\gamma\in\bigcup_{j=1}^4\mathbf F_{3^j}\) inside an algebraic closure.
The union has \(81+27-3=105\) elements. For
\(x+x^{-1}=\gamma\) with \(\gamma\in\mathbf F_{3^j}\), the map
\(x\mapsto x^{3^j}\) fixes \(x\) or inverts it. Thus its order divides
\(3^j-1\) or \(3^j+1\).
For \(x\ne1\),
\[
 F_D(\gamma)=(x^{D+1}-x^{-D})/(x-1),
\]
and at \(x=1\) it equals \(n\bmod3\). Consequently the full list
depends only on \(n\) modulo
\[
 L=\operatorname{lcm}\big(24,\ 2(3^j-1),\ 2(3^j+1)\colon 1\le j\le4\big)
 =1\,790\,880=96\cdot5\cdot7\cdot13\cdot41.
\]

In fact these evaluations distinguish all the residues within
\(n=65\bmod96\). For each \(r=5,7,13,41\) take \(x\) of order \(r\).
Its trace \(x+x^{-1}\) occurs in the union since \(r\) divides one
of the listed orders. If two indices \(D,E\) give the same evaluation,
then either \(x^D=x^E\) or \(x^{D+E+1}=-1\) by the displayed fraction.
The latter is impossible for odd \(r\), so \(D=E\bmod r\).

For \(n_t=1+(2+3t)2^m\) with odd \(m\ge5\), we have
\(n_t=65\bmod96\). At fixed \(m\), the period in \(t\) is
\(L/96=18\,655\). Avoiding factors \(5,7,13,41\) leaves exactly
\(4\cdot6\cdot12\cdot40=11\,520\) classes. The choice \(m=47\)
has \(2^{47}=2^{332192807}\bmod L\), aligning the labels with the
prize exponent. After excluding perfect powers of the form \(n_t-1\),
the replay found a prime at this smaller exponent in every class. The largest label
needed was 1,374,491. Each has \(2+3t<2^{47}\) and passed both FLINT
primality and the independent Proth proof \(3^{(n_t-1)/2}=-1\bmod n_t\).

Two labels one period apart at \(m=47\) illustrate the collision.

| Label | Number | Verification |
|---:|---:|---|
| 67,090,001 | 28326234984964308336641 | Prime by Proth |
| 67,108,656 | 28334111358500114268161 | \(125775899783\cdot225274566967\) |

Both factors exceed \(2^{34}\). The replay also compares the two
remainders directly modulo \(\operatorname{lcm}_{1\le j\le4}(Z^{3^j}-Z)\)
by binary powering. These checks concern the uniform discriminant
criterion. Using the size, additional evaluations, or componentwise
information could distinguish more cases.

## Actual prize-size profiles

I computed every profile on the [4,798,662 remaining eligible positions](proth_eta_shift_extract.md).
All 11,520 classes occur, with **355 to 486 candidates each**. Each class
matches a smaller verified Proth prime. Thus this calculation rules out **zero**
more positions by a necessary condition valid uniformly across the exponents.

Set \(P(Z)=\operatorname{lcm}_{1\le j\le4}(Z^{3^j}-Z)\), of degree 105.
Work with \(T^2-ZT+1=0\) over \(\mathbf F_3[Z]/P\). Repeated squaring
starting from \(T\) gives a preperiod of 4 and a period of 60 by exact
coefficient comparison. Consequently \(T^{2^{332192806}}=T^{2^{46}}\).
Call the common element \(V\). From \(V^2\) advance by multiplication by
\(V^3\) for each successive label. If the pair is \(a+bT\) then the entire
profile is the remainder of \(a+(Z+1)b\). The pair returns to its starting
value after exactly 18,655 labels. The replay also checks the computed
vectors against binary powering on sampled small prime representatives.

After loading the mask, counting took 0.567 CPU seconds and generating
the complete table and checking the matches took 0.324 CPU seconds on
one low-priority M4 thread. For each occupied residue in increasing order,
encode its count in four little-endian bytes followed by 105 bytes of
coefficients starting at degree zero. SHA-256 is
4718c3ea76286939f6ae6f1515b0cc00147a9caa395fe6cf06b601681bb4cf7b.


## Keeping the sign of a substitution determinant

Another scalar is the determinant of substitution by \(X^k+X^{-k}\)
in the \(Z\)-power basis, substituting into representatives of degree
below \(D\) and reducing modulo \(F_D\). It equals the Jacobi symbol
\((k/n)\). For a nonunit the map on pairs has at most
\((n/\gcd(k,n)+1)/2<D\) distinct images, forcing rank loss.
For a unit the substitution permutes the roots. Over the complex
numbers the same permutation comes from \(\zeta_n\mapsto\zeta_n^k\).
Its sign is the action on the Vandermonde product of the roots,
whose square is \(n^{D-1}\). As \(D\) is even, the sign is the action
on \(\sqrt n\). The quadratic Gauss sum for the squarefree part
\(s\) of \(n\) gives \((k/s)=(k/n)\), since \(s=1\bmod4\).
The permutation on indices is identical in characteristic three.

The replay checks the 27 cubic answers on the 13 original controls,
including six composites. At both 17 and 65 it directly computes
discriminants for all 2,184 rational maps through degree three and
1,092 monic polynomials through degree six, and builds the substitution
matrices for every \(0\le k<n\).

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_disc.py
~~~

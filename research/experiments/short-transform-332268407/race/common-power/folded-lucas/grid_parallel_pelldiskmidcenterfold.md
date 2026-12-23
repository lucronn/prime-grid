# Low carry bits on the centered grid

A cyclic projection of the [centered family](grid_parallel_pelldiskmidcenter.md)
can keep millions of carry bits and still give the same answer as the
projection with none. In a test retaining 23 bits, 167 positions lit up.
The true representation parity at one of those positions is provably zero.
This rules out using that projection as an exact replacement for the parity.

[Replay](grid_parallel_pelldiskmidcenterfold.py) ·
[Earlier cyclic test](grid_parallel_pelldiskmidwrap.md) ·
[Independent primality certificate](grid_parallel_pelldiskmidcenterproof.md)

## What is being counted

Set
\[
 q=166096408,\quad Q=2^q,\quad d=27+50j,\quad c=d^2-10,\quad
 F_j(X)=X^2+cX+25,\quad N_j=F_j(Q)/25,\quad 0\le j<2^{27}.
\]
Here \(Q=6\bmod25\) and \(Q+c=0\bmod25\).
Write \(U=Q/64,\ I=(N_j-129)/64\). Use
\[
 g(u)=16u^2+11u,\qquad h(v)=2v^2+v,\qquad
 n=129+64(g(u)+h(v))=(32u+11)^2+8(4v+1)^2
\]
on \(-U\le u<U,\ -4U\le v<4U\).
The parity of solutions of \(g+h=I\) counts positive odd pairs
\(x^2+8y^2=N_j\) modulo two. Indeed \(N_j=1\bmod64\) forces
\(x^2=57\bmod64\) for odd y. Exactly one sign gives \(x=11\bmod32\)
and one gives \(y=1\bmod4\). The rectangle contains both signed
coordinates since \(\sqrt{N_j}<Q/2\).

Take \(6\le s\le55365466\) and put
\[
 B=2^s,\qquad a=B/64,\qquad A=\sigma B,\qquad \sigma\in\{1,-1\},
 \qquad M=(2^{q-s}-\sigma)/R,\qquad P=2aM .
\]
Use \(R=1\) or \(R=25\) when M is integral. For 25 the allowed
values of \(q-s\) modulo 20 are 0 for the plus sign and 10 for the
minus sign. For each label take all the parities
\[
 C_r=\#\{(u,v):g(u)+h(v)-I\equiv rM\bmod P\}\bmod2,\qquad 0\le r<2a.
\]
Given divisibility by M, these addresses retain the lowest \(s-5\)
bits of the quotient, up to 55,365,461 bits over the stated range.

* Every \(C_r\) with \(r\ne0\) vanishes.
* For \(R=1\), \(C_0\) vanishes too.
* For \(R=25\), \(C_0\) is the parity of \(25n=F_j(A)\) on
  \(-a\le u<a,\ -4a\le v<4a\). When \(0<F_j(A)/25<B^2/4\)
  this includes every positive odd pair with the specified norm.
  Larger positive values require the rectangle limits.

Summing the vector gives the same parity as testing congruence modulo
M alone. A solution with quotient zero and one with any nonzero
multiple of \(2a\) as quotient have the same address.

## Proof by folding the two intervals

Since \(U=a(RM+\sigma)\), the v interval consists of \(4R\) full
periods plus or minus a residual interval of half-width \(4a\)
centered at zero modulo P. Full periods cancel in pairs. The u
interval gives R full periods plus or minus a residual interval
of half-width a centered at \(P/2\) modulo P. Indeed the endpoints
\(\pm RP/2\) agree there because R is odd. In parity arithmetic
the two signs give the same correction. Translation by \(P/2\) adds
\(P/2\bmod P\) to g.

One full u period remains. Reflect its residues by
\(u\mapsto-u-11/16\bmod M\), preserving u modulo \(2a\) by the
Chinese remainder theorem. The reflection preserves g modulo P
and cancels all pairs except \(32u+11=0\bmod M\). At a surviving
residue, any hit would give
\[
                  25\cdot8(4v+1)^2\equiv F_j(A)\pmod M,
\]
since \(Q=A\bmod M\).

On the smaller rectangle \(0<n<3B^2/4\), and the same upper bound
holds for \(8(4v+1)^2\) alone. Also \(|F_j(A)|\le B^2+2^{66}B+25\).
The bound \(q-s\ge\max(2s+10,s+72)\) gives
\[
 M\ge (2^{q-s}-1)/25>20 B^2+2^{66}B+25
\]
by averaging the two bounds on \(2^{q-s}\).
Hence the displayed congruence forces equality, impossible because
the right side is odd. This removes the full u period.

The residual translation is zero modulo M. The same size bound now
forces \(25n=F_j(A)\) at every hit before translation. Subtracting
\(F_j(Q)\) gives
\[
            \frac{g+h-I}{M}=-\frac{aR(Q+A+c)}{25}.
\]
Since \(Q+c=0\bmod25\) and A is a signed power of two, the right
side cannot be integral when \(R=1\). For \(R=25\), \(Q+A+c\)
is odd. Thus the unshifted address is \(-a\bmod 2a\) and the
translation adds a, leaving address zero. Conversely every solution
in the smaller rectangle contributes there.

## Numerical checks and a false hit

The replay compared 69 complete cyclic products spanning 13,010
addresses at small exponents, including the fixed residues of the
reflection. These tests used odd multipliers 1 and 5. At the prize
exponent and \(R=25\), the following counts cover all \(2^{27}\)
labels by monotonicity of \(F_j(A)\) in j and the bound on n.

| s | Sign | Labels inside the norm bounds | Odd parity | Reduced norm prime among hits |
|---:|:---:|---:|---:|---:|
| 8 | + | 1 | 0 | 0 |
| 18 | − | 10 | 0 | 0 |
| 28 | + | 1,381 | 167 | 113 |

The hit indices in the last row sum to 112,590. The replay factors
only the small positive norms, uses split prime representations in
\(\mathbb Z[\sqrt{-2}]\) to enumerate pairs, and checks the unclipped
parity by literal enumeration through \(s=18\).

At \(j=68,\ s=28,\ \sigma=1\) the smaller norm is prime, with a
unique positive odd pair inside the rectangle,
\[
     52755627^2+8\cdot5306261^2=3008407426564097 .
\]
At the prize exponent,
\[
                  N_{68}\equiv7099=31\cdot229\pmod{229^2}.
\]
The prime 229 is 5 modulo 8. Since \(-2\) is a nonsquare there,
divisibility of \(x^2+8y^2\) by 229 would imply divisibility of both
coordinates, hence divisibility of the norm by \(229^2\).
The exact parity is therefore zero. A separate direct check at
\(q=108\) gives valuation \(s-6\) for the unshifted quotient of
this reduced pair, as predicted.

## Limits of rational changes of coordinates

For each positive integer m, \(F_j(X^m)\) is irreducible over
\(K=\mathbb Q(\sqrt{-2})\). To prove it put
\(\beta=(d+\sqrt{d^2-20})/2\). Its quadratic conjugate has product
5 with it. The two roots of \(F_j\) are their negative squares.
The odd radicand lies strictly between \((d-1)^2\) and \(d^2\),
so its real quadratic field differs from \(\mathbb Q(\sqrt2)\).
Since the latter is the real subfield of \(K(i)\), the extension
\(L=K(i,\beta)\) has degree four over K.

For \(m=2h\), choose \(\theta^h=i\beta\). Then
\(\beta=(5-\theta^m)/d\) and \(i=\theta^h/\beta\), so
\(K(\theta)\) contains L. At five the polynomial
\(X^2-dX+5\) has two distinct roots modulo five, one zero and one
a unit. Hensel lifting gives a choice of \(\beta\) with valuation
one, since their product is 5. The square root of \(-1\) also
lifts. Thus L embeds in the unramified quadratic field
\(\mathbb Q_5(\sqrt{-2})\) with this choice of \(\beta\).
There \(X^h-i\beta\) is Eisenstein, giving degree h over L and
\(4h=2m\) over K for \(\theta\). This proves irreducibility for
even m. Any factorization for odd m would persist after replacing
X by \(X^2\).

Each monic irreducible \(F_j(X^m)\) is fixed by conjugation of K.
Its order in a rational function \(x^2+8y^2\) with
\(x,y\in\mathbb Q(X)\) must be even, by factoring this function as
\((x+2y\sqrt{-2})(x-2y\sqrt{-2})\). Consequently no nonempty
product or ratio of disjoint sets of distinct labels at a common m
admits such a rational representation.

For \(m\mid q\), take \(Z=2^{q/m}\) and let G and H be the products
of \(F_j(X^m)\) on the numerator and denominator sets. Suppose
\(P(Z)/S(Z),D(Z)/S(Z)\) represent \(G(Z)/H(Z)\) at this one Z,
with integer polynomials and \(S(Z)\ne0\). The polynomial
\[
               H(P^2+8D^2)-GS^2
\]
is nonzero by irreducibility and vanishes at Z. Its lowest nonzero
coefficient must be divisible by Z. By Cauchy–Schwarz each
coefficient of a square is bounded in magnitude by the sum of the
squared coefficients of its base. Positivity of the coefficients
on the support of G and H gives
\[
       H(1)(\|P\|_2^2+8\|D\|_2^2)+G(1)\|S\|_2^2\ge Z .
\]
Each factor at 1 is \(d^2+16<2^{66}\). For \(Z=2^{q/2}\) and
at most one label on each side, some coefficient vector has norm
exceeding \(2^{41524067}\). With up to \(2^{20}\) labels on each
side the combined \(\|P\|_2^2+8\|D\|_2^2+\|S\|_2^2\) exceeds
\(2^{13842188}\). These bounds concern coefficient sizes only.

Finally, for odd coordinates scaled by five so that
\(x^2+8y^2=25N_j\), write \(x_k,y_k\) for their centered residues
modulo \(2^k\). At every cut \(5\le k\le q\),
\[
                   (x_k^2+8y_k^2-25)/2^k\ge1 .
\]
The quotient is integral and nonnegative. Zero would represent 25
with odd \(y_k\), impossible since 5 is inert and would divide
both coordinates. The replay checked the coefficient bound at four
bases for 101 odd pairs at \(q=28\), with 2,424 positive carries.

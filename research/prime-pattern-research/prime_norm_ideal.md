# A positive quartic count with an exact prime singleton

## Scope · 2026-12-19

Use positive integer labels \(n\equiv31\bmod96\) from the
[paired norm construction](prime_norm_joint.md). In fact the
following identities hold throughout \(n\equiv7\bmod24\).
Such \(n\) are coprime to six and nonsquare. Let \(r_3(n)\)
and \(r_6(n)\) count positive integer pairs in
\(4x^2+3y^2=n\) and \(u^2+6v^2=n\) respectively.

Write \(\chi_D\) for the primitive quadratic character of
fundamental discriminant \(D\), \(\mathbf1\) for the constant
one function and \(*\) for Dirichlet convolution. Set
\[
 A_D=\mathbf1*\chi_D,\qquad
 F=\mathbf1*\chi_{-3}*\chi_{-24}*\chi_8 .
\]
The replacement coefficient \(F(n)/4\) counts a finite set of
integer quadruples. It has the same positive support as
\(r_3(n)r_6(n)\) and equals one exactly at primes in this
residue class.

## Normalizing the two binary forms

For \(D=-3,-24\), \(A_D(n)\) is the number of integral
ideals of norm \(n\) in the quadratic field of discriminant
\(D\). At an unramified split prime, distributing exponent
\(e\) between the two prime ideals gives \(e+1\) choices.
At an inert prime there is one choice for even \(e\) and
none for odd \(e\). These are the local divisor sums.

For \(D=-3\), Minkowski's ideal class bound
\(2\sqrt3/\pi<2\) gives class number one. In the integer
ring \(\mathbb Z[\omega]\), \(\omega=(-1+\sqrt{-3})/2\),
each nonzero ideal has six generators, one for each unit.
Since two is inert, an odd-norm generator
is nonzero in the residue field of four elements. The six
units cover its multiplicative group twice. Exactly two
generators reduce to one. These are precisely the generators
in \(\mathbb Z+2\mathbb Z[\omega]=\mathbb Z[\sqrt{-3}]\),
and so give two signed representations by \(X^2+3Y^2\).
Reduction modulo eight forces \(X\) even for the target
class. Both coordinates are nonzero by nonsquareness and
coprimality to three. Accounting for the four sign choices,
\[
                         r_3(n)=A_{-3}(n)/2 .
\]

For \(D=-24\), the integer ring is \(\mathbb Z[\sqrt{-6}]\).
Minkowski's bound \(2\sqrt{24}/\pi<4\) leaves only the unit
ideal and the ramified prime ideals \(\mathfrak p_2\) and
\(\mathfrak p_3\) as possible class representatives.
Here \(\mathfrak p_2^2=(2)\) and
\(\mathfrak p_2\mathfrak p_3=(\sqrt{-6})\).
The ideal \(\mathfrak p_2\) is nonprincipal since
\(u^2+6v^2=2\) has no integer solution. The two ramified
ideals represent the same nonprincipal class of order two.
If an ideal of norm \(n\) belonged to this class, multiplying
by \(\mathfrak p_2\) would give a principal ideal of norm
\(2n\). But \(u^2+6v^2\equiv2n\equiv2\bmod3\) is impossible.
All ideals of the requested norm are therefore principal.
Each has two generators, from the units \(1,-1\), and again
the axes are excluded. Hence
\[
                         r_6(n)=A_{-24}(n)/2 .
\]

## The square correction and the effect of removing it

At \(p\nmid6\) put \(\alpha=\chi_{-3}(p)\) and
\(\beta=\chi_{-24}(p)\), so \(\alpha\beta=\chi_8(p)\).
The product of the two local divisor sums has generating
series
\[
 \sum_{e\ge0}A_{-3}(p^e)A_{-24}(p^e)z^e
 =\frac{1-\alpha\beta z^2}
 {(1-z)(1-\alpha z)(1-\beta z)(1-\alpha\beta z)}.
\]
For \(\alpha=\beta=1\) its coefficients are \((e+1)^2\).
With one negative sign they are \(e+1\) for even \(e\)
and zero otherwise. With two negative signs they are one
for even \(e\) and zero otherwise. This verifies the formula
in every unramified case. The denominator alone gives the
Euler series of \(F\) upon inversion. Thus with \(\mu\)
the Möbius function,
\[
 r_3(n)r_6(n)=\frac14
       \sum_{d^2\mid n}\mu(d)\chi_8(d)F(n/d^2).              \tag{1}
\]
The derivation uses the Euler factors away from two and
three, which suffice for all the labels here.

Removing the square correction in (1) gives
\[
 F(p^e)=
 \begin{cases}
 \binom{e+3}3,&p\equiv1,7\bmod24,\\
 e/2+1,&p\not\equiv1,7\bmod24,\ e\ \mathrm{even},\\
 0,&p\not\equiv1,7\bmod24,\ e\ \mathrm{odd}.
 \end{cases}                                               \tag{2}
\]
Indeed the two possible series are \((1-z)^{-4}\)
and \((1-z^2)^{-2}\). Comparing with the three product
cases proves exact agreement of the positive supports.
The magnitudes can change with square divisibility.

Suppose \(F(n)>0\). At least one exponent is odd since
\(n\) is nonsquare. Each such exponent must occur at a
prime in the first line of (2). For odd \(e\), one of
\(e+1,e+3\) is divisible by four and the other by two.
Thus \((e+1)(e+2)(e+3)/6\) is divisible by four and
is at least four, with equality only at \(e=1\). Every
other positive local factor at a nonzero exponent is
at least two. Consequently
\[
  F(n)/4\in\mathbb Z_{\ge0},\qquad
                  F(n)/4=1\ \Longleftrightarrow\ n
                       \text{ is prime}.                    \tag{3}
\]
In particular a sum of these replacement coefficients over
an interval is one exactly when a single prime occurs and
all other slots have zero paired support.

## A quartic interpretation

Let \(K=\mathbb Q(\sqrt2,\sqrt{-3})\) and
\(L=\mathbb Q(\sqrt2)\). The two defining quadratic
fields have coprime discriminants \(8,-3\). By the
coprime-discriminant integral basis theorem the products
of their integral bases form an integral basis of \(K\).
Its discriminant is \(8^2(-3)^2=576\) by the product
trace matrix. Thus every integer of \(K\) is uniquely
\[
 \xi=X+Y\omega,\qquad
 X=a+b\sqrt2,\quad Y=c+d\sqrt2,\quad a,b,c,d\in\mathbb Z .
\]
Writing the bar for complex conjugation, we have
\[
 \begin{aligned}
 \xi\bar\xi &= X^2-XY+Y^2=A+B\sqrt2,\\
 A&=a^2-ac+c^2+2(b^2-bd+d^2),\\
 B&=2ab-ad-bc+2cd,\\
 N_{K/\mathbb Q}(\xi)&=A^2-2B^2 .
 \end{aligned}                                             \tag{4}
\]

For \(p\nmid6\) the Frobenius in the group of order four
is trivial exactly when both defining quadratic characters
are positive. Then there are four prime ideals of norm
\(p\). Otherwise Frobenius has order two, giving two prime
ideals of norm \(p^2\). The ideal counts are precisely (2).
The Minkowski class bound is
\[
            \frac{4!}{4^4}\left(\frac4\pi\right)^2
                       \sqrt{576}<4 .
\]
There is no ideal of norm two because two is inert in
\(\mathbb Q(\sqrt{-3})\), and none of norm three because
three is inert in \(L\). Indeed the residue fields in
these subfields must embed in the residue fields above
them. Hence the class number of \(K\) is one.

The Galois group acts freely on the ideals of norm \(n\).
For a supported nonsquare, pick an odd exponent at a
completely split prime as above. Every nonidentity group
element pairs the four prime ideals there into two
transpositions. An invariant ideal would have even total
exponent at that prime. Therefore the number of Galois
orbits of ideals is \(F(n)/4\).

### Units and an exact choice of representative

Put \(\varepsilon=1+\sqrt2\). The units of \(L\) are
\(\{\pm\varepsilon^j:j\in\mathbb Z\}\). Indeed by changing
sign and multiplying by a power of \(\varepsilon\) put a
real unit \(x=u+v\sqrt2\) in \([1,\varepsilon)\).
Its conjugate \(x'\) satisfies \(|x'|=1/x\), so
\(2\sqrt2\,|v|\le x+1/x<2\sqrt2\). Thus \(v=0\) and \(x=1\).

The roots of unity of \(K\) are the six powers of
\(-\omega\). A larger cyclic group containing these six
would have order divisible by six and Euler totient at
most four, leaving only twelve. That would force \(i\)
into \(K\), whereas the three quadratic subfields have
discriminants \(8,-3,-24\). For a unit \(z\) of \(K\),
all conjugates of \(z/\bar z\) have modulus one. This
quotient is an algebraic integer and hence a root of
unity by Kronecker's theorem. Multiplication of \(z\)
by a root of unity changes the quotient by a square
of a root of unity. We can thus achieve a quotient
of one or minus one. In the latter case the adjusted
unit is \(\sqrt{-3}\,t\) for \(t\in L\), and its
relative norm \(3t^2\) has odd valuation at the inert
prime over three in \(L\), contradicting that it is a
unit. The former case gives a real unit. Thus the full
unit group of \(K\) consists of a sixth root of unity
times an arbitrary integral power of \(\varepsilon\).

For a generator of an ideal of norm \(n\) set
\[
                      R=\frac{A+B\sqrt2}{A-B\sqrt2}.
\]
Both real conjugates of the relative norm are positive.
Multiplying the generator by \(\varepsilon\) multiplies
\(R\) by \(\varepsilon^4\). The field automorphism
negating \(\sqrt2\) inverts \(R\). Together these actions
give a unique choice \(1<R<\varepsilon^2\) within the
orbit of ratios. The lower endpoint would give \(B=0\)
and a square norm. The upper endpoint would give \(A=2B\)
and an even norm. This first restriction is exactly
\(0<2B<A\). The remaining symmetries are multiplication
by a sixth root of unity and complex conjugation. They
give a unique representative with complex argument
between zero and \(\pi/6\) in the embedding with both
\(\sqrt2\) and \(\operatorname{Im}\omega\) positive.
This is equivalent to \(0<2Y<X\). Equality at an edge
would force \(Y=0\) or \(X=2Y\), giving a square rational
norm by (4).

It follows that **the unweighted number of integer
quadruples** satisfying
\[
 A^2-2B^2=n,\qquad 0<2B<A,\qquad
                0<2(c+d\sqrt2)<a+b\sqrt2
\]
is exactly \(F(n)/4\). The first cone implies
\(A<\sqrt{2n}\). Since
\(A\ge(a^2+c^2)/2+b^2+d^2\), the search region is
finite and each coordinate is \(O(n^{1/4})\). A way
to count within that region at the required cost
remains necessary.

### An alternative sector using only integer comparisons

Keep \(0<2B<A\). The final angular restriction can also
be imposed using only the two vectors \(a+c\omega\) and
\(b+d\omega\). The six rotations and complex conjugation
act on these vectors simultaneously. The first vector
is nonzero, since otherwise \(\xi\) would be a multiple
of \(\sqrt2\) and its norm even. Put it into the closed
sector from angle zero to \(\pi/6\). In the interior
this is already unique. On either edge the remaining
reflection exchanges the two sides of the line through
that edge, so choose the second vector on the inward
side. Explicitly the replacement for \(0<2Y<X\) is
\[
  0\le2c\le a,\qquad
  c=0\ \Longrightarrow\ d>0,\qquad
  2c=a\ \Longrightarrow\ b>2d .
\]
If both vectors lie on the same edge line, either
\(c=d=0\) or \(a=2c,\ b=2d\). In either case (4) gives
a square norm. Thus the tie rules always choose exactly
one representative on these labels. The chosen tuple
may differ from that in the irrational sector.

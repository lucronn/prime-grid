# Literal size of a two-state modular certificate

Use the [modular protocol](modular.md). Suppose \(p=1+k2^m\) is
prime in the target interval. Work over \(\mathbb F_p\), with
\(L=m-1,\ d=2^L,\ D=2d\). Let \(F\) be any valid modular witness,
so \(FF^*=0\bmod(X^d+1)\) and \(T=[X^0]F^*\tau F\ne0\).
Assume a binary tensor train of width at most two in ordinary digit
order. Each digit may use different matrices, with arbitrary choices
of basis between digits. The following bound charges the literal
entries of those matrices.

## The inverse fibers

All roots of \(X^d+1\) in the field have order \(D\). On this grid
we have \(F(x)F(x^{-1})=0\). Since \(T\ne0\), some evaluation of
\(F^*\tau F\) is nonzero. Hence there is a fixed root \(\xi\)
with both \(F(\xi)\) and \(F(-\xi^{-1})\) nonzero.

For \(a=2^j,\ 1\le j<L\), group roots by \(y=x^a\). A pair of
fibers \(y,y^{-1}\) is called mixed if there is a nonzero value on
each. They are distinct since \(y\) has order \(D/a\ge4\). The
pair containing \(\xi^a\) is always mixed. On one fiber the
polynomial is represented by

\[
 P_y(X)=\sum_{i<a} X^i \sum_{t<d/a} f_{i+at}y^t .
\]

On a mixed pair, \(P_y\) and \(P_{y^{-1}}\) are independent.
Otherwise \(X^{a-1}P_y(X)P_y(X^{-1})\) would vanish on both
fibers. Its degree is below \(2a\) and it is nonzero. Thus the
coefficient matrix at **every** interior cut has rank two, proving
the one-state obstruction. Write \(A_1,A_2\) for its low-index
polynomial basis.

For \(a\ge4\) and a primitive \(a\)-th root \(\rho\), the two
determinants with rows evaluated at \(X,X\rho^u\), \(u=1,2\),
each have at most \(2(a-2)\) nonzero roots. This follows from the
[degree-width argument](jacobi.md) once both determinants are
nonzero. For \(u=1\) the leading-degree proof applies directly.
For \(u=2\), vanishing would make \(A_1/A_2\) invariant under a
rotation of order \(a/2\). Divide out the polynomial gcd. The two
coprime polynomials must have the same dilation eigenvalue by unique
factorization. Their exponents are all in the same class modulo
\(a/2\), necessarily zero since they are coprime. They span
\(1,X^{a/2}\). The gcd then has degree below \(a/2\), making
\(F(X)=G(X)H(X^{a/2})\) with \(\deg G<a/2\). This would give
rank one at the preceding cut.

On one fiber color each point according to whether \(F(x)=0\)
or \(F(x^{-1})=0\), choosing either in a tie. Every three consecutive
points have two with equal color. Each directed pair at distance
one or two occurs in at most two such triples. Hence at least \(a/2\)
pairs give determinant roots in the two fibers, reversing the
endpoints on the inverse fiber. These are distinct as pairs of
step and starting point, including across mixed pairs. The number
\(M_j\) of mixed inverse pairs therefore satisfies

\[
 1\le M_j\le 4(a-2)/(a/2)<8,\quad j\ge2.
\]

## Two neighboring digits expose a primitive root

For interior digit \(j\) let \(P_j(z)=M_{j,0}+z M_{j,1}\) be
its matrix pencil. It has a nonzero determinant polynomial. Indeed
a singular 2 by 2 pencil has a common kernel or a common image line.
For two nonzero rank-one terms this follows by writing them as
outer products. Either alternative collapses one of the adjacent
ranks to one. The same conclusion holds if one term is zero and
the other singular.

Each mixed pair at level \(j+1\) has two possible child pairs at
level \(j\), obtained by square roots. If a child is missing, one
of its two fibers vanishes identically. In the tensor product its
two-coordinate suffix vector is zero, since the low basis is
independent. The parent vector is nonzero. As the former equals
\(P_j(y)\) times the latter, the missing fiber supplies a root of
\(\det P_j\). There can be at most two such roots, giving
\(M_j\ge2M_{j+1}-2\). Consequently \(M_{j-1}\le2\) for \(j\ge6\):
otherwise the preceding three bounds give 4, 6 and at least 10.

Let \(x_j=\xi^{2^j}\) for \(6\le j\le m-3\). At the parent of
the pair containing \(x_j\), the other child either is absent or
survives. If absent, \(\det P_j\) has a root \(-x_j^{\pm1}\).
If present, at least one of their four children is missing. Then
\(\det P_{j-1}\) has a root \(\lambda\) with
\(\lambda^2=\pm x_j^{\pm1}\). This supplies an algebraic constraint
on the **same power chain** at every pair of sites. It also allows
the missing child to change at different cuts.

## Lifting short entries and charging their heights

Use \(C_j\) bits for the magnitudes of all entries at sites
\(j-1,j\), counting literal signed integers or the individual
numerators and denominators of rationals invertible at \(p\).
Clearing denominators in either determinant gives an integral
polynomial of degree at most two and coefficient absolute sum at
most \(8\cdot2^{C_j}\), by expanding the two products. Its reduction
is nonzero. Choose a primitive irreducible factor having the required
root modulo \(p\). The log base two of its Mahler measure is at most
\(C_j+3\), since the measure is multiplicative, at least one on
nonzero integer factors and at most the coefficient absolute sum.

Take a root of that factor and, as needed, square, negate or invert
it to produce \(\beta_j\) reducing to \(x_j\). For a nonmonic
primitive factor this reduction follows from Gauss's lemma on its
integer polynomial relations, localizing at the nonzero root when
inverting. Its new primitive minimal polynomial \(A_j\) has degree
\(e_j\le2\), and

\[
 H_j=\log_2 M(A_j)\le 2(C_j+3),\qquad
 h_j=H_j/e_j\ge1/4.
\]

Here \(M(A)\) is the absolute leading coefficient times the product
of \(\max(1,|\alpha|)\) over roots. Negation and inversion preserve
absolute height \(h\), and a fourth power multiplies \(h\) by four.
These facts follow from the product formula for absolute logarithmic
height. A root of unity of degree at most two has order at most
six, incompatible with the order \(D/2^j\ge8\). For a nontorsion
quadratic either the leading or constant coefficient has magnitude
at least two, or checking monic quadratics with constant \(\pm1\)
gives measure at least the golden ratio. A nontorsion nonzero
rational has measure at least two.

In any 30 consecutive sites within positions \(5,\ldots,m-3\), pair
successive sites and use their upper indices \(j\). Consecutive
samples satisfy \(x_{j+2}=x_j^4\). If \(A_j(X)\) and
\(A_{j+2}(X^4)\) have a common complex root then
\(h_{j+2}=4h_j\). Otherwise their nonzero integral resultant is
divisible by \(p\) and satisfies

\[
 \log_2 p\le e_je_{j+2}+4e_{j+2}H_j+e_jH_{j+2}
 \le64+16C_j+4C_{j+2}.
\]

Use \(|\alpha^4-\beta|\le2\max(1,|\alpha|)^4\max(1,|\beta|)\)
in the product over root pairs. Thus any broken link costs at least
\((\log_2p-64)/16\) bits among the two pairs. If all fourteen links
hold instead, the last pair alone costs at least \(4^{14}/8-3\)
bits, which is larger at this target.

## Size and checks

Since \(\log_2p>332192807\), each such 30-site window needs at
least 20,762,047 bits. The 5,536,546 disjoint windows require at
least **114,950,028,269,662 bits** in all, over 14.36 decimal TB.
One literal stream takes at least 44.90 seconds at 320 GB/s.
Charging such a stream on all 1,539,058 modeled trials would require
at least **2.189 T4-years** before arithmetic or verification.
Only a successful certificate is proved to need this much literal
data. A search can spend less on failed attempts or generate entries
implicitly. No universal runtime floor follows from this count.

Run [python3 -B two_state.py](two_state.py). The 6,561 choices of
zero or one unit spectral value in each inversion pair at \(p=673\)
gave 4,160 with nonzero \(T\), of which 64 had width two. At five
further primes, twenty prescribed supports with two, three or four
spectral values also had width two. The checks covered 372 missing
children and 344 power links. The maximum observed number of mixed
pairs was one. The grandchild case is covered by proof and was
unneeded in the examples. Independent review checked the proof
and the literal bit calculation. Apple M4, Python 3.14.6, NumPy
2.5.1, 0.24 s wall, 0.21 s CPU and 29.3 MiB peak RSS.

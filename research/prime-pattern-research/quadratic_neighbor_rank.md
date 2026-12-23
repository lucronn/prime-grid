# Binary determinant rank on a fixed pair of primitive shells

[Protocol and quaternion coordinates](quadratic_neighbors.md) ·
[Small residue and rank checks](quadratic_neighbor_rank.py)

Fix **one** wheel-admissible \(A=rs\) with the
neighboring factors. On the individual normalized
primitive points of those exact norms consider the
matrix of the necessary condition
\[
               [\,2^k\mid \Im(a'b')\,].
\]
At \(k=38000000\) its binary rank exceeds
**\(2^{75999962}\)**. A sum of products of separate
binary features of the two points needs at least
this many terms to represent this test. The target
requires at least 55,365,474 zero bits here. This
argument concerns the indicated intermediate test.
The additional bits, odd divisibility, exact labels
and parity sums can all change rank. In particular
one cannot infer a lower bound for a direct algorithm
returning only the final aggregate.

## Equidistribution in a norm fiber

Here \(m=2^k,\ k\ge3\), and \(n\) denotes either
factor. In the quaternion order \(\mathcal O\) let
\(G=(\mathcal O/m\mathcal O)^\times\). Exactly half
the four-coordinate vectors have odd norm. Norm
is well defined modulo \(2m\) since the polar form
is even on this order. The norm on local units at
two is onto the odd units. Norms 5 and 3 are attained,
and 5 generates the subgroup one modulo four.
The norm of \(1+m\mathcal O_2\) is exactly
\(1+2m\mathbb Z_2\), since even scalars in the
increment already give this by squaring \(1+m\)
and taking the closed subgroup generated. Thus
each compatible fiber has size \(H=m^3/2\).

Let \(T_d\) be the image modulo \(m\) of norm-one
elements congruent to 1 modulo eight in the subring
\(\mathbb Z_2[\sqrt{-d}]\), for \(d=2,1\) respectively.
Use \(J\) for the first square root, \(i\) for the
second. For each \(b=0\bmod8\) the equation
\(a^2=1-db^2\) has a unique root \(a=1\bmod4\)
in the 2-adics, automatically one modulo eight.
Modulo \(m\) take its square modulo \(2m\). Thus
\(t=|T_d|=m/8\). It acts on the left of \(P\), and
on the left of \(Q^*\) for the right shell. These
actions preserve the corresponding triples modulo
\(m\) and all chosen signs modulo eight.

For the unrestricted shell let \(N_g\) count points
in residue \(g\) in the compatible fiber, and write
\(\overline N_g\) for its average over \(T_d g\).
The following estimate works also for a single
fiber of very high level:
\[
 \sum_g |\overline N_g-4\sigma(n)/H|^2
             \le 4\tau(n)^2 n/t.                     \tag{1}
\]
For the second shell take residues of \(Q^*\).
The star is an integral isometry.

### Hecke argument for (1)

Use the definite Hamilton algebra over the rationals.
The order has index a power of two in the Hurwitz
order and is maximal split at every odd prime.
Every locally principal right ideal class has an
integral representative of odd norm. Multiply on
the left by a rational quaternion sufficiently close
to the inverse local generator at two and clear
the remaining odd denominators. For odd \(n\) the
local column lattices count \(\sigma(n)\) integral
right ideals of norm \(n\), by the rank-two Hermite
forms at each odd prime. The \(4\sigma(n)\) elements
of norm \(n\) give exactly this many principal ideals
after division by the four units. This proves class
number one without assuming the order is Euclidean.

At two take level \(1+m\mathcal O_2\) and elsewhere
the full local unit groups. By class number one the
definite finite adelic quotient is
\(\mathcal O^\times\backslash G\). Stabilizers are
trivial since \(k\ge3\). Use counting measure. Each
norm fiber here has size \(H/4\). The unnormalized
odd Hecke operator \(T_n\) sums all integral local
right cosets at determinant valuation \(v_p(n)\),
including scalar multiples, and acts trivially at
two. Its row at the identity consists of the classes
of \(P^{-1}\) for norm-\(n\) elements \(P\) modulo
right units. Indeed the adelic representative of
the ideal is trivial at two, and removing its
global generator on the left gives \(P^{-1}\)
there. The entry at \([g^{-1}]\) equals \(N_g\),
since the right-unit action on residues is free.

On the subspace of functions factoring through
reduced norm, \(T_n\) is \(\sigma(n)\) times the
translation by \(n^{-1}\). These give all automorphic
characters, by the reduced norm description and the
local norm images above. On the orthogonal complement
use the definite Jacquet–Langlands correspondence
and Deligne's Ramanujan bound for weight-two cusp
forms. The infinite type is trivial on the definite
side, the finite level is supported at two and the
central characters are unitary. At every odd prime
the two Satake parameters in classical normalization
have absolute value \(\sqrt p\). The full determinant
operator at \(p^e\) has eigenvalue the complete
degree-\(e\) symmetric sum, bounded by
\((e+1)p^{e/2}\). The simultaneous unitary spectral
decomposition therefore bounds the operator and its
adjoint by \(\tau(n)\sqrt n\) on this complement.
This invokes the classical unramified bounds, with
no level-dependent asymptotic constant.

Averaging the row at the identity over the right
action of \(T_d\) on the quotient commutes with the
odd Hecke operators. Inverting the residue converts
that action to left multiplication on \(g\). The
averaged base delta has squared norm \(1/t\) since
no nonidentity element congruent to one modulo eight
is a global unit. Its character projection is uniform
on the base norm fiber. Apply the adjoint to the
remaining part and lift back to residues, multiplying
the squared norm by four. This proves (1).

## Removing nonprimitive points before matching

For either imaginary quadratic ring use one generator
per nonzero integral ideal. Multiplication by that
generator on the left of \(P\) or \(Q^*\) imposes
the common divisor condition in the ring pairs.
Its norm \(d'\mid n\) is odd. On compatible residues
this gives a bijection from the fiber at \(n/d'\)
to that at \(n\) commuting with the chosen torus.
Möbius inversion and the triangle inequality in
(1) give the same bound with mean \(4U_\chi(n)/H\)
and right side multiplied by \(C^2\), where
\[
 C\le\prod_{p\mid n}(1+1/\sqrt p)^2<2^{1656}.
\]
Indeed the norm factor is \(1/\sqrt{d'}\) and
\(\tau(n/d')\le\tau(n)\). The two split primes
or the single inert prime of norm \(p^2\) give
the displayed majorant.

Since \(2^{83048210}<n<2^{83048211}\), roughness
gives \(\tau(n)\le n^{1/25}\) and
\(\log_2 C\le 2\lfloor83048211/25\rfloor/(5792\cdot0.693)\).
For a missing orbit every averaged count on it
is zero. Thus the fraction \(f\) of empty residue
orbits satisfies
\[
 f\le\frac{H\tau(n)^2n C^2}{4tU_\chi(n)^2}
 \le 2^{2k}n^{-23/25}C^2/0.81
 <2^{-401040}\qquad(k=38000000).
\]
Also a single orbit's relative error is bounded by
\(H\tau(n)\sqrt n C/(2tU_\chi(n))\), by charging
all \(t\) equal entries in the square sum.
At \(k=19000000\) this is below \(2^{-200000}\).
These estimates control occupancy. They give no
assertion that the number of points is odd.

## Two charts and the incidence matrix

Use the notation of the [bilinear formula](quadratic_neighbors.md).
Write \(P=(a+ib,c+id)\) in this paragraph only.
Fix \(c=1,\ b=2\bmod8,\ d=0\bmod8\) and take the
unique \(a=1\bmod4\) solving the norm equation at
\(r\) modulo \(2m\), with \(a\) read modulo \(m\).
The radicand is one modulo eight. Put
\[
 U=u/w=(ad+bc)/w,\qquad V=v/(2w)=(ab-2cd)/w .
\]
They are both six modulo eight and fill this entire
rectangle bijectively. At bit \(j\ge3\) changing
\(b,d\) by multiples of \(2^j\) changes \(a,w\)
by multiples of \(2^{j+1}\), using \(b,d\) even
and the same square-root branch. The two output
bits have invertible derivative rows \((1,1)\)
and \((1,0)\) over the binary field.

On the right take \(Q=(x,e+if)\), real \(x=1\bmod4\),
\(e=0\bmod8,\ f=2\bmod8\), solving the norm equation
at \(s\) the same way. Then \(\xi=B_1/E,\ \eta=D_1/E\)
fill the rectangle \(0,2\bmod8\) with identity
next-bit map. Each distinct chart entry lies in a
different torus orbit. The full fiber has \(H/t=4m^2\)
orbits. At most \(4m^2 f\) entries disappear from
either rectangle when we demand an integral primitive
witness. Choose one such witness per remaining entry,
which preserves the normalization and the congruence
of the observable. In particular no population parity
is used to supply these rows.

Write \(L=m/8,\ U=6+8a_1,\ V=6+8b_1,\
\xi=8x_1,\ \eta=2+8y_1\). Divide
\(U+2V\xi+\eta=0\bmod m\) by eight after substitution.
The result is
\[
        1+a_1+y_1+12x_1+16b_1 x_1=0\bmod L .
\]
After permuting the column intercept, this is the
point-line incidence matrix \([y=a+16bx\bmod L]\),
with \(L^2\) rows and columns.

### Exact binary rank before deletions

For multiplier \(d_0\) a power of two, put \(z=1+t'\)
in \(\mathbb F_2[t']/(t'^L)\). Multiplication by
\(z\) cyclically shifts the intercept in the basis
\(1,z,\ldots,z^{L-1}\). The block matrix is thus
the polynomial evaluation matrix with nodes
\(z^{d_0 x}\) and exponents \(b\). Before truncation
in \(\mathbb F_2[[t']]\), use monic Newton polynomials
at the successive nodes. The triangular diagonal
valuations are
\[
             e_j=d_0\sum_{i=1}^j 2^{v_2(i)} .
\]
This follows from the valuation of \(z^a-z^b\).
Every entry below the diagonal in that column has
at least the same valuation, since an interval of
\(j\) consecutive positive integers contains at
least \(\lfloor j/2^u\rfloor\) multiples of \(2^u\).
Factoring out the diagonal leaves a unit triangular
matrix. Reduction gives exact binary rank
\(\sum_{0\le j<L}\max(0,L-e_j)\), including repeated
nodes after reduction.

Here \(d_0=16\), and \(e_j\le16j(1+(k-3)/2)<2^{29}j\)
for \(j>0\). The first \(L/2^{30}\) terms each
contribute more than \(L/2\). Deleting at most
\(8m^2 f=512L^2f\) rows and columns together leaves
rank above \(L^2/2^{32}=2^{75999962}\), as claimed.

## Reproduction

The [replay](quadratic_neighbor_rank.py) uses the
[one-core command](quadratic_prefix.md). It verified
34,816 unit residues, 162,720 torus images, 528
mean-square comparisons, 10,922 chart entries and
10,922 paired determinants. All 21 binary eliminations
agreed with the evaluation formula. At size 64 the
three ranks were 848, 512 and 128 for multipliers
1, 2 and 16. The individual check times were 0.737,
0.084 and 0.830 CPU seconds. Independent prime-researcher
work derived the definite Hecke bound and checked
the torus projection, primitive correction, exponent
and an alternative incidence chart. The measurements
check the finite implementations of the formulas.
The target conclusion uses the spectral theorem and
the inequalities above.

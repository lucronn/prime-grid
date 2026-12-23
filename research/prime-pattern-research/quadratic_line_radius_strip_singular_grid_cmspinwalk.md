# Untwisted and sign-weighted mixing on the normalized tree

## Protocol · 2026-12-19

For every odd squarefree \(M>1\) supported on primes \(q\ge7\)
with \(2\) a square, predict a uniform operator bound
\(O((L+1)2^{-L/2})\) on mean-zero shell functions after \(L\)
independent signs of the [tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Predict the same bound on all shell functions when each path is
weighted by the product of its signs. On the generated group check
the extra character of the determinant and distinguish the case
where five is a square everywhere. Use one common sign for all
prime factors.

Test the tree-to-quaternion map and all shell transitions at 7
and then 31, with opposite square classes of five. Test accessibility
with one extra parity coordinate at both primes and their product.
Check the nonbacktracking graph at seven against an exact integer
test on its adjacency square. Use a nonsquare value of two as a
periodicity control and check the determinant exception at seven.
Reject a claimed identity on any mismatch. These are local tests
of the unconditioned walk with no production labels or large powers.

## Bound and scope

In coordinates \((x,u,v)\), let
\[
 T_d(x,u,v)=\tfrac12(x-6du+2dv,\ dv,\ -x-2du+2dv),
       \qquad d=\pm1 .
\]
This divides each signed tree step by two. The seed is
\((1,-1,-1)\). Take any squarefree \(M>1\) whose prime divisors
are \(q\ge7,\ q=\pm1\bmod8\), and set
\[
 X_q=\{x^2+12u^2-8uv+3v^2=8\}\subset\mathbb F_q^3,\qquad
 X_M=\prod_{q\mid M} X_q.
\]
Use **one common sign** at every prime in each step. On the uniform
\(\ell^2\) space let \(P_\pm F=(F\circ T_{-1}\ \pm F\circ T_{+1})/2\)
and let \(\Pi\) project to constants. For \(L\ge1\),
\[
 \boxed{\quad
  \max\big\{\|P_+^L-\Pi\|,\ \|P_-^L\|\big\}
    \le C_L
    =2^{-L/2}\frac{L-1+\sqrt{(L-1)^2+8}}2
    \le (L+1)2^{-L/2}.\quad}                                    \tag{1}
\]
Interchanging the two signs in the signed difference changes its
\(L\)-th power only by \((-1)^L\). The estimate applies equally to
adjoints. A fixed exterior permutation on either side preserves the
norm bound. It concerns independent uniform signs before conditioning.

Each \(X_q\) has \(q(q+(\frac{-10}{q}))\) points. Exactly two have
\(u=v=0\). The fraction on the simultaneous content axes at the
primes of \(M\) under uniform measure is therefore
\[
         \prod_{q\mid M}\frac{2}{q(q+(\frac{-10}{q}))}.
\]
At any other odd prime away from five with two a nonsquare, \(x^2=8\)
is impossible. The prime five is excluded by the original integral
norm equation and the nonsquare of two there.

## The two directed successors

Use the definite quaternion algebra of discriminant five and maximal
order \(\mathcal O\) in the [integer word count](quadratic_line_radius_strip_singular_grid_cmderivative.md).
Write its letters as \(e,f=\pi e\), with
\(\pi^2=-5,\ \operatorname{nrd}(e)=2\). The letter \(f\) has norm ten.
Set \(U^2=-2,\ V^2=-10,\ UV=-VU\) in the
[spin coordinates](quadratic_line_radius_strip_singular_grid_cmspinmove.md),
and let \(\pi_0=UV/2\). The trace-zero quaternion
\[
   X=P\pi_0,\qquad
   P=\big(2x+(2u+v)U+(2u-v)V\big)/4
\]
has norm ten on the normalized shell. This is an invertible linear
map to trace-zero coordinates at every \(q\mid M\). Indeed
\(1,U,V,UV\) are orthogonal for the norm, with squared norms
\(1,2,10,20\). Each letter \(g=e,f\) satisfies
\(g\pi_0=\pi_0\bar g\). Therefore the normalized wrap
\(P\mapsto gPg/\operatorname{nrd}(g)\) acts on \(X\) by conjugation
by \(g\). By the [two-flip formula](quadratic_line_radius_strip_singular_grid_cmspinmark.md),
the actual \(T_d\) is the wrap for \(d\) conjugated by the involution
\(J=\operatorname{Ad}(\pi)\). Equivalently in coordinates \(JX\)
the two actions are \(\operatorname{Ad}(e),\operatorname{Ad}(f)\).

At each \(q\mid M\), the algebra splits as matrices and
\(\mathcal O/q\mathcal O=M_2(\mathbb F_q)\). A trace-zero matrix
of determinant ten has separable characteristic polynomial
\(t^2+10\). All such matrices are conjugate under \(\mathrm{SL}_2\):
the centralizer in \(\mathrm{GL}_2\) has determinant onto
\(\mathbb F_q^\times\), by the split torus or the quadratic field
norm. Its order is \((q-1)^2\) or \(q^2-1\), respectively.
This proves the shell size and transitivity of
\(G_0=\prod_{q\mid M}\mathrm{PSL}_2(\mathbb F_q)\) on \(X_M\).

At two the maximal order is \(M_2(\mathbb Z_2)\). Consider its
three-regular tree of homothety classes of rank-two lattices, with
neighbors given by index two. Put
\(\Gamma_0=\mathcal O[1/2]^\times/\mathbb Z[1/2]^\times\).
The base vertex \(o\) is fixed precisely by the three projective
units of \(\mathcal O\). In fact a stabilizer element may be scaled
by a power of two to be a unit at every finite prime. The unit
\(\zeta\) of order three cycles the three neighboring lines modulo two.
The letter \(e\) moves \(o\) to a neighbor, so this group acts
transitively on vertices and simply transitively on directed edges.

Take the base edge \(o_*\to o\) with \(o_*\) the line \(\mathbb F_2\)
in the model \(\mathcal O/2\mathcal O=\operatorname{End}_{\mathbb F_2}(\mathbb F_4)\).
The kernel of \(e\bmod2\) is precisely this line, so \(eo_*=o\).
Its image is one of the other two lines. The element \(\pi\)
fixes the base edge and exchanges these two outgoing directions by
conjugation in \(\mathbb F_4\). Since \(\pi\) normalizes \(\mathcal O\),
the two successors of a directed edge labeled by \(g\in\Gamma_0\)
are exactly
\[
                         ge,\qquad g\pi e\pi^{-1}.               \tag{2}
\]

## A congruence graph and its spectrum

Projective reduction of \(\Gamma_0\) lands in \(G_0\), since the
norm is a power of two and two is a square at every prime in \(M\).
We prove surjectivity and the spectral estimate together, using
positive definite quaternary theta series. This also treats arbitrary
products of primes without any independence assumption on the signs.

For \(\gamma\in G_0\) take the rank-four integer lattice
\[
 L_\gamma=\{a\in\mathcal O:\ a\bmod q\in\mathbb F_q\gamma_q
                                      \text{ for all }q\mid M\},
\]
where each projective matrix specifies a line. Use the reduced norm
as quadratic form. Its bilinear Gram determinant is \(25M^6\):
the order has reduced discriminant five, and the index is \(M^3\).
All the lattices are locally isometric. At a prime dividing \(M\)
choose determinant-one representatives and send one to the other by
left multiplication in \(\mathrm{SL}_2(\mathbb F_q)\), lifted to
\(\mathrm{SL}_2(\mathbb Z_q)\) by elementary matrices. Elsewhere
the lattices coincide locally with \(\mathcal O\).

Here are the precise modular-form inputs.

* The theta series of an integral positive definite quadratic form
  of rank four is modular of weight two on \(\Gamma_1(N)\), for the
  least \(N\) making \(N\) times the inverse Gram matrix integral
  with even diagonal. We may use the common odd multiple \(25M^6\).
  The Gram matrix is nonsingular alternating modulo two, so its
  inverse has zero diagonal modulo two as well.
  [Voight, *Quaternion Algebras*, Definition 40.4.3 and Theorem 40.4.4](https://jvoight.github.io/quat-book.pdf)
* The differences of the theta series are cusp forms. At infinity
  the two constant terms are one. At \(a/c\) the leading limit of
  \(y^2\Theta(a/c+iy)\) as \(y\downarrow0\) is a common Gaussian
  integral times \(c^{-4}\sum_{r\bmod c}\exp(2\pi i a Q(r)/c)\).
  This follows by splitting the four-dimensional sum into residue
  classes and taking Riemann sums. The integral depends only on
  the determinant and the finite sums agree by local isometry and
  the Chinese remainder theorem. Thus the difference has zero
  constant term also at every rational cusp.
* Decompose this fixed cusp form by diamond characters and the
  classical oldform and newform decomposition. For a normalized
  primitive cusp eigenform of weight two and any character, at a
  prime away from its level the two roots of the Hecke polynomial
  have modulus the square root of that prime. Here every level
  divides the odd common level. The recurrence at two therefore
  bounds the coefficient at \(2^j\) by \((j+1)2^{j/2}\) on each
  newform. Old dilations by odd factors greater than one have zero
  coefficient there. This gives \(O_M((j+1)2^{j/2})\) for each
  difference, with no uniformity in \(M\) needed at this step.
  [Deligne, *La conjecture de Weil I*, Théorème 8.2](https://www.numdam.org/item/PMIHES_1974__43__273_0.pdf)

For \(j\ge1\), count elements of norm \(2^j\) outside
\(2\mathcal O\) with projective residue \(\gamma\). This count is
the theta coefficient at \(2^j\) minus the one at \(2^{j-2}\)
if \(j\ge2\), since multiplication by two preserves all the lines.
Such elements have only nonzero invertible reductions at \(q\mid M\).
Modulo the two signs they are precisely elements of \(\Gamma_0\)
moving \(o\) to distance \(j\). Indeed the two elementary divisors
at two have exponents \(0,j\) after taking the primitive integral
representative. Each vertex at distance \(j\) has six signed
representatives by the stabilizer calculation. Summed over
\(\gamma\) the count is therefore \(6\cdot3\cdot2^{j-1}\).
Since all pairwise differences are \(O_M((j+1)2^{j/2})\),
every \(\gamma\) occurs for all sufficiently large \(j\). This
proves surjectivity.

The kernel of reduction acts freely on vertices, since no nontrivial
projective unit reduces to a scalar at \(q\ge7\). An edge inversion
would square to a vertex stabilizer and would therefore be a
projective involution with trace zero. An invertible scalar cannot
have trace zero at these primes. Thus the quotient is an ordinary
three-regular graph with directed edges \(G_0\), allowing multiplicity.
Starting at the base vertex, the matrix counting length-\(j\)
nonbacktracking paths is obtained by summing the above counts over
each coset of the order-three stabilizer and dividing by six.
Each path has a unique tree lift. All other rows are translates.
Consequently on mean-zero vertex functions the path matrix has
norm \(O_M((j+1)2^{j/2})\).

For adjacency \(A\), the generating function of these path matrices
is \((1-t^2)(I-tA+2t^2I)^{-1}\), by deleting immediate reversals.
An eigenvalue \(|\lambda|>2\sqrt2\) on the mean-zero subspace
would give an uncancelled pole of modulus below \(1/\sqrt2\),
contradicting that coefficient bound. This excludes the bipartite
character as well. **Every nonconstant adjacency eigenvalue lies
in \([-2\sqrt2,2\sqrt2]\)** uniformly in \(M\).

## Operator norm on edges and the common parity bit

Write \(B\) for the average of the two nonbacktracking successors
on directed edges. For a unit adjacency eigenvector \(\phi\) of
eigenvalue \(\lambda\) write \(U,V\) for its tail and head lifts.
Then \(BU=V,\ BV=(\lambda V-U)/2\). Distinct orthogonal vertex
eigenvectors give orthogonal blocks, since the cross inner product
uses \(A/3\). Off constants the blocks have dimension two by the
strict bound \(|\lambda|<3\). On their joint orthogonal complement
after also removing the constants, both vertex sums vanish, and
\(B\) is minus edge reversal divided by two.

On a two-dimensional block \(B\) has norm one, since it is an
average of permutations and \(BU=V\). Its determinant is \(1/2\),
so its singular values are \(1,1/2\). Put \(Y=\sqrt2B\) and
\(t=\lambda/(2\sqrt2)\). With \(U_j(t)\) the Chebyshev polynomials
of the second kind, \(U_{-1}=0\), we have
\[
 Y^j=U_{j-1}(t)Y-U_{j-2}(t)I,\quad
 \|Y^j\|_{\rm F}^2=2+\tfrac12 U_{j-1}(t)^2\qquad(j\ge1).
\]
Indeed \(\operatorname{tr}Y=2t,\ \det Y=1,\ \|Y\|_{\rm F}^2=5/2\).
The larger singular value \(s_j\) of \(Y^j\) satisfies
\((s_j-s_j^{-1})^2\le j^2/2\) since \(|t|\le1\). Hence on
mean-zero edges, including \(j=0\),
\[
       \|B^j\|\le2^{-j/2}\frac{j+\sqrt{j^2+8}}{2\sqrt2}.
\]

Use the abstract group
\(\widetilde G=G_0\rtimes\langle\tau\rangle\), with one involution
\(\tau\) acting by conjugation by the reductions of \(\pi\).
It records the parity of the number of \(f\)'s, equivalently the
norm valuation at five modulo two. Keep this bit even when the
action of \(\pi\) is inner in every factor. With
\(R_aF(g)=F(ga)\) the ordinary step on this group is
\[
   P=(R_e+R_{\tau e})/2=\tfrac12(I+R_\tau)R_e .
\]
One step puts the result in the right-\(\langle\tau\rangle\)
invariants. Their restriction to \(G_0\) is isometric and the
induced operator is precisely (2), averaged. Taking \(j=L-1\)
gives \(C_L\) on the mean-zero group subspace. In particular the
two elements generate the entire extension, since a proper subgroup
would give a nonconstant fixed function.

Multiplication by the character \(\eta\) that is one on \(G_0\)
and minus one on its other coset conjugates \(P\) to the signed
operator. On the abstract group the exceptional line for the signed
operator is therefore \(\eta\). The actual projective image equals
the extension if five is nonsquare in any factor, and then \(\eta\)
is the determinant square-class character there. Its signed average
is fixed, even though its mean is zero. If five is square everywhere,
the actual image is \(G_0\), and the uniform measure on each coset
projects to the uniform measure on \(G_0\). Lifts from that image are
orthogonal to \(\eta\).

For the shell, lift a function by \(F(g)=f(g^{-1}x_0)\) for a
fixed shell point \(x_0\), in the coordinates \(JX\). This is an
isometry for uniform probability measures. Both cosets separately
give uniform shell points by transitivity of \(G_0\). Thus **every**
shell lift is orthogonal to \(\eta\). The right translations induce
the inverse point actions, so taking adjoints proves (1) for the
stated forward steps as well.

## Small checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinwalk.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinwalk.py)
constructed \(2\times2\) quaternion matrices independently of the
tree recurrence. At seven it found 168 directed edges and 56 vertices,
with the required two successors at every edge. Fraction-free
elimination proved \(8I-A^2+\mathbf1\mathbf1^{\mathsf T}\) positive
definite. Both signs agreed on all 56 and 930 shell points at seven
and 31. Adding the common parity bit gave orbits of sizes 112,
1,860 and 104,160 at seven, 31 and their product. At seven the
two determinants had opposite square classes. At eleven both
were nonsquares, so the ordinary group walk has a period-two
character outside the hypotheses.

The first run caught insertion of absent keys by the square-root
lookup in the shell-size check. Using a nonmutating lookup fixed
the control. Including this run the two checks took **.08 M4 CPU
seconds**, .11 summed wall, maximum RSS 20,971,520 bytes. The
coordinate and graph checks were finite. The uniform estimate uses
the theta-series and newform theorems above.

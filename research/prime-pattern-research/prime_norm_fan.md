# A half-circle count for the positive norm

Let \(Z=7\bmod8\) and count the positive integer solutions of
\(4x^2+3y^2=Z\). Both coordinates are odd. For a power of two
\(S=2^s\ge2\) put \(B=\lfloor\sqrt S\rfloor\). The physical
comparison below uses \(s=110730948\) and \(Z<2^{332192840}\).

## Vertices and adjacent edges

For a point \(P=(x,y)\) use the lattice
\[
 \Lambda_P=\{(a,b)\in\mathbb Z^2:ax+3by=0\bmod S\}.
\]
Its determinant is \(S\). Retain the **primitive lattice**
vectors in the half-square
\[
                       1\le a\le B,\qquad |b|\le B .
\]
Primitivity means the first lattice point on the ray.
Order these vertices by increasing \(b/a\). Join consecutive
vertices, with no edge from the last back to the first.

There is at least one vertex. Map the \((B+1)^2>S\) pairs
in \(\{0,\ldots,B\}^2\) to their linear residues modulo \(S\).
A nonzero difference of equal residues is short enough.
Neither coordinate can be zero, since both coefficients are
units and \(B<S\). Orient the difference by \(a>0\) and take
the first lattice point on its ray. This accounts for the
vertical cut of the half-circle and both closed square edges.

There are at most two vertices. Two vectors with the same
sign of \(b\) have determinant of magnitude strictly below
\(B^2\le S\). They must be collinear, and primitivity and
orientation identify them. When both signs occur, write the
vertices \(H_-,H_+\) in angular order. Then
\[
                         \det(H_-,H_+)=S .                  \tag{1}
\]
Indeed the triangle with these vertices and zero is contained
in the closed square. A further lattice point off the two
radial edges would give an intermediate ray, since its first
coordinate is positive. Primitivity excludes further points
on those edges. Pick's theorem in lattice coordinates gives
area \(1/2\), proving (1). Conversely two short opposite-sign
vectors of \(\Lambda_P\) with determinant of magnitude \(S\)
are a basis and give exactly this edge.

Thus each point contributes one to the vertex count minus
the adjacent-edge count, even when there is just one ray.
Taking this signed count modulo two gives the same parity
as counting all positive norm representations.

## Eliminate the edges before testing the label

Write a vertex \(H=g(u,\sigma v)\), with \(u,v>0\) coprime,
\(\sigma=\pm1\), and \(g\) its ordinary coordinate gcd.
Put \(M=S/g\). Replacing \(g\) by \(\gcd(g,S)\) preserves
membership, so primitivity forces \(g\mid S\).
Since \(g\le B<S\), \(M\) is even and \(u,v\) are both odd.
With \(L=ux+3\sigma vy\), the exact primitive conditions are
\[
    M\mid L \quad(g=1),\qquad
    L=M\ell,\quad \ell\text{ odd}\quad(g>1).                \tag{2}
\]
In the second case dividing \(H\) by two must leave the
lattice. No other common prime is possible.

Every edge has an endpoint with \(g=1\). Otherwise both
basis vectors would have even coordinates, but
\((3y,-x)\in\Lambda_P\) has both coordinates odd. Charge
the subtraction for the edge to its endpoint with \(g=1\).
When both have \(g=1\), charge it to \(H_-\).

This convention determines a weight \(w_S(H)\) using only
the direction and \(S\). Every \(g>1\) has weight one.
For \(g=1\) look for a positive pair \(c,d\le B\) with
\[
                             ud+vc=S .                     \tag{3}
\]
If \(H\) occurs, the possible partner is \((c,-\sigma d)\).
It automatically belongs to \(\Lambda_P\). In fact, for
any integer \(E\) of determinant one with \(H\), the vectors
\(H,SE\) generate a sublattice of \(\Lambda_P\) of the
same determinant. Every vector of determinant \(\pm S\)
with \(H\) is in this lattice and forms a basis with \(H\).
Thus there is at most one partner, by the same-sign bound.
Equivalently two distinct positive solutions of (3) would
have determinant a nonzero multiple of \(S\) of magnitude
less than \(B^2\).

The inclusive endpoint test for (3) uses
\[
 \max\!\left(1,\left\lceil\frac{S-uB}{v}\right\rceil\right)
 \le c\le
 \min\!\left(B,\left\lfloor\frac{S-u}{v}\right\rfloor\right),
 \qquad c=S v^{-1}\bmod u .
\]
At \(u=1\) use the sole class modulo one. Test the first
member of this progression at or above the lower endpoint.
The components \(c,d\) have the same parity and their gcd
divides \(S\). The resulting rule for \(g=1\) is

| Partner in (3) | Signs of \(b\) with weight one |
| --- | --- |
| Absent | Both |
| Both components even | Neither |
| Both components odd | Positive only |

All omitted weights are zero. The edge charge proves the
integer identity
\[
 \#\{P>0:Q(P)=Z\}
 =\sum_H w_S(H)\,
     \#\{P>0:Q(P)=Z,\ H\text{ satisfies (2) at }P\}.
                                                               \tag{4}
\]
In particular the weights can be computed before the first
norm query. Omitting the ordinary common content would lose
the retained endpoint of every edge with an even partner
and any isolated vertex of content greater than one.

## A count of the retained directions

Every odd slope \(r=x/(3y)\bmod S\) determines the lattice.
Conversely one can use \(x=3r,\ y=1\) to apply the geometry
to any odd slope, independently of \(Z\). A retained signed
ray with \(g=1\) fixes one slope. At \(g>1\) the condition
\(ur+\sigma v=M\ell\bmod S\) with \(\ell\) odd fixes
\(g/2\) different odd slopes. Since each slope has exactly
one retained endpoint, the signed direction counts \(N_g\)
obey
\[
 N_1+\sum_{\substack{g\mid S\\1<g\le B}}\frac g2 N_g=S/2,
 \qquad
 N_g=2\,\#\{u,v\le B/g:\ u,v>0\text{ odd},\ (u,v)=1\}
                         \quad(g>1).                       \tag{5}
\]
For example the unsigned coprime count at radius \(n\) is
\(\sum_{d\le n,\ d\ {\rm odd}}\mu(d)
 \lceil\lfloor n/d\rfloor/2\rceil^2\) by Möbius inversion.
Equation (5) counts the direction weights without finding
any edge individually. It does not weight the norm tests
by their success at the supplied label.

## Projected candidates and signs

For a signed reduced vector \((u,\sigma v)\) use
\[
 A=u^2+12v^2,\quad d_P=4\sigma vx-uy,\qquad
                     AZ=4L^2+3d_P^2 .
\]
Both \(A\) and \(d_P\) are odd. To test **both** signs
of \(b\) together, list positive magnitudes
\(\delta=|d_P|\le\lfloor\sqrt{AZ/3}\rfloor\) satisfying
\[
 \begin{array}{ll}
  3\delta^2=AZ\bmod 4M^2, & g=1,\\
  3\delta^2=AZ-4M^2\bmod 32M^2, & g>1 .
 \end{array}                                               \tag{6}
\]
The second line uses \(\ell^2=1\bmod8\) from (2).
After division by three each right hand side is one
modulo eight. For a square congruence modulo \(2^n\) here,
one can compute one root \(1+4t\) by solving
\(t+2t^2=(\text{right hand side}-1)/8\bmod2^{n-3}\).
The derivative in this last equation is odd, so precision
doubling suffices. For two odd roots, one of their sum
and difference has valuation exactly one. The other must
vanish modulo \(2^{n-1}\). Thus all roots give two classes
\(\pm\delta_0\) modulo \(2M^2\) or \(16M^2\), respectively.
This keeps both lifts of each sign in the original modulus.

Require \((AZ-3\delta^2)/4=\lambda^2\) to be an integer
square and check (2) using \(\lambda=|L|\). For
\(\lambda>0\) use the two trials \(\epsilon=\pm1\),
\[
       x'=\frac{u\lambda+3v\epsilon\delta}{A},\qquad
       y'=\frac{4v\lambda-u\epsilon\delta}{A}.               \tag{7}
\]
Require integral nonzero coordinates. Return the positive
point \((|x'|,|y'|)\) only for a retained sign
\(\sigma=\operatorname{sign}(x'y')\).
Indeed in these coordinates \(L=\operatorname{sign}(x')\lambda\)
and \(d_P=\operatorname{sign}(y')\epsilon\delta\).
Conversely any incidence with \(L\ne0\) can be reflected to
make the direction \((u,v)\) and the linear form positive.
The simultaneous sign reversal is then fixed. The two
trials give distinct absolute first coordinates when both
are integral, since
\((x'_+)^2-(x'_-)^2=12uv\lambda\delta/A^2>0\).

The derivative of the norm at \(P\) along
\((u,4\sigma v)\) is \(8L\). At \(L=0\), only \(g=1\)
and \(\sigma=-1\) can occur. The two trials in (7) are
simultaneous negatives and contribute **one** candidate.
Use only \(\epsilon=1\) there. The case \(\delta=0\)
cannot occur by oddness. No axis, orientation or derivative
correction remains in (4).

For example \(P=(13,13)\), \(Z=1183\) at \(S=32\) has
the isolated vertex \((3,-1)\) with \(L=0\). At \(S=16\)
the same point also has the vertex \((4,4)\), which takes
the full weight. The point \((43,3)\), \(Z=7423\) at
\(S=64\) has vertices \((7,-5),(3,7)\). Their determinant
is 64 and the positive second component wins the tie.

## Explicit work at the physical scale

Here \(S=2^{110730948},\ B=2^{55365474}\) and \(Z<S^3/16\).
Before the coprimality or partner tests, each \(g<B\)
has \(S/(4g^2)\) unsigned odd pairs, and \(g=B\) has one.
The sum over powers of two is **\((S+2)/3\)**. At most
\(S/4\) pairs require the test (3).

We have \(A\le13S/g^2\), giving
\(\delta<\sqrt{13/48}\,gM^2<gM^2\).
At \(g=1\) at most one positive magnitude below \(M^2\)
can occur in the two opposite classes of period \(2M^2\).
At \(1<g\le8\) there is again at most one, as the period
is \(16M^2\). For \(g\ge16\) the interval from zero through
\(gM^2\) contains \(g/16\) periods and at most \(g/8\)
magnitudes. Thus the total number of projected square tests
is at most
\[
 \sum_{\substack{g\mid S\\g<B}}\frac{S}{4g^2}
           \max(1,g/8)+B/8
                         =\frac{43S}{128}+\frac{B}{16}.
\]
Each successful square needs at most two sign trials.
The loop can stream one pair at a time using polynomial
space in \(\log Z\). This is \(O(S\,\mathrm{polylog}\,Z)\)
bit work for one count.

Conversely, even after the edge cancellation, (5) gives
\[
 \sum_{g>1}\frac g2 N_g
 \le \sum_{\substack{g\mid S\\1<g<B}}\frac{S}{4g}+B
 =\frac S4+\frac B2 .
\]
The unsigned loop on retained ordinary primitive directions
alone therefore has at least \(S/8-B/4>2^{110730944}\)
entries. This is a lower bound on explicit traversal of
this partition. The [grouped root tally](quadratic_line_radius_strip_singular_root_tally.md)
already has the same cube-root exponent. The determinant
test eliminates the edge list but leaves the individual
projected square tests to be aggregated.

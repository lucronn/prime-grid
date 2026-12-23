# Splitting the whole row at the odd wheel

## Protocol · 2026-12-19

Test an explicit alternative to the large root-of-unity
expansion for the [404 scalar requests](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Split each copy of \(G\) by the two exponent residues
modulo \(M\), and match before computing high products.
Calculate the exact number of compatible pairs of
exponent residues on **every** admissible start from
local conics. Compare its minimum and maximum to the
number before identifying equal squares. Check what
happens if dyadic low exponents are fixed first. Try
to prove both input sections contain noncancelling
monomials even at \(K/2-\ell-25\) additional low
bits per exponent. Charge both input sizes and
distinguish section activity from a nonzero answer.

Use the actual 3,352 primes of the winning wheel.
Compare local predictions to direct square maps for
every unit target at \(5,7,11,13,17,19\) and the
squarefree wheel 35. Require failure of plain division
by four per field component. For the three miniature
laws in the scalar replay compare the section-by-section
product to exact signed ideal parities on every
root and both children through the terminal period.
Test a missing odd match and a missing reflected sign.
Use a single low-priority local run. No production
power, factoring search, large transform or predictor.

### Refinement after the first controls

The independent paper check suggests taking the
lowest nonzero height separately in each input
section. Test whether this gives a nonzero product
at that height before the sum over sections and
before the final address filter. Also check whether
*some* pair of terms in every matching section can
come within one grid spacing of the required two
real outputs while satisfying both low congruences.

Use \(M=5,7,35,\ h=1,2\), and two distinct admissible
residue targets per modulus. Directly enumerate the
local exponent support and dyadic choices. Check
the lowest products with exact binary convolution
and their cyclic reductions. Round real solutions
to the specified coordinate classes by CRT and
check all low residues, orientations, height cut
and address errors. Do not infer that a nearby sum
actually contributes to the desired coefficient.
Bound the miniature enumeration by selecting one
dyadic match per odd section plus every dyadic match
on the first odd section of each target.

## Exact size of the odd split

For every start of the [whole-row search](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
and every child request, between \(2^{82158}\)
and \(2^{82162}\) matched odd sections remain,
with the upper endpoint excluded. This counts
distinct exponent pairs after identifying equal
square values. Each input section is nonzero even
after independently fixing any compatible low
\(83,197,605\) dyadic bits in **both** exponents.
In each matched product some coefficient survives
below the height cutoff. These statements concern
the whole sections. The final requested coefficient
can still vanish.

Write \(K=166490646,\ \ell=47693,\ T=2^K,\)
\(T'=M2^{K-\ell},\ R'=T'/2^{16}\). At height
\(y\in[175T'/1024,T')\) and oriented address
\(x_0\), a request for a node after \(e\) lifts
has \(x_*=x_0+iR'\), \(J=2^eR'/4\). It reads
degree \(Y=y/2-1\) and address \(X_*=(x_*-1)/4\)
modulo \(J\) in \(G(U,V)G(U^3,V^{-3})\)
over the binary field. Since \(M\mid R'\), the
odd matching equation is the same at every node.

For each factor use the [oriented coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
\(a=1\bmod4,\ b\) even, allowing both signs of
\(a\). The exponents before the factor of three
are \(k=(L-1)/4,\ m=(W+1)/8\), where
\[
       L=a^2+b^2,\qquad W=b^2+2ab-a^2 .
\]
For the second pair write \(c,d\) for the inputs.
When the first exponent residues are \((k,m)\)
modulo \(M\) the second residues must be
\(((Y-k)/3,(m-X_*)/3)\). This is a permutation
of the ambient residue space.

### Local sign orbits

In \((\mathbb Z/M)[\sqrt2]\) the matching equations
become
\[
 u^2+3v^2=C,\qquad
 u=a+b+b\sqrt2,\quad v=c-d+c\sqrt2,\qquad
 C=2(1+\sqrt2)(x_0+y\sqrt2).
\]
Indeed the two squares have coordinates
\((2L+W,L+W)\) and \((2L-W,L-W)\)
respectively, as in the [edge calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md).
Each change from the input coordinates is invertible.
The changes from the corresponding exponent pairs
to the square values have determinants of magnitude
32, also units. Each local \(C\) is a unit because
the wheel requires \((2y^2-x_0^2,M)=1\).

A split prime gives two fields of order \(Q=p\).
An inert prime gives one field of order \(Q=p^2\).
In each, with quadratic character \(\chi\), there are
\[
 N_Q=Q-\chi(-3),\qquad
 S_Q=\frac{N_Q+2[C\text{ square}]+2[C/3\text{ square}]}4
\]
coordinate pairs and distinct matched square values,
respectively. For the first formula factor the conic
when \(-3\) is a square, giving \(Q-1\) pairs. In
the nonsplit case a nonzero norm fiber in the
quadratic extension has \(Q+1\) elements. For the
second count, quotient by the two independent sign
changes. Their nontrivial fixed sets occur on the
axes, with simultaneous negation having no fixed
point. This gives the two corrections to division
by four. All results are exact before using any
assumption on the distribution of primes.

Take the product over 6,615 field components.
The raw coordinate count has bit length 95,386.
For each component the negative character of \(C\)
minimizes \(S_Q\) and the positive character maximizes
it, with ties if three is a nonsquare. The extremal
products have bit lengths **82,159** and **82,162**.
Both extrema occur. Any unit \(C\) is allowed by the
invertible local map on \(x_0,y\), and each choice
extends to a sampled start by the [CRT sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
As an independent coarse bound the product exceeds
\(M^2\delta/4^{6615}>2^{82151}\), by the local raw
counts and \(\delta>1/8\).

Giving both input exponents of each factor a common
unit multiplier modulo \(M\), independently for the
two factors, can group at most \(\varphi(M)\) matches
into a pair of orbits. This follows because specifying
the first residues fixes the second. Even granting
this grouping for free leaves more than \(2^{34465}\)
groups. This includes the formal scalings by powers
of two. Scaling residues alone need not preserve any
of the high coefficients.

### What survives at the binary section

Fix \(0\le h\le K/2-\ell-25=83197605\). The
second factor has \(2^{2h}\) possible residue
pairs modulo \(2^h\), each fixing the first by
the same matching rule. For an arbitrary matched
odd pair and any such dyadic choice, each input
has an oriented coordinate representative modulo
\[
                        B=M2^{h+2}.
\]
For the dyadic part use the [bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
from coordinates modulo \(2^{h+2}\) to \(L,W\)
modulo \(2^{h+3}\), with \(L=1\bmod4,\ W=-1\bmod8\).
The low \(k\) leaves one extra bit of \(L\) free.
Choose either lift and combine with any corresponding
odd square root by CRT. Center the two coordinate
representatives modulo \(B\). Then \(L\le B^2/2\)
and \(B<2^{K/2-23}\).

At the smallest degree in each fixed section,
the terms are distinct. Equality of both exponents
would give equal squares of two elements of the real
quadratic field, hence the same coordinates up to
common sign, fixed by the orientation. Also
\(|W|\le\sqrt2 L\). The product of the two lowest
degree coefficients is a nonzero Laurent polynomial
by the integral domain property. Its support has
diameter at most \(2\sqrt2(L_1+3L_2)/8<J\).
The weighted degree is below \(Y\). Consequently
the cyclic fold cannot kill this whole product.
This argument allows using the low dyadic sections
either before or after the odd sections.

At the largest \(h\) there are at least
\(2^{166477368}\) nonzero matched section products
when all these dyadic choices are enumerated.
The proof says nothing about their sum at degree
\(Y\). For instance the least degrees exhibited
above are far below that degree.

### Real feasibility near a specified slot

The same residue choices can put a pair of terms
close to the **requested** height and signed address.
For any \(x=x_0+iR'\) with \(|x|\le y\) take
\(y_*=y-2^{K-19}\). Choose real first coordinates
with \(L_1=y_*,\ W_1=x\) and real second coordinates
with \(L_2=y_*/3,\ W_2=-x/3\).
These exist because on the circle of radius
\(\sqrt L\), \(W/L=\sqrt2\sin(2\theta-\pi/4)\),
and \(|x|<\sqrt2 y_*\). In particular the initial
address \(x_0\) always works.

Round each of the four coordinates to its specified
class modulo \(B\), moving each by at most \(B/2\).
The two Euclidean displacements are at most \(B\).
The spectral norms of the quadratic forms are one
and \(\sqrt2\), so each \(L\) changes by less than
\(3B\sqrt T\), each \(W\) by less than \(5B\sqrt T\).
The resulting integer outputs
\(\tilde y=(L_1+3L_2)/2,\ \tilde x=(W_1-3W_2)/2\)
therefore satisfy
\[
 \begin{aligned}
 &0<y-\tilde y<2^{K-18}<R',\qquad
       |\tilde x-x|<2^{K-19}<R',\\
 &\tilde y=y\bmod 2^{h+1}M,\qquad
       \tilde x=x\bmod 2^{h+2}M .
 \end{aligned}
\]
Each such input term survives individually even at
this much larger radius. Equal degree and equal
folded address would give identical \(L\) and equal
\(W\) modulo \(2R'\). Three is invertible at every
period. Apply the same oriented bijection with
coordinate modulus \(2^{K-\ell-16}\), larger than
the entire enclosing coordinate box. The coordinates
then coincide. The two input terms can cancel against
other **pairs** in a product, and the high output
constraints remain essential. In particular these
approximate witnesses cannot stand in for an
exact slot at a nearby address.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.py) matched all 1,828
local targets. Plain division by four per field
missed 1,492. The section products agreed with
signed ideal parity on all 118,960 nodes of the
2,960 miniature trees, including all descendants
of even nodes. Removing the odd constraint changed
2,959 trees, even after correcting the scale of
the signed index. Forgetting the reflection changed
2,739 trees. The follow-up checked 246 leading
products, their cyclic reductions and rounded
witnesses with exact integer output tests.

The initial replay used .34 M4 CPU seconds, .35 wall
and 24,985,600 bytes peak RSS. The added witness
controls ran separately in .09 CPU seconds, .10 wall
and 25,477,120 bytes peak RSS. A prime-researcher
independently checked the orbit and low-product
arguments. Explicitly visiting the odd sections
even at one operation apiece and \(10^{15}\)
operations per second would require over \(2^{82108}\)
seconds per root. The [404-call price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows 38,646–43,595 seconds per call including
inputs and validation. An implicit sum across
sections would require a separate cost analysis.

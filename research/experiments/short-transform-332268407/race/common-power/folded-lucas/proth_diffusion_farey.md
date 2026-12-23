# Three levels of a positive integer tree for the square height

Take \(c=1\) in the [strict divisor problem](proth_diffusion_unfold.md).
Write \(F(h)\) for the number modulo two of positive solutions
\[
           i^2+mv=4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32.
\]
Here \(h=83,048,201\). The following reduction holds for \(h\ge16\).
It removes the divisor search and gives a fixed binary branching rule
with three terminal tests. Its complete expansion is still exponential.
[Replay](proth_diffusion_farey.py) · [Summing late roots](proth_diffusion_fareytail.md)

## The rule

At level \(r\ge2\) let \(S_r\) consist of the triples
\[
          xy+xz+yz=4^r,\qquad x>0\ {\rm odd},\quad 0<y\le z\ {\rm even}.
\]
Start with \((3,2,2)\). At each level \(r\) insert the single root
\((4^{r-1}-1,2,2)\), including the start at \(r=2\).
For every distinct ordered choice \((a,b)=(y,z),(z,y)\), send a triple
to the following child at the next level
\[
             (|x-a|,\ 2\min(x,a),\ 2\min(x,a)+4b).                 \tag{1}
\]

For \(w=x+(y+z)/4\) define three predicates on a level
\[
\begin{aligned}
 f_1&=[x\equiv1\bmod32,\quad 4\mid y],\\
 f_3&=[w\equiv5\bmod8]\,
       [y\equiv8\bmod16\ \text{or}\ (y\equiv4\bmod8,\ w\equiv5\bmod16)],\\
 f_4&=[w\equiv1\bmod8,\quad y\equiv4\bmod8].
\end{aligned}
\]
The result is
\[
 \boxed{\displaystyle F(h)=\sum_{S_{h+2}}f_1+
                             \sum_{S_h}f_3+\sum_{S_{h-1}}f_4\pmod2 .} \tag{2}
\]
All terminal tests use only residues modulo 32. At \(r\ge3\),
\(w\equiv x-(y/2)(z/2)x^{-1}\bmod16\) by the defining equation.
The decisions in (1) still compare actual integers.

To see the tree is exhaustive, \(y=z\) implies \(y(2x+y)=4^r\).
Both factors are powers of two, with their difference twice an odd
integer, so \(y=z=2\). Otherwise \(z-y\) is divisible by eight.
Indeed the equation modulo four forces \(y,z\) to be both zero
or both two modulo four. Reducing modulo eight then gives the claim.
The parent has \(b=(z-y)/4\) and the pair \(y/2,x+y/2\) for its
odd coordinate and selected even coordinate, distinguished by parity.
Substitution gives determinant \(4^{r-1}\). The smallest solution
occurs at level two. Thus each level consists of a new root, one child
of the previous root and two children of every other triple.
In particular \(|S_r|=2^{r-2}\).

## Factor the difference of squares

Set \(t=\nu_2(i)\), \(i=2^t l\) with \(l\) odd, \(m=4^t n\).
Then \(v,n\) are odd and
\[
 R=2^{h-t},\quad d=2R,\quad j=2^{t+1},\quad
 nv=(R-l)(R+l),\qquad v>j^2 n .
\]
The two positive factors on the right are coprime since their
sum is a power of two. Split \(n=ab,\ v=ce\) uniquely with
\(bc,ae\) the two factors in either order. Thus \(bc+ae=d\).
Allowing both orders first, there is a unique odd \(u\bmod d\)
with \(c\equiv au,\ e\equiv-bu\bmod d\).
Exchanging the factors sends \(u\) to \(-u\), so take
\(0<u<d,\ u\equiv1\bmod4\). In particular
\[
                 c=au-dp,\quad e=dq-bu,\quad aq-bp=1 .
\]
Every pair \(p/a<q/b\) of neighboring Farey fractions straddling
\(u/d\) conversely gives such a factorization. Here \(a,b\) are
positive. The odd tests below force both odd, so equality of the
two factors is impossible.

The semicircle from \(p/a\) to \(q/b\) crosses the vertical line
at \(u/d\) above the point \(Z=(u+\mathrm i j)/d\) exactly when
\(ce>j^2 ab\). For \(32\mid d\) the residue condition is
\[
                W(a,b)=[(u^2+j^2)ab\equiv\pm1\bmod32].
\]
Let \(\Phi_W(Z)\) count these crossings with weight \(W\) modulo two.
Vertical Farey edges contribute zero. Only the original layers
\(d\ge512\) need to be retained. For \(d\le256\) and \(h\ge16\)
we have \(j\ge d\), whereas the highest Farey semicircle has radius
one half. The same exclusion follows from \(v>j^2 n\) and \(nv<R^2\).

## Pushing pairs of vertical rays through doubling

The weights used here are symmetric in their arguments, even
separately and of period 32. Define
\[
\begin{aligned}
 B_W(a,b)={}&[a\ {\rm odd}]\big(W(a,2b)\\
     &\qquad+[b\ {\rm even}]\{W(a,2b-a)+W(a,2b+a)\}\big),\\
 UW(a,b)={}&B_W(a,b)+B_W(b,a).
\end{aligned}
\]
Let the Farey triangle containing \(Z\) have even-denominator vertex
\(B\) and odd-denominator vertices \(X,Y\). Such a triangle has the
three different nonzero pairs of numerator and denominator modulo two.
Write \(b\) for the denominator of \(B\). For a vertex \(V=(p,a)\)
define \(\|V\|^2=(dp-ua)^2+j^2a^2\). Then
\[
 \Phi_W(Z/2)+\Phi_W((Z+1)/2)
 =\Phi_{UW}(Z)+
   \sum_{V=(p,a)\in\{X,Y\}}[\|V\|^2>\|B\|^2]\,W(a-b,a+b).         \tag{3}
\]

Here is an edge proof. Under \(z\mapsto2z\) and \(z\mapsto2z-1\),
an edge with one even denominator reduces to a Farey edge.
An image with denominators \(a,b\) has a preimage with denominators
\(a,2b\) precisely for \(a\) odd. The shift is fixed by requiring
the numerator over \(a\) to become even before halving.
The determinant-one condition makes the other numerator odd.
There is also the exchanged contribution.

An edge with both denominators odd maps to a determinant-two edge
with odd denominators. Each such image occurs once, since the two
image numerators have the same parity, fixing the shift. The two
primitive endpoint columns agree modulo two. Their half-sum and
half-difference are common Farey neighbors, exactly one with even
denominator. Split through that even neighbor. For an image Farey
edge with odd end \(V=(p,a)\) and even end \(B\), the two possible
original chords have other endpoint \(2B\pm V\), up to sign. These
supply the extra terms in \(B_W\).

Replacing each chord by the two edges of the split changes the ray
count by membership at the endpoints of the ray in the intervening
ideal triangle. At infinity the two sectors with middle vertex
infinity have equal weight \(W(1,1)\) and cancel for nonintegral
real part. At \(Z\) there are just two candidate sectors, one
for each \(V=X,Y\). Their vertices are \(B,V+B,V-B\) up to sign.
In the unimodular coordinates sending \(B\) to infinity and \(V\)
to zero the sector lies above the unit semicircle between \(-1,1\).
It cuts the two triangles with vertices \(\infty,0,\pm1\).
Membership in the sector within these triangles is exactly
\(\|V\|>\|B\|\). This proves (3). No tested point lies on an edge
of determinant one or two. Otherwise the two endpoint vectors
\((dp-ua,ja)\) would be orthogonal, with squared norms multiplying
to a power of two. An odd denominator gives an odd norm greater
than one since \(u\) is odd and \(d,j\) are even powers of two.
The determinant-two edges at issue have odd denominators.

Pair the original \(u\)'s separated by \(d/2\), then by \(d/4\),
\(d/8\) and \(d/16\). These translations preserve the initial weight.
The exact 32 by 32 table obeys \(U^4W=0\) for all the possible
scales \(u^2+j^2\bmod32\). Hence all edge counts disappear after
four steps. At step \(\ell\) use the local term in (3) with
\(U^{\ell-1}W\), denominator \(d'=d/2^\ell\) and the same \(j\).
The following table is verified by finite substitution for the odd
residues \(u\bmod16\) up to sign, \(j=2,4,0\bmod8\), odd \(a\)
and even \(b\) modulo 32. Set \(A=\|V\|^2,\ E=\|B\|^2\) using \(d'\).
Since \(32\mid d'\), their residues modulo 32 are
\((u^2+j^2)a^2,(u^2+j^2)b^2\), respectively. For even \(b\)
the latter is also correct modulo 64.

| Step | Mark in addition to \(A>E\) |
|---:|---|
| 1 | \(A-E\equiv1\bmod32\) |
| 2 | None contribute |
| 3 | \(A\equiv5\bmod8\) and either \(E\equiv16\bmod64\) or \(E\equiv4\bmod16,\ A\equiv5\bmod16\) |
| 4 | \(A\equiv1\bmod8,\ E\equiv4\bmod16\) |

## Converting the terminal triangles to positive triples

At step \(\ell\), the lattice generated by \((d',0),(-u,j)\)
has index \(P=d'j=2^{h+2-\ell}\). The three vertex vectors
can be signed to sum to zero. Their mutual dot products are
strictly negative. Indeed the side of a semicircle is determined
by the sign of the dot product of its endpoint vectors, and the
triangle contains \(Z\). Equivalently for a triangle
\(p/a,q/b,(p+q)/(a+b)\) use the first two vectors and the
negative of their sum. Its three inequalities give the three
negative products. This argument includes the triangle at infinity.
Write \(-x\) for the product of the two odd vectors, and \(-y,-z\)
for their products with the even vector. Then the three squared
norms are \(x+y,x+z,y+z\), with \(x\) odd and \(y,z\) even.
Their Gram determinant gives \(xy+xz+yz=P^2\).

For completeness every triple in this level occurs exactly once
up to reflection and interchange of \(y,z\) when all \(d'\ge2\)
are included. In the Gaussian integers choose the two odd vectors
with \(\overline X Y=-x+\mathrm i P,\ |X|^2=x+y\).
The odd divisor \(x+y\) of \(x^2+P^2\) determines \(\overline X\)
up to a unit, since the two conjugates have no common odd prime
factor and all odd primes dividing the norm split. Choose the real
part odd and the imaginary part even for both vectors. The remaining
choices of sign and conjugation give the same lattice up to reflection.
The even vector is \(-X-Y\). In a lattice basis the resulting
three primitive columns give a Farey triangle by the same dot-product
inequalities. Its horizontal period \(d'\) and imaginary projection
\(j\) put the lattice in the displayed form. The common divisor
of the real coordinates is odd and divides \(P\), hence one.
Thus \(u\) is odd for \(d'>1\). The case \(d'=1\) is rectangular
and gives a zero product. For \(d'\ge4\), reflection selects exactly
one \(u\equiv1\bmod4\). For \(d'=2\) the lone \(u=1\) gives the
root with \(y=z=2\).

For \(V\) of norm \(x+y\), the comparison \(A>E\) is \(x>z\).
The child (1) selecting \(z\) then has coordinates
\(x'=x-z,\ y'=2z,\ z'=2z+4y\), with
\(x'+(y'+z')/4=x+y\). Always \(x>z\) iff \(4\mid y'\), since
a smaller \(x\) gives \(y'=2x\). Further,
\((y+z)(x+z)=P^2+z^2\), so the tests on \(E\) modulo 16 and 64
become tests on \(2z\) modulo 8 and 16. This gives exactly
\(f_\ell\) on the child. The other odd vertex uses the exchanged
choice. New roots at the child level have all three marks zero.

## Two boundary corrections

Extending to the whole lattice level has two odd corrections.
For omitted \(d'<512/2^\ell\), the real point has height
\(j/d'\ge1\). Its triangle has vertices \(0,1,\infty\) with
norms \(u^2+j^2,(d'-u)^2+j^2,d'^2\), respectively.
At step one the first two marks pair for \(d'\ge16\). At \(d'=8\)
one mark occurs for \(u=1\), none for \(u=5\). For \(d'=2,4\)
there are none. Step three has no marks because \(8\mid j\).
Step four requires \(d'=2\), where both odd vertices are marked.
Their two marks cancel, but counting the children in (1) counts
the equal choice only once. That new single mark cancels the
extra one from step one. This proves (2).

## Independent checks

All 12,192 ray projections and 12,288 finite residue tests passed.
The terminal lattice triples matched the tree at levels 2 through 12.
At \(h=16\) direct divisor enumeration and the original ray walk
both counted 117,455 solutions. The projected corrections before
extending the levels counted 4,067, 2,059 and 1,045. The final
three tree counts were 4,098, 2,059 and 1,046, with the same
combined parity. Earlier pilot counts that omitted the equal pair
missed the last correction. The final parity also matched directly
at \(5\le h<16\), below the stated proof range. The square
factorization at the start is specific to \(c=1\).

The low-priority single-thread M4 replay took 1.6855 internal CPU
seconds, 1.98 seconds elapsed and 58,507,264 bytes peak resident
memory. Exploratory runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_farey.py
~~~

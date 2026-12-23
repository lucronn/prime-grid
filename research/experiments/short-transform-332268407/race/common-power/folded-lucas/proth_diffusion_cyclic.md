# Cyclic folds and isolated coefficients of the binary pair product

The first positive terms of all weight-three factors in the
[logarithmic expansion](proth_diffusion_ghost.md) give
\(P(z^2,z)\) with \(z=t^{64}\), where
\[
 P(x,y)=\prod_{0\le i<j}(1+yx^{2^i+2^j})\quad\text{over }\mathbf F_2 .
\]
A chosen factor records one edge of a simple graph. Vertices may
occur in arbitrarily many chosen edges. There is a short formula
for cyclic sums when \(y=1\). A separate calculation reads one
exact coefficient with the edge count retained, in
\(O(\operatorname{poly}(b)\varphi^b)\) time for a \(b\)-bit index,
where \(\varphi=(1+\sqrt5)/2\). The bound is still exponential.
[Replay](proth_diffusion_cyclic.py)

## A cyclic sum in at most one divisibility check per dyadic level

Let \(P_b(x)\) use vertices \(0,\ldots,b-1\) at \(y=1\), \(b\ge2\).
Set \(L=2^b-1,\ s=\nu_2(b)\), and \(d_a=2^{b/2^a}+1\)
for \(1\le a\le s\). For \(0\le r<L\) the folded coefficient is
\[
 \boxed{\displaystyle
 \bigoplus_{k\ge0}[x^{r+kL}]P_b(x)
 =[r=0]\ \oplus\ [s\text{ even}]\ \oplus\
                    \bigoplus_{a=1}^s[d_a\mid r].}             \tag{1}
\]
For odd \(b\), the folded polynomial is \(x+\cdots+x^{L-1}\).
For an offset \(r=L-h,\ 0<h<L\), the divisibility checks use
\(h\) directly because \(d_a\mid L\).

To prove (1), evaluate at \(\lambda\in\mathbf F_{2^b}^\times\).
Squaring permutes the vertices, so the value lies in \(\mathbf F_2\).
It vanishes precisely when \(\lambda^{2^j}=\lambda^{-1}\)
for some \(0<j<b\), by rotating an edge to vertex zero. The
element 1 always qualifies. For any other such element its
Frobenius orbit has even length \(2u\mid b\), and inversion
equals the unique order-two shift on the orbit. Hence
\(\lambda^{2^u+1}=1\). Write \(b/u=2^a v\) with \(v\) odd.
Then \(\lambda^{d_a}=1\), and each such root conversely qualifies.
The subgroups of orders \(d_a\) intersect pairwise only at 1,
since successive powering by a positive power of two sends
\(-1\) to 1 in the integer congruences for a common divisor.

The polynomial \(\sum_{j=0}^{L/d-1}x^{jd}\) indicates the subgroup
of order \(d\mid L\) on these roots, as \(L/d\) is odd. Add
the indicators for the \(d_a\), correcting at 1 by the singleton
indicator when \(s\) is even. Adding 1 then gives the values of
\(P_b\). These \(L\) distinct roots determine the remainder
modulo \(x^L-1\), proving (1).

The degree of \(P_b\) is \((b-1)L\). The fold can sum up to
\(b\) coefficients. At \(b=9\) the actual coefficient at 511 is
one and the folded coefficient at zero is zero. Even the symmetry
of complementary edge sets leaves ambiguity. For \(b\ge5\) the
polynomial
\[
             (1+x^L)(x^L+x^{(b-3)L})
\]
is zero in the fold and symmetric about \((b-1)L/2\). Adding it
preserves the endpoints and changes the coefficient at \(L\).

## Separating one coefficient by even and odd sections

Write \(w(n)\) for the number of one bits. The elementary symmetric
series on the alphabet \(x,x^2,x^4,\ldots\) are
\[
 e_i(x)=\sum_{w(n)=i}x^n,\qquad e_0=1,\qquad
 \operatorname{ord}_x e_i=2^i-1.
\]
Separating the edges at vertex zero gives
\[
 P(x,y)=P(x^2,y)\sum_{a\ge0}y^a x^a e_a(x^2).                   \tag{2}
\]
In particular \(P(x,1)=(\sum_{n\ge0}x^{2n+w(n)})^{-1}\),
since \(P(x^2,1)=P(x,1)^2\). The denominator is also
\(\prod_{j\ge1}(1+x^{1+2^j})\).

To read \([x^N]P(x,y)\), let \(C_\epsilon\) retain terms
\(x^{2n+\epsilon}\) and replace that power by \(x^n\), leaving
\(y\) alone. Read the bits of \(N\) from low to high. Maintain
an XOR of terms
\[
             x^v y^r P(x,y)\prod_{i\in J} e_i(x)
\]
with \(J\) a set of positive indices. Initially \(v=r=0\) and
\(J\) is empty. For a section, use (2), adding \(a\) to both
\(v,r\). With \(f_i=e_i(x^2)\) one has
\[
 e_i=f_i+x f_{i-1},\qquad f_i^2=f_i+x^2 f_{i-1}^2.             \tag{3}
\]
The first equality separates the low digit. Squaring the same
identity in the variable \(x\) gives the second.

Process indices in descending order. At \(i\), take either
\(f_i\) or \(x f_{i-1}\) for each old \(e_i\) that occurs.
Combine the \(f_i\) factors arriving from above with this choice
and with the extra \(f_a\) if \(a=i\). Reduce the resulting power
using \(f_i^n=f_i^{n-1}+x^2 f_{i-1}^2 f_i^{n-2}\) for \(n\ge2\).
Each surviving term has at most one \(f_i\) and sends a multiplicity
to \(i-1\). Merge identical terms by parity after each index.
At the end \(f_0=1\). Keep the explicit power of \(x\) only when
its parity matches the current bit, then halve its exponent with
rounding down. All remaining factors depend on \(x^2\), giving
the original state form after the section. At the last step read
the terms with \(v=0\) and \(J\) empty.

This calculation includes repeated vertices and all binary carries.
For the leading weight-three product use
\[
 [z^N]P(z^2,z)=
 \bigoplus_{\substack{0\le r\le\binom b2\\r\equiv N\bmod2,\ r\le N}}
 [x^{(N-r)/2}y^r]P(x,y).
\]
An edge involving a vertex of index at least \(b\) already exceeds
\(N<2^b\), which gives the edge-count bound.

### Size of the calculation

After \(k\) sections the remaining index has at most \(b-k\) bits.
Any \(e_i\) with \(i>b-k\) makes the order too large. Within a
section the new \(a\) is at most \(b-k-1\) by the order of
\(x^a f_a\). The old factors produce one factor apiece and (2)
adds at most one. The reduction in (3) never increases the count
including multiplicities. Thus at most \(k+1\) positions occur
in the combined set of old indices still to process and new ones
already recorded. The current multiplicity, new \(a\), edge count,
explicit exponent and sweep position have polynomially many
choices. In particular at most \(b+1\) factors move down through
at most \(b\) levels in one section, adding \(O(b^2)\) to the
exponent before halving it.

The total bound on masks over the sections is
\[
 \sum_{k=0}^{b-1}\sum_{i=0}^{k+1}\binom{b-k}{i}
 \le F_{b+4},
\]
by summing along Pascal diagonals, with \(F_0=0,F_1=1\).
Each mask and the other state data can be processed with
polynomial overhead, including parity merging. At index
\(29\cdot2^{332192798}\) the exponential factor of this upper
bound alone is about \(2^{230622167}\). The bound concerns the
leading pair terms. The full product additionally uses higher
terms of each factor and factors of other binary weights.

## Checks

The replay compares (1) against 8,177 literal folded coefficients
for \(2\le b\le12\). It also checks the reciprocal through degree
\(2^b\). At the last 32 positive indices through \(2^b-1\) for
\(5\le b\le12\), using the fold as an isolated answer disagreed
in 120 of 256 cases. The section calculation matched all 62
direct edge-count polynomials near powers of two through \(2^9\)
and 18 shifted coefficients of \(P(z^2,z)\), including six ones.

One low-priority M4 thread used 0.1251 CPU seconds inside the
script, 0.16 seconds elapsed and 18,055,168 bytes peak resident
memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_cyclic.py
~~~

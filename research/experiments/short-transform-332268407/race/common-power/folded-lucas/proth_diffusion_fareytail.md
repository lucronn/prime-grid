# Summing the late roots of the square-height tree

In the [positive integer tree](proth_diffusion_farey.md), put
\(h=83,048,201=2n+1\), so \(n=41,524,100\). The following
terminal nodes have combined parity **zero**. A root's level
is the level where its equal-even triple was inserted.

| Test | Terminal level | Included root levels, inclusive | Nodes | Parity |
|---|---:|---:|---:|---:|
| \(f_1\) | \(2n+3\) | \(n+1\) through \(2n+3\) | \(2^{n+2}\) | 1 |
| \(f_3\) | \(2n+1\) | \(n\) through \(2n+1\) | \(2^{n+1}\) | 0 |
| \(f_4\) | \(2n\) | \(n-1\) through \(2n\) | \(2^{n+1}\) | 1 |

This discards \(2^{41524103}\) terminal nodes by an exact calculation.
Their fraction of the three full levels is only
\(1/(11\cdot2^{n-5})\). Earlier roots still dominate this expansion.
The [power-of-four divisor calculation](proth_diffusion_strictsquare.md)
uses another partition of the original sum. The two removed sets
have no established disjointness. [Replay](proth_diffusion_fareytail.py)

## Descendants up to the first comparison change

For a root at level \(r\ge5\), let \(s\) be the number of child
steps so far. For \(0\le s\le r-1\) put \(J=2^{s+1}\). The exact
list of descendants is
\[
 (x,y,z)=\left(4^{r-1}-u(J-u),\quad Ju,\quad J(J-u)\right),
 \qquad u\ {\rm odd},\quad 1\le u\le J/2 .
\]
Indeed \(x-z=4^{r-1}-J^2+u^2>0\) through \(s=r-2\).
Taking either even choice in the child rule replaces \(u\)
by \(u\) or \(J-u\) while doubling \(J\). They coincide only
at the initial root. This proves the list by induction.
At age zero it has one entry, and at positive age \(2^{s-1}\).

The combined masks \((f_1,f_3,f_4)\) for these lists are
\((0,0,1)\) at age one and \((1,0,0)\) at age three.
All other ages in this range give zero. Direct substitution
suffices for ages zero through three. For \(s\ge4\) only
\(f_1\) can contribute, with \(x\equiv u^2\bmod32\). The
interval contains a whole number of periods of length 16, each
with two hits at \(u\equiv\pm1\bmod16\).

## The next two child steps

At age \(r-1\) take \(J=2^r\). Then
\[
       x=(J/2-u)^2,\quad y=Ju,\quad z=J(J-u).
\]
Here \(x<z\), \(32\mid y,z\), and \(x\equiv u^2\bmod32\).
The first-generation children have smaller even coordinate either
a multiple of 32 or twice an odd number. Thus \(f_4=0\) one step
later. Two steps later the combined \(f_3\) vanishes, and the
combined \(f_1\) is
\[
                    [x>3y,\quad u^2\equiv1\bmod32].
\]

To check this, for first choice \(a\in\{y,z\}\) write \(b\) for
the other. If \(x>a\) then \(a=y\), and the next odd coordinate
is \(x-y\) against \(2y,2y+4z\). Only \(x-y>2y\) can give \(f_1\)
and \(f_3\) is impossible. For \(x<a\) the three child residues
are \((-x,2x,2x)\) modulo 32. Selecting an even parameter smaller
than the new odd one gives odd output \(-3x\bmod32\), which is
five modulo eight. The new \(w\) is \(x\bmod16\), which is one
modulo eight. Both tests therefore vanish. Selecting a larger
even parameter gives a smaller even output twice an odd number,
which fails both tests.

For \(f_1\) at \(r=n+1\), the surviving condition becomes
\(0<u<(4-\sqrt{15})2^n,\ u\equiv\pm1\bmod16\). The
[earlier root](proth_diffusion_triangularpair.md) has
\(\lfloor 2^n\sqrt{15}\rfloor\equiv15\bmod64\).
Consequently the largest possible integer is zero modulo 16.
The two residue classes together have even count.

## Three child steps

For \(f_4\) after three steps take \(r=n-1\). Starting a step
at \((p,a,b)\) with \(a,b\) even, the branch selecting \(a\)
contributes to \(f_4\) one step later iff
\[
                p>a,\qquad a\equiv2\bmod4,\qquad p+b\equiv1\bmod8 .
\]
Apply this rule twice backwards. From first child
\((p,a,b)\), the second choice \(a\) can produce a marked
grandchild's child only for \(p<a\), since \(p>a\) would give a
multiple of four as the next smaller even coordinate and both even
coordinates agree modulo four. For \(p<a\), the next triple is
\((a-p,2p,2p+4b)\). Both possible final \(w\)'s are one modulo
eight. Indeed \(a+p\equiv1\bmod8\) for both first child types,
and \(4b\) is divisible by eight. The final contribution is
\([a>3p]+[a>3p+4b]\) modulo two. Exchange \(a,b\) for the other
second choice.

In the first child from selecting \(y\), the combined result is
\([3y<5x,\ 3x<5y]\). In the first child from selecting \(z\) it is
\([3z<5x+4y,\ 4y<3z+3x]\). These reductions use
\(4z>3x+3y\) and \(5x<3z\), both obtained from \(0<u<J/2\)
in the displayed parametrization. Solving the two pairs of
inequalities for \(u/J\) gives the open intervals
\[
  \left(\frac{8-\sqrt{55}}6,\frac{8-\sqrt{39}}{10}\right),
  \qquad
  \left(\frac{\sqrt{39}-2}{10},\frac{10-\sqrt{55}}6\right).
\]
The replay computes two integer roots \(V=\lfloor J\sqrt a\rfloor\)
and verifies \(0\le aJ^2-V^2\le2V\) for each. Their residues
modulo 60 are 13 for 55 and 18 for 39. Thus the four endpoint
floors after multiplication by \(J\) are respectively 0, 0, 0, 3
modulo four. Counting positive odd integers through \(b\) uses
\(\lfloor (b+1)/2\rfloor\). This gives even parity over both
intervals, completing the table.

## How much information do the branches need?

Take \(j=2^{n-1}\). At level \(2n\) two actual nodes are
\[
      (16j^2+1-j,j,j^2-j),\qquad
      (4j^2+1-2j,2j,4j^2-2j).
\]
They occur at \(u=1\) in the initial formula for ages \(n-2,n-1\).
Both have \(x>z>y\) and identical low 41,524,099 bits in each
coordinate. Their \(f_4\) values and the \(f_3\) values on the
immediate children vanish. After three steps there are eight
\(f_1\) hits for the first node and one for the second. To certify
these comparisons the replay substitutes \(j=2^{16}\). Every
comparison is the sign of a quadratic in \(j\). The integer
coefficients of coordinates and differences through the first three
steps are bounded in magnitude by \(2\cdot16\cdot6^3\), by the
absolute row sums of the child maps. Therefore the leading nonzero
coefficient fixes each sign for every \(j\ge2^{16}\). All residues
modulo 32 also agree. The three-level response cannot be assigned
per node using only those low bits and the current coordinate order.
This leaves possible identities across nodes.

## Checks

The replay checked 8,176 nodes in the initial parametrization
and 4,088 nodes at the comparison change for root levels 5 to 13.
It compared all the extra steps to explicit children. The
low-priority single-thread M4 replay including the target square
roots took 0.6733 internal CPU seconds, 0.90 elapsed seconds and
149,667,840 bytes peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareytail.py
~~~

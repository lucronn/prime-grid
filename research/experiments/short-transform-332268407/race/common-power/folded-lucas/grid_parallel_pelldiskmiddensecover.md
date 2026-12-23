# How the grid boundary can determine a shortened result

For the [dense grid](grid_parallel_pelldiskmiddense.md) I tested whether
a shortcut could retain just the lowest k bits of the congruence while
preserving the 27-byte output. I kept the same prime candidates and the
same field weights throughout.

At every depth from 1 through **166,096,361** the shortcut can produce
**any of the \(2^{216}\) outputs** by adjusting the outer boundary of the
count. One fixed adjustment gives the same prescribed output at all
these depths. All the boundaries are monotone staircases and cover the
same exact representations. The actual 27-byte answer at depth
332,192,810 remains unknown.

For example, 98 small changes made the shortcut select only position
10. Its mark is provably zero. The [archive replay](grid_parallel_pelldiskmiddensereuse.md)
and a separate modular power check give
\[
 p=665765279,\qquad 1+301\cdot2^{332192812}
       \equiv12699440p\bmod p^2 .
\]
Here p is prime and 119 modulo 120. If the mark were one, the unique
prime of odd valuation would be p and the number would be p times a
square. That is impossible modulo 5.

[Replay and controls](grid_parallel_pelldiskmiddensecover.py)

## Exact and shortened sums

Use \(q=332192812,\ Q=2^q,\ L=2^{q/2},\ H=2^{27},\ M=H-1\).
The top norm is \(B=1+(1+30M)Q\). Work in the same binary polynomial
quotient by R as the [decoder](grid_parallel_pelldiskmiddense.md#the-216-coefficients),
where \(X^M=1\). For positive x and y use only integral values of
\[
 g=(x^2-1)/24,\qquad h=(y^2-1)/10,\qquad b=(Q-16)/120,\qquad D=Q/4.
\]
At depth d retain pairs with \(g+h-b=0\bmod 2^d\) and sum
\[
                    X^{(g+h-b)D^{-1}\bmod M}
\]
over the chosen region. Take the inverse modulo the odd M.

At \(d=q-2\) the norm \(5x^2+12y^2\) is \(1+Q(1+30j)\)
for some integer j. Positivity gives \(j\ge0\). Any region containing
the quarter ellipse up to B and contained strictly below \(B+30Q\)
therefore gives exactly \(W\bmod R\). The map from this remainder to
the last 216 bits of \(W/R\) is invertible and binary linear.

## A family of exact boundaries

Set \(k=q/2-45,\ T=2^k M,\ P=12T,\ U=5T\). Both coordinates
have short descriptions even at the full exponent. For each
\(a=tP\) with \(t\ge0,\ 5a^2<B\), take the positive columns
\(a<x\le a+P\) up to height
\[
       f(a)=\sqrt{(B-5a^2)/12},\qquad C=U\lceil f(a)/U\rceil .
\]
There are 619,925,134 such slabs. Reserve 216 consecutive slabs
starting with \(t=357913946=1+\lceil16384 L/P\rceil\). In each
reserved slab either keep the original height or choose a column
\(x_*\) and raise the heights as follows.

| Columns | Height |
|---|---:|
| \(a<x<x_*\) | \(C+U\) |
| \(x=x_*\) | \(C+1\) |
| \(x_*<x\le a+P\) | \(C\) |

These heights decrease weakly throughout the region. On the reserved
interval and preceding slab, \(17a^2>B\), so \(a>f(a)\) and the
magnitude of the slope exceeds \(5/12=U/P\). Consecutive rounded
heights drop by at least U. Every slab covers the ellipse. With
\(S=5P^2+12(2U)^2=1920T^2\), the norm at any upper corner is at most
\[
 B+2\sqrt{BS}+S < B+22Q.
\]
The replay checks the strict bound by squaring with integers in units
of \(2^k\), rounding \(B/2^{2k}\) upward. It checks every modified
slab and its predecessor individually.

## Why the shorter calculation can take any value

Translation by P changes g by \(Tx+6T^2\). Translation by U changes
h by \(Ty+5T^2/2\). Both changes are multiples of T, preserving
eligibility, every tested congruence through k, and the weight.
Reflection of x about the midpoint of a full period pairs equal
terms. Zero and the midpoint are ineligible. The y period has the
same property, using both classes \(1,-1\bmod10\).

Thus every original slab cancels at all shortened depths through k.
Each column raised by U also contributes zero. The one extra point
at \((x_*,C+1)\) has the weight and residue of \((x_*,1)\).
For reserved slab number \(r=0,\ldots,215\), choose
\[
 5x_*^2+11=0\bmod 2^{k+3},\qquad x_*=1\bmod3,\qquad x_*=r\bmod M.
\]
For the dyadic part start with \(w=1\). If
\(e=1+55w^2\) is zero to n bits, replacing w by \(w(1+e/2)\)
gives error \(e^2(3+e)/4\), zero to at least \(2n-2\) bits.
Take \(x_*=11w\bmod 2^{k+2}\). This fixes a class of odd x with
the required square. Combining with the two odd moduli gives one
column in the slab since \(3M2^{k+2}=P\). The congruences at 3
and 5 allow division by 120, so this point passes all k low bits.

The resulting 216 possible contributions are
\[
            X^{(5r^2+11-Q)(30Q)^{-1}\bmod M}\bmod R .
\]
The replay lifted and checked the root at **166,096,364 bits**, then
solved the odd parts of the congruences and obtained rank 216 by
binary elimination. For the false hit it independently summed the
selected powers in the original field at all eight odd roots. They
agree with \(X^{10}\). The recovered tail is 0x376 with all higher
bits zero. With the low bit selecting slab zero, the changes are

~~~text
a710c566bb49f2c098b841b80d29b0ab12ebbfb0ee220dcc0555a0
~~~

## Direct small controls

At width eight the replay counted eligible pairs in each slab and
each added strip directly. It also tested each of the eight norms
by integer square roots. All 16 choices of four boundary changes
preserved the listed exact positions, while giving 16 distinct
shortened outputs at each tested depth.

| q | Shortened depths | Exact positions |
|---:|---:|---|
| 20 | 1 | 5, 7 |
| 24 | 1 through 3 | 5 |

Agreement across increasing depths or a successful sparse decode
alone cannot validate this shortcut. The construction concerns
shortened sums on these covers. It gives no estimate of statistical
correlation for a specific, independently chosen boundary.

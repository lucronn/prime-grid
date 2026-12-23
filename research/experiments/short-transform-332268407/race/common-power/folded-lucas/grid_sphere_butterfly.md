# An exact butterfly for the signed prime grid

At depth 26 the new calculation recovered all **32,768 group
parities** in 28.65 ms. Following all 67,108,864 paths took 106.40 ms
on the same CPU. The calculation pairs groups of paths using a
symmetry of the [sphere tree](grid_sphere_tree.md). Each pair shares
one rotation and two XORs of packed tables.

The [signed strip](grid_translate_family.md) needs much finer
groups. The first two questions at prize size still require
\(2^{166096363}\) middle blocks with this algorithm. I also found
a lower bound of \(2^{55365473}\) for separated products that
preserve the entire binary distribution across a cut in the actual
tree. Computing one or two bins directly remains open.

[Replay](grid_sphere_butterfly.py) · [Packed native code](grid_sphere_butterfly.cpp) ·
[Earlier three-block join](grid_sphere_rare.md)

## A mixed difference at every pair of branches

A step with sign s sends \(P=(2u,y,z)^\top\) to
\[
 T_sP=(2z,2su-y,2su+3y)^\top,\qquad P_{\rm start}=(2,1,1)^\top .
\]
At depth m all endpoints give \(4u^2+3y^2+z^2=2^{2m+3}\) with
\(u,y,z=1\bmod4\). The parity at a fixed signed z marks every
prime \(n=2^{2m+3}-z^2\) with \(3\nmid z\). It can also mark
composites and is followed by an independent
[Lucas proof](grid_sphere_lucas.md).

Separate a prefix i and suffix j by any fixed word of length k.
Read the signs as bits, with the bit nearest the middle at position
zero on each side. Use either consistent encoding of the signs.
Let \(Z_{ij}\) denote the final z. Then for all distinct indices
on both sides,
\[
 v_2(Z_{ij}Z_{i'j'}-Z_{ij'}Z_{i'j})
   =4+k+v_2(i-i')+v_2(j-j').                                      \tag{1}
\]

To prove this, absorb the matching inner bits on the two sides
into the middle product M of length \(l=k+v_2(i-i')+v_2(j-j')\).
Each remaining prefix ends with an opposite choice and each
remaining suffix starts with one. Write \(D=\operatorname{diag}(1,3,1)\),
\(T_s^*=D^{-1}T_s^\top D\). For a remaining suffix product S
use \(L=DS^*e_3\), so \(Z=L^\top MP\) at the cut. The two outer
words on either side can have arbitrary earlier signs.

Normalize prefix children by their second entry, an odd unit.
The third coordinate is 5 modulo 16 because it differs from
the second by \(4y\). The first is 2 or 10 modulo 16 according
to the sign. In fact \(u/y=1\bmod4\) and \(z/y=5\bmod8\)
for a positive-depth parent. The root interchanges the two
choices. Therefore \(P\times P'\) divided by eight is
\((0,1,1)^\top\bmod2\).

For the suffix use the reverse adjoint step
\((x,y,z)\mapsto(s(3y+z),z-y,2x)\) from \(e_3\).
After the first step x and y are odd and z is even. Multiplying
the child by D and dividing by the second coordinate gives first
coordinate \(-s\bmod4\) and third coordinate \(2\bmod4\)
(zero on the first step). Hence \(L\times L'\) divided by two
is \((0,0,1)^\top\bmod2\).

By the two-by-two minor identity the determinant in (1) equals,
up to sign, \((P\times P')^\top\operatorname{adj}(M)(L\times L')\).
Since \(T_s^* T_s=4I\) and \(\det T_s=8s\),
\(\operatorname{adj}(M)=\pm 2^l M^*\).
Modulo two, one adjoint step sends \(e_3\) to \((1,1,0)^\top\)
and preserves that vector afterwards. Either it or \(e_3\)
pairs to one with \((0,1,1)^\top\). This proves (1) including
the case of an empty middle.

## Rotations and half-turns

Take h bits on each side, \(n=2^h,\ m=2h+k\). For output precision
\(d=h+k+4\), let \(L=2^{d-2}\). Index \(1\bmod4\) residues modulo
\(2^d\) by consecutive powers of five. Their order is L since
\(v_2(5^t-1)=2+v_2(t)\) for positive t. Write \(e_{ij}\) for the
index of \(Z_{ij}\). The mixed difference of indices has valuation
\(2+k+v_2(i-i')+v_2(j-j')\) when below \(d-2\) and is zero modulo
L otherwise, by dividing (1) by the odd crossed product.

Represent a parity histogram by a polynomial modulo \(Y^L-1\)
over the binary field. Multiplying by \(Y^u\) rotates it by u.
For \(0\le b\le h\), store n such polynomials
\[
 G_b(i,j)=\sum_{v\equiv j\bmod 2^b}Y^{e_{iv}-e_{ij}},
 \qquad 0\le i<2^{h-b},\quad 0\le j<2^b,\quad 0\le v<n.
\]
Initially \(G_h=1\). To form level b put \(a=2^{h-b-1}\),
\(c=2^b,\ i<a,\ j<c\). Compute
\[
 A=G_{b+1}(i,j),\qquad B=Y^{e_{i,j+c}-e_{ij}} G_{b+1}(i,j+c).
\]
Then
\[
 G_b(i,j)=A+B,\qquad G_b(i+a,j)=A+Y^{L/2}B .
\]
Indeed the row shift changes the mixed difference by zero on
the first child, and by \(L/2\) on the second. The latter rotation
just exchanges two halves in memory. The final answer is
\(\sum_i Y^{e_{i0}}G_0(i,0)\). Convert to the usual bin
\((z-1)/4\bmod L\) by the same permutation.

There are \(hn/2\) paired updates plus n final rotations. With
w-bit words each rotation and XOR costs \(O(\lceil L/w\rceil)\)
word operations, in addition to obtaining the shifts. Working
space for two layers is \(2nL\) bits. At one character over an
odd field the same updates work with \(Y\) specialized to a
primitive L-th root, reducing the transforms to \(O(hn)\) field
operations. A single character combines different bins.

The character matrix at such a root has full rank n. For distinct
i and \(i'\), pair each column with the column obtained by flipping
bit \(h-1-v_2(i-i')\). The corresponding ratios of entries in
the two rows differ by a sign. The row sum of ratios therefore
vanishes, while equal rows give n. Over the complex numbers all
singular values are \(\sqrt n\). A rank-t approximation consequently
has mean squared error per entry at least \(1-t/n\).

## How many separated products are needed in characteristic two?

This bound applies to computing the full distribution, including
arbitrary binary weights on the two sides of a cut. It uses actual
paths starting from the specified root. Write \(Y=1+X\), so
\(Y^L-1=X^L\). Consider factoring the entries \(Y^{e_{ij}}\)
into a sum of terms \(a(i)b(j)\) over this truncated series ring.
Here d may be larger than the precision used for the butterfly.

Use a cut with no middle and vary s prefix bits at distances
\(0,2,\ldots,2s-2\) from the cut and s consecutive suffix bits
starting at zero. Fix the other signs. If \(m\ge3s-1\) and
\(L>2^{2s+1}-2^{s+1}\), the resulting matrix requires at least
\(2^s\) terms.

Lift its entries to binary power series. In a recursive block with t
bits still free on either side, the highest free row position is
\(2t-2\), the lowest free column position \(s-t\). Pair rows
differing in that row bit. Split columns by that column bit.
Let \(\rho\) be the ratio of the second row to the first at the
first column of the zero half. Put \(\lambda=2^{t+s}\).
By (1) the ratios throughout the zero half agree with \(\rho\)
modulo \(X^{2\lambda}\), and in the other half agree with
\(\rho(1+X^\lambda)\) to the same precision. This follows from
\((1+X)^\lambda=1+X^\lambda\). The exponents can be lifted
arbitrarily modulo L, since \(2\lambda\le L\) under the stated
power-of-two condition.

Replace the second row of each pair by its difference from
\(\rho\) times the first and divide by \(\rho X^\lambda\).
After reordering, this gives
\[
 \begin{pmatrix} A & B\\0&B\end{pmatrix}+O(X^\lambda),
\]
where A and B are the two smaller blocks. The inverse of the
displayed matrix has pole order bounded by the larger of the
inverse pole orders for A and B. Inductively this is at most
\(\sum_{i=1}^{t-1}2^{s+i}<\lambda\), starting at unit entries.
Thus the error times the displayed inverse has positive order,
so a geometric series absorbs the error without increasing the
pole bound. Undoing the row operation adds at most \(\lambda\).
The full inverse has pole order at most
\(\sum_{i=1}^s2^{s+i}=2^{2s+1}-2^{s+1}\).

A shorter factorization modulo \(X^L\) would lift to a singular
matrix of power series differing from this matrix by \(O(X^L)\).
The same inverse argument forces it to be invertible, a
contradiction. At \(m=166096419,\ d=166096395\), one can take
\(s=55365473\). A method tailored to the sum with fixed weights
or a particular pair of target bins could bypass this bound.

## Measurements and prime selection

Three alternating runs on one low-priority CPU thread gave these
medians including the native table setup. Every bit agreed.

| Depth | Bins | Odd bins | Packed ms | Direct ms |
|---:|---:|---:|---:|---:|
| 14 | 512 | 264 | 0.011 | 0.024 |
| 18 | 2,048 | 1,000 | 0.093 | 0.363 |
| 20 | 4,096 | 2,044 | 0.297 | 1.473 |
| 22 | 8,192 | 4,064 | 1.319 | 6.211 |
| 24 | 16,384 | 8,220 | 6.557 | 25.601 |
| 26 | 32,768 | 16,308 | 28.651 | 106.399 |

The replay checked 79,876 mixed determinants and the orthogonality
identity modulo 998,244,353. For \(s=1,2,3\) it expanded the
series matrix as a binary linear map. Increasing the truncation
from the pole bound to one beyond it raised the binary ranks from
4 to 6, 48 to 52 and 448 to 456 respectively.

For complete searches use \(b=1,\ldots,4\) and
\(2b+2\le r\le15-b\). On each grid \(m=r+b-1\), and the two
first queries select \(z=1+2^rj\) for \(j=1,3\bmod4\).
On an odd answer, refine one bit at a time using
[the existing decoder](grid_translate_family.py). At precision
d take \(h=m+4-d,\ k=m-2h\) and sum over the middle words.
The Python replay computed 61 histograms for 26 grids. The 15
proposals included a prime in each of the 14 grids containing
one. The Lucas check rejected the composite 24,111,103 in an
empty grid. FLINT checked every eligible number independently.
The complete Python selections with proof took 296.54 ms in
total. Direct Lucas searches through first success or exhaustion
took 0.21 ms in the same replay.

The installed [Prime Grid](<../../../../../../Explore Prime Grid.html>)
checked 89 distinct visible numbers, including 22 primes, in both
directions. The search at \(r=10,b=4\) selected **410,015,743**
at zero-based upper pixel **(14,112, 3,870)** and its lower
reflection **(18,654, 28,896)**. At \(r=11,b=4\) it selected
1,941,991,423 beyond the viewer.

At prize size the first d is \(r+2=166096395\), so \(h=28\)
and \(k=166096363\). Even a free operation per middle word
would leave this approach far behind the [earlier join](grid_sphere_rare.md).
The measured gains apply to coarser grouped counts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_butterfly.py
~~~

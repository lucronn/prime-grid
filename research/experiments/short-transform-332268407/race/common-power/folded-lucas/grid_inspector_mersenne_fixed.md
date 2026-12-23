# Reflecting the three-square sum and removing half the new lookups

For every odd p from **332,192,831 through 500,000,117**, put
\(k=(p-1)/2,\ r=k-1,\ L=\lceil k/2\rceil,\ N=4^r,\ M=2^p-1\).
Over the binary field take the [inverse series](grid_inspector_mersenne_cubic.md)
\(\Delta(Q(X))=X,\ Q=XB^8\), where
\(\Delta(q)=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\).
Write \(U=1+XU^4\) with constant one. Then
\[
 \boxed{\displaystyle
 \frac{\tau(M)}2\bmod2
   =\bigoplus_{j=0}^{L-3} [X^{5N-1-4^{j+1}}] B(X)^5 U(X).}
\]
At the first eligible prime exponent the sum has **83,048,206**
terms. A common square calculation certifies that the next 83,048,209
terms through \(j=r\) are all zero, covering the full search
interval in the same pass. The reflection changes the input series
and can exchange entries at different j. The cutoff applies to the
new series.

A dense implementation would need \(5\cdot2^{332192828}\) entries,
five times the size of the previous table. At \(j=0\) the direct
square loop alone still has more than \(2^{166096413}\) possible
odd indices before further screens. This is a reduction in the
number of requested coefficients. The [discovery estimate](grid_inspector.md)
still depends on the cost of extracting the remaining parities.
[Python replay](grid_inspector_mersenne_fixed.py) ·
[Forward scan](grid_inspector_mersenne_fixed.cpp) ·
[Independent scan](grid_inspector_mersenne_fixed_check.cpp)

## An involution across the list

For any odd \(p\ge3\), the [scale-two expansion](grid_inspector_mersenne_taps.md)
summed over j counts, modulo two, triples
\[
 x^2+y^2+z^2=3M,\qquad x\ {\rm odd},\quad y=2\bmod4,\quad z=0\bmod4 .
\]
Take each absolute triple once. Indeed the third variable in
that expansion becomes \(z=2^{j+2}w\), w positive odd.
No coordinate is a multiple of three, since modulo three that would
force all three to be multiples, whereas \(3M=3\bmod9\).
The range \(0\le j\le r\) includes every possible z by size.

Choose signs so that \(x,y,z\) are all one modulo three.
Then \(t=(x+y+z)/3\) is odd and one modulo three. For the latter
claim write the coordinates as \(1+3a,1+3b,1+3c\) and use the
norm modulo nine to get \(a+b+c=0\bmod3\).
The map
\[
             (x,y,z)\longmapsto(2t-x,\,2t-z,\,2t-y)
\]
preserves the sum, norm, normalizations and parities, and squares
to the identity. It pairs the nonfixed terms even when z moves
to a different valuation. Each fixed triple satisfies
\[
 x=t,\qquad y=t+3v,\qquad z=t-3v,\qquad M=t^2+6v^2.
\]
Conversely each positive solution of the last equation admits
one choice of signs with \(t=1\bmod3\) and \(4\mid t-3v\),
since t and v must both be odd. This recovers the
[original binary count](grid_inspector_mersenne_sphere.md).

To retain the z coordinate, put \(u=t+2v\). Then
\[
                          3u^2+2z^2=5M .
\]
The fixed triples correspond bijectively to **positive** u,z with
this norm and \(4\mid z\). To invert, first sign z to be one
modulo three, possible by the norm. Then sign u to be z modulo
five, since \(u^2=z^2\bmod5\) and \(5\nmid M\) for odd p.
Now \(t=(3u+2z)/5,\ v=(u-z)/5\) have the required properties.

## The replacement inverse series

For \(z=2^{j+2}w\), w positive odd, the corresponding parity is
\[
 [q^{5M}]\,\Delta(q^3)\Delta(q)^{8\cdot4^{j+1}} .
\]
The [level-three identities](grid_inspector_mersenne_cubic.md#from-the-merged-product-to-level-three)
give \(\Delta(q^3)=X^3 U(X)^8\) for \(X=\Delta(q)\).
Multiplying the series by \(q^5=X^5 B(X)^{40}\) gives
\[
                (X^{1+4^{j+1}} B(X)^5 U(X))^8 .
\]
Extract at \(5\cdot2^p\). After removing the eighth power, keep
even indices and halve them \(p-3\) times. These sections commute
with substitution of \(\Delta\), because odd powers have only odd
exponents and even powers are squares. The final coefficient at
five is preserved since \(\Delta(q)=q+O(q^9)\). The resulting
lookup is the one in the box, initially summed through \(j=r\).
A larger j is impossible by \(2z^2\le5M\).

## One square root for the entire interval

We exclude every solution of the replacement norm with
\(2^L\mid z\) throughout the stated interval. This removes all
indices \(j\ge L-2\) together. Let \(b=250000058\) and compute
an odd R satisfying \(3R^2+5=0\bmod2^{b+1}\). For a proposed
solution at \(\ell=L\),
\[
       3u^2=-5\bmod2^{2\ell+1},\qquad
       u=\pm R\bmod 4^\ell ,
\]
since one of \(u-R,u+R\) has valuation exactly one.
Here \(2\ell\le b\), and \(p\ge 2\ell+1\).
Allow either sign of u and set \(c=R\bmod 4^\ell\). From
\(|u|<\sqrt{10/3}\,2^k\) we get the following complete list.

| k | p | Possible n in \(u=c+n4^\ell\) |
|---|---|---|
| \(2\ell\) | \(4\ell+1\) | \(-2,-1,0,1\) |
| \(2\ell-1\) | \(4\ell-1\) | \(-1,0\) |

For each candidate test whether \(5M-3u^2\) lies among the residues
\(2s^2\bmod q\) for small primes q. Failure at one q is decisive.
This tests a necessary condition for a large power of two in z.
A prime M can have its representation at a smaller power.

To find R, lift y with \(1+15y^2=0\bmod 2^{a+1}\) from \(a=3,y=1\).
Put \(e=(1+15y^2)/2\). Replacing y by \(y(1+e)\) makes the
new residual \(3e^2+2e^3\), divisible by \(2^{2a}\).
Thus the next precision can be \(2a-1\), keeping y modulo
that many bits. Take \(R=5y\bmod2^b\). The replay verifies the
full required congruence directly, splitting R in half so the
irrelevant high product can be omitted. The SHA-256 of its
little-endian encoding in 31,250,008 bytes is
~~~
54dc8e827c1b3004a4b89a2f58f5fd2a67b80f78e3205a27f4eead44d2043149
~~~

The forward scan tracks the prefix of R modulo q at the start
of each 32-bit word. There are sixteen possible cuts per word.
The remainder of the word below the cut supplies the final part
of c. The phase \(\ell\bmod(q-1)\) determines \(4^\ell\bmod q\),
so one table of six-bit masks per q suffices.

## Verification and cost

For \(83{,}048{,}208\le\ell\le125{,}000{,}029\), the two heights
at each step cover **83,903,644 odd exponents**, including all
[2,032,620 selected candidates](grid_inspector_mersenne_budget.md).
These counts are numbers of paired heights with at least one
possible n at either height.

| Last prime checked starting at 7 | Pairs remaining |
|---:|---:|
| 7 | 41,951,822 |
| 47 | 161,308 |
| 97 | 210 |
| 139 | 0 |

The independent implementation takes the same verified R, scans
downward, and works modulo q with \(w=c/4^\ell,\ h=16^{-\ell}\).
Removing the highest remaining base-four digit d changes
\((w,h)\) to \((4w-d,16h)\). It tests for an ordinary square in
\[
         (2z/4^\ell)^2 = a-10h-6(w+n)^2,\qquad a=20\ \text{or}\ 5,
\]
using 20 at \(p=4\ell+1\) and 5 at \(p=4\ell-1\).
All 31 intermediate survivor counts agree between the scans.

The direct checks through \(p=19\) covered 494 triples, including
312 that changed valuation under reflection and 12 fixed triples.
All 45 pairs of lookup positions agreed with the respective
three-square and fixed-point counts. The total fixed parity agreed
with direct enumeration of divisor pairs for all nine exponents.

Ordinary integer square-residue tests at all 999 paired heights
from 2 through 1,000 reproduced the native masks. Genuine high
solutions exist at small exponents. For example \(p=9\) gives
\((u,z)=(13,32)\) and \(5M=2555\).

The shared root and verification took 2.17 CPU seconds, the forward
sieve 1.23 and the descending sieve 2.74 on one low-priority M4 thread.
The parent process peaked at 418,234,368 bytes. Compilation, controls
and exploratory runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_fixed.py
~~~

# Two small residues of a quadratic sum give the prime count

For any subset of the [6,494,721 surviving labels](grid_parallel_pelldiskmiddenserectmore.md),
one sum modulo **8,192** and one modulo **59,049** give the exact
number of primes. They use just the second, third and sixth roots
of one. Each summand is a product of two linear combinations of
root indicators plus a linear correction. The moduli describe the
output arithmetic. The roots are still tested modulo the original
100-million-digit labels.

The [one-thread replay](grid_parallel_pelldiskmiddenserectmoment.py)
checked 300 small masks and 109 full-width artificial histograms.
Direct enumeration took 11.2 ms on 15 small labels, against 0.028 ms
for FLINT. A binary linear recurrence producing even the diagonal
of the contracted sum on the actual mask needs width greater than
\(2^{296413417}\). Computing the sum directly remains open.

## Which counts to use

Write \(n=1+2^a3^b=1+3t^2\) on the
[rectangle](grid_parallel_pelldiskmiddenserectangle.md). The residue
\(w=(1+3t)/2\bmod n\) satisfies \(w^2-w+1=0\) and has exact order
six at every prime divisor, since n is coprime to six. For
\(d=2,3,6\) let
\[
 Z_d(n)=\frac1d\#\{x\bmod n:x^d=1\bmod n\}.
\]
Equivalently the count before division is the additive character sum
\(n^{-1}\sum_{h,x\bmod n}\exp(2\pi i h(x^d-1)/n)\). Each prime
power dividing n has exactly d roots by cyclicity of its unit group.
Writing \(k=\omega(n)-1\), the Chinese remainder theorem gives
\[
 Y=Z_2=2^k,\quad Z=Z_3=3^k,\quad W=Z_6=6^k=YZ.
\]
A grid label is prime exactly when \(k=0\). The nonsquare residue
modulo five rules out even powers. An odd prime power \(q^e\)
would have odd geometric quotient \((q^e-1)/(q-1)\) dividing
\(2^a3^b\). Since \(q=1\bmod3\), lifting exponents gives its
valuation at three as \(v_3(e)\). This bounds the quotient by e,
impossible for \(e>1\).

The [earlier binary moments](grid_gaussian_scalar_analytic.md)
used powers through seven of the normalized square-root count.
The third roots available here allow degree two in the three counts.

## Two sums

For each modulus in the table, let
\[
 L_{a,b}=W-bY-aZ+ab,\qquad
 Q=cL_{a,b}L_{a',b'}+rY+sZ+uW .
\]
Here the table parameters are independent of the grid exponents.

| M | c | a | \(a'\) | b | \(b'\) | r | s | u |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8,192 | 381 | 488 | 832 | 3 | 1,273 | 5,184 | 0 | 2,368 |
| 59,049 | 32,887 | 24,194 | 36,175 | 1,458 | 52,380 | 0 | 56,376 | 42,849 |

Compute \(B_M=\sum_n Q\bmod M\) over the selected positions.
Each is congruent to **48 times the prime count C**. Divide the
first residue by 16 and multiply by \(3^{-1}\bmod512\). Divide the
second by three and multiply by \(16^{-1}\bmod19683\).
Together these determine C modulo \(6^9=10077696\), above the
maximum possible count. The same formulas can count successive
halves of a nonempty mask to isolate a prime.

The division in the root counts can be performed by choosing one
representative per orbit under multiplication by \(w^{6/d}\).
Use the greatest representative for \(d=2\) and the least for
\(d=3,6\), with residues in \([0,n)\). Let \(I_d(x)\) be the
indicator of a chosen root. An individual test requires a power
of degree at most six and at most six comparisons. Put
\[
 \ell_{a,b}(x)=I_6(x)-bI_2(x)-aI_3(x)+ab/n .
\]
Here \(1/n\) is a modular inverse, equal to one at both output
moduli for the actual labels. Then the same Q is
\[
 \sum_{x,y\bmod n}\left(
 c\,\ell_{a,b}(x)\ell_{a',b'}(y)
 +\frac{rI_2(x)+sI_3(x)+uI_6(x)}n\right)\bmod M .
\]
One may use the product of all selected labels as a common period
on both coordinates. Each repetition factor is one modulo M since
every label is. This describes the sharing without requiring that
the labels be pairwise coprime.

## Why the constants work

For the selected positions form the histogram polynomial
\(H(X)=\sum_n X^{\omega(n)-1}\). The target is \(H(0)\). A constant,
the three linear terms and five distinct quadratic products read
the nine values
\[
 \{H(v):v=2^i3^j,\ 0\le i,j\le2\}.
\]
In particular \(H(1)\) is just the mask size. Let V be the set of
nine nodes and \(P(X)=\prod_{v\in V}(X-v)\). The remainder of H on
division by the monic P has integer coefficients and agrees with H
at every node. Its value at zero agrees with \(H(0)\) modulo
\(|P(0)|=6^9\). Lagrange interpolation gives the scaled value as
\[
 \sum_{i,j=0}^2 C_{ij}H(2^i3^j),\qquad
 C_{ij}=48\prod_{\substack{v\in V\\v\ne z}}\frac{v}{v-z},
 \quad z=2^i3^j .
\]
The factor 48 clears the two- and three-parts of all denominators.
The coefficient matrices modulo 8,192 and 59,049 are respectively
\[
 \begin{pmatrix}3584&2048&2560\\872&7968&4984\\5055&5364&381\end{pmatrix},
 \qquad
 \begin{pmatrix}39366&2079&38789\\0&40257&49224\\19683&13959&32887\end{pmatrix}.
\]
Since \(L_{a,b}=(Y-a)(Z-b)\), the quadratic expression in the
table is a product of the two monic quadratics in Y and Z times c,
with just three lower terms corrected. Expanding gives exactly
the two displayed matrices. Thus the eight variable moments need
not be returned separately.

## How much information is necessary?

The following statements concern arbitrary histograms of the
specified size. The exponents in the actual grid could impose
additional restrictions.

* **First moments alone fail, even exactly.** The polynomial
  \((X-1)(X-2)(X-3)(X-6)=36-72X+47X^2-12X^3+X^4\)
  gives two histograms by taking the positive and negative parts of
  its coefficients. Both have 84 entries and agree on all three
  linear moments, but the numbers of primes differ by 36.
* **The binary precision is sharp for recovering C modulo \(2^9\)
  from binary moments.** Take \(2P(X)/(X-4)\), reduce coefficients
  to centered residues modulo \(2^{12}\) and adjust the coefficient
  of X by a multiple of \(2^{12}\) so the coefficient sum is zero.
  The resulting polynomial vanishes at all nine nodes modulo
  \(2^{12}\). At four this uses
  \(v_2(2\prod_{v\ne4}(4-v))=12\).
  Its two histograms have 2,952 entries each and counts differing
  by 768, nonzero modulo 512.
* **The ternary precision is sharp for C modulo \(3^9\) from
  ternary moments.** The same construction with \(3P(X)/(X-9)\)
  and modulus \(3^9\) uses
  \(v_3(3\prod_{v\ne9}(9-v))=9\). Each histogram has 26,019
  entries and the counts differ by 6,561.

Identical padding at exponent one gives each pair the size of
the survivor mask. The last two bounds treat each prime base
independently.

## Limits on generating the sums as streams

In characteristic two, the diagonal \(x=y\) of the displayed
two-variable summand equals \(D_n(x)=I_6(x)+I_2(x)\). Indeed c and
both b parameters are odd, both a parameters and the correction
are even. The two supports are disjoint, since the least sextic
representative lies below \(n/2\) and the greatest quadratic one
lies above it. Thus the support size is \(6^k+2^k<6^{\omega(n)}\).

On the [sieved mask](grid_parallel_pelldiskmiddenserectmore.md),
every prime divisor exceeds \(2^{24}\). Therefore
\(\omega(n)<(\log_2 n)/24\). In characteristic two the n-th
roots of unity are distinct because n is odd. The rank of the
circulant of \(D_n\) is the number of nonzero Fourier modes.
A basis of translated rows must cover every column, so this
rank is at least n divided by the support size. In particular it
exceeds
\[
 n^{1-(\log_2 6)/24}>2^{296413396}
 \qquad(n>2^{332192812}).
\]
Any common divisor of two distinct labels divides the difference
of \(16^i81^j\) at their addresses, whose absolute value is below
\(2^{84694}\). Thus modes of order greater than this are unique
to their label, even in the aggregate. There are fewer than
\(2^{169388}\) roots of all smaller orders combined. Each label
therefore keeps more than \(2^{296413395}\) unique modes. The
6,494,721 survivors give more than **\(2^{296413417}\)** modes.
A scalar constant-coefficient recurrence generating this whole
diagonal must have each mode as a characteristic root.

The sextic indicator by itself has a stronger bound. For a
prime-power component of n, let \(\omega\) now denote a primitive
cube root modulo that component. At a nontrivial additive character
with value z at one, the six unquotiented roots contribute
\[
 \sum_{v\in\{1,\omega,\omega^2\}}(z^v+z^{-v})
   =(1+z)(1+z^\omega)(1+z^{\omega^2})\ne0
\]
in characteristic two. This uses \(1+\omega+\omega^2=0\) in the
exponents and the fact that all three exponents are units. At a
trivial character the sum is zero. By CRT the exact number of modes
of the unquotiented indicator is \(\prod_{p^e\parallel n}(p^e-1)\).
In particular all primitive modes survive. The six dilations of
\(I_6\) by the known subgroup recover that indicator, so \(I_6\)
itself needs at least \(\varphi(n)/6\) primitive modes.

The distinct primes are spaced at least six apart. With
\(K=\lfloor332277508/24\rfloor\), their reciprocal sum is below
\(2^{-24}+\log(1+6K/2^{24})/6<0.30\), giving
\(\varphi(n)>0.70n\). No label divides another by the same difference
bound, so the canonical sextic stream summed over the mask has
more than **\(2^{332192831}\)** modes. These results address generating
whole streams. A method extracting their sums directly could evade
them.

## Checks

The replay evaluated the root powers at 1,250,505 residues across
nine reduced grid labels and six constructed products, including
repeated prime powers in the latter. It matched the three FLINT
primes, every individual decision, all 300 masks and literal double
sums at 13, 91 and 193. The 109 artificial histograms tested counts
from zero to the full 6,494,721, with exponents reaching into the
millions. Polynomial gcds in the binary field checked the spectral
calculations independently.

| Period | All sextic modes | Canonical sextic modes | Contracted diagonal modes |
|---:|---:|---:|---:|
| 13 | 12 | 13 | 12 |
| 91 | 72 | 87 | 90 |
| 637 | 576 | 636 | 636 |
| 1,729 | 1,296 | 1,725 | 1,725 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectmoment.py
~~~

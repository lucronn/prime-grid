# Five products per step of the signed Lucas sweep

The [joint Lucas certificate](grid_sphere_lucas.md) has a short
recurrence across absolute indices. On the
[12,266,645-label mask](grid_sphere_orbitsigns.md) it cuts the
terminal calculation from **1,899,278,324** modular products to
at most **486,471,939**. Including the common starting traces gives
a factor of 2.73 in product count for this particular large batch.

A direct implementation still needs over **509.36 decimal TB per
residue**. An explicit example below gives identical small-modulus
observations at two different checkpoint pairs whose integer gcd
results differ. Recovering the answer for the specified pair
without the large modulus remains open. [Replay](grid_sphere_sharedtrace.py)

## Recurrence

Put \(T=2^r,\ Q=2^{2b+1},\ K=T/2,\ A_j=Q-j^2\), and
\[
 n_j=A_j T^2-2jT-1,\qquad h_j=K A_j-j,\qquad n_j+1=2T h_j.
\]
Use odd \(|j|\le J=\lfloor\sqrt Q\rfloor\) with \(3\nmid1+Tj\),
\(b\ge1,\ r\ge2b+2\).
Write \(D_k(z+z^{-1})=z^k+z^{-k}\), \(g=2+\sqrt3,\ z=g^T\).
The two starting traces are \(X=z+z^{-1}\) and
\(Y=z^K+z^{-K}\). Starting at 4, iterate \(x\mapsto x^2-2\)
and save the results after \(r\) and \(2r-1\) steps. For any
selected set S with \(P=\prod_{j\in S}n_j\), the [certificate](grid_sphere_lucas.md#a-shared-product-for-any-selection)
gives
\[
 \gcd\left(P,\prod_{a\in\{|j|:j\in S\}}
       (D_{Q-a^2}(Y)+D_a(X))\right)
       =\prod_{\substack{j\in S\\n_j\ {\rm prime}}} n_j .
\]
Taking the product over every positive odd \(a\le J\) also works.
In fact, each factor is
\[
       z^{-K A_a}(1+z^{K A_a-a})(1+z^{K A_a+a}).
\]
At any proper prime divisor of a composite label, z has odd order
by the [signed divisor exclusion](grid_sphere_lucas.md#certificate).
Thus extra factors cannot cause a false acceptance.

For \(i=0,1,\ldots\) let \(a_i=Q-(2i+1)^2\) and use
\[
 C_i=D_{a_i}(Y),\quad H_i=D_{a_i+8}(Y),\quad
 E_i=D_{8(i+1)}(Y),\quad U_i=D_{2i+1}(X),\quad
 e=D_8(Y),\quad u=D_2(X).
\]
The wanted factor is \(C_i+U_i\). Start at
\(C_{-1}=C_0,\ H_{-1}=H_0,\ U_{-1}=U_0=X,\ E_{-1}=2,\ E_0=e\).
Then
\[
 \boxed{\begin{aligned}
 C_{i+1}&=E_i C_i-H_{i-1},\\
 H_{i+1}&=E_i H_i-e H_{i-1}+C_{i-1},\\
 E_{i+1}&=eE_i-E_{i-1},\\
 U_{i+1}&=uU_i-U_{i-1}.
 \end{aligned}}
\]
Indeed \(a_i-8(i+1)=a_{i+1}\) and
\(a_i+8(i+1)=a_{i-1}+8\). Use
\(D_s D_t=D_{s+t}+D_{s-t}\) and then
\(D_{a_{i-1}+16}=e H_{i-1}-C_{i-1}\).
These are polynomial identities, valid even over a composite modulus
with repeated factors. No division or root extraction is required.

## Operation counts and checks

At \(r=166096393,\ b=27,\ J=189812531\), there are 94,906,266
positive odd indices. Only the signed classes 3 and 9 modulo 12 can
duplicate absolute indices on the mask. Comparing their sorted
lists gives **11,940,393** distinct absolute positions. The replay
counts the two previous ladder lengths by exact integer thresholds
at powers of two. Both methods charge one fewer multiplication than
the number of included factors for forming their product.

| Stage | Individual terminal ladders | Coupled sweep |
|:---|---:|---:|
| Common starting traces | 332,192,785 | 332,192,785 |
| Terminal trace construction | 1,887,337,932 | 474,531,547 |
| Product of selected factors | 11,940,392 | 11,940,392 |
| Total | 2,231,471,109 | 818,664,724 |

The sweep column includes 222 products for \(C_0,H_0,e,u\)
and five per transition, even at unselected positions.
The [pairwise coprimality](grid_sphere_cross.md) gives a lower
bound of 509,361,412,044,468 bytes per dense common residue. Groups
can be processed separately, paying again for the initial traces.
For small or sparse groups a standalone ladder can be cheaper.

The common starting traces set a separate limit. Suppose the
implementation writes one fixed-width residue to device memory
after each doubling. Even if the terminal step were free, covering
this list once writes more than
\[
   12266645(2r+26)(2r-1)/8
\]
bytes. For any partition into batches, the bit lengths of their
moduli sum to at least the same lower bound on the combined width.
One year requires **5.36 PB/s** just for these writes. At 320 GB/s
the writes alone take over **16,767 device-years**. This budget
covers the full list and assumes materialization at every step.
It leaves out reads, arithmetic, and the final gcd.
[T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

All 30 reduced gcd calculations agreed with FLINT primality, on
243 appearances including 46 primes. The replay compared 264
individual terms and checked products over both the full and
selected ranges. For a short-modulus check it used the actual
prime factor **878,814,913** of the [excluded label](grid_sphere_orbitsigns.md)
\(j=26180729\). Since the modulus p here is a known prime, the
two starting indices can be reduced modulo \(p^2-1\). At the
prize parameters, all 8,192 initial terms agreed. Their product
modulo p was 192,179,974. Three alternating runs gave median CPU
times of 1.88 ms for the recurrence and 41.52 ms for the direct
ladders. These timings cover the terminal calculation at this
short modulus only.

## Which short observations agree?

Take \(B_0=2^{r+1}-2\) and let c equal one plus the odd part
of \(B_0!\). Consider the alternative pair \(D_c(X),D_c(Y)\).
It amounts to using \(z^c\) in place of z throughout. At any
prime label z has order dividing \(2h_j\), and c is even.
At any proper prime divisor of a label z already has odd order.
So the altered product has gcd **one** with P.

Yet the two checkpoint pairs agree modulo **every** positive
integer through \(B_0\). For odd primes \(p\ge5\) in this range
the order of g modulo p divides \(p-1\) or \(p+1\) in the
quadratic algebra. Its two-part divides T. Modulo \(p^a\) the
order can increase by at most a factor \(p^{a-1}\), by binomial
expansion. Hence for \(p^a\le B_0\) the order of z divides the
odd part of \(B_0!\), using the distinct factors \(p\pm1\) and
\(p^{a-1}\) when \(a>1\). At three use \(g^3=-1\bmod3\),
so the order of z divides \(3^a\). At two, \(g^4=1\bmod8\)
gives \(z=1\bmod 2^{r+1}\). Chinese remaindering finishes the
claim. The same construction works with any smaller cutoff.

At \(r=8,b=3\), the replay took cutoff 257 and an explicit
1,438-bit c. At all 256 moduli from 2 through 257 it computed
both checkpoint pairs directly. Over the product of the reduced
labels the two gcds were 18,733,710,286,873,756,159 and 1.
This limits a reconstruction that depends on only the short
checkpoint residues. The defining integer exponents give extra
information to an algorithm exploiting their particular form.

## An obstruction for scalar linear recurrences

The coupled recurrence uses a varying coefficient \(E_i\) from
a second recurrence. Consider instead the unmodded integer sequence
\(F_i=C_i+U_i\) for all \(N=94906266\) positive odd indices.
For a homogeneous relation
\[
 \sum_{k=0}^p R_k(i)F_{i+k}=0,\qquad 0\le i<N-p ,
\]
with polynomial coefficients of degree at most q, a nonzero
relation requires
\[
                (p+1)(q+1)+p>N.
\]
In particular constant coefficients require order at least
47,453,133.

To prove this set \(m=(p+1)(q+1)\) and suppose \(m+p\le N\).
Take rows \(0\le i<m\) and columns \(i^d F_{i+k}\) for
\(0\le k\le p,\ 0\le d\le q\). With
\(\lambda=g^{2^{2r-1}}\) each \(F_i\) lies between
\(\lambda^{a_i}\) and \(4\lambda^{a_i}\), because
\((2i+1)/K<1\le a_i\).
In the determinant the largest possible exponent
\(\sum_i a_{i+k_i}\) is attained by assigning the largest
k to the first \(q+1\) rows, then the next largest and so on.
Indeed swapping an increasing pair of assigned k values increases
the sum by at least eight. Within each block the sum over d
is a Vandermonde determinant on consecutive row indices. Its
absolute value is at least one. The whole leading block therefore
has magnitude at least \(\lambda^{\sum_i a_{i+k_i}}\).
The ratio of the bound for all remaining terms to this is at most
\(m! (4N^q)^m\lambda^{-8}<1\). The numerator has fewer than
\(2^{60}\) bits while \(\log_2\lambda>2^{2r-1}\).
The matrix is nonsingular. The replay also checked 35 small
matrices at the short prime used above. The integer bound does
not automatically transfer to residue fields.

There is a finite-field version for one branch. At a prime label
write \({\rm ord}(z)=2d\) with d odd, as follows from the fixed
seed sign. For \(j_i=j_0+2i\) put \(w_i=z^{h_{j_i}}\).
Then \(w_{i+k}=w_i w_k (z^{-8K})^{ik}/w_0\). The matrix with
entries \(w_{i+k}\) on the first s rows and columns is a
diagonally scaled Vandermonde and has rank s for \(s\le d\).
The corresponding matrix on \(1+w_{i+k}\) has rank at least
\(s-1\). A small d permits the [short certificate](grid_sphere_seedskip.md)
at the common odd index \(\operatorname{lcm}(1,3,\ldots,2u-1)\)
when \(d\le2u-1\), since \(z\) raised to this index is \(-1\).
This gives no evidence that d is small for a surviving prime.

## Single common index or common polynomial

A sufficient universal replacement of the product is \(1+z^L\)
with L an odd multiple of every \(h_j\) in the selection.
At a prime label \(z^{h_j}=-1\) implies \(z^L=-1\). At a
proper prime divisor z has odd order. Requiring the vanishing for
every root of \(z^{h_j}=-1\) forces \(h_j\mid L\), by taking
a primitive root of order \(2h_j\). On the actual mask **L needs
over 127.33 decimal TB** in dense binary form.

Indeed let \(W=2J,\ M=12266645\). For an odd prime power \(p^e\)
the roots of \(h_j=0\bmod p^e\) are contained in at most two
classes modulo \(p^{\lceil e/2\rceil}\). Complete the square to
\((2Kj+1)^2=1+4K^2Q\bmod p^e\). If the right side vanishes
there is a single class. Otherwise dividing by the square part
of its p-adic valuation leaves at most two unit roots, with the
original classes fixed at least to the stated precision.
The number of occurrences in excess of two is therefore at most
\(2W/p^{\lceil e/2\rceil}\) and is zero for \(p>W\).
Sum over powers and then odd primes. The excess log weight is
at most
\[
 4W\sum_{3\le p\le W}\frac{\log_2p}{p-1}
 \le12W\log_2 W.
\]
For the last bound use \(p/(p-1)\le3/2\) and
\(\lfloor W/p\rfloor\ge W/(2p)\) in the prime valuation sum
for \(W!\). Every \(h_j>2^{r+25}\). Counting the first two
occurrences of each prime power against twice the lcm gives
\[
 \log_2 L>
 \tfrac12\big(M(r+25)-12W\cdot29\big)
 =1018656842928017.
\]

One can also seek a Laurent polynomial \(P_0(U,V)\) over the
rationals with individual exponents below \(2^{96}\) in absolute
value. Require \(P_0(z^K,z)=0\) for every complex root of
\(z^{h_j}=-1\) for every selected signed j. Then
\[
              \prod_{j\in S}(1+U^{A_j}V^{-j})\ \mid\ P_0(U,V).
\]
To see this, reduce the substituted polynomial modulo
\(z^{h_j}+1\). Two terms can combine only if
\(h_j\mid K\Delta u+\Delta v\), hence
\(h_j\mid j\Delta u+A_j\Delta v\). The latter expression has
absolute value below \(2^{154}<h_j\) and must vanish. Since
\(\gcd(A_j,j)=1\), the exponent differences are multiples of
\((A_j,-j)\). Thus each line of exponents has alternating
coefficient sum zero, precisely divisibility by its binomial.
The primitive vectors give irreducible Laurent binomials by a
unimodular change of coordinates. Their slopes are distinct
because \(j/(Q-j^2)\) strictly increases.

For a nonzero polynomial the Newton polygon consequently contains
the Minkowski sum of those M segments up to translation, and its
edge directions include all their directions with both signs.
Indeed the extreme face in any direction is the sum of the
extreme faces of the factors, as their leading forms multiply
without vanishing. Thus there are at least **24,533,290 terms**,
with spans at least \(\sum A_j\) and \(\sum |j|\) in U and V.
Using the M outermost odd positions to minimize the first and
the M central positions to minimize the second gives respective
lower bounds **27,945,941,803,402,344,930,907** and
**75,235,289,778,013**. These estimates concern a universal
root identity. They leave open additional arithmetic of a
particular residue and short circuits for factored polynomials.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_sharedtrace.py
~~~

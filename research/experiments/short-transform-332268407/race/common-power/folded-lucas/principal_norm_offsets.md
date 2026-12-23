# Shifted grids for the degree-32 norm search

I tested whether combining several shifted binary grids and allowing division could produce witnesses for the [fixed norm search](principal_norm_pool.md). On every one of the 4,798,585 screened labels, even a quotient of two field elements fails in the following ranges.

* Each of the 32 coordinates on either side can use **four signed 72-bit chunks at any four shared positions**. The positions can be different for every candidate.
* With 64-bit chunks, allow a regular grid of **119,838 slots**, two copies of a grid of **1,984 slots** at an arbitrary relative offset, or three copies of a grid of **43 slots** at two arbitrary relative offsets.
* With 64-bit chunks, a progression of **2,034 slots with any common stride** also fails. The model even allows an independent translation by an integer multiple of the full exponent at each slot.

These bounds exclude families of formulas. They do not exclude any candidate from being prime. A complete solver with dense output remains open. [Integer replay](principal_norm_offsets.py) · [Arbitrary shifts for a different quadratic family](proth_chunks.md) · [Regular grids for the eight forms](principal_norm_joint.md)

## Expressions covered

Set \(m=332192807,\ k=2+3i,\ 0\le i<2^{26},\ n=1+k2^m\). Use the [screened list](proth_diffusion_cm.md), where \(K=k2^m\) is never a proper power. For a power of two \(d\ge2\) use the field \(F=\mathbb Q(\zeta_{2d})\) in the basis \(1,\zeta,\ldots,\zeta^{d-1}\). Seek \(A,B\in F,\ B\ne0\) with
\[
                 N(A)=c\,n\,N(B),\qquad c\in\{1,193\}.
\]
Here N is the absolute field norm. This includes B equal to 1, and also a denominator that is an arbitrary nonzero field element of the same allowed shape.

Choose positive integers \(b,r,L\), and \(s\ge0\) shared integer shifts \(u=(u_1,\ldots,u_s)\). Each coordinate can be a sum of at most \(P=r\binom{s+L}s\) terms
\[
       a\,2^{v\cdot u+\lfloor mj/r\rfloor},\qquad
       |a|<2^b,\quad a,j\in\mathbb Z,\quad v\in\mathbb Z_{\ge0}^s,\quad
       \sum_i v_i\le L .
\]
Allow arbitrary j at every occurrence, including negative j. A common shift of all coordinates cancels in the quotient. At \(L=1\) the offsets are zero and the s free shifts. At \(s=1,r=1\) the shifts are the first \(L+1\) multiples of any stride. Missing positions and signed cancellations are allowed.

Define
\[
 H=db+\left\lceil\log_2\!\left((1+193\cdot3\cdot2^{26})d!\,P^d\right)\right\rceil,
 \qquad J=\begin{cases}0&r=1\\d-1&r>1.\end{cases}
\]
There is **no solution** if
\[
                         m>r(s+1)(dL)^s (H+J).
\]
For \(d=32\) the largest excluded parameters obtained by varying one at a time are as follows. The first column counts free shifts in addition to offset zero.

| s | b at r = L = 1 | r at b = 64, L = 1 | L at b = 64, r = 1 |
|---:|---:|---:|---:|
| 0 | 10,381,020 | 119,838 | any |
| 1 | 162,197 | 1,984 | 2,033 |
| 2 | 3,372 | 43 | 6 |
| 3 | 72 | 1 | 1 |

## Proof

**Integer cancellation.** Write each norm as the determinant of multiplication in the displayed basis. Since \(\zeta^d=-1\), each matrix entry is one signed coordinate. Expand the proposed equality, retaining the identities of terms even at tied exponents. The sum of absolute integer coefficients is below
\[
       (1+c(1+k))d!(P\,2^b)^d\le 2^H.
\]
Sort by binary exponent, first clearing negative exponents with a common shift. Split at every gap of at least H. If adjacent exponents at a split are \(z,z'\), the prefix through z is divisible by \(2^{z'}\) and has absolute value below \(2^{z+H}\le2^{z'}\). Thus each cluster vanishes separately.

**Keeping the cancellations.** Before the common shift, an exponent has the form
\[
       V\cdot u+\lambda m-\epsilon,\quad
       V=\sum_{\ell=1}^d v_\ell,\quad
       \lambda=\delta+\sum_{\ell=1}^d j_\ell/r,\quad
       \epsilon=\sum_{\ell=1}^d\{mj_\ell/r\}.
\]
Here \(\delta=1\) on the \(ck2^mN(B)\) terms and zero elsewhere. For every adjacent pair in one cluster, form a row from the difference of their \((V,\lambda)\). Its dot product with \((u,m)\) has magnitude at most \(H+J\). Indeed the integer gap is at most \(H-1\) and the difference of the rounding errors is strictly below d, or zero at \(r=1\).

The last column must depend on the other columns. Otherwise, take a nonsingular minor of full rank \(a\le s+1\) containing that column. Its absolute determinant is at least \(1/r\), since only the last column can have denominators. Each minor of order \(a-1\) in the other columns has magnitude at most \((dL)^{a-1}\). Each row there is a sum of \(dL\) differences of two unit vectors, allowing zero for an omitted coordinate. Expand by multilinearity. A square matrix of such single differences has determinant zero or a signed unit, by expanding any row with at most one entry or using the all-ones kernel when every row has two.

Solve on the chosen columns with the original dot products on the right, setting the other variables to zero. Independence of the last column forces its coordinate to be m. Cramer's rule gives
\[
           m\le ra(dL)^{a-1}(H+J)\le r(s+1)(dL)^s(H+J),
\]
a contradiction. Therefore there is an integer null vector \((w,h)\) with \(h>0\) and \(r\mid h\), by clearing denominators and scaling.

**Why division cannot help.** Multiply each input term by \(T^{v\cdot w+jh/r}\). This gives Laurent polynomials \(A_*, B_*\) over F, with \(B_*(1)=B\ne0\). On expanding, each cluster has a single T exponent because of the null vector. Thus
\[
       N(A_*)=c(1+K T^h)N(B_*),
\]
where conjugates act on coefficients only.

The odd part of k cannot be a square. Otherwise \(k=2^a q^2\) with q odd, and \(k\equiv2\bmod3\) forces a odd, making K a square. Since K is not a proper power and d is a power of two, the valuations of K in F have gcd one. They are \(d(m+v_2(k))\) over the totally ramified prime 2 and \(v_p(k)\) at the unramified odd primes dividing k, including an odd valuation. If \(T^h+K\) had a monic factor of positive degree e over F, its constant term raised to h would equal \(\pm K^e\). The valuations force \(h\mid e\). Thus the reciprocal \(1+KT^h\) is irreducible over F. It has the same multiplicity in every conjugate of a Laurent polynomial over F. Its multiplicity on the left is a multiple of d and on the right is one more than a multiple of d. This proves the exclusion.

## Checks

The replay checked the actual sieve mask against the proper-power exclusions and evaluated the table with integer arithmetic. Each maximum is checked on both sides of the cutoff.

For \(d=2,k=5,c=1,b=1,r=2,s=L=1\) one can use \(1+c(1+k)=7\) in the height, giving threshold 88. The replay used \(m=3,5,7,9,11,89,91,119\), all offsets \(0\le u<m\) and \(j=1,3,6\). For each choice it formed all signed coordinate sums on the four positions \(0,u,\lfloor mj/2\rfloor,u+\lfloor mj/2\rfloor\). Set intersection checked 679,524,508 ordered norm pairs after removing duplicates within each coordinate system and the zero denominator. All 46 hits were below the cutoff. The 631,548,378 pairs above it gave zero hits.

At degree 32 the replay multiplied known generators by sixteen nonconstant denominators per case. It recovered all 48 planted ratios at the prime 7,937 with multiplier 1 and the composite 197,633 with multipliers 1 and 193. These are scaled controls outside the exclusion range. FLINT resultants and independent recursive norms agreed. The run took 1.43 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B -u principal_norm_offsets.py
~~~

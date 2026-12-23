# Additive shifts of the prime mask overlap at most once

Write \(u_{ij}=16^i81^j\) with \(0\le i,j<8192\). **All positive
differences of the grid values are distinct.** This property survives
arbitrary screening, translation, reflection and nonzero scaling. It
therefore applies to the actual exponents \((R-1-k_0u_{ij})W\) of the
[packed coefficient](grid_parallel_pelldiskmiddenserectrefine.md).

For any mask of M positions let H be the polynomial supported at its
shift exponents, with nonzero weights. For any scalar polynomial D with
h nonzero terms over the same field,
\[
       |\operatorname{supp}(DH)|\ge h(M-h+1).
\]
In particular **no multiplier with at most M terms can shrink the
support**. This includes a sparse constant-coefficient recurrence
attempting to reduce H to a short list of boundary terms. The statement
concerns exact products with all output positions retained. A recurrence
tailored to a single coefficient can escape this bound.

[Replay](grid_parallel_pelldiskmiddenserectshifts.py) ·
[Current mask](grid_parallel_pelldiskmiddenserectmore.md) ·
[Rectangle](grid_parallel_pelldiskmiddenserectangle.md)

## Why the grid is an additive Sidon set

Suppose two pairs of grid values have the same sum, allowing repeated
terms. Divide through by the common minimum powers of 16 and 81.
Modulo 16 the number of terms with column exponent zero agrees on the
two sides, since \(81=1\bmod16\). Modulo three the same holds for terms
with row exponent zero. If all four terms share either coordinate,
ordinary base-81 or base-16 digits settle the equality. Otherwise each
side has exactly one minimum of each kind.

If both sides have a term at the origin, cancel it. The remaining two
possibilities, after swapping sides or reordering, are
\[
 1+16^a81^b=16^c+81^d,\qquad
 16^a+81^b=16^c+81^d
\]
with all exponents positive. For \(1\le h\le8191\), lifting exponents gives
\[
 v_2(81^h-1)=4+v_2(h)\le16,\qquad
 v_3(16^h-1)=1+v_3(h)\le9.
\]

* In the first equation, \(81\mid16^c-1\), hence \(27\mid c\).
  Comparing \(81^d-1\) with \(16^a81^b-16^c\) gives
  \(4\min(a,c)\le16\), so \(a\le4\). Also
  \(4\min(b,d)\le9\). Having \(b\le2\) is too small to reach
  \(16^c\), so \(d\le2\). But the distinct fourth powers
  \(16^a81^b\) and \(16^c\) would then differ by only \(81^d-1\).
  The gap is at least \(2^{3c}\) by factoring the difference.
* In the second equation a nontrivial solution can be ordered
  \(a>c,\ d>b\). Now
  \(4c=4+v_2(d-b)\le16\) and
  \(4b=1+v_3(a-c)\le9\), so \(c\le4,\ b\le2,\ 27\mid a-c\).
  The difference \(|16^a-81^d|=|16^c-81^b|\) would be at most
  \(2^{16}\), below the gap \(2^{3a}\).

Thus every sum determines its unordered pair. Equating two nonzero
differences and moving the negative terms across proves uniqueness of
ordered differences.

## Sparse multipliers and more general affine copies

Any two distinct translates of the mask intersect at most once by
difference uniqueness. Among h translates there are \(hM\) occurrences.
A site covered r times for \(r\ge2\) can lose at most r occurrences
after summation, at most \(2\binom r2\). Summing over sites proves the
support inequality. For example, a binomial leaves at least \(2M-2\)
terms. The argument also works with vector tags and scalar multipliers.

If the h copies have arbitrary nonzero scales and **pairwise distinct
origins in the normalized u coordinate**, each pair intersects at most
33 times. Consequently the bound becomes \(h[M-33(h-1)]\). It rules out
any reduction for \(h\le\lfloor M/33\rfloor\).

| Mask | M | Distinct positive differences | Affine cutoff |
|---|---:|---:|---:|
| Prior | 8,881,216 | 39,437,994,378,720 | 269,127 |
| Further screened | 6,494,721 | 21,090,697,186,560 | 196,809 |

To see the affine bound, clear rational denominators and count solutions of
\[
 A16^i81^j-C16^{i'}81^{j'}=B,\qquad ABC\ne0.
\]
For each of 2 and 3 the two term valuations either agree strictly below
the valuation of B or at least one equals it and the other is no smaller.
If both primes use the first case, both coordinate differences are fixed.
Substitution then determines the grid value uniquely.

For the remaining cases, first fix \(i,i'\). There are at most two
solutions in \(j,j'\). Indeed three solutions in increasing j would
have strictly monotone \(j'\). Subtract successive pairs. Taking
3-adic valuations gives
\(v_3(A)+4\min(j_1,j_2)=v_3(C)+4\min(j'_1,j'_2)\)
for each adjacent pair. Decreasing \(j'\) is impossible. Increasing
\(j'\) forces equal \(j-j'\) on the first two solutions, incompatible
with fixed nonzero B. Exchanging the roles of the primes gives the
same two-solution bound for fixed \(j,j'\).

Now count solutions where one term has 2-adic valuation \(v_2(B)\).
If the first term attains equality, i is fixed. At most one such
solution can have second valuation above \(v_2(B)+16\). Subtracting
two would give first-side valuation
\(v_2(B)+v_2(81^{|j_1-j_2|}-1)\le v_2(B)+16\).
There is one analogous possible exception with sides exchanged.
Within this 16-wide valuation band each side has at most five possible
columns because valuations advance by four. At least one column is
fixed by equality, giving at most nine column pairs including both
orientations. If equality is attainable on both sides the shared
corner is counted once. This gives at most \(2+2\cdot9=20\) solutions.

At three the band width is nine, allowing three rows on either side.
The same argument gives at most \(2+2\cdot5=12\) more. Including the
single solution with both valuations strictly below those of B yields 33.

## What about a pure dilation?

A dilation about the common origin can share many points. Only ratios
\(16^s81^t\) can produce a match, and they act by translation on the
address grid. For the complete binary grid, let \(T_r f(q)=f(q^r)\).
Then the unweighted mask satisfies the exact corner recurrence
\[
 (1+T_{16})(1+T_{81})\sum_{i,j} q^{u_{ij}}
    =(1+T_{16}^{8192})(1+T_{81}^{8192})q
\]
in characteristic two. This cheap representation describes the
unscreened mask. It still asks for the theta series at the intervening
indices when paired with an arbitrary coefficient sequence.

On the [current 6,494,721-position mask](grid_parallel_pelldiskmiddenserectmore.md),
any two distinct nonconstant affine copies leave **at least 7,125,194
terms** after summation, even with weights chosen to cancel every
coincidence. For distinct origins the earlier 33-point bound suffices.
For a common origin the following exact calculation bounds the overlap
under every nonidentity dilation.

The replay calls the full screen, verifies its SHA-256 digest and
counts the positions by row and column modulo three.

| Row | Column 0 | Column 1 | Column 2 |
|---:|---:|---:|---:|
| 0 | 0 | 1,782,594 | 0 |
| 1 | 1,465,984 | 0 | 1,466,140 |
| 2 | 0 | 1,780,003 | 0 |

Exact binary elimination gave rank **5,462**. This is maximal because
all positions lie in the union of 2,731 rows and 2,731 columns.
Consequently a sum of separable binary row-by-column masks needs
exactly 5,462 products, even if each factor is arbitrarily chosen.

A translation changing a residue class has at most **2,932,124**
matches. For each of the eight nonzero displacements modulo three
sum the smaller populations of the source and target classes, then
take the largest sum.

### Integer convolution for shifts preserving the classes

Divide both shift coordinates by three. Within each occupied class
use reduced column and row coordinates x and y starting at zero.
Write \(R=2731,\ N=R^2=7{,}458{,}361\). Encode the class in a cycle
of length N at positions \(x+Ry\). A reduced displacement \((s,t)\)
maps to \(s+Rt\bmod N\). Since \(|s|,|t|<R\), only the identity
maps to zero. Each circular bin counts all linear coincidences in
its preimage and bounds any one of them from above.

For a class with occupied indices C form the two integers
\[
 P=\sum_{k\in C} 2^{24k},\qquad
 Q=\sum_{k\in C} 2^{24(-k\bmod N)} .
\]
Multiply them and add the digits above the first N digits back to
the low half. Add these folded products over the four classes.
No base-\(2^{24}\) digit can overflow since every bin counts at most
one target per source point and the total population is below \(2^{24}\).
The replay checks the bin at zero, reflection symmetry and the sum of
all bins against the sum of squared class populations.

The largest nonzero-index bin has **2,023,012** coincidences, attained
only at \(\pm106{,}583\bmod N\). For one of these bins the replay
independently intersected the original packed rows at all four possible
displacements. In original grid units the counts are

| Column shift | Row shift | Overlap |
|---:|---:|---:|
| 222 | 117 | 1,968,269 |
| 222 | −8,076 | 18,225 |
| −7,971 | 120 | 35,991 |
| −7,971 | −8,073 | 527 |

The sum is exactly 2,023,012. Taking the larger of the two class bounds
gives a uniform overlap cap of 2,932,124, so the surviving support is at
least \(2(6{,}494{,}721-2{,}932{,}124)=7{,}125{,}194\).
The checks took 5.942 CPU seconds on one low-priority thread after
rebuilding the mask.

Reduced checks enumerated 52,326 different positive differences on
an 18 by 18 panel. On a 5 by 5 panel, specifying two image points
enumerated 176,700 rational affine maps with nonzero intercept and
at least two matches. All had exactly two.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectshifts.py
~~~

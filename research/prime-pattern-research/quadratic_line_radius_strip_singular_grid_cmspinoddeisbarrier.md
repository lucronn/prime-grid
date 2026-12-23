# When the high norm equations force several linear directions

## Scope · 2026-12-19

Use the [eleven-column equations](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
at the [coupled start law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Test whether the [projected certificate](quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.md)
can keep at most one rational linear direction as the gap
below \(K/3\) grows. Count the distinct outputs of the two
real quadratic equations on a finite coefficient box. To
distinguish differences that move the linear entries from
those that only move the products, use the exact discriminant
of the three product coefficients. All bounds below are
paper inequalities.

Write \(K=166490646,\ c=K/3-l,\ m=2^l,\ P=3c/2+500,\ L=2^P\).
Take even \(c\) and \(l\ge100000\). Use the checked column
size bounds below. In the original metric consider the
rational span of projections of homogeneous solutions of
length below \(L^2/3\) onto the first four scalar entries.
For all gaps at or above the indicated values this span has
at least the following rank.

| Minimum gap \(c\) | Rank lower bound | Further exclusion |
|---:|---:|---|
| 5,550,000 | 2 | Rare low tuples counted below |
| 7,162,000 | 4 | Same |
| 7,930,000 | 2 | None |
| 13,876,000 | 4 | None |

The exceptional fraction in the first two rows is less than
\(2^{-3498}\) in the complete admissible low law, in addition
to any failure of the column size checks. In particular the
doubled [one-trace gap](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md)
of 5,638,000 already forces rank at least two under these
conditions. The proof below does not force rank four at
that gap.

All constructed differences have signed slot zero, so
the same obstruction holds with the slot fixed. The result
concerns the homogeneous system even if the actual target
is ruled out by an earlier consistency check. Independent
relaxed directions need not give actual representations.

## The equations and the retained radius

Let \(R=\mathbb Z[\pi]\), \(\pi=\sqrt2,\ \epsilon=1+\pi\),
\(F=\mathbb Q(\pi),\ E=F(\omega)\), where
\(\omega^2+\omega+1=0\). Bar conjugates only \(\omega\).
Put \(\delta=1+2\omega\), \(Q(u)=u\bar u\),
\(B(u,v)=u\bar v+\bar u v\), \([u,v]=(u\bar v-\bar u v)/\delta\).
Use coefficient sup norms in \(1,\epsilon\) over \(R\),
and in the two corresponding pairs for \(1,\omega\) over
\(R\). Write \(N\) for the norm from \(F\) to \(\mathbb Q\).

For an admissible \(r\), take \(u,v\) in the tangent module
\(\Lambda=\{\eta:B(r,\eta)=0\bmod m\}\) and the affine
representative \(w\) as in the column proof. Let
\[
 b=[u,v]/m\ne0,\quad A=Q(u),\quad B_0=B(u,v),\quad C=Q(v).
\]
Assume \(\|u\|,\|v\|\le2^{307}\sqrt m,\ \|w\|\le2^{307}m^{3/2}\),
so \(\|b\|\le2^{617}\) and \(|Nb|\le2^{1236}\).
With zero slot the output of the homogeneous left side is
\[
 \Phi(a,d,p,h,f)=
  \frac{bB(w,u)}m a+\frac{bB(w,v)}m d+Ap+B_0h+Cf\in R.
                                                               \tag{1}
\]
Use independent \(R\)-entries for the three products. The
first four scalar coordinates, those of \(a,d\), have
weight \(L\), the remaining six have weight one.

Multiply any zero difference in (1) by \(\epsilon\)
in each entry. This preserves the equation and grows
the weighted Euclidean norm by at most \(1+\sqrt2\),
since the real coefficient matrix is
\(\left(\begin{smallmatrix}0&1\\1&2\end{smallmatrix}\right)\).
One nonzero projected pair then gives two independent
rational directions. Two \(F\)-independent projected pairs
give four. This uses the actual two-row field structure.

The boxes below have scalar linear side \(X\le L/16\)
and scalar product side \(Y\le L^2/256\). Differences
and their \(\epsilon\)-multiples have lengths at most
\[
        (1+\sqrt2)\sqrt{4/16^2+6/256^2}\ L^2<L^2/3 .
\]
Their last nonzero basis index therefore has orthogonal
spacing below \(L^2/3\). Any rule retaining all rows
through the last spacing at most \(2\sqrt8 L^2\)
includes these directions in its projected span. The
same conclusion holds for the former \(128L^2\) cutoff
and the integer implementation after scaling every
length by \(2q\). A residual test that reduces the available
radius at a particular target below the proved bound
can discard additional directions. The rank bound does
not count the points surviving such a test.

## A restriction on differences in the products

For \(\eta\in\Lambda\), Cramer's rule gives
\(b\eta=uz+vt\) for \(z,t\in R\). Hence the ideal
\((A,B_0,C)\) contains \(b^2Q(\eta)\). Taking
\(\eta=m,\delta r\) gives \(b^2m^2,3b^2Q(r)\). Since
\(Q(r)\) is a unit at \(\pi\), the ideal contains \(b^2\).
Also
\[
                      4AC-B_0^2=3m^2b^2 .                     \tag{2}
\]

Put \(D_0=2^{l/2-320}\). Any product-only differences
\((p,h,f)\) of sup norm less than \(D_0\) satisfying
\(Ap+B_0h+Cf=0\) lie on at most one \(F\)-line.
Indeed two independent ones have nonzero cross product
\(e=\lambda(A,B_0,C)\in R^3\), with \(\lambda b^2\in R\)
by the ideal inclusion. By (2),
\[
 |N(4e_1e_3-e_2^2)|
     =9m^4 |N(\lambda b^2)|^2/|Nb|^2
     \ge 9m^4/2^{2472}.
\]
But \(\|e_i\|\le8D_0^2\), since multiplication in \(R\)
costs a factor at most four in sup norm. The left side is
at most \(4\cdot1280^2 D_0^8<2^{-2537}m^4\), a contradiction.

## Counting the low tuples with a particularly small relation

Set
\[
        h_0=\lfloor l/3\rfloor-2000,\qquad H_0=2^{h_0}.
\]
Count all \(r\) for which **some** allowed pair \(u,v\)
has a nonzero relation \(Ap+B_0h+Cf=0\) with
\(\|p\|,\|h\|,\|f\|<H_0\). The following count is independent
of the choice of reduced pair. It uses ideal divisors only
as an upper bound, with no factorization step for the
algorithm.

### A fixed relation and determinant

If \(f\ne0\), completing the square using (2) gives
\[
 (fB_0+2hA)^2-(h^2-pf)(2A)^2=-3m^2b^2 f^2.                 \tag{3}
\]
The right side is strictly negative in each real embedding,
so \(\Delta=h^2-pf\) is totally positive. Put
\(Z=fB_0+2hA+2A\sqrt\Delta\). If \(\Delta\) is nonsquare
in \(F\), the ideal of \(Z\) in the totally real quadratic
extension has relative norm \((3m^2b^2 f^2)\).
At each prime ideal of \(R\) of exponent \(e\) in that
norm, splitting gives at most \(e+1\) choices, and inertia
or ramification gives at most one. Thus there are at most
\(d_R(3m^2b^2 f^2)\) possible ideals, where \(d_R\) counts
integral ideal divisors. For square \(\Delta\), its root
lies in \(R\) and the same bound counts the divisors
of the right side in \(R\). The other factor is then
determined by \(Z\). In either case \(Z\) determines
\(A,B_0,C\).

Every absolute real embedding of \(Z\) is below
\(2^{100000000}\), using
\(\|A\|,\|B_0\|,\|C\|\le2^{619}m\) and
\(\|\Delta\|\le8H_0^2\). The nonzero integral norm
bounds each absolute embedding below in magnitude by
\(2^{-300000000}\). For a fixed principal ideal there
is at most one generator in each box of signed dyadic
intervals in all embeddings. A nonzero difference
would belong to that same ideal but have smaller
absolute norm than the ideal norm. There are fewer than
\(2^{30}\) intervals per embedding, giving at most
\(2^{120}\) choices per ideal. If \(f=0,\ p\ne0\),
exchange \(A,C\) and \(p,f\). If \(p=f=0\), one
needs \(B_0=0\), and \(A\) divides \(3m^2b^2\) by (2).
The same ideal and interval bound applies.

### Summing the divisor counts

We have \(d_R(3m^2b^2)\le9(4l+1)2^{2472}<2^{2504}\),
since \(2=\pi^2\) and \(d_R(I)\le N(I)\) for integral
ideals. By submultiplicativity the remaining factor
in (3) is at most \(d_R(f^2)\). Sum this factor over
all nonzero \(f\) in the box. The ideal \((f)\) has norm
at most \(M=4H_0^2\), with at most \(2^{60}\) generators
in the box by the same dyadic intervals. For any ideal
\(I\), \(d_R(I^2)\) is bounded by the number of ordered
factorizations of \(I\) into three integral ideals, since
\(2e+1\le\binom{e+2}{2}\). The number of ideals of norm
\(n\) in a quadratic field is at most the ordinary divisor
count of \(n\). Thus the sum of these factorization
counts through norm \(M\) is at most
\[
 \sum_{n\le M}\tau_6(n)\le M(1+\log M)^5 ,
\]
by summing over the first five positive factors. With
\(1+\log M<2^{26}\), the sum over \(f\) is at most
\(2^{192}H_0^2\). Allowing \(p,h\), the exchanged case
and the zero-middle-coefficient case \(B_0=0\), a bound
for the number of Gram triples at fixed \(b\) is
\[
                 2^{198+2504+120} H_0^6 .                    \tag{4}
\]

### Returning to the original low tuples

There are fewer than \(2^{1238}\) possible \(b\).
With the Gram triple and \(b\) fixed, any two realizing
pairs differ by a common factor \(\mu\in E\) with
\(\mu\bar\mu=1\), since \(u\bar v=(B_0+\delta mb)/2\).
From \(b\Lambda\subset uR+vR\) we obtain
\(\mu bm,\mu b\delta r\in\mathcal O_E\). The elements
\(m,\delta r\) are coprime there, so \(\mu b\) is integral.
Its two absolute complex embeddings equal those of
\(b\), at most \(4\cdot2^{617}\). Inverting the paired
embeddings bounds every rational coefficient by four
times that, giving fewer than \(2^{2500}\) possibilities
for the pair. This step avoids charging an unrestricted
divisor count of \(A\).

For fixed \(u,v\) take one with least \(\pi\)-valuation
\(s_0\). Since \(b\delta r\in uR+vR\),
\(s_0\le v_\pi(b)\le1236\). Divide that element by
\(\pi^{s_0}\) to obtain a unit \(u'\) at \(\pi\).
Tangency implies
\[
             r=\delta u' z\bmod 2^t,\quad
             z\in R/2^tR,\quad t=l-618 .
\]
Here the relative trace kernel is \(\delta R\) modulo
every power of two, and the division lost at most
618 ordinary bits. The absolute norm of \(r\) is
\(-1\bmod2^t\). Thus \(N(z)^2\) is fixed and odd.
There are at most four possible \(N(z)\), and for
\(z=i+j\pi\) each \(j\) allows at most four \(i\)
per norm by \(i^2-2j^2=N(z)\). Including all lifts to
\(m\) gives at most \(16\cdot 2^t 2^{4(l-t)}=2^{l+1858}\)
possible residues.

Combining these bounds with (4) gives fewer than
\(2^{l+8500} H_0^6\) exceptional residues. Divide by the
\(3m^3/4\) equally likely admissible low residues in the
[uniform feasible-prefix law](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
The fraction is below \(2^{8501+6h_0-2l}<2^{-3498}\).
For actual representation mass use the
[absolute low-residue error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
once for the union with the first short-tangent event of
the column proof. That event has complete fraction at most
\(2^{-383}\) and controls the size checks. Multiplying
by fewer than \(17q\) expected oriented tuples per draw
and 4,096 draws gives probability below \(2^{-341}\) of
any actual tuple in the excluded sets for \(q\le2^{24}\).
These are upper bounds on exceptions to the rank
obstruction, not probabilities of discovery.

## Finite counts that force projected rank

Each real coefficient in (1) has sup norm below
\(2^{1238}m\), since
\(\|B(w,u)\|\le24\|w\|\|u\|\).
For four integer entries in \([0,X)\) and six in
\([0,Y)\), with \(X\le Y\), there are \(X^4Y^6\)
input choices and at most \(2^{2488}m^2Y^2\) distinct
outputs. Indeed the output sup norm is below
\(2^{1243}mY\), including multiplication by each input.

First exclude the small relations counted above. Take
\[
 x_*=\min(P-4,\lfloor l/4\rfloor-160),\qquad
 X=2^{x_*},\qquad Y=X^2 .
\]
In the indicated range \(H_0\le Y\le D_0\). For fixed
output and fixed linear entries, all product points
lie in an affine rational plane by (2) and the cross
product bound. Distinct points are at Euclidean distance
at least \(H_0\). Packing disks in that plane gives at
most
\[
           (1+2\sqrt6\,Y/H_0)^2<36(Y/H_0)^2
\]
choices. If there were no projected nonzero difference,
this would bound the entire fiber of each output.
If all projected differences lay on one \(F\)-line,
the fiber bound is at most \(X^2\) times as large,
since one of \(a,d\) determines the other on a translate
of this line. Thus the two sufficient inequalities are
\[
 \begin{array}{ll}
  8x_*+2h_0-2l>2494 &\Longrightarrow\text{rank at least two},\\
  6x_*+2h_0-2l>2494 &\Longrightarrow\text{rank four}.
 \end{array}
\]
At gaps 5,550,000 and 7,162,000 the respective left
sides are 4,124 and 10,466. At 5,638,000 the first is
1,177,458. Each bound increases with the gap until the
minimum switches. In the capped range even the second
left side is at least \(l/6-4968\), sufficient for
\(l\ge100000\).

### Bounds requiring only the checked sizes

For the first deterministic row take
\(Y=D_0,\ X=\min(L/16,D_0)\). The cross product bound
alone gives at most \(Y^2\) product points per fixed
linear pair and output, by projecting the line onto
one nonconstant real entry. Comparing counts gives
rank at least two if \(4\log_2 X>l+3128\). At gap
7,930,000 we have \(4P-l=15118\). The product side
is already below \(L^2/256\), and the inequalities
persist when the cap on \(X\) takes effect.

For the last row take \(X=Y=L/16\), now \(Y\ge D_0\).
For a fixed output and fixed linear pair the affine
product plane has rational dimension four, since
\(A\ne0\). Take a maximal \(D_0/3\)-separated subset
of its box points. Disjoint balls of radius \(D_0/6\)
give at most
\((1+6\sqrt6\,Y/D_0)^4<2^{16}(Y/D_0)^4\)
centers. Every point lies within \(D_0/3\) of one
of them. In each such ball the cross product bound
gives at most \(D_0^2\) points by the same projection.
If all linear differences lay on one \(F\)-line, the
maximum fiber size would be \(2^{16}X^2Y^4/D_0^2\).
The input count exceeds that capacity across all outputs
when \(2P-l>3152\). At gap 13,876,000 the difference
is 8,118 and grows thereafter.

No query time or projected speedup is inferred from
these counts. The remaining question is how much the
actual target residual and the three exact product
identities cut down the forced relaxed directions.
This derivation used scalar arithmetic and paper checks
only. A separate prime-researcher checked the ideal and
discriminant arguments, the divisor average, dyadic
boxes, return to the low tuple, packing and thresholds.
All exceptional fractions and tuple debits above are
for each fixed even gap. The quantifier over allowable
pairs is simultaneous at that gap. For all gaps together
on the same draws use a union bound over fewer than
\(2^{25}\) gaps, giving a combined debit below
\(2^{-316}\).

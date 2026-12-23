# Which rows can be shared across the packed circles?

On all **8,388,608 packed labels**, every known row \(y=Y_i\) has
exactly one positive point, \((1,Y_i)\) on its own label. All rows
\(y=2Y_i\) or \(3Y_i\) are empty. The [replay](grid_axis_grouping.py)
checked each of these conclusions for **70,368,744,177,664 ordered
pairs** using one sorted list of 64-bit words. The full-size run took
6.42 CPU seconds on one thread.

For any fixed row y, at most **two labels** can have a point with
odd x. A short continued fraction and a quadratic equation recover the
possible positions without traversing the labels. This also works for
both diagonals. In a reduced benchmark ten row lookups took 9.65 ms,
against 1.31 ms for direct GMP square tests.

## Counting the contribution

Write \(Q=2^k,\ k=114371854,\ U=2^{k/2},\ m=Q/4\). With F and
\(t_j\) from the [packed construction](grid_axis_packed.md), put
\[
       A_j=F t_j,\qquad Y_j=U A_j,\qquad n_j=1+Y_j^2 .
\]
Count positive primitive pairs \(x^2+y^2=n_j\) with x odd. Their
count \(C_j\) is \(2^{\omega(n_j)-1}\), so its parity is the
[prime bit](grid_axis_repcount.md#one-of-eight-selected-locally)
and equals the [quarter-grid sum](grid_axis_project.md) modulo four.
Any subset can discard other positions after recovering the indices.

The known rows thus contribute exactly one term per selected label.
The parity of the remaining rows still determines whether each label
is prime. A complete scan of \(4\mid y,\ 0<y\le Y_{\max}\) has at
least \(2^{170290706}\) rows. Since each squared multiplier more than
doubles, even processing each such row just once instead of repeating
it for every applicable label cuts the number of row visits by less
than \(1/(1-1/\sqrt2)<3.415\). This comparison counts a visit per
row regardless of the work inside it.

## All rows divisible by U

Set \(y=Uv\). Choose the unique sign of x congruent to one modulo
\(Q/2\), possible because \(x^2=1\bmod Q\). Write the signed x as
\(1+(Q/2)h\). The equation becomes
\[
                  A_j^2-v^2=h+mh^2 .
\]
The [endpoint sizes](grid_axis_packed.md#grid-on-a-single-axis)
give \(A_j<2^{113104782},\ \sqrt{n_j}<2^{170290709}\) and
\(|h|<2^{55918857}\). Thus \(A_j^2/m\) and \(v^2/m\) differ modulo
one by less than \(2^{-64}\). One h gives at most one positive v for
a fixed label, so this entire layer uses fewer than \(2^{55918881}\)
possible (label,h) pairs.

For each j the stored unsigned word \(w_j\) satisfies
\[
        2^{64} A_j^2/m=w_j+e_j\bmod 2^{64},\qquad 0\le e_j<24 .
\]
Start with the leading fractional bits of \(F^2/m\), reserving the
bit lengths of the 23 larger squared choices beyond the final 64.
At each step multiply by the selected square, discard the reserved
low bits for that step, and keep the remaining fractional prefix.
The multiplier divided by the discarded power of two is below one,
so each step adds less than one to the initial error below one.
The replay rebuilt F, checked its archived digest and checked four
prefixes directly.

The minimum circular word distance between distinct labels was
**7,112**. For any given v, only one word can be close enough.
With indices attached to the sorted list, a binary search and at most
one square test suffice. A row with \(v=A_i\) therefore has just the
known point. The same spacing also prevents two different labels
from having occupied rows within \(2^{1267000}\) consecutive steps
of size U because
\[
 |v^2-v'^2|\le 2^{113104783}|v-v'|<m/2^{64}
 \quad\text{when }|v-v'|\le 2^{1267000}.
\]

## Translated and scaled copies

The replay computed the following minima of
\(\|w_j-cw_i\|_{2^{64}}\) over both indices. The norm denotes
distance to the nearest multiple. Only the first row excludes \(i=j\).

| c | Minimum |
|---:|---:|
| 1 | 7,112 |
| 4 | 593,674 |
| 9 | 28,623 |
| −1 | 124,350 |

For \(r=1,2,3\), set \(v=rA_i+z\) with \(|z|\le2^{1267000}\).
A point would give
\[
       A_j^2-r^2 A_i^2=2rA_i z+z^2+h\bmod m .
\]
The absolute value on the right is below \(m/2^{64}\), since its
first term is below \(2^{114371785}\) and the other two together
are below \(2^{114371786}\). The word distance would have to be at
most \(1+24(1+r^2)\), impossible except at \(r=1,\ i=j\). There
the right side must equal zero. For nonzero z, \(|2A_i+z|>|h|\)
since \(F\ge2^{108906453}\), giving a contradiction. This proves
that the entire neighborhoods have no additional points. Just the
lower half of the first set of neighborhoods covers more than
\(2^{1267023}\) distinct positive rows through \(Y_{\max}\), using
\(A_{i+1}>\sqrt2 A_i\) for disjointness.

The last table row also excludes every square of the form
\(1+Y_i^2+Y_j^2\). The signed root would again be \(1+(Q/2)h\),
now with \(|h|<2^{55918860}\). This would put the word distance
below 49. The distance from the closest single word to zero was
1,834,480,142,747.

## Recovering the labels on an arbitrary line

Take \(P=ax+by,\ B=-bx+ay,\ c=a^2+b^2\) with b odd and
\(\sqrt c\le2^{49000000}\). The row and both diagonals are included.
Since x is odd and y even, B is odd. Its square is
\[
           B^2=c-P^2+Q C u,\qquad C=c F^2,\quad u=t_j^2 .
\]
If \(c-P^2\ne1\bmod8\), the line is empty. Otherwise find the root
\(z=1\bmod4\) of \(z^2=c-P^2\bmod Q\) in \([0,Q/2)\) by doubling
the precision. A sign of B equals \(z+(Q/2)h\). Put
\[
 g=(c-P^2-z^2)/Q,\quad T=\max_j t_j^2,\quad
 H=1+\left\lfloor\sqrt{c+QCT}/(Q/2)\right\rfloor .
\]
Then \(1\le u\le T,\ |h|\le H\) and
\[
      zh+mh^2=g+Cu,\qquad h=ru+s\bmod m,\quad
       r=C/z,\quad s=g/z\bmod m .
\]
The two divisions defining r and s use the inverse of odd z. Here
\(T<2^{8396658}\) and \(H\le2^{55918857+49000000}\), so
\(m>16TH\).

Find a nonzero q with \(|q|\le4T\) and \(0\le d<m/(4T)\) satisfying
\(d=rq\bmod m\). Run Euclid on m and the least residue of r, tracking
the coefficient q of r. Stop at the first remainder d below the
threshold. Consecutive remainders and their coefficients have
determinant of magnitude m and coefficients of alternating sign,
so the previous remainder times \(|q|\) is at most m.

All possible points now lie on a **single line**
\[
                qh-du=\delta,\qquad
                \delta=qs\bmod m\quad\text{centered}.
\]
Indeed \(|qh-du|\le4TH+m/4<m/2\). Substitution gives
\[
                mdh^2+(zd-Cq)h+C\delta-gd=0 .
\]
At \(d=0\) the linear coefficient is nonzero. There are at most two
h values and each fixes u. Retain exact positive squares, recover both
signs of B, invert the projection and check positivity, integrality,
odd x and coprimality. For the packed tags
\[
         t_j\mathrm{OFF}^{-23}=1+2^{48}j\bmod 2^{71},
\]
so each recovered t proposes one index. Recompute that multiplier
and check membership in the requested subset.

## Small controls

* At \(k=20,F=1\), the multipliers \(1,5,11,55\) gave 13 primitive
  pairs and one prime. Direct square enumeration agreed on 64,347
  row and diagonal queries. Five more cases from 257 to 65,537 agreed
  with explicit quarter sums and FLINT.
* The bound of two is attained for \(k=22,F=3679\). On
  \(y=75665864\), the multipliers 13 and 23 give \(x=62199839\)
  and \(155903969\), respectively. Both are primitive points.
* The timing used 1,024 prebuilt labels from 8,501 to 11,721 bits,
  with \(k=5000,F=2^{1750}+1\) and the depth-ten multiplier choices
  starting at one. Five known rows and their translates by four
  yielded the same five hits by both procedures. The full-size
  measurement covers the sorted-prefix method only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_grouping.py
~~~

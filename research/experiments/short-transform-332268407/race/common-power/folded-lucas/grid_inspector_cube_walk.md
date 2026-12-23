# Short coordinates on the two periodic walks

For every address of the [quartic grid](grid_inspector_union.md),
more than \(2^{41524035}\) different matches at the upper period
have **zero contribution** to the exact circle count. They can be
discarded as one family. All exact points with a short coordinate
defined below can be generated from fewer than \(2^{13841374}\)
rotations. The entire short family covers less than
\(2^{-124572280}\) of the upper-period matches, so this pruning
alone gives a negligible reduction in a complete sweep.

[Replay](grid_inspector_cube_walk.py) ·
[Paired periods](grid_inspector_cube_joint.md) ·
[Earlier rational directions](grid_inspector_cube_directions.md)

## Two walks and a scalar sum

Fix one address and put \(t=4BV_A,\ n=t^2,\ m=n-1,\ h=n+1\).
We need \(x^2+y^2=N=1+16n^2\), with
\[
 x=8u+1,\quad y=4v,\quad -n/2\le u<n/2,\quad 1\le v\le n.
\]
Write \(g(u)=4u^2+u\). Matching \(g(u)+v^2=1\) modulo both m
and h gives all exact points plus \((u,v)=(0,1)\), by
[the range of the difference](grid_inspector_cube_periods.md#combining-the-near-periods).
In characteristic two this extra point cancels the known point
\((0,n)\). For an integer count remove the extra point only.

View the two residues of a table entry as its row and column.
After removing \(v=1,n\), consecutive entries of the square table
along
\[
 m,\ 2,\ m-2,\ 4,\ m-4,\ \ldots,\ m-(n-4),\ n-2
\]
share alternately a column and a row. In particular an XOR of
row-only values reduces to the two endpoints, and column-only
values cancel. More explicitly, let \(G(i,j)\) count entries of g
at row i and column j. Put \(r_j=1-4j^2\bmod m\) and
\(c_j=1-4j^2\bmod h\). The exact count minus one is
\[
 \sum_{j=1}^{(n-2)/2}\left(G(r_{j-1},c_j)+G(r_j,c_j)\right).
\]
Replace the plus between the two terms by a minus in characteristic
two. The changing column prevents an immediate telescope.

The g table itself splits into two walks. For \(l=n/4,\ k=n/8\)
the first concatenates the blocks
\((-l-j,j,l-j,-2l+j)\) for \(0\le j<k\), then \((-l-k,k)\).
The second uses \((-k-j,3k+j,3k-1-j,-k+1+j)\) for
\(0\le j<k-1\), then \((1-l,2l-1)\).
The ranges partition the u interval. Consecutive inputs sum to
\(-l\bmod m\) or \(l\bmod h\), alternately, starting at m for
the first walk and h for the second. These sums ensure equality
of g in that period.

## One parameter for all upper-period matches

Since \(t^2=-1\bmod h\), the equation modulo h becomes
\[
            s=x+ty,\qquad z=x-ty,\qquad sz=17\bmod h .
\]
Here \(h=9\bmod17\), since B is 14 and every variable is one
modulo 17. For every unit s the equation fixes both x and y
modulo h. Each interval of u and v has length \(h-1\). Thus s
gives exactly one point of the box except when the omitted u or v
is needed. Those omissions have \(x=-3\bmod h\) or \(y=0\bmod h\).
Their equations in s are \(s^2+6s+17=0\) and \(s^2=17\bmod h\).
The discriminants are units, so at most \(2\tau(h)\) classes
are missing by lifting each root at each odd prime.

## All short coordinates

Let \(H=2^{13841365}\), so \(t>4096H^6\) by the
[archived size bounds](grid_inspector_cube_joint.md#how-much-of-a-table-can-cancel).
Consider any representation
\[
                  s=(a+bt)/c\bmod h,\qquad
         |a|,|b|\le H,\quad 1\le c\le H,\quad \gcd(c,h)=1 .
\]
If this class contains an exact point, then
\[
              a^2+b^2=17c^2,\qquad
              x+iy=\frac{a+ib}{c(1-\epsilon\,4i)}
                         (1+\epsilon\,4in)
              \quad\text{for some }\epsilon=\pm1 .
\]
Conversely an integral result of this formula with the required
normalization gives an exact point in the class. The norm equation
gives the box and reduction at \(i=t\bmod h\) gives the class.
The divisions in the formula are ordinary rational arithmetic.

To prove necessity set \(r=a^2+b^2>0,\ D=2cr\) and
\[
         W=(r+17c^2)(a,b),\qquad V=(r-17c^2)(b,-a).
\]
Multiplying \(cs=a+bt\) by \(a-bt\) and using \(sz=17\)
gives \(rz=17c(a-bt)\bmod h\). Therefore for an integral
two-vector A,
\[
                   D(x,y)=W+tV+hA .
\]
The vectors W and V are orthogonal and
\(|W|^2-|V|^2=17D^2\). Squaring and subtracting \(D^2N\), then
dividing by h, gives
\[
  h(|A|^2-16D^2)+2t A\cdot V+
               (|V|^2+2A\cdot W+32D^2)=0.
\]
In units of \(H^3\), the upper bounds for \(D, |W|, |V|, |A|\)
are \(4,27,25,17\), respectively. For the last use
\(\sqrt N<4h\) and \((27+25t)/h<1\).
The last two terms together have magnitude at most
\((850t+2055)H^6<h\). Hence the coefficient of h vanishes.
The constant term has magnitude below t, so both remaining terms
vanish too. We now have
\[
          |A|=4D,\qquad |A+W|=D,\qquad A\cdot V=0 .
\]
If V were nonzero then A and W would be parallel. This would give
\(|W|=3D\) or \(5D\). The first contradicts
\(|W|^2\ge17D^2\), and the second gives
\(|V|/|W|=\sqrt8/5\), contradicting the rational ratio from their
definitions. Thus \(V=0\), proving \(r=17c^2\).
Then A and \(A+W\) are perpendicular. In complex notation
\(A=\epsilon\,4i(A+W)\) and \(W/D=(a+ib)/c\), proving the formula.

The reduced denominator d of the unit rotation divides \(17c\)
and N. The second divisibility follows by multiplying the integral
output by \(1-\epsilon\,4in\). Since \(17\nmid N\), any
nontrivial normalized point requires a divisor of N in c.
A denominator of one gives only the known normalized point.

## Enumerating the surviving directions

It suffices to generate \(Z=(a+ib)/(c(1-4i))\) of norm one
and try both signs in the formula. Write
\[
         Z=(j+ik)^2/(j^2+k^2),\quad \gcd(j,k)=1 .
\]
This parametrization follows by taking the rational slope of the
line through \(-1\), including \(j=0\) for \(-1\). The common
divisor of the two numerators and denominator is at most two by
coprimality. Thus \(j^2+k^2\le34H\). Multiplying by \(1-4i\)
and reducing produces the primitive triple. Keep the triple within
the height bound and require c to be a unit modulo h.
Even counting the whole square and both signs gives fewer than
\(2(2\sqrt{34H}+1)^2<512H\) trials. This reduces the work on
the short family from cubic to linear in H. The linear sweep itself
is impractical at full height.

For a check on a [known composite](grid_inspector_cube_periods.md#a-short-calculation-that-gives-a-wrong-answer)
take address 1,489,713. At \(c=2279161,\ t=1517540\bmod c\)
the triple \(a=9327161,\ b=1145356\) gives
\[
           x+iy=(279161+2262000i)(1+4in)/c .
\]
Both numerators vanish modulo c. This verifies a nontrivial
surviving class without constructing the full point.

## How many genuine matches are removed?

The entire short family has at most \((2H+1)^2H<2^{41524098}\)
classes. For a lower bound use \(1\le a,b,c\le H\).
There are more than \(H/2^{29}\) choices of c coprime to h.
For each such c and any b there are more than \(H/2^{29}\)
choices of a with \(\gcd(a,c)=\gcd(a+bt,h)=1\).
Indeed each condition together forbids one class per prime of ch.
Inclusion-exclusion gives \(H\varphi(ch)/(ch)\) with error at most
\(\tau(ch)<2^{13696000}\) by the [divisor bound](grid_inspector_cube_joint.md#how-much-of-a-table-can-cancel).
The same estimate with h applies to c. The factor
\(\varphi(ch)/(ch)\ge1/(1+\log_2(ch))>2^{-28}\) follows by
ordering the distinct primes. Deleting the at most one positive
a with \(a^2+b^2=17c^2\) still leaves \(H/2^{30}\) choices.

These triples have distinct s. After cross multiplication a
collision gives \(A_0+tB_0=0\bmod h\) with
\(|A_0|,|B_0|\le H^2\). The size bound forces both to be zero,
and the fractions \(a/c\) are reduced. After removing the at most
\(2\tau(h)\) omitted classes, more than \(H^3/2^{60}=2^{41524035}\)
actual upper-period matches are therefore excluded.
There are over \(2^{166096378}\) upper-period matches in total
by the same estimate on \(\varphi(h)\) and the lower bound on n.

## Checks

On the 28 multiples of four through 112 for t, explicit walks
returned all 65 points obtained independently by integer square
roots. On the 25 radii with \(17\nmid h\), the replay also checked
all 100,608 unit classes, with 30 missing from the box.
Five larger choices of t gave 5,040 short triple checks at height
six. The norm excluded 5,000 and the rotations found all five hits.
A constructed example at \(t=4(41\cdot2^{52}+12)\) gave a
nontrivial point with triple \((169,4,41)\). At height 169 the
rational parametrization generated exactly the 120 primitive
triples found by an independent integer square-root search.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_walk.py
~~~

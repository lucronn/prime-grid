# One square correction after summing all the linear addresses

## Protocol · 2026-12-19

On the [ordinary 681-grid word](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
try to express both row and sign boundaries by clipping
the common unary product in its **norm index**. Split
each signed row into its positive and negative parts,
parameterized by the same \(0\le j<q\), increasing
in the original signed address. Combine every linear
address before the first quadratic correction. Require
just one common correction controlled by 14 bits and
one ordinary geometric read. Bound the dimensions and
cost of the resulting array at the actual production
cut. Identify what would still need an evaluator.

For a finite replay use every accepted start at
\((M,k,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\)
with \(T'=M2^k,\ q=2^s,\ B=2\). Pair consecutive
grids, wrapping at the last if needed. Use the two
triangular products and compare to direct factor counts
including their selector at three. Expand the summed
array for these reduced sizes and compare direct
diagonal extraction to successive controlled shifts
and a binomial product. Retain both signed endpoints,
empty pieces and holes. Check omitting the centered
cut, mixed bit products, the negative translation
and the change of rank across a genuine gap. Require
all four controls to fail somewhere. Reject exact
identities on one discrepancy. Use short local
arithmetic, without large powers or model fitting.

## Result

Use the [wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md) with
\(q=2^{14},\ R'=T'/q,\ J=R'/4,\ X={T'}^2,\ C'=3T'/8\).
Let \(P\) be either one of the two triangular products
in the [ordinary representation](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
There is a single common square correction **after**
all draws, rows and signs have been added. Its input
has a description using linear progressions and
a clipped version of \(P\) per row. The full intermediate
array has \(2^{42}\) entries. The correction and readout
need only \(2^{14}\) entries if they can be accessed
individually. The large unresolved evaluation is now
a sum of clipped affine sections at the requested
indices. This identity alone gives no time estimate
for that sum.

## Real endpoints and tags

For one height \(y=y_0+C'r\) set
\[
   L_y=\max(X/8,y^2+1),\qquad
   P_y(t)=\sum_{\substack{m\ge0\\L_y\le8m+7<X}}
                           [t^m]P(t)\,t^m .
\]
The clip is exact because \(|x|<y\) is equivalent to
\(2y^2-x^2>y^2\). The two sign pieces have origins
\[
     b=x_0-T'\quad\text{and}\quad b=x_0,\qquad
     x=b+4Jj,\qquad 0\le j<q.
\]
Thus \(i=j-q\) on the first piece and \(i=j\) on
the second. The nonempty real positions in either
piece form an interval, since the absolute value
is monotone on it. Use the existing exact endpoints.
If \(j_0\) is the first retained index in the piece
and \(l\) its global rank including all holes at three,
set \(\omega=a^{l-j_0}\) in the 48-bit field.
Skip empty pieces. Each retained mark then has weight
\(\omega a^j\). Negative exponents are permitted in
the field. Recompute this intercept at every piece,
including after a real gap.

## A common affine array

Set \(m_b=(2y^2-b^2-7)/8\), an integer even when
the origin is outside the clip. For the entire batch
form the bivariate polynomial
\[
 \begin{aligned}
 C(Z,W)&=\sum_{0\le j<q,\ 0\le h<q^2} C_{j,h}Z^j W^h ,\\
 C_{j,h}&=\sum_{\rm pieces}\omega\,
                 [t^{m_b-Jbj-2J^2h}]P_y(t).
 \end{aligned}                                                    \tag{1}
\]
Every input address in (1) is affine in \(j,h\).
Use zero for indices outside the series. Equivalently,
each piece contributes
\[
 \omega [t^{m_b}]P_y(t)
     \prod_{k=0}^{13}(1+(Zt^{Jb})^{2^k})
     \prod_{k=0}^{27}(1+(Wt^{2J^2})^{2^k}).
\]
Coefficient extraction here applies to the whole
product, including Laurent powers for negative \(b\).
The second product is shared by all pieces. Also,
\(m_b\bmod J\) is constant **over one grid** by
the [two-row identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.md).
Thus the same first section suffices before clipping
at each of the two heights. There are at most
1,362 clips and 2,724 sign pieces in all.

For a fixed piece, two addresses of (1) agree only
if \(b(j-j')=-2J(h-h')\). Since \(b\) is odd
and \(q\mid2J\), this first forces \(j=j'\) and
then \(h=h'\). In particular (1) does not obtain
a speedup from repeated addresses inside a piece.

## Moving the square past the sum

Work modulo \(W^{q^2}-1\) and leave the first
coordinate unwrapped. For \(0\le k<14\) define a
linear permutation \(S_k\). On terms with bit \(k\)
of the \(Z\)-degree set, substitute \(Z\mapsto
ZW^{-2^k}\). Keep every other term. These operations
commute and on \(Z^j W^h\) together give
\[
          Z^j W^{h-j\sum_k 2^k[j_k=1]}
                         = Z^j W^{h-j^2}.
\]
Hence the **one** answer is
\[
  \boxed{\displaystyle
      [Z^{q-1}W^0]\,(S_{13}\cdots S_0 C)
                     \prod_{k=0}^{13}(Z^{2^k}+a^{2^k})
               =\sum_{j=0}^{q-1}a^j C_{j,j^2}.}                \tag{2}
\]
The geometric product has coefficient \(a^j\)
at \(Z^{q-1-j}\). Since \(0\le j^2<q^2\), the cyclic
shift produces exactly one contributing \(h\) per row.
At that address,
\[
        m_b-Jbj-2J^2j^2=(2y^2-(b+4Jj)^2-7)/8 .
\]
Thus the clip, ranks and zero coefficients at the
omitted class reproduce precisely the actual word.
The coefficient comparison between the two unary
products is required only on this diagonal. In the
rest of (1) they can differ at multiples of three.

As a functional on arbitrary input arrays, the mask
\(a^j[h=j^2]\) has rank exactly \(q\) over the working
field. The \(q\) distinct square columns give a
nonsingular diagonal minor. This rules out replacing
the correction by fewer than \(q\) separated row and
column weights valid for all arrays. The arrays in
(1) have extra arithmetic structure.

## Cost and controls

At six bytes per entry the full table takes 24 TiB.
One can stream it or use (2) directly on 16,384
selected cells, with at most 16,384 multiplications
and additions once those cells are available. Expanding
(1) on these cells still asks for up to **44,630,016**
clipped positions before endpoint and zero pruning.
The real terms after pruning are exactly the original
rank population. Materializing all of (1) or treating
its entries as free would misprice the work. Computing
only the diagonal still requires the high coefficients
of the original triangular product. The available
15,612,801–17,612,443 T4 seconds cover this together
with all other acquisition costs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear.py) used 384, 576
and 384 complete grids. Direct factor counts matched
1,344 field words from the two products. There were
10,051 physical positions including 5,022 negatives
and 3,347 holes. Omitting the centered cut changed
990 words, the negative translation 1,316, the rank
reset at gaps 378 and the cross terms of the square
1,048. The tests used \(q=4,8\) and order 85 in the
binary field of size 256. One run took **.21 M4 CPU
seconds**, .23 wall, peak RSS 24,215,552 bytes.

## Refinement protocol · remove every separate clip

Replace each \(P_y\) by one common product of the
two unary factors truncated separately to length
\(X/8\). Carry out the multiplication with low modulus
\(2J^2\) and a cyclic high variable of length \(2q^2\).
Move the real selector to a range mask on \(j\) at
each input, independent of \(h\). Predict the same
14 conditional shifts and final scalar, with no
variable-height truncation of either factor. Test the
two unary products throughout the three miniature
shapes. Compare the requested vertical sections to
direct parity, preserving the high carry at the low
boundary. Try length \(q^2\), omitting the carry,
and dropping the mask. Require failure in at least one
word for each. Inspect the number of low unary terms
per class before considering arithmetic at target size.

## One multiplication shared by every address

Set \(L=2J^2,\ H=q^2\), so **exactly**
\(X/8=LH\). For either \((c,d')=(1,6),(4,3)\)
take \(U_c(t)=\Phi(t^c)\bmod t^{LH}\), likewise
\(U_{d'}\). Use the ring
\[
       t^L=V,\qquad V^{2H}=1
\]
and write its single product
\[
             U_c(t)U_{d'}(t)=\sum_{r=0}^{L-1} t^r B_r(V).
\]
This is just exponent division with a retained carry.
A pair of terms \(t^{Lu+r},t^{Lv+s}\) contributes
at low residue \((r+s)\bmod L\) and high index
\(u+v+\lfloor(r+s)/L\rfloor\). The ordinary
product has degree at most \(2LH-2\), so the
length-\(2H\) reduction loses no coefficient.
In particular the lower half agrees with every
coefficient of \(P\) needed in the real window.

For each piece and \(j\) take the affine quotient
and residue
\[
               m_b-Jbj=Lk_j+r_j,\qquad 0\le r_j<L .
\]
Let \(I\) be its original real interval of \(j\)'s.
Replace the vertical column of (1) by
\[
           \sum_{\rm pieces}\omega [j\in I]\,
                          W^{k_j} B_{r_j}(W^{-1})
                 \pmod{W^{2H}-1}.                               \tag{3}
\]
Run (2) with this doubled period. The wanted entry
of \(B_{r_j}\) is \(k_j-j^2\), which belongs to
\([0,H)\) for every retained address by the real
cuts. The interval mask has moved to \(j\), so
**a single pair of factors with one fixed truncation**
serves all 681 draws. No high clipping or nonlinear
shift is needed during the input multiplication.
The doubled period costs 48 TiB if the combined
array is materialized. For selective reads the
same 16,384 output cells suffice. This trades
the separate clips for a common product and
short interval masks.

### Inverting a single factor address

At production size \(J=M2^\nu,\ \nu=166442937\).
Each individual \(U_c\) has **at most one term per
low residue**, including before parity. Indeed its
index \(n\) is below \(T'/2<2^{K-1}\). After dividing
out the two-part of \(c\), the modulus \(L\)
still contains at least \(K-1\) binary places.
The triangular numbers \(T_n=n(n+1)/2\) for
\(0\le n<2^{K-1}\) permute the residues modulo
\(2^{K-1}\). For two different indices only one
of \(n-n'\) and \(n+n'+1\) is even, and its
absolute value is below \(2^K\). Their product
cannot be a multiple of \(2^K\).

Consequently one may first reject a low address
failing the two-part of \(c\), invert the odd
factor modulo \(2^{K-1}\) and call the resulting
residue \(v\). Solve
\[
               (2n+1)^2=8v+1\bmod 2^{K+2}.
\]
Among the odd roots exactly one lies between zero
and \(2^K\), by the permutation just proved. Check
the full residue modulo \(L\) and the truncation
before returning the high quotient. All such
arithmetic must be charged. This only gives
individual membership. Even \(U_6\) has at least
\(T'/8\) terms. For an addressed \(r\), locating the
pairs of occupied residues summing to \(r\bmod L\)
without scanning either support remains open.

### Carry replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarycarry.py
~~~

The [second replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarycarry.py) agreed
on 178,176 low-half coefficients and 1,344 complete
words. The short wrap introduced 533 high aliases
and changed 417 words. Dropping the carry changed
1,267 and removing the interval mask changed 1,278.
The miniature factor buckets had maxima two or four.
Their dyadic depth is too small for the production
singleton argument. One run used **.14 M4 CPU
seconds**, .15 wall and 23,920,640 bytes peak RSS.

### Singleton check protocol

Test the production inequality on a miniature with
\(M=5,\ k=13,\ s=2,\ K=16\), using forward
triangular terms of scales 1, 3, 4 and 6. Verify
injectivity and invert every 127th occupied address
and 256 deterministic random residues per scale
(seed 3751). Include a flip of a high bit below
\(L\) that preserves the small dyadic inverse, to
check the final membership test. Use only short
integers. Reject on the first disagreement.

The depth-16 replay in the same script found 50,905
distinct within-factor terms across the four scales.
All 403 sampled terms returned their exact high
quotient. All 403 altered addresses failed membership
and the 1,024 random checks matched the forward
lists. The repeat including these tests cost .15
M4 CPU seconds, .16 wall and 28,917,760 bytes peak RSS.

# The residue table for one fixed circle index

## Protocol before replay · December 21, 2026

At the [first odd boundary](gfn_theta_join.md#joining-at-one-prescribed-n-d-and-c)
one needs a single coefficient at \(M=X^2/(4A)\).
Use the [exact coordinate](gfn_theta_weights.md#an-exact-coordinate-for-separating-c)
and absorb the index into the odd-square factor
\(B_M(u)=\Delta(z(u))(u/z(u))^M\). Try to compute the
answer by separating low and high bits of its argument.
The family of interest allows a wide gap between the
precision needed for the coefficient and the low indices
needed for a rank test.

* Predict \(u=z/(1+z^2)\) through degree \(2A-2\) with
  a discrepancy at the next degree for every \(A=2^r\),
  \(r=2,\ldots,11\). Compare with reversion from the
  actual Lambert factor. Compute the transformed odd
  squares independently by signed sums on binary digits.
  Require exact agreement in range and failure beyond.
* For \(K=2^m,\ 3\le m\le8\) test the full low-by-high
  table of the pure substitution on odd low residues and
  \(0\le q<K/4\). Predict rank \(K/4\) and the same
  rank even after doubling the high range. Test every
  prefix of the first range. Compare the signed sums to
  direct formal composition. Check for failures when
  carrying the pure formula into the true coordinate
  beyond its guaranteed range.
* At the true coordinate and \(K\mid 2M\) test every
  \(K\ge8\) with \(K^2/4\le A\) in the above ten panels.
  Use the two square targets \(M=K^2 A, 9 K^2 A\)
  when r is even, and \(2K^2 A,18K^2 A\) otherwise.
  Add a smaller dyadically divisible square at the first
  possible valuation, multiplied by an odd square to
  place it above \(AK^2\). Require the latter to
  change some entries without lowering rank.
  Verify the fixed-index coefficient with and without
  the unit correction on a separate small complete
  input panel \(A=4,16,64\), positive even square roots
  through 64, using an independent signed square count.
  Require an actual failure on dropping the correction.
* Size a rank witness using only residues of C with
  known visible terms for every physical shift-48 row.
  Interpret it only for separated tables. No model fit,
  physical labels or speed credit for a formal identity.

### Correction before the second replay

The first run stopped on an auxiliary disjoint-support
assertion. Roots \(x\) and \(K/2-x\) both lie below
\(K/2\) and have equal squares modulo K. For example at
\(K=8\) the squares 1 and 9 both hit the first low
residue. The signed table before the two triangular
transforms should instead be the incidence matrix of a
tree with the last vertex removed. Keep the original rank
predictions. Check the two end indices per eligible
residue, connectivity, the precise edge count and the
extra dependency at the first excess column, including
a direct parity check of the full untrimmed incidence
matrix after discarding roots above \(K/2\).

## A tree for a low and high split

Put \(t=z/(1+z^2)\), with inverse
\(z_0(t)=\sum_{i\ge1}t^{2^i-1}\) by the equation
\(z_0=t(1+z_0^2)\). Both changes preserve the
logarithmic differential over the binary field.
Consequently for positive odd n the coefficient of
\(B(t)=\Delta(z_0(t))\) is
\[
 [z^n]\Delta(z)(1+z^2)^n
 =\sum_{x>0,\ x\ {\rm odd}}\binom n{(n-x^2)/2}\pmod2 .
\]
Out-of-range terms vanish. By binary expansion this is
the parity of the ways to assign signs to the set bits
of n so their sum is a positive square.

Let \(K=2^m,\ m\ge3,\ L=K/4\). In the matrix
\(B_{b,q}=[t^{Kq+b}]B(t)\), use odd \(1\le b<K\)
and nonnegative q. **The first L columns are independent.
The whole infinite matrix has rank L.** There is also
an explicit first relation,
\[
              B_{\cdot,L}=\sum_{i=0}^{m-2} B_{\cdot,L-2^i}.
\]

For a positive integer d write \(P_{d,c}=1\) at each
positive signed sum c of its set bits, with zeros
elsewhere. Each sum is attained once, since the flipped
bits are recovered from \((d-c)/2\). Take \(P_{0,0}=1\)
with zeros in the rest of that row and column.
This is unit lower triangular, also on odd indices.
Before applying P on the low and high sides the matrix is
\[
 E_{a,s}=[Ks+a\text{ is a positive square}]
        +[Ks-a\text{ is a positive square}],
 \qquad 1\le a<K\ \text{odd},\quad s\ge0.
\]
For a positive high sum the low part may have either
sign. For zero high sum only the positive low sum counts.
Thus \(B=P_{\rm odd} E P^\mathsf{T}\) with the stated
index ranges. Only \(a\equiv\pm1\bmod8\) can occur in E,
giving the upper bound L.

Use the columns from zero through L inclusive. All
contributing positive odd roots are less than \(K/2\),
since \((K/2+1)^2=KL+K+1\). For each positive odd
\(x<L\) the two roots \(x,K/2-x\) have equal squares
modulo K. These are the only repetitions. Indeed a match
forces one of the sum or difference divisible by \(K/2\)
as the other has valuation one. The opposite square
residue is impossible modulo eight. The two rows
\(a=x^2\bmod K\) and \(K-a\) are exactly two edges
\[
          s\leftrightarrow t,\qquad s+1\leftrightarrow t+1,
          \qquad s=\lfloor x^2/K\rfloor,\quad t=s+L-x.
\]
This accounts for every eligible row.

To prove connectivity give every vertex a value constant
on edges. As x increases by two, s increases by zero
or one and t falls by two or one. At a unit increase,
the old edge \(s\leftrightarrow t\) and new shifted
edge \(s+2\leftrightarrow t\) give equal values at
s and \(s+2\). Starting at zero this identifies each
parity through the last s plus one. The last x equals
\(L-1\), giving \(t=s+1\), so the two parities agree.
The consecutive pairs \(t,t+1\) start at \(L-1,L\)
and cover every remaining vertex. This also handles
\(K=8\) directly. The L edges on \(L+1\) vertices
form a tree. Its incidence matrix has just the constant
vector in its right kernel. Deleting the last column
proves the claim for E and hence for B.

For the extra relation, the high transform keeps column L
unchanged. For each \(0\le i<m-2\) the positive signed
sums of \(L-2^i\) give exactly those positive \(s<L\)
of valuation i. The remaining term \(i=m-2\) supplies
zero. Adding those columns gives the sum of all earlier
raw columns, equal to the last one. A prime-researcher
independently reviewed the connectivity, boundary cases
and transformed relation.

## Applying the result at a fixed M

For the [coordinate](gfn_theta_weights.md#an-exact-coordinate-for-separating-c)
\(u^{A-1}=D L_r\), write its inverse as \(z(u)\).
From the first three odd Lambert terms,
\[
  (D L_r)/z^{A-1}=1+z^2+z^{2A-2}+O(z^{2A}),\qquad
  (t/z)^{A-1}=(1+z^2)/(1+z^{2A}).
\]
Taking the unique odd unit root and reverting each
series preserves the first discrepancy in degree \(2A-1\)
of the coordinates. The same holds after composing
with the odd squares, which have linear term one.
Thus \(K^2/4\le A\) suffices for the first L columns
of the actual coordinate to have exactly the above rank.

The fixed-index scalar needs
\[
 [z^M]\Delta(z)H_C(z)
   =[u^M]B_M(u)H_C(z(u)),\qquad
 B_M(u)=\Delta(z(u))(u/z(u))^M.
\]
If \(K\mid 2M\), the unit is a series in \(u^K\)
since \(z(u)/u\) is even and the dyadic part of M
acts by Frobenius. This is another unit triangular
column operation. In particular the rank still holds
for **each such M**, allowing a different factorization
for each candidate. The relation for the pure substitution
can change.

For the [physical strip](gfn_circle_large_shift.md#candidate-supply-and-proof)
use \(r=2j-2,\ 2^{166096403}\le X,\ h=100663296\).
Take
\[
 m=\min(j,2h-2j+1,166096403-r-1).
\]
Then \(K^2/4\le A,\ K\mid2M,\ AK^2\le M\).
For all indicated j the [universal rule](gfn_theta_join.md#when-the-same-auxiliary-series-serve-every-candidate)
holds, K divides A, and every odd \(1\le C<K\)
has a visible term by \(\operatorname{ord} H_C\le AC^2-C\).
Its required low residue is \(b\equiv M+C\bmod K\),
a permutation of the odd residues. The slack from
\(A(K-1)^2\) to M exceeds \(K^2/4\), so simple order
bounds allow all witness columns.

| j | \(\log_2 K\) | Lower bound on binary rank as a power of two |
| ---: | ---: | ---: |
| 32,966,563 | 32,966,563 | 32,966,561 |
| 33,554,432 | 33,554,432 | 33,554,430 |
| 55,532,139 | 55,032,126 | 55,032,124 |
| 55,532,140 | 55,032,124 | 55,032,122 |

For example a sum of products of low-only and high-only
functions representing the whole indicated factor table
at the last unpooled bin needs at least \(2^{55032124}\)
terms. The much finer \(2A\) residue of each \(H_C\)
can select far fewer entries. The theorem allows such a
sparse lookup, a different decomposition, or cancellation
with the other factor before building the table.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_catalan.py
~~~

The [checker](gfn_theta_catalan.py) matched 21,840 signed
cells, 126 prefix ranks, all six transformed dependencies,
4,082 in-range odd coefficients and ten predicted boundary
failures. The 60 true rank tests passed with 496 bits
changed by the unit in aggregate. All 96 direct scalar
checks matched, with 31 errors on omitting the unit.
The failed disjointness check, corrected replay and extra
dependency replay used .27 CPU / .31 elapsed seconds
combined on the Apple M4 with Python 3.14.6, peak RSS
21,233,664 bytes. No GPU, cloud or candidate labels.
Credit zero campaign savings. The open scalar issue is
whether the exact \(2A\) residue selected in each column
avoids the large separated table.

# Rank after fixing every direction of an affine draw

## Protocol · 2026-12-18

The [seed rank](quadratic_line_field_trace.md) and
[direction expansion](quadratic_line_affine_derivative.md)
allow a solver to specialize to one sampled matrix.
Test whether the actual query still has high binary
matrix rank in the **offset alone**, simultaneously for
all nonempty address sets, even when the set is selected
after seeing the directions. Keep the same split wheel,
positive mark or prime indicator and conditional minimum
prime fraction \(2^{-24}\) on the original line.

* For a function of row and column words test the
  rank of its difference in a uniform XOR direction.
  The prime-researcher's fiber argument predicts that
  if a fraction \(\delta>0\) of the translated sums
  \(h+T_u g\) have rank at most \(t\), the rank of
  \(g\) is at most \(1/\delta+2bt\) with \(b\) row
  bits. Try this even with an arbitrary additive
  offset table \(h\). Check the row-space integration
  step and loss per direction. Require rank above
  \(2^{1339300}\) with failure below \(2^{-1339400}\)
  after 21 directions and allowing every subset.
* For directions \(M_j\) represent the query at a
  subset by a polynomial in the commuting translations
  \(T_{M_j}\). Use \(X_j=1+T_{M_j}\), \(X_j^2=0\).
  Test multiplication by the complement of a minimal
  support to recover the full flat. Check the stronger
  deterministic recovery for odd subsets. Require
  counterexamples to using a nonminimal support or
  dropping the nonempty-set condition.
* Enumerate all functions on two row bits and one
  column bit, every additive table, all directions and
  all nonvacuous rank thresholds. Test recovery on
  all nonempty three-bit address sets in the formal
  algebra and on the complete two-bit address laws
  on three output bits, including singular directions.
  Include a case of losing rank for a bad draw and
  a changed result if the address set depends on
  the evaluation offset. Also compare all subsets
  on miniature positive lines using deterministic
  seed 20261218. Record the largest explicit costs
  and the remaining scope for a single sampled offset.

Use one low-priority thread, no target powers, new
prediction holdouts, GPU or Colab. Charge the
[affine schedule](quadratic_line_affine_moments.md)
for acquisition, proof and verification.

### Refinement after the first translation check

The first permutation check caught a short row mask
in the miniature rank routine. Use all the bits of
each column. Test the prime-researcher's stronger
bound on rank loss via the leading monomials in a
basis of the column space. On every three-bit
Boolean column and all pairs of such columns
compare derivative ranks to the number of pivots
containing each variable. Require an example where
the pivot lower bound is strict. Check the entropy
prices for losses of 10, 12 and 25 bits per step.

## A whole family of large ranks for almost every draw

Let \(f\) be the prime bit or the positive odd-coordinate
mark on the [original line](quadratic_line_cubes.md).
View the \(83388608\) bits of the offset \(a=(x,y)\)
as \(b=22\cdot1895195=41694290\) low row bits and
the remaining column bits. The [raw identity minor](quadratic_line_field_trace.md)
gives binary rank greater than \(2^{1339972}\)
assuming at least \(2^{-24}\) of the line consists of
primes. Fixing the six top bits in that argument
exhibits a submatrix of this full matrix.

For independent uniform directions \(u_1,\ldots,u_{21}\)
write \(Mv=\sum v_i u_i\) with binary addition.
With failure probability less than \(2^{-1339430}\),
**every nonempty subset** \(S\) of the \(2^{21}\)
addresses has
\[
 {\rm rank}_{\mathbb F_2}
   \left[\bigoplus_{v\in S} f(a+Mv)\right]_{x,y}
 >2^{1339384}.
\]
This includes all bisection shapes, any rearrangement
of the address labels and any choice of \(S\) made
from \(M\) alone. Each matrix is evaluated with one
set across all offsets. The result concerns exact
representations as sums of products of row and column
functions. A calculation tailored to both a single
offset and the directions remains open.

### One uniform direction

Write \(T_u g(a)=g(a+u)\) and \(D_u=1+T_u\).
Translations independently permute rows and columns.
For any fixed binary matrices \(h,g\), let \(\delta>0\)
be the fraction of shifts \(u\) for which
\({\rm rank}(h+T_u g)\le t\). In a fiber with the
column component of \(u\) fixed, choose bad row
components of density at least \(\delta\). Subtract
one of these row components from the others and take
a basis \(w_1,\ldots,w_s\) from the differences.
Then \(2^{b-s}\le1/\delta\).
Each \(D_{(w_j,0)}g\) has rank at most \(2t\) by
adding two bad tables and undoing the common shift.

Every row of \(g\) is a sum of a representative
of its coset and rows of these difference matrices,
by walking along the basis directions. Consequently
\[
      {\rm rank}(g)\le2^{b-s}+2st\le1/\delta+2bt .
\]
This fiber argument came from the independent
prime-researcher. For \({\rm rank}(g)>R_0\) take
\(t=R_0/2^{27}\). Since \(2b/2^{27}<2/3\), the
bad fraction is less than \(3/R_0\). Set \(h=g\)
and iterate on fresh directions. After 21 successful
steps the full flat \(\prod_i D_{u_i} f\) has rank
greater than \(2^{1339972-27\cdot21}=2^{1339405}\).
The total failure probability is less than
\(3\sum_{j=0}^{20}2^{27j-1339972}<2^{-1339430}\).

### Every shaped query from the full flat bound

In the formal binary algebra \(X_j^2=0\) form
\[
       P_S=\sum_{v\in S}\prod_{j:v_j=1}(1+X_j).
\]
The upper subset transform is invertible, so for
nonempty \(S\) some monomial \(X^A\) is present.
Choose one minimal by inclusion. Then
\(X^{A^c}P_S=\prod_j X_j\). Every term using a
variable outside \(A\) dies by squaring, and no
proper subset of \(A\) occurs. Substitute
\(X_j=D_{u_j}\), which commute and square to zero.
The full flat is thus an XOR of at most \(2^{21-|A|}\)
translates of the shaped answer. Rank subadditivity
proves the simultaneous bound without any union cost
over shapes. The identity also holds on singular maps.

For odd \(|S|\) the query operator itself squares
to the identity by characteristic two. This gives
the deterministic lower bound \({\rm rank}(f)/|S|\)
for every choice of directions. Short scans can be
padded with unused independent columns for the
probability argument. For six independent blocks
and both flags a union bound costs a factor of at
most twelve, keeping failure below \(2^{-1339426}\).

### Sharpening by the entropy of monomials

Use the difference basis as the first \(s\) row
directions after an invertible change of coordinates.
Write the column space of \(g\) as squarefree binary
polynomials on row bits. Echelonize for distinct
leading monomials in lexicographic order. In a basis
polynomial whose leading support contains \(j\),
differencing in \(j\) deletes that bit from the
leading support and drops terms missing it. Deletion
preserves order among the surviving terms. Hence
each of the first \(s\) variables occurs in at most
\(2t\) leading monomials.

Draw a uniform leading support among the
\(r={\rm rank}(g)\) pivots. If \(t=R_0/2^l\) and
\(r>R_0\), each of its first \(s\) bits is set
with probability at most \(2^{1-l}\).
Entropy subadditivity and the elementary binary
entropy bound \(H_2(z)\le z\log_2(e/z)\) give
\[
 \log_2 r\le b-s+s H_2(2^{1-l})
        \le\log_2(1/\delta)+b(2l+1)/2^l .
\]
For each row below the replay checks
\(c+b(2l+1)/2^l<1339972-20l\). Thus every step
fails with probability below \(2^{-c}\) conditional
on earlier success. Charge 21 steps and 21 further
bits of rank loss for the simultaneous statement.

| Loss \(l\) per step | \(c\) | All ranks exceed | Failure below per flag and scan |
| ---: | ---: | ---: | ---: |
| 10 | 480,000 | \(2^{1339741}\) | \(2^{-479995}\) |
| 12 | 1,075,000 | \(2^{1339699}\) | \(2^{-1074995}\) |
| 25 | 1,339,408 | \(2^{1339426}\) | \(2^{-1339403}\) |

## Replay and limits

The [replay](quadratic_line_affine_rank.py) in the
[one-thread environment](quadratic_line_supply.md)
checked 196,608 fiber thresholds with 13 equalities
and 1,726 nonempty zero-rank fibers. A separate
sixteen-row identity example gave 16 shifts of rank
at most one. Of 196,608 pivot inequalities, 62,316
were strict. For 255 nonempty sets on three address
bits, an arbitrary term choice failed 655 times.
All 245,760 two-direction reconstructions and
131,072 odd inversions passed. Some draws lost rank
in 13,152 comparisons against the raw matrix.
On a point mass one can always choose a singleton
after inspecting the offset to make the result zero,
while the full flat has nonzero entries.

The six prior positive progressions used 64 acquired
flags for 6,120 subset tests. There were 2,654
nonzero sums and only two nonzero full-flat tables
in these deliberately small spaces. The final M4 run
used .44 CPU seconds, .50 wall seconds and 59,162,624
bytes peak RSS. The initial short-mask failure used
.31 CPU seconds. The prime-researcher independently
checked the transfer and minimal-support identities
and supplied the entropy refinement.

At 320 decimal GB/s, one bit per separated term
would require more than \(2^{1339317}\) years even
under the basic bound. The [six-block plan](quadratic_line_affine_moments.md)
allows 8.914–10.369 days per answer after the
candidate-generation allowance, two proof paths
and reserves. The rank price applies to explicitly
listing the separated terms. It leaves implicit
nonlinear evaluation and controlled approximation
of the scalar open.

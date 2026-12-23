# Commuting shifts on the complementary transfer

## Protocol · 2026-12-19

Try to pass the [folded precision](quadratic_line_radius_strip_singular_grid_fold.md)
at a later height using two earlier heights as well.
In the [projective transfer](quadratic_line_radius_strip_singular_grid_nineform.md)
replace the sign variable by \(z^2\delta\) with \(\delta^2=0\),
use projective weights \(2j\) on level \(j\), and divide
the complementary operator by \(z^2\). Predict periodic
powers with period dividing 12 after at most six powers
modulo \(z^2\). Check the full zero-sum cubic space
and the separate trivial cubic space on every basis
vector, requiring a proof that the omitted levels
cannot contribute. Record the least preperiod and
period and reject the stated bound on any failure.

Lift the identity by Frobenius and combine with a
shift canceling the ordinary line. Require a four-height
identity on all six whole-label words at precision beyond
the later of the first two heights. Use the complete
residue recurrence at widths 32, 64, then 128 as a
held-out width. Count individual compared cells, require
failures of omitting the earlier correction, and give
the cost and limits of the resulting identity. No
target powers, sieve advantage, training or accelerator.

The first full matrix run gave preperiod one in both
cases, with signed periods two and six for the trivial
and nontrivial cubic spaces. For the unsigned projection
predict periods one and three with the same preperiod.
If this works, pay the single derivative in a large
Frobenius power separately, aiming at a displacement
of \(6N\) in \(k\) and at least \(2N-5\) additional
signed coefficients for dyadic \(N\).

The unsigned cubic period is also six modulo \(z^2\),
rejecting this attempted improvement. Determine the
least monic **binary** annihilator of the image through
degree six, for the two projections separately and
jointly. Check modulo \(z\) and \(z^2\) with the sign.
Charge the largest height displacement of every term.

The signed image polynomials modulo \(z^2\) are
\(1+x^2\) at the trivial character and
\(1+x^2+x^4\) at the nontrivial one. Put \(W=16N\)
and \(s=4N\). Check the four-height prediction at
every \(10N+2\le K\le W+4\). The shift-sum
\(D_j=C_j+C_{j+s}\) should satisfy
\(D_K=(1+Y^s)D_{K-s}+(1+Y^{2s})P D_{K-2s}\)
at \(K\ge14N+3\), or \(14N+2\) even, where
\(P\) sums the other two colors of the same sign.
Measure the last failure before the bound, and test
both dropping the last term and using the identity
in place of \(P\). Also look at the easier interval
\(K\ge W+1\) to distinguish the simple period.

The last failure was \(K=14N\) for all three widths.
For the uncolored sums within one fixed physical sign,
predict rank one for the constant normalized operator
and stable scalar \(1+z^2\bmod z^4\) unsigned. Test
\(C_K=(Y^s+Y^{2s})C_{K-s}\) for \(K\ge5W/8+3\)
and \(C_K=(1+Y^s)C_{K-s}\) for \(K\ge3W/4+4\).
Use both signs on the earlier widths and fresh 256,
checking the stable scalar separately by the transfer.
Require actual failures of the simpler formula outside
its predicted range.

## The two relations

At \(n=2k+1\), count whole ordinary marks of
\(2^{n+2}-w^2\) with the conventions of the
[signed tree](quadratic_line_radius_strip_singular_grid_fiber.md).
Use the physical sign and the three colors
\(4^{1-k}w^2\bmod9\). The exponent of \(Y=1+z\)
is \(i=\log_9(w^2)\), compatible at all precisions.
At dyadic width \(W\), reduction modulo \(z^W=1+Y^W\)
therefore gives every parity at \(w^2\bmod8W\).
Let \(C_k\) denote the six raw words, \(U_k\) the
two words after summing colors within a sign, and
\(P\) the map sending each color to the sum of the
**other two colors of the same sign**. All sums
are binary. An ordinary mark can have a square cofactor.

1. For every power of two \(s\ge4\) and \(K>s\),
   \[
   U_K=(Y^s+Y^{2s})U_{K-s}
       \pmod {z^{\min(3K-2s-3,\ K+2s-1)}}.                 \tag{1}
   \]
   In particular at \(W=4s\), **every cell** is
   determined by two cells at the earlier height when
   \(K\ge W/2+1\). For \(K\ge3W/4+1\), the simpler
   multiplier \(1+Y^s\) works because the difference
   \(z^{2s}U_{K-s}\) vanishes. Here one can also use
   \(1+Y^{-s}\) for the same reason.
2. Let \(W=16N\), \(N\) a power of two, and \(s=4N\).
   For \(K\ge14N+2\), write \(D_j=C_j+C_{j+s}\).
   In the full width-\(W\) table,
   \[
          D_K=z^s D_{K-s}+z^{2s}P D_{K-2s}.                 \tag{2}
   \]
   Equivalently, with \(A=1+Y^s,\ B=1+Y^{2s}\),
   \[
   C_{K+s}+Y^s C_K+(A I+B P)C_{K-s}+B P C_{K-2s}=0 .
   \]
   One later cell constrains one cell at \(K\) and
   two at \(K-s\), plus width-\(W/2\) parent parities
   at \(K-s,K-2s\). The earliest row enters only through
   these parents. This distinction matters when using
   a later measurement to infer an earlier child.

Both formulas apply to signed raw rows before any
deletion of lower orders. The two powers in (1) are
cheap shifts. They still need values at the earlier
height. For \(W=2^{29},s=2^{27}\) the thresholds in
(1) and (2) are respectively \(268435457\) and
\(469762050\) in \(K\). Each cell then has a square
condition through 32 bits.

## Full transfer of the lowest complementary terms

Use the paired operator \(M\), root, terminals and scale
\(H\) in the [projective proof](quadratic_line_radius_strip_singular_grid_nineform.md).
Include the odd-sign parity \(J\) by changing its variable
to \(t_0=z^2\delta,\ \delta^2=0\). Extraction of \(J=1\)
now costs two powers. Work with two separate coefficient
spaces, the constant ternary function and the six-dimensional
zero-sum space at the nontrivial cubic character. For the
former drop all ternary phases.

Use the projective levels on the first \(j\) bits of
\(((X-1)/4,(S-3)/8)\), with weights \(w_j=2j\).
The one-sign terminal pays these weights by \(2^j\ge2j\).
Each pair pulls level \(j\) to at most \(j-2\), floored
at zero. Scale differences at level \(i\ge1\) cost at
least \(2^{i+1}\) before division by the output weight.
Consequently an input or output of level at least two
costs **at least four** in \(M\). Indeed a drop by two
levels suffices, and any higher output level than the
pulled-back level needs a scale difference. When the
input alone is high, that difference also carries the
input weight.

On the cubic space \(M^2+M=0\bmod z^2\) as in the
projective proof. Write \(\Pi=\lim M^{2^a}\), the
ordinary projector. Then \(\Pi=M^2\bmod z^4\).
On the trivial space take \(\Pi=0\), since the four
constant branches sum to zero through degree one.
On both spaces \(G=M(1-\Pi)/z^2\) is integral.
Modulo \(z^2\) it has no input or output beyond
levels zero and one. This proves that the finite
matrix calculation covers all levels, including
arbitrarily large input depths.

### Reproducible matrix certificate

At level one keep the root \((1,3)\) and the two
other reachable pair classes \((1,11),(5,11)\)
modulo \((8,16)\). For signs \(e,h\), put
\[
 c=1-2eX,\quad a=3+2eX,\quad
 b=3c+2hS,\quad g=c-2hS.
\]
The next point is \((a/g,b/g)\). For each branch
use the exponent difference of \(g+14a+2b\)
and \(1+14X+2S\), evaluated modulo 32 before taking
the log of the squares. This gives powers of \(Y\)
through degree seven. Use \(\xi^{r'+1}\) on the
cubic space, \(r'=1-er,\ v'=r'+ehv\) modulo three.
Multiply by \(1+z^2\delta\) if \(e=-1\).
In the [replay](quadratic_line_radius_strip_singular_grid_transient.py)
the first block is the root value and the other two
blocks are differences from it divided by \(z^2\).
Use the two vectors \((1,0,1),(0,1,1)\) in \(v\) for
each \(r\) on each block. Thus the 18 cubic and three
trivial input columns are full bases over their
respective coefficient rings.

Compute \((M+M^3)/z^2\) in the cubic case and \(M/z^2\)
in the trivial case. The following are the least monic
binary polynomials \(f\) with constant one and
\(G f(G)=0\) at the indicated precisions. All coefficients
include the dual variable. Each list follows by checking
every odd bit mask in increasing order through degree six.

| Modulus | Trivial | Cubic | Joint |
| --- | --- | --- | --- |
| \(z\) | \(1+x\) | \(1+x^2+x^4\) | \(\sum_{i=0}^5 x^i\) |
| \(z^2\) | \(1+x^2\) | \(1+x^2+x^4\) | \(1+x^6\) |

Both signed matrices have preperiod one at \(z^2\),
then periods two and six. The unsigned periods are
one and six. In particular a shorter cubic period
of three already fails before retaining the sign.

### Lifting the cubic relation

Raise \(G f(G)\) to power \(N\) by Frobenius. For
every \(m\ge N\) on the cubic space this gives
\[
           G^m(1+G^{2N}+G^{4N})=0\bmod z^{2N}.
\]
The trivial version omits the last term. Let \(T_j\)
be the complementary part of the raw row. For the
cubic identity start at \(j=K-8N\). Then
\(m=(j-1)/2\) at odd \(j\), \((j-2)/2\) at even \(j\).
At \(K\ge10N+2\) both have \(m\ge N\). Restoring the
\(z^{2m}\) factors at the three heights gives a
coefficient \(z^{8N}\) on the earliest term and
\(z^{4N}\) on the middle one. At even \(j\) the
complementary two-sign terminal is already divisible
by \(z^2\), by the terminal improvement in the
projective proof. With the new weights its nonconstant
levels still cost \(2^{i+1}-2i\ge2\), and the sign
part contains \(z^2\). The trivial two-sign terminal
has the same divisibility by the four-branch sum.
At odd \(j\) use only integrality. After extracting
the sign, the precision is at least
\[
                        K+2N-2-[K\text{ odd}].
\]
Use the trivial identity starting at \(K-4N\).
On the three colors, \(P\) kills constant triples
and is the identity on triples of sum zero. Thus
\(T_K+z^s T_{K-s}+z^{2s}P T_{K-2s}=0\) to this
precision in every raw channel. All height shifts
preserve the physical sign convention, and the
normalized cubic phase differs from the paired
phase by a fixed factor at common parity.

Finally \(s=W/4\) adds \(W/8\) pairs, an even number.
This removes the ordinary dual derivative, and
\(\lambda^{W/8}=1\bmod z^W\) by the
[ordinary scalar](quadratic_line_radius_strip_singular_grid_transfer.md).
Take the difference between this identity and its
translate by \(s\) to get (2) whenever the stated
precision reaches \(W\). More generally the corrected
row \(C_K+z^s C_{K-s}+z^{2s}P C_{K-2s}\) obeys
the ordinary scalar rule at any shift divisible by
four up to that precision.

## A second ordinary line for the uncolored words

The constant matrix of \(G\) on the trivial space
has just one nonzero entry, one at the root on the
root column, including the scaled sign. Unsigned,
\(G^2=G\bmod z^2\). Its ordinary line therefore
exists by successive squaring and its unsigned
complement has order at least two. Denote its
unsigned unit eigenvalue by \(\eta\).

To read \(\eta\bmod z^4\), start on the constant
column, compare \(G^2\) and \(G^3\), and take the
ratio at the root. The unsigned complementary
power is already zero there. A path leaving levels
zero and one and returning costs at least four
in \(G\), two each way by the level estimates.
Thus only the three-by-three low block is needed
for the ratio. Compute \(M\) on that block through
degree five, using two extra powers before dividing
level-one differences. The logs modulo eight suffice.
In order of increasing bit index, the resulting
root polynomials are encoded by 13 and 9. Hence
\[
             \eta=(1+z^3)/(1+z^2+z^3)
                       =1+z^2\bmod z^4 .
\]

### Faster decay away from this line

Here a single normalized step gives a stronger
error estimate than the preceding pair truncation.
Keep level zero constant. At level \(i\ge1\) use
\[
             X\bmod 2^{i+2},\quad S\bmod 2^{i+4},
             \qquad w_i=3i-1.
\]
At level zero \(X=1\bmod4,\ S=3\bmod8\).
For each sign \(e\), set \(D=1-2eX\). The map
\((X,S)\mapsto(S/D,4/D-1)\) sends agreement at
level \(i\) to agreement at \(i+1\). At zero use
\(D\bmod8\) to compute the second output modulo
32. At higher levels subtract the two fractions.

Divide each internal step by \(z\) after summing
the two branches with the projective scale from
the nineform proof. Call the operators \(F_0,F_1\)
according as the negative branch carries no sign
or the weight \(1+z^2\delta\). Both have block form
on the root and the remaining weighted levels
\[
                   F_b=
                   \begin{pmatrix}
                      a_b & z B_b\\ z C_b & z^2 D_b
                   \end{pmatrix},
                   \qquad a_b(0)=1.
\]
Indeed on the constant column the scale exponents
differ by an odd number, so their sum starts at
degree one. The first-level weight is two. Pulling
a higher level down one pays three, leaving two
after division. At an output \(i\ge1\) requiring
a scale difference, the cost from the constant
column is at least \(2^{i+1}-(3i-1)-1\ge1\).
Every other input column contributes at least
two more. These estimates are uniform in depth.

Both possible pair products \(F_1F_0,F_0F_1\)
reduce to the root projector modulo \(z\) and
have rank-one commuting projectors by the same
squaring argument. The individual steps intertwine
them because \(F_b(F_{1-b}F_b)^j=(F_bF_{1-b})^j F_b\).
On either complementary kernel a vector \((u,v)\)
has \(u\in z^{r+1}\) whenever the nonconstant
coordinates \(v\) lie in \(z^r\). This follows
from the root row of the projector, which has
unit leading entry and other entries divisible
by \(z\). The block form then gives \(v'\in z^{r+2}\)
at the next step. At the root the final evaluation
gains one further power.

The terminal sum belongs to \(z\) times this
weighted module. At the root its two constants
cancel. For \(i\ge2\) compare the terminal quotient
\[
             (S+2eX)/(1+\alpha X+\beta S).
\]
At fixed \(S\), a change in \(X\) is multiplied
by a factor divisible by four since
\(2e(1+\beta S)-\alpha S=0\bmod4\).
At agreement level \(i-1\), the quotient therefore
agrees modulo \(2^{i+3}\). The log of its square
agrees modulo \(2^{i+1}\), enough to pay
\(w_i+1=3i\) by Frobenius. At level one only
the change in \(S\) can affect the quotient
modulo 16. The two signs see the same change
modulo 16, either zero or eight, since its factor
is odd. A change by eight toggles the log by two
modulo four for both branches. The coefficients
of degree two in those two differences cancel,
leaving at least three. The sign multiplier has
constant term one and preserves this cancellation.

At height \(k\) there are \(k-1\) internal steps.
Their normalized complementary part costs at
least \(1+2(k-1)+1\) powers at the root by the
terminal, the successive gains and the root
evaluation. Restoring the \(k-1\) divisions
and extracting the sign gives at least
\[
                         3k-3 .
\]
This estimate holds on both parities of \(k\).
The unit on the new unsigned line is still
\(\eta\). In either choice of weights, the
normalized iterates of the same constant function
have the same root values. Their consecutive
ratios tend to the unit on that line because
the constant column has unit ordinary projection.

### Recovering the two shifted cells

Put \(j=K-s>0\). A shift by \(s\) introduces
\(s/2\) more pairs on the same projected line.
Since \(s/2\) is even it removes the dual
derivative. Restoring the internal powers of \(z\)
gives the multiplier \(z^s\eta^{s/2}\) up to
precision \(3j-3+s=3K-2s-3\), including the
error of the earlier row. The physical signs
agree because \(4\mid s\). By Frobenius
\[
      z^s\eta^{s/2}=z^s(1+z^s)+O(z^{3s})
                    =Y^s+Y^{2s}+O(z^{3s}).
\]
The [signed moment bound](quadratic_line_radius_strip_singular_grid_fiber.md)
gives \(U_j=0\bmod z^{j-1}\). It applies in the
logarithmic coordinate by the [triangular change
of index](quadratic_line_radius_strip_singular_grid_auxiliary.md).
Multiplying the scalar error by the actual earlier
word therefore costs at least \(K+2s-1\). This
proves (1) and the simplified form in its range.

## Complete row comparisons and cost

The [replay](quadratic_line_radius_strip_singular_grid_transient.py)
uses the independent residue recurrence from the
nineform calculation, with \(c^2\) carried as a
cyclic bitset and unprojected ternary residues.
All six cells include every label and every square
cofactor. No sieve or learned ranking enters either
side. These are exact finite identities, so checking
all coordinates requires no sampling interval.

| Width | Bits in (2) through \(K=W\) | Last failure of (2) | Bits in (1) from \(K=W/2+1\) through \(W\) | Last failure of (1) | Last failure using \(1+Y^s\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 576 | 28 | 1,024 | 15 | 23 |
| 64 | 2,688 | 56 | 4,096 | 31 | 47 |
| 128 | 11,520 | 112 | 16,384 | 63 | 95 |
| 256 | 47,616 | 224 | 65,536 | 127 | 191 |

On the 62,400 bits of (2), omitting all corrections
failed on 31,696 bits. Removing the earliest term
failed on 31,056. Replacing \(P\) by the identity
failed on 28,752. Width 128 was the first holdout
for (2). The stronger uncolored test added 256
after seeing the earlier widths. The bound \(W/2+1\)
was sharpened by proof after all four measurements.
The observed extra success at \(K=W/2\) remains
outside (1). The residue run independently checks
the row identities. The matrix certificate itself
has a single implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_transient.py
~~~

The last replay used 2.28 M4 CPU seconds, 2.30
wall seconds and 61,161,472 bytes peak RSS. Including
the exploratory matrices, rejected half-period and
shorter runs, six calls used 5.18 CPU seconds and
5.29 summed wall seconds. No target powers, training,
accelerator or cloud. At full scale each right side
uses a constant number of cell queries, with their
acquisition still to be charged. These relations
give no measured improvement to the [direct
estimate](quadratic_line_deep.md) of 252,934–253,125
T4-years at half odds. A next test is to eliminate the
earlier parities using exact lower-order lifts, retaining
the cost of every extra height and remaining square
cofactor before inferring any gain in prime yield.
